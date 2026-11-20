# Moderated t-tests (limma) and secreted ligand signature activity inference (SecAct).
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(SecAct))
scratch <- commandArgs(trailingOnly = TRUE)[[1L]]
output <- file.path(scratch, "aggregate")

read_matrix <- function(name) {
  as.matrix(read.delim(file.path(scratch, name), row.names = 1L, check.names = FALSE))
}
read_design <- function(name) read.delim(file.path(scratch, name), stringsAsFactors = FALSE)
emit <- function(table, name) {
  write.table(table, file.path(output, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

host <- read_matrix("host.tsv")
facs <- read_matrix("facs.tsv")
host_group <- read_design("host_design.tsv")$group
facs_design <- read_design("facs_design.tsv")
axis_map <- read_design("axes.tsv")
genes <- unique(axis_map$gene)
axes <- split(axis_map$gene, axis_map$axis)
main_score <- "SOS_Capillarization_8G"
homeostasis_score <- "LSEC_Fenestration_5G"
stopifnot(ncol(host) == 24L, ncol(facs) == 24L, length(genes) == 20L)
stopifnot(all(genes %in% rownames(host)), all(genes %in% rownames(facs)))

definitions <- list(
  grade3_vs_grade0 = c("grade0"),
  grade3_vs_combined_reference = c("grade0", "untreated"),
  grade3_vs_untreated = c("untreated")
)

standardized_values <- function(matrix, axis_members) {
  z <- t(scale(t(matrix)))
  scores <- t(vapply(axis_members,
                     function(members) colMeans(z[members, , drop = FALSE]),
                     numeric(ncol(matrix))))
  colnames(scores) <- colnames(matrix)
  list(z = z, scores = scores)
}

host_fit <- function(matrix, reference) {
  pick <- host_group == "grade3" | host_group %in% reference
  grade3 <- host_group[pick] == "grade3"
  model <- model.matrix(~ grade3)
  fit <- eBayes(lmFit(matrix[, pick, drop = FALSE], model))
  list(fit = fit, coefficient = 2L, n = sum(pick), n_grade3 = sum(grade3), pick = pick)
}

limma_rows <- function(fit, k, features, contrast, scope) {
  i <- match(features, rownames(fit$coefficients))
  se <- fit$stdev.unscaled[i, k] * sqrt(fit$s2.post[i])
  halfwidth <- qt(.975, fit$df.total[i]) * se
  raw_p <- fit$p.value[i, k]
  data.frame(
    feature = features, contrast = contrast, stat_unit = "patient", analysis_scope = scope,
    logFC = fit$coefficients[i, k], AveExpr = fit$Amean[i], t = fit$t[i, k],
    P.Value = raw_p, adj.P.Val = p.adjust(raw_p, method = "BH"),
    adj.P.Val_all_fitted_features = p.adjust(fit$p.value[, k], method = "BH")[i],
    logFC_ci95_low = fit$coefficients[i, k] - halfwidth,
    logFC_ci95_high = fit$coefficients[i, k] + halfwidth,
    stringsAsFactors = FALSE
  )
}

host_tables <- lapply(names(definitions), function(contrast) {
  model <- host_fit(host, definitions[[contrast]])
  table <- limma_rows(model$fit, model$coefficient, genes, contrast, "collapsed exact single-gene log2 RMA")
  table$n_total <- model$n
  table$n_grade3 <- model$n_grade3
  table$n_reference <- model$n - model$n_grade3
  table$empirical_bayes_background_n <- nrow(host)
  table
})
emit(do.call(rbind, host_tables), "host_limma_locked_genes.tsv")

sort_levels <- c("CD31", "EPCAM", "CD45", "FAP")
sort <- factor(facs_design$sort, levels = sort_levels)
block <- factor(facs_design$block)
facs_model <- model.matrix(~ 0 + sort + block)
stopifnot(qr(facs_model)$rank == ncol(facs_model), nlevels(block) == 6L)
facs_contrast <- numeric(ncol(facs_model))
facs_contrast[match(paste0("sort", sort_levels), colnames(facs_model))] <- c(1, -1/3, -1/3, -1/3)
facs_raw_fit <- eBayes(contrasts.fit(lmFit(facs, facs_model), facs_contrast))
facs_raw <- limma_rows(facs_raw_fit, 1L, genes, "CD31_vs_mean_EPCAM_CD45_FAP", "collapsed exact single-gene log2 RMA")

facs_features <- standardized_values(facs, axes)
facs_score_reference <- rbind(facs_features$z, facs_features$scores)
facs_score_fit <- eBayes(contrasts.fit(lmFit(facs_score_reference, facs_model), facs_contrast))
facs_scores <- limma_rows(facs_score_fit, 1L, rownames(facs_features$scores), "CD31_vs_mean_EPCAM_CD45_FAP", "mean within-cohort standardized genes")
facs_all <- rbind(facs_raw, facs_scores)
facs_all$patient_n <- nlevels(block)
facs_all$arrays_qc <- ncol(facs)
facs_all$paired_residual_df <- nrow(facs_model) - qr(facs_model)$rank
emit(facs_all, "facs_limma_patient_blocked.tsv")

# Locked biology names. No screening on inferred activity is used to add targets.
ligands <- c("VEGFA", "PGF", "ANGPT1", "ANGPT2", "THBS1")
signature <- getFromNamespace("load_sig_matrix", "SecAct")("SecAct", 5e5)
signature_genes <- intersect(rownames(host), rownames(signature$X))
stopifnot(length(signature_genes) >= 20L)
set.seed(20261118)
native <- SecAct::SecAct.activity.inference(
  inputProfile = host, is.differential = FALSE, is.singleSampleLevel = TRUE,
  sigMatrix = "SecAct", is.group.sig = TRUE, lambda = 5e5, nrand = 1000L, ncores = 4L,
  rng_method = "mt19937"
)
activity <- as.matrix(native$zscore)
stopifnot(ncol(activity) == 24L, identical(colnames(activity), colnames(host)))
usable <- apply(activity, 1L, function(a) all(is.finite(a)) && sd(a) > 0)
inferred <- activity[usable, , drop = FALSE]
available_ligands <- intersect(ligands, rownames(inferred))
coverage <- data.frame(
  ligand = ligands,
  is_native_signature = ligands %in% colnames(signature$X),
  estimate_status = ifelse(ligands %in% available_ligands, "ESTIMATED", "NOT_ESTIMABLE_NATIVE_ACTIVITY"),
  overlap_signature_genes_n = length(signature_genes),
  signature_matrix_genes_n = nrow(signature$X),
  assayed_exact_background_genes_n = nrow(host),
  native_version = as.character(packageVersion("SecAct")),
  inferential_unit = "patient"
)
emit(coverage, "host_secact_ligand_coverage.tsv")
stopifnot(length(available_ligands) > 0L)

secact_tables <- lapply(names(definitions)[1:2], function(contrast) {
  model <- host_fit(inferred, definitions[[contrast]])
  table <- limma_rows(model$fit, model$coefficient, available_ligands, contrast, "bulk liver inferred native SecAct activity z-score")
  names(table)[names(table) == "logFC"] <- "activity_z_difference"
  names(table)[names(table) == "logFC_ci95_low"] <- "activity_z_ci95_low"
  names(table)[names(table) == "logFC_ci95_high"] <- "activity_z_ci95_high"
  table$n_total <- model$n
  table$n_grade3 <- model$n_grade3
  table$n_reference <- model$n - model$n_grade3
  table$active_ligand_background_n <- nrow(inferred)
  table$role <- ifelse(table$feature == "VEGFA", "predefined focal ligand", "predefined auxiliary ligand")
  table
})
emit(do.call(rbind, secact_tables), "host_secact_prespecified_ligands.tsv")

secact_corr <- lapply(c("oxaliplatin_exposed", "all_available"), function(scope) {
  pick <- if (scope == "oxaliplatin_exposed") host_group != "untreated" else rep(TRUE, ncol(host))
  axes_here <- standardized_values(host[genes, pick, drop = FALSE], axes)$scores
  rows <- lapply(available_ligands, function(ligand) {
    x <- inferred[ligand, pick]
    do.call(rbind, lapply(c(main_score, homeostasis_score), function(score) {
      y <- axes_here[score, ]
      r <- cor.test(x, y, method = "pearson")
      rho <- cor.test(x, y, method = "spearman", exact = FALSE)
      data.frame(ligand = ligand, score = score, patient_n = sum(pick), stat_unit = "patient", sample_scope = scope,
                 pearson_r = unname(r$estimate), pearson_ci95_low = r$conf.int[[1L]],
                 pearson_ci95_high = r$conf.int[[2L]], pearson_p = r$p.value,
                 spearman_rho = unname(rho$estimate), spearman_p_asymptotic = rho$p.value)
    }))
  })
  result <- do.call(rbind, rows)
  result$pearson_bh_within_scope <- p.adjust(result$pearson_p, method = "BH")
  result
})
emit(do.call(rbind, secact_corr), "host_secact_axis_associations.tsv")
cat("limma", as.character(packageVersion("limma")), "| SecAct", as.character(packageVersion("SecAct")),
    "| patient-level bulk input", ncol(host), "| signature overlap", length(signature_genes),
    "| signature permutations", 1000L, "\n")
