#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_1.R (FIG v3.1 Native Laser-Aligned Asymmetric Composite)
# Host Non-Tumor Liver Sinusoidal Capillarization & Ligand Context (GSE32384)
# 100% dynamic lookup from plot_data/ & TRUTH_CARD.tsv; zero lollipop sticks
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggforce)
  library(scales)
  library(dplyr)
  library(tidyr)
  library(readr)
})

cmd_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_all, value = TRUE)
script_dir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1L]))) else getwd()
source(file.path(script_dir, "lib", "sci_pub_plot_primitives.R"))

args <- commandArgs(trailingOnly = TRUE)
proj_dir <- if (length(args) >= 1L) {
  args[[1L]]
} else {
  Sys.getenv("CRC_SOS_PROJECT_DIR", unset = dirname(script_dir))
}
out_dir <- file.path(proj_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

tc_df <- read_tsv(file.path(proj_dir, "TRUTH_CARD.tsv"), show_col_types = FALSE)
tc_num <- function(var_id, field) {
  row <- tc_df$Exact_Value[tc_df$Var_ID == var_id]
  stopifnot(length(row) == 1L)
  parts <- trimws(strsplit(row, ";", fixed = TRUE)[[1L]])
  kv <- strsplit(parts, "=", fixed = TRUE)
  keys <- vapply(kv, `[[`, character(1L), 1L)
  vals <- vapply(kv, `[[`, character(1L), 2L)
  idx <- match(field, keys)
  stopifnot(!is.na(idx))
  as.numeric(vals[[idx]])
}

fmt_p <- function(p) {
  ifelse(p < 1e-4, sprintf("P=%.2e", p), ifelse(p < 0.01, sprintf("P=%.4f", p), sprintf("P=%.3f", p)))
}

pal <- list(
  injury = "#B83B2B", protect = "#1F5A8A", lsec = "#0F766E",
  neutral = "#64748B", amber = "#C26D17", purple = "#6D28D9",
  dark = "#0F172A", ref = "#94A3B8"
)

theme_panel_card <- function(base_size = 8.8, legend_pos = "bottom") {
  theme_sci_pub(base_size = base_size, legend_pos = legend_pos) +
    theme(
      panel.background = element_rect(fill = "#F8FAFC", colour = "#CBD5E1", linewidth = 0.42),
      panel.grid.major.y = element_line(colour = "#E2E8F0", linewidth = 0.34),
      panel.grid.major.x = element_line(colour = "#EDF2F7", linewidth = 0.28)
    )
}

embed_complex_heatmap_panel <- function(ht_obj, width_px, height_px, tag_lbl, title_txt) {
  tmp_png <- tempfile(fileext = ".png")
  grDevices::png(tmp_png, width = width_px, height = height_px, res = 340, bg = "white")
  ComplexHeatmap::draw(
    ht_obj,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    merge_legend = TRUE,
    padding = unit(c(3, 3, 3, 3), "mm")
  )
  grDevices::dev.off()
  im <- magick::image_trim(magick::image_read(tmp_png), fuzz = 2)
  im <- magick::image_border(im, "white", "18x14")
  magick::image_write(im, tmp_png, format = "png")
  on.exit(unlink(tmp_png), add = TRUE)
  sci_embed_external_image_panel(tmp_png, tag = tag_lbl, title = title_txt)
}

build_single_zebra_forest <- function(df, xlab_txt, null_val = 0.0, xlims = NULL, tag_lbl = NULL, title_txt = NULL, sub_txt = NULL) {
  df <- df[seq_len(nrow(df)), , drop = FALSE]
  df$row_idx <- rev(seq_len(nrow(df)))
  df$sig_flag <- ifelse((df$low > null_val) | (df$high < null_val), "Sig", "NS")
  df$right_col <- paste0(sprintf("%.2f (%.2f–%.2f)", df$est, df$low, df$high), "  ", df$p_txt)
  zebra_df <- df[df$row_idx %% 2L == 0L, , drop = FALSE]
  zebra_df$x_lo <- xlims[1]
  zebra_df$x_hi <- xlims[2]

  p <- ggplot(df, aes(y = row_idx)) +
    geom_rect(
      data = zebra_df,
      aes(ymin = row_idx - 0.46, ymax = row_idx + 0.46, xmin = x_lo, xmax = x_hi),
      inherit.aes = FALSE, fill = "#E2E8F0"
    ) +
    geom_vline(xintercept = null_val, linetype = "dashed", colour = pal$ref, linewidth = 0.48) +
    geom_linerange(aes(xmin = low, xmax = high, colour = sig_flag), linewidth = 0.70) +
    geom_point(aes(x = est, colour = sig_flag), size = 2.45, shape = 18) +
    scale_colour_manual(values = c("Sig" = "#B91C1C", "NS" = "#334155")) +
    scale_x_continuous(limits = xlims, expand = c(0, 0)) +
    scale_y_continuous(
      breaks = df$row_idx,
      labels = df$disp_lbl,
      sec.axis = sec_axis(~., breaks = df$row_idx, labels = df$right_col),
      expand = expansion(add = c(0.55, 0.55))
    ) +
    labs(x = xlab_txt, y = NULL) +
    theme_panel_card(base_size = 8.8, legend_pos = "none") +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y.left = element_text(hjust = 1, face = "bold", size = 8.0, colour = pal$dark),
      axis.text.y.right = element_text(hjust = 0, size = 7.5, colour = "#1E293B"),
      panel.grid.major.y = element_blank()
    )
  style_sci_panel(p, tag_lbl, title_txt, subtitle_text = sub_txt)
}

# Dynamic denominators from TRUTH_CARD.tsv
n_exp  <- as.integer(tc_num("S1-002", "N"))
n_all  <- as.integer(tc_num("S1-003", "N"))
n_g3   <- as.integer(tc_num("S1-005", "N"))
n_g0   <- as.integer(tc_num("S1-006", "N"))
n_untr <- as.integer(tc_num("S1-007", "N"))
n_perm <- as.integer(tc_num("S3-002", "n_permutations"))

lbl_untr <- sprintf("Untreated (n=%d)", n_untr)
lbl_g0   <- sprintf("Grade 0 (n=%d)", n_g0)
lbl_g3   <- sprintf("Grade 3 dilation (n=%d)", n_g3)

gse32384_pat <- read_tsv(file.path(proj_dir, "plot_data/Gate2/GSE32384_patient_level_plot_data.tsv"), show_col_types = FALSE)
host_eff_all <- read_tsv(file.path(proj_dir, "plot_data/Gate2/host_effect_sizes_plot_data.tsv"), show_col_types = FALSE)
host_coup    <- read_tsv(file.path(proj_dir, "plot_data/Gate2/host_axis_coupling_plot_data.tsv"), show_col_types = FALSE)
host_c3      <- read_tsv(file.path(proj_dir, "plot_data/Gate2/host_C3_plot_data.tsv"), show_col_types = FALSE)

gene_order_20 <- c(
  "CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1",
  "STAB2", "FCGR2B", "LYVE1", "CLEC4G", "DNASE1L3",
  "MKI67", "TOP2A", "PCNA", "CCNB1",
  "RPLP0", "RPS27A", "ACTB"
)
gene_mod_vec <- factor(
  c(rep("Capillarization (8)", 8), rep("Fenestration (5)", 5), rep("Cell-Cycle (4)", 4), rep("Housekeeping (3)", 3)),
  levels = c("Capillarization (8)", "Fenestration (5)", "Cell-Cycle (4)", "Housekeeping (3)")
)

# Panel 1A: Hero 20-Gene x 24-Biopsy ComplexHeatmap
pat_ord <- gse32384_pat %>%
  mutate(
    hist_grp = factor(
      case_when(
        group == "Untreated" ~ lbl_untr,
        group == "Grade0" ~ lbl_g0,
        TRUE ~ lbl_g3
      ),
      levels = c(lbl_untr, lbl_g0, lbl_g3)
    )
  ) %>%
  arrange(hist_grp, SOS_Capillarization_8G_all_N24)

rma_cols <- paste0(gene_order_20, "_log2_RMA")
mat_f1 <- t(as.matrix(pat_ord[, rma_cols]))
rownames(mat_f1) <- ifelse(gene_order_20 == "CD34", "CD34*", gene_order_20)
colnames(mat_f1) <- pat_ord$GSM_ID
mat_f1_z <- pmax(pmin(t(scale(t(mat_f1))), 2.2), -2.2)

eff_n19_genes <- host_eff_all %>%
  filter(contrast == "grade3_vs_grade0", feature_class == "gene") %>%
  slice(match(gene_order_20, feature))

hist_cols <- setNames(c("#64748B", pal$protect, pal$injury), c(lbl_untr, lbl_g0, lbl_g3))
top_ha_f1 <- HeatmapAnnotation(
  Histology = pat_ord$hist_grp,
  `8-Gene (z)` = pat_ord$SOS_Capillarization_8G_all_N24,
  `5-Gene (z)` = pat_ord$LSEC_Fenestration_5G_all_N24,
  col = list(
    Histology = hist_cols,
    `8-Gene (z)` = colorRamp2(c(-1.5, 0, 1.5), c("#2166AC", "#F8FAFC", "#B2182B")),
    `5-Gene (z)` = colorRamp2(c(-1.5, 0, 1.5), c("#64748B", "#F8FAFC", "#0F766E"))
  ),
  annotation_name_gp = gpar(fontsize = 7.8, fontface = "bold"),
  simple_anno_size = unit(3.1, "mm"),
  show_legend = c(TRUE, FALSE, FALSE)
)

right_ha_f1 <- rowAnnotation(
  `Hedges g` = anno_barplot(
    eff_n19_genes$hedges_g,
    baseline = 0, border = FALSE,
    gp = gpar(fill = ifelse(eff_n19_genes$hedges_g >= 0, pal$injury, pal$lsec), col = NA),
    width = unit(16, "mm")
  ),
  annotation_name_gp = gpar(fontsize = 7.8, fontface = "bold")
)

ht_f1 <- Heatmap(
  mat_f1_z,
  name = "Row Z",
  col = colorRamp2(c(-2.0, 0, 2.0), c("#2166AC", "#F8FAFC", "#B2182B")),
  top_annotation = top_ha_f1,
  right_annotation = right_ha_f1,
  column_split = pat_ord$hist_grp,
  row_split = gene_mod_vec,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 8.0, fontface = "italic"),
  column_title_gp = gpar(fontsize = 8.1, fontface = "bold"),
  row_title_gp = gpar(fontsize = 7.8, fontface = "bold"),
  row_title_rot = 0,
  border = "#334155",
  heatmap_legend_param = list(direction = "horizontal", title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 7.5))
)

p1a <- embed_complex_heatmap_panel(ht_f1, width_px = 3150, height_px = 2350, tag_lbl = "A", title_txt = "20-Gene Liver Biopsy Heatmap")

# Panel 1B: Exposed Composite Scores (Boxplot + Jitter; n < 15)
gse32384_exp <- gse32384_pat %>%
  filter(oxaliplatin_exposed == TRUE) %>%
  mutate(grp_lbl = factor(if_else(group == "Grade3", lbl_g3, lbl_g0), levels = c(lbl_g0, lbl_g3)))

exp_long <- gse32384_exp %>%
  select(
    GSM_ID, grp_lbl,
    `8-Gene\nCapill.` = SOS_Capillarization_8G_exposed_N19,
    `5-Gene\nLSEC` = LSEC_Fenestration_5G_exposed_N19,
    `4-Gene\nCell-Cycle` = CellCycle_Ctrl_4G_exposed_N19,
    `3-Gene\nHousekeep.` = Housekeeping_Ctrl_3G_exposed_N19
  ) %>%
  pivot_longer(-c(GSM_ID, grp_lbl), names_to = "score_name", values_to = "z_val") %>%
  mutate(score_name = factor(score_name, levels = c("8-Gene\nCapill.", "5-Gene\nLSEC", "4-Gene\nCell-Cycle", "3-Gene\nHousekeep.")))

g_8g <- tc_num("S2-022", "g")
p_8g <- tc_num("S2-022", "P")
q_8g <- tc_num("S2-022", "q")
g_5g <- tc_num("S2-023", "g")
p_5g <- tc_num("S2-023", "P")

exp_cols <- setNames(c(pal$protect, pal$injury), c(lbl_g0, lbl_g3))
p1b_raw <- ggplot(exp_long, aes(x = score_name, y = z_val, colour = grp_lbl, fill = grp_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.42) +
  geom_boxplot(width = 0.56, outlier.shape = NA, alpha = 0.22, position = position_dodge(width = 0.68), linewidth = 0.48) +
  geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.68, seed = 42), size = 1.80, alpha = 0.92) +
  scale_colour_manual(values = exp_cols, name = NULL) +
  scale_fill_manual(values = exp_cols, name = NULL) +
  annotate(
    "text", x = 2.50, y = 2.48, hjust = 0.5, vjust = 1,
    label = sprintf("8-Gene g=%.2f (%s, q=%.3f)\n5-Gene g=%.2f (%s)", g_8g, fmt_p(p_8g), q_8g, g_5g, fmt_p(p_5g)),
    size = 2.52, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(ylim = c(-1.55, 2.56)) +
  labs(x = NULL, y = sprintf("Standardized Score (z, N = %d)", n_exp)) +
  theme_panel_card(base_size = 8.8, legend_pos = "bottom")
p1b <- style_sci_panel(p1b_raw, "B", "Exposed Liver Composite Scores", subtitle_text = sprintf("Oxaliplatin-exposed non-tumor liver (N = %d)", n_exp))

# Panel 1C: Inverse Coupling Scatter with Honest Rounded Convex Hulls (plot_scatter_hull)
coup_exp <- host_coup %>% filter(sample_scope == "oxaliplatin_exposed")
p1c_hull <- plot_scatter_hull(
  df = gse32384_exp,
  x_col = "LSEC_Fenestration_5G_exposed_N19",
  y_col = "SOS_Capillarization_8G_exposed_N19",
  group_col = "grp_lbl",
  xlab = "5-Gene LSEC Fenestration Score (z)",
  ylab = "8-Gene Capillarization Score (z)"
) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.40) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.40) +
  geom_smooth(
    data = gse32384_exp,
    aes(x = LSEC_Fenestration_5G_exposed_N19, y = SOS_Capillarization_8G_exposed_N19),
    inherit.aes = FALSE, method = "lm", formula = y ~ x, se = TRUE,
    colour = pal$dark, fill = "#CBD5E1", alpha = 0.30, linewidth = 0.65
  ) +
  scale_colour_manual(values = exp_cols, name = NULL) +
  scale_fill_manual(values = exp_cols, name = NULL) +
  annotate(
    "text", x = 1.56, y = 1.72, hjust = 1, vjust = 1,
    label = sprintf("Spearman ρ=%.2f (%s)\nPearson r=%.2f (%s)", coup_exp$spearman_rho[1], fmt_p(coup_exp$spearman_p_two_sided[1]), coup_exp$pearson_r[1], fmt_p(coup_exp$pearson_p_two_sided[1])),
    size = 2.55, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(xlim = c(-1.66, 1.62), ylim = c(-1.38, 1.82)) +
  theme_panel_card(base_size = 8.8, legend_pos = "bottom")
p1c <- style_sci_panel(p1c_hull, "C", "Inverse Fenestration Coupling", subtitle_text = sprintf("Non-parametric hulls (n = %d & %d; N = %d)", n_g0, n_g3, n_exp))

# Panel 1D: Zebra Table-Forest of Composite & Top Marker Effects
q_cd34 <- tc_num("S2-002", "q")
cd34_lbl <- sprintf("CD34* (q=%.4f)", q_cd34)
lbl_8g_19 <- sprintf("8-Gene Score (N=%d)", n_exp)
lbl_7g_19 <- sprintf("7-Gene No FLT1 (N=%d)", n_exp)
lbl_8g_24 <- sprintf("8-Gene Score (N=%d)", n_all)
lbl_5g_19 <- sprintf("5-Gene LSEC (N=%d)", n_exp)

f1d_rows <- bind_rows(
  host_eff_all %>%
    filter(contrast == "grade3_vs_grade0", feature %in% c("SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G", "CD34", "VWF", "PECAM1", "PLVAP", "FLT1")) %>%
    mutate(scope_n = n_exp),
  host_eff_all %>%
    filter(contrast == "grade3_vs_combined_reference", feature == "SOS_Capillarization_8G") %>%
    mutate(scope_n = n_all)
) %>%
  mutate(
    disp_lbl = case_when(
      feature == "SOS_Capillarization_8G" & scope_n == n_exp ~ lbl_8g_19,
      feature == "SOS_Capillarization_8G" & scope_n == n_all ~ lbl_8g_24,
      feature == "SOS_Capillarization_7G_NoFLT1" ~ lbl_7g_19,
      feature == "LSEC_Fenestration_5G" ~ lbl_5g_19,
      feature == "CD34" ~ cd34_lbl,
      TRUE ~ sprintf("%s (N=%d)", feature, scope_n)
    ),
    est = hedges_g,
    low = hedges_g_ci95_low,
    high = hedges_g_ci95_high,
    p_txt = fmt_p(wilcoxon_rank_sum_p)
  )
ord_1d <- c(
  lbl_8g_19, lbl_7g_19, lbl_8g_24, cd34_lbl,
  sprintf("VWF (N=%d)", n_exp), sprintf("PECAM1 (N=%d)", n_exp),
  sprintf("PLVAP (N=%d)", n_exp), sprintf("FLT1 (N=%d)", n_exp), lbl_5g_19
)
f1d_rows <- f1d_rows %>% slice(match(ord_1d, disp_lbl))
p1d <- build_single_zebra_forest(
  f1d_rows, xlab_txt = "Hedges' g (95% CI)", null_val = 0.0,
  xlims = c(-1.85, 2.75), tag_lbl = "D", title_txt = "Composite & Marker Effect Table",
  sub_txt = "Bias-corrected Hedges' g and Wilcoxon rank-sum P"
)

# Panel 1E: Directional Dumbbell Shift (Control |d| -> Target |d|; zero lollipop sticks)
c3_sub <- host_c3 %>%
  filter(contrast == "grade3_vs_grade0") %>%
  mutate(
    comp_lbl = case_when(
      target_score == "SOS_Capillarization_8G" & control_score == "Housekeeping_Ctrl_3G" ~ "8-Gene vs Housekeeping",
      target_score == "SOS_Capillarization_7G_NoFLT1" & control_score == "Housekeeping_Ctrl_3G" ~ "7-Gene vs Housekeeping",
      target_score == "SOS_Capillarization_7G_NoFLT1" & control_score == "CellCycle_Ctrl_4G" ~ "7-Gene vs Cell-Cycle",
      TRUE ~ "8-Gene vs Cell-Cycle"
    ),
    abs_ctrl = abs(control_cohen_d),
    abs_targ = abs(target_cohen_d),
    right_lbl = sprintf("Δ|d|=%.2f (%s)", delta_abs_d, fmt_p(p_diff_exact_two_sided))
  ) %>%
  arrange(desc(delta_abs_d))
c3_sub$row_idx <- rev(seq_len(nrow(c3_sub)))
zebra_1e <- c3_sub[c3_sub$row_idx %% 2L == 0L, , drop = FALSE]

ols_b  <- tc_num("S3-010", "estimate")
ols_lo <- tc_num("S3-010", "ci_low")
ols_hi <- tc_num("S3-010", "ci_high")
ols_p  <- tc_num("S3-010", "P")

pts_1e <- bind_rows(
  c3_sub %>% transmute(row_idx, val = abs_ctrl, role = "Control |d|"),
  c3_sub %>% transmute(row_idx, val = abs_targ, role = "Target |d|")
) %>%
  mutate(role = factor(role, levels = c("Control |d|", "Target |d|")))

p1e_raw <- ggplot(c3_sub, aes(y = row_idx)) +
  geom_rect(
    data = zebra_1e,
    aes(ymin = row_idx - 0.44, ymax = row_idx + 0.44, xmin = 0, xmax = 1.82),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  geom_segment(
    aes(x = abs_ctrl, xend = abs_targ, y = row_idx, yend = row_idx),
    colour = "#475569", linewidth = 0.82,
    arrow = arrow(length = unit(1.8, "mm"), type = "open")
  ) +
  geom_point(data = pts_1e, aes(x = val, y = row_idx, shape = role, fill = role, colour = role), size = 2.85, stroke = 0.9) +
  scale_shape_manual(values = c("Control |d|" = 21, "Target |d|" = 19), name = NULL) +
  scale_fill_manual(values = c("Control |d|" = "#FFFFFF", "Target |d|" = pal$lsec), name = NULL) +
  scale_colour_manual(values = c("Control |d|" = "#475569", "Target |d|" = pal$lsec), name = NULL) +
  scale_x_continuous(limits = c(0, 1.82), breaks = seq(0, 1.6, by = 0.4), expand = c(0, 0)) +
  scale_y_continuous(
    breaks = c3_sub$row_idx,
    labels = c3_sub$comp_lbl,
    sec.axis = sec_axis(~., breaks = c3_sub$row_idx, labels = c3_sub$right_lbl),
    expand = expansion(add = c(0.95, 0.55))
  ) +
  annotate(
    "text", x = 0.91, y = 0.24, hjust = 0.5, vjust = 0,
    label = sprintf("Dual-control HC3 OLS: β=%.2f (%.2f–%.2f, %s)", ols_b, ols_lo, ols_hi, fmt_p(ols_p)),
    size = 2.42, fontface = "italic", colour = pal$dark
  ) +
  labs(x = "Standardized Magnitude |Cohen's d|", y = NULL) +
  theme_panel_card(base_size = 8.8, legend_pos = "bottom") +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y.left = element_text(face = "bold", size = 7.9, colour = pal$dark),
    axis.text.y.right = element_text(size = 7.5, colour = "#1E293B"),
    panel.grid.major.y = element_blank()
  )
p1e <- style_sci_panel(p1e_raw, "E", "Permutation & Dual-Control Gate", subtitle_text = sprintf("%s exact allocations (N = %d)", format(n_perm, big.mark = ","), n_exp))

# Panel 1F: SecAct Secreted Ligand Profile (Activity Δz vs 8-Gene Score Correlation)
fdr_cut <- 0.05
lbl_fdr_sig <- sprintf("Δz BH q < %.2f", fdr_cut)
lbl_fdr_ns  <- sprintf("Δz BH q ≥ %.2f", fdr_cut)

sec_lig <- read_tsv(file.path(proj_dir, "plot_data/Gate2/SecAct_ligand_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(contrast == "grade3_vs_grade0", feature %in% c("PGF", "THBS1", "ANGPT2", "ANGPT1", "VEGFA")) %>%
  left_join(
    read_tsv(file.path(proj_dir, "plot_data/Gate2/SecAct_axis_associations_plot_data.tsv"), show_col_types = FALSE) %>%
      filter(sample_scope == "oxaliplatin_exposed", score == "SOS_Capillarization_8G") %>%
      select(ligand, pearson_r, pearson_p),
    by = c("feature" = "ligand")
  ) %>%
  mutate(
    fdr_grp = if_else(adj.P.Val < fdr_cut, lbl_fdr_sig, lbl_fdr_ns),
    abs_r = abs(pearson_r),
    lig_lbl = sprintf("%s (8G r=%.2f)", feature, pearson_r),
    right_lbl = sprintf("Δz %.1f (%s)", activity_z_difference, ifelse(adj.P.Val < fdr_cut, sprintf("q=%.3f", adj.P.Val), fmt_p(P.Value)))
  ) %>%
  arrange(activity_z_difference) %>%
  mutate(row_idx = seq_len(n()))
zebra_1f <- sec_lig[sec_lig$row_idx %% 2L == 0L, , drop = FALSE]

sec_cols <- setNames(c(pal$purple, pal$neutral), c(lbl_fdr_sig, lbl_fdr_ns))
p1f_raw <- ggplot(sec_lig, aes(y = row_idx)) +
  geom_rect(
    data = zebra_1f,
    aes(ymin = row_idx - 0.44, ymax = row_idx + 0.44, xmin = -12, xmax = 25),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.50) +
  geom_linerange(aes(xmin = activity_z_ci95_low, xmax = activity_z_ci95_high, colour = fdr_grp), linewidth = 0.75) +
  geom_point(aes(x = activity_z_difference, colour = fdr_grp, size = abs_r)) +
  scale_colour_manual(values = sec_cols, name = NULL) +
  scale_size_continuous(range = c(2.1, 4.3), breaks = c(0.3, 0.8), name = "|8G r|") +
  scale_x_continuous(limits = c(-12, 25), expand = c(0, 0)) +
  scale_y_continuous(
    breaks = sec_lig$row_idx,
    labels = sec_lig$lig_lbl,
    sec.axis = sec_axis(~., breaks = sec_lig$row_idx, labels = sec_lig$right_lbl),
    expand = expansion(add = c(0.55, 0.55))
  ) +
  labs(x = sprintf("Inferred Bulk SecAct Δz (95%% CI, N = %d)", n_exp), y = NULL) +
  theme_panel_card(base_size = 8.8, legend_pos = "bottom") +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y.left = element_text(face = "bold", size = 7.9, colour = pal$dark),
    axis.text.y.right = element_text(size = 7.5, colour = "#1E293B"),
    panel.grid.major.y = element_blank()
  )
p1f <- style_sci_panel(p1f_raw, "F", "SecAct Secreted Ligand Profile", subtitle_text = "Bulk activity Δz (right) and 8-gene Pearson r (left)")

top_f1 <- (p1a | (p1b / p1c)) + plot_layout(widths = c(1.60, 1.06))
bot_f1 <- (p1d | p1e | p1f) + plot_layout(widths = c(1.16, 1.02, 1.04))
fig1 <- (top_f1 / bot_f1) + plot_layout(heights = c(1.52, 0.96))

ggsave(file.path(out_dir, "Figure_1.pdf"), fig1, width = 16.2, height = 11.5, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_1.png"), fig1, width = 16.2, height = 11.5, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_1 (.pdf & .png)")
