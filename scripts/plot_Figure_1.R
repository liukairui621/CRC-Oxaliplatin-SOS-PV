#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_1.R (FIG v2.0 / v3.3 Bento 2D-Spanning Composite)
# Host Non-Tumor Liver Sinusoidal Capillarization & Ligand Context (GSE32384)
# 100% dynamic lookup from plot_data/ & TRUTH_CARD.tsv; 0 forest / 0 dumbbell / 0 top-legend
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
  library(ggforce)
  library(ggrepel)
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

embed_complex_heatmap_panel <- function(ht_obj, width_px, height_px, tag_lbl, title_txt, sub_txt = NULL) {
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
  im <- magick::image_border(im, "white", "16x12")
  magick::image_write(im, tmp_png, format = "png")
  on.exit(unlink(tmp_png), add = TRUE)
  p_img <- sci_embed_external_image_panel(tmp_png)
  style_sci_panel(p_img, tag_lbl, title_txt, subtitle_text = sub_txt, wrap_blackbox = TRUE)
}

# Dynamic denominators and permutation anchors from TRUTH_CARD.tsv
n_exp  <- as.integer(tc_num("S1-002", "N"))
n_all  <- as.integer(tc_num("S1-003", "N"))
n_g3   <- as.integer(tc_num("S1-005", "N"))
n_g0   <- as.integer(tc_num("S1-006", "N"))
n_untr <- as.integer(tc_num("S1-007", "N"))
n_g3_u <- n_g3 + n_untr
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

# Panel 1A: Hero 20-Gene x 24-Biopsy ComplexHeatmap (spans 2 sub-rows in bento_5_hero_tl)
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
  column_title_gp = gpar(fontsize = 8.0, fontface = "bold"),
  row_title_gp = gpar(fontsize = 7.8, fontface = "bold"),
  row_title_rot = 0,
  border = "#334155",
  heatmap_legend_param = list(direction = "horizontal", title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 7.5))
)

p1a <- embed_complex_heatmap_panel(
  ht_f1, width_px = 2850, height_px = 2450, tag_lbl = "A",
  title_txt = "20-Gene Liver Biopsy Heatmap",
  sub_txt = sprintf("GSE32384 non-tumor liver biopsies (N = %d; CD34* 20-gene BH q < 0.05)", n_all)
)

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
  geom_point(position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.68, seed = 42), size = 1.85, alpha = 0.92) +
  scale_colour_manual(values = exp_cols, name = NULL) +
  scale_fill_manual(values = exp_cols, name = NULL) +
  annotate(
    "text", x = 0.58, y = 2.52, hjust = 0, vjust = 1,
    label = sprintf("8-Gene g=%.2f (%s, q=%.3f)\n5-Gene g=%.2f (%s)", g_8g, fmt_p(p_8g), q_8g, g_5g, fmt_p(p_5g)),
    size = 2.50, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(ylim = c(-1.60, 2.62)) +
  labs(x = NULL, y = sprintf("Standardized Score (z, N = %d)", n_exp)) +
  theme_panel_card(base_size = 8.8, legend_pos = "none") +
  theme_legend_inside("topright", ncol = 1, text_size = 7.4)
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
    "text", x = 1.58, y = 1.78, hjust = 1, vjust = 1,
    label = sprintf("Spearman ρ=%.2f (%s)\nPearson r=%.2f (%s)", coup_exp$spearman_rho[1], fmt_p(coup_exp$spearman_p_two_sided[1]), coup_exp$pearson_r[1], fmt_p(coup_exp$pearson_p_two_sided[1])),
    size = 2.52, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(xlim = c(-1.68, 1.64), ylim = c(-1.62, 1.88)) +
  theme_panel_card(base_size = 8.8, legend_pos = "none") +
  theme_legend_inside("bottomleft", ncol = 1, text_size = 7.4)
p1c <- style_sci_panel(p1c_hull, "C", "Inverse Fenestration Coupling", subtitle_text = sprintf("Non-parametric hulls (n = %d & %d; N = %d)", n_g0, n_g3, n_exp))

# Panel 1D: Multi-Contrast Host Sinusoidal & Control Dot-Heatmap (replaces forest + dumbbell!)
q_cd34 <- tc_num("S2-002", "q")
cd34_lbl <- sprintf("CD34* (q=%.4f)", q_cd34)

c3_hk <- host_c3 %>% filter(contrast == "grade3_vs_grade0", target_score == "SOS_Capillarization_8G", control_score == "Housekeeping_Ctrl_3G")
c3_cc <- host_c3 %>% filter(contrast == "grade3_vs_grade0", target_score == "SOS_Capillarization_8G", control_score == "CellCycle_Ctrl_4G")
ols_b <- tc_num("S3-010", "estimate")
ols_p <- tc_num("S3-010", "P")

col_c1 <- sprintf("Exposed G3 vs G0 (N=%d)", n_exp)
col_c2 <- sprintf("All Livers G3 vs Ref (N=%d)", n_all)
col_c3 <- sprintf("G3 vs Untreated (N=%d)", n_g3_u)

feat_keep_1d <- c(
  "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
  "CellCycle_Ctrl_4G", "Housekeeping_Ctrl_3G",
  "CD34", "VWF", "PECAM1", "PLVAP", "FLT1"
)
feat_disp_1d <- c(
  "SOS_Capillarization_8G" = "8-Gene Score",
  "SOS_Capillarization_7G_NoFLT1" = "7-Gene No FLT1",
  "LSEC_Fenestration_5G" = "5-Gene LSEC",
  "CellCycle_Ctrl_4G" = "4-Gene Cell-Cycle",
  "Housekeeping_Ctrl_3G" = "3-Gene Housekeep.",
  "CD34" = cd34_lbl,
  "VWF" = "VWF",
  "PECAM1" = "PECAM1",
  "PLVAP" = "PLVAP",
  "FLT1" = "FLT1"
)

f1d_df <- host_eff_all %>%
  filter(
    contrast %in% c("grade3_vs_grade0", "grade3_vs_combined_reference", "grade3_vs_untreated"),
    feature %in% feat_keep_1d
  ) %>%
  mutate(
    contrast_lbl = factor(
      case_when(
        contrast == "grade3_vs_grade0" ~ col_c1,
        contrast == "grade3_vs_combined_reference" ~ col_c2,
        TRUE ~ col_c3
      ),
      levels = c(col_c1, col_c2, col_c3)
    ),
    feat_lbl = factor(
      unname(feat_disp_1d[feature]),
      levels = rev(unname(feat_disp_1d[feat_keep_1d]))
    )
  )

p1d_base <- plot_effect_dot_heatmap(
  df = f1d_df,
  row_col = "feat_lbl",
  col_col = "contrast_lbl",
  effect_col = "hedges_g",
  p_col = "wilcoxon_rank_sum_p",
  effect_lim = 1.85,
  effect_name = "Hedges' g"
) +
  theme(
    axis.text.y = element_text(face = "bold", size = 8.1, colour = pal$dark),
    axis.text.x = element_text(angle = 15, hjust = 1, face = "bold", size = 8.0, colour = pal$dark)
  )

sub_1d <- sprintf(
  "%s-perm. Δ|d|: vs HK %.2f (%s), vs CC %.2f (%s); HC3 β=%.2f (%s)",
  format(n_perm, big.mark = ","),
  c3_hk$delta_abs_d[1], fmt_p(c3_hk$p_diff_exact_two_sided[1]),
  c3_cc$delta_abs_d[1], fmt_p(c3_cc$p_diff_exact_two_sided[1]),
  ols_b, fmt_p(ols_p)
)
p1d <- style_sci_panel(p1d_base, "D", "Host Sinusoidal & Control Contrasts", subtitle_text = sub_1d)

# Panel 1E: SecAct Secreted Ligand Activity Δz vs 8-Gene Score Correlation Plane (2D Bubble)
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
    fdr_grp = factor(if_else(adj.P.Val < fdr_cut, lbl_fdr_sig, lbl_fdr_ns), levels = c(lbl_fdr_sig, lbl_fdr_ns)),
    neg_log_p = -log10(pmax(P.Value, 1e-10)),
    repel_lbl = sprintf(
      "%s\nΔz=%.1f (%s)",
      feature, activity_z_difference,
      ifelse(adj.P.Val < fdr_cut, sprintf("q=%.3f", adj.P.Val), fmt_p(P.Value))
    )
  )

sec_cols <- setNames(c(pal$purple, pal$neutral), c(lbl_fdr_sig, lbl_fdr_ns))
p1e_raw <- ggplot(sec_lig, aes(x = activity_z_difference, y = pearson_r, colour = fdr_grp)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.46) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.46) +
  geom_linerange(aes(xmin = activity_z_ci95_low, xmax = activity_z_ci95_high), linewidth = 0.72, alpha = 0.65) +
  geom_point(aes(size = neg_log_p, fill = fdr_grp), shape = 21, colour = pal$dark, stroke = 0.55, alpha = 0.92) +
  ggrepel::geom_label_repel(
    aes(label = repel_lbl),
    size = 2.42, fontface = "bold", fill = alpha("white", 0.92), colour = pal$dark,
    linewidth = 0.18, box.padding = 0.36, point.padding = 0.25, seed = 42, show.legend = FALSE
  ) +
  scale_colour_manual(values = sec_cols, name = NULL) +
  scale_fill_manual(values = sec_cols, name = NULL) +
  scale_size_continuous(range = c(2.8, 6.2), guide = "none") +
  coord_cartesian(xlim = c(-12.5, 25.5), ylim = c(-0.42, 1.08)) +
  labs(
    x = sprintf("Inferred Bulk SecAct Δz (95%% CI, N = %d)", n_exp),
    y = "Pearson r with 8-Gene Capillarization Score"
  ) +
  theme_panel_card(base_size = 8.8, legend_pos = "none") +
  theme_legend_inside("topleft", ncol = 1, text_size = 7.4)
p1e <- style_sci_panel(
  p1e_raw, "E", "SecAct Secreted Ligand Activity Plane",
  subtitle_text = "Bulk activity Δz (horizontal 95% CI) vs 8-gene score coupling"
)

fig1 <- assemble_sci_bento(list(p1a, p1b, p1c, p1d, p1e), preset = "bento_5_hero_tl")

ggsave(file.path(out_dir, "Figure_1.pdf"), fig1, width = 16.4, height = 11.6, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_1.png"), fig1, width = 16.4, height = 11.6, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_1 (.pdf & .png)")
