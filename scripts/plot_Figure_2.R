#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_2.R (FIG v2.0 / v3.3 Bento 2D-Spanning Composite)
# Endothelial Compartment Localization in HLiCA (N=96/103) & GSE39396 (N=6)
# 100% dynamic lookup from plot_data/ & TRUTH_CARD.tsv; uncropped stratum axes
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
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

theme_panel_card <- function(base_size = 8.6, legend_pos = "bottom") {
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

n_donors_umap <- as.integer(tc_num("S1-008", "N"))
n_cells_umap  <- as.integer(tc_num("S1-008", "cells"))
n_bins_umap   <- as.integer(tc_num("S1-008b", "bins"))
n_min_donors  <- as.integer(tc_num("S1-008b", "min_donors_per_bin"))
n_pairs       <- as.integer(tc_num("S1-009", "N"))
n_facs        <- as.integer(tc_num("S1-010", "N"))
n_arrays      <- as.integer(tc_num("S1-010", "arrays"))

umap_bins <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/HLiCA_native_UMAP_binned_plot_data.tsv.gz"),
  show_col_types = FALSE
) %>%
  mutate(
    fine_bed = case_when(
      author_cell_type == "Periportal LSEC" ~ "Periportal LSEC",
      author_cell_type == "Central Venous LSEC" ~ "Central Venous LSEC",
      author_cell_type == "Hepatic Artery" ~ "Hepatic Artery EC",
      author_cell_type == "Portal Vein" ~ "Portal Vein EC",
      TRUE ~ "Vascular EC / Broad LSEC"
    )
  )

# Panel 2A: Hero Native HLiCA 5-group UMAP (spans 2 sub-rows in bento_6_spatial)
cent_2a <- umap_bins %>%
  group_by(fine_bed) %>%
  summarise(cx = median(UMAP_1), cy = median(UMAP_2), .groups = "drop")

xr2 <- range(umap_bins$UMAP_1)
yr2 <- range(umap_bins$UMAP_2)
dx2 <- diff(xr2)
dy2 <- diff(yr2)
ax_x0 <- xr2[1] - 0.03 * dx2
ax_y0 <- yr2[1] - 0.03 * dy2

p2a_raw <- ggplot(umap_bins, aes(x = UMAP_1, y = UMAP_2, colour = fine_bed, size = n_cells)) +
  geom_point(alpha = 0.88) +
  scale_colour_manual(
    values = c(
      "Periportal LSEC" = "#0F766E",
      "Central Venous LSEC" = "#2DD4BF",
      "Hepatic Artery EC" = "#B83B2B",
      "Portal Vein EC" = "#E07A5F",
      "Vascular EC / Broad LSEC" = "#6D28D9"
    ),
    guide = "none"
  ) +
  scale_size_continuous(range = c(1.2, 4.4), breaks = c(25, 250, 1000), name = "Cells/bin") +
  ggrepel::geom_label_repel(
    data = cent_2a, aes(x = cx, y = cy, label = fine_bed), inherit.aes = FALSE,
    size = 2.65, fontface = "bold", fill = alpha("white", 0.92), linewidth = 0.18,
    colour = pal$dark, box.padding = 0.30, seed = 42
  ) +
  annotate("segment", x = ax_x0, xend = ax_x0 + 0.18 * dx2, y = ax_y0, yend = ax_y0,
           colour = pal$dark, linewidth = 0.58, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  annotate("segment", x = ax_x0, xend = ax_x0, y = ax_y0, yend = ax_y0 + 0.18 * dy2,
           colour = pal$dark, linewidth = 0.58, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  annotate("text", x = ax_x0 + 0.09 * dx2, y = ax_y0 - 0.045 * dy2, label = "UMAP 1", size = 2.5, fontface = "bold") +
  annotate("text", x = ax_x0 - 0.05 * dx2, y = ax_y0 + 0.09 * dy2, label = "UMAP 2", size = 2.5, fontface = "bold", angle = 90) +
  coord_cartesian(xlim = c(xr2[1] - 0.10 * dx2, xr2[2] + 0.07 * dx2), ylim = c(yr2[1] - 0.10 * dy2, yr2[2] + 0.07 * dy2), expand = FALSE) +
  theme_void() +
  theme(
    panel.background = element_rect(fill = "#F8FAFC", colour = "#CBD5E1", linewidth = 0.42),
    legend.position = "bottom", legend.direction = "horizontal",
    legend.title = element_text(size = 8.0, face = "bold"), legend.text = element_text(size = 7.6)
  )
p2a <- style_sci_panel(
  p2a_raw, "A", "Healthy Liver Endothelial UMAP",
  subtitle_text = sprintf("%s ECs in %d bins (≥%d donors/bin, N = %d)", format(n_cells_umap, big.mark = ","), n_bins_umap, n_min_donors, n_donors_umap)
)

# Panel 2B: Reciprocal UMAP Module Glow (8-Gene vs 5-Gene)
umap_dual <- umap_bins %>%
  select(
    UMAP_1, UMAP_2, n_cells,
    `8-Gene Capillarization` = capillarization_8G_mean_log1p_cp10k,
    `5-Gene Fenestration` = fenestration_5G_mean_log1p_cp10k
  ) %>%
  pivot_longer(c(`8-Gene Capillarization`, `5-Gene Fenestration`), names_to = "mod_panel", values_to = "expr_val") %>%
  mutate(mod_panel = factor(mod_panel, levels = c("8-Gene Capillarization", "5-Gene Fenestration")))

p2b_raw <- ggplot(umap_dual, aes(x = UMAP_1, y = UMAP_2, colour = expr_val, size = n_cells)) +
  geom_point(alpha = 0.88) +
  facet_wrap(~ mod_panel, ncol = 2) +
  scale_colour_viridis_c(option = "inferno", direction = -1, name = "Mean log1p(CP10K)") +
  scale_size_continuous(range = c(0.8, 3.0), guide = "none") +
  labs(x = "UMAP 1", y = "UMAP 2") +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom") +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
p2b <- style_sci_panel(p2b_raw, "B", "Reciprocal UMAP Module Glow", subtitle_text = "Descriptive spatial bin expression without cell-level testing")

# Panel 2C: Donor-Pair Octile Stratum Trajectories (uncropped ylim fixing P1-01!)
h96_raw <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/HLiCA_96donor_paired_beds_aggregate_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  filter(feature %in% c("SOS_Capillarization_8G", "LSEC_Fenestration_5G"))
n_strata <- n_distinct(h96_raw$paired_difference_rank_bin)
n_per_stratum <- as.integer(n_pairs / n_strata)

h96_bins <- h96_raw %>%
  mutate(
    mod_lbl = recode(feature, "SOS_Capillarization_8G" = "8-Gene Capillarization", "LSEC_Fenestration_5G" = "5-Gene Fenestration"),
    bin_id = paste0(feature, "_", paired_difference_rank_bin)
  ) %>%
  select(mod_lbl, bin_id, `Continuous EC` = non_sinusoidal_mean, `Sinusoidal LSEC` = sinusoidal_mean) %>%
  pivot_longer(c(`Continuous EC`, `Sinusoidal LSEC`), names_to = "bed", values_to = "mean_z") %>%
  mutate(bed = factor(bed, levels = c("Continuous EC", "Sinusoidal LSEC")))

d_8g_h <- tc_num("S4-022", "estimate")
p_8g_h <- tc_num("S4-022", "P")
d_5g_h <- tc_num("S4-023", "estimate")
p_5g_h <- tc_num("S4-023", "P")

p2c_raw <- ggplot(h96_bins, aes(x = bed, y = mean_z, group = bin_id, colour = mod_lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.42) +
  geom_line(linewidth = 0.72, alpha = 0.82) +
  geom_point(size = 2.15) +
  scale_colour_manual(values = c("8-Gene Capillarization" = pal$injury, "5-Gene Fenestration" = pal$lsec), name = NULL) +
  annotate(
    "text", x = 1.5, y = 1.35, hjust = 0.5, vjust = 1,
    label = sprintf("8-Gene Δ=%.2f (%s)\n5-Gene Δ=+%.2f (%s)", d_8g_h, fmt_p(p_8g_h), d_5g_h, fmt_p(p_5g_h)),
    size = 2.48, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(ylim = c(-1.68, 1.44)) +
  labs(x = sprintf("Paired Donor Beds (%d Strata × %d Pairs, N = %d)", n_strata, n_per_stratum, n_pairs), y = "Donor-Stratum Mean Score (z)") +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom")
p2c <- style_sci_panel(p2c_raw, "C", "Donor-Pair Stratum Trajectories", subtitle_text = "Each score independently ordered by paired bed difference")

# Hero Panel 2D: Sorted Primary Colorectal Cancer ComplexHeatmap (GSE39396; bottom-left wide slot in bento_6_spatial)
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
rma_cols <- paste0(gene_order_20, "_log2_RMA")

facs_pat <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/GSE39396_6patient_sorts_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    frac_grp = factor(
      recode(sort, "Epcam" = "EpCAM+", "CD45" = "CD45+", "FAP" = "FAP+", "CD31" = "CD31+"),
      levels = c("EpCAM+", "CD45+", "FAP+", "CD31+")
    )
  ) %>%
  arrange(frac_grp, patient_id)

mat_f2 <- t(as.matrix(facs_pat[, rma_cols]))
rownames(mat_f2) <- gene_order_20
colnames(mat_f2) <- paste0(facs_pat$frac_grp, "_", facs_pat$patient_id)
mat_f2_z <- pmax(pmin(t(scale(t(mat_f2))), 2.2), -2.2)

top_ha_f2 <- HeatmapAnnotation(
  Fraction = facs_pat$frac_grp,
  `8-Gene (z)` = facs_pat$SOS_Capillarization_8G,
  col = list(
    Fraction = c("EpCAM+" = "#3B82F6", "CD45+" = "#64748B", "FAP+" = "#C26D17", "CD31+" = pal$injury),
    `8-Gene (z)` = colorRamp2(c(-1.0, 0, 1.8), c("#2166AC", "#F8FAFC", "#B2182B"))
  ),
  annotation_name_gp = gpar(fontsize = 7.8, fontface = "bold"),
  simple_anno_size = unit(3.1, "mm"),
  show_legend = c(TRUE, FALSE)
)

ht_f2 <- Heatmap(
  mat_f2_z,
  name = "Row Z",
  col = colorRamp2(c(-2.0, 0, 2.0), c("#2166AC", "#F8FAFC", "#B2182B")),
  top_annotation = top_ha_f2,
  column_split = facs_pat$frac_grp,
  row_split = gene_mod_vec,
  cluster_columns = FALSE,
  cluster_rows = FALSE,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 7.6, fontface = "italic"),
  column_title_gp = gpar(fontsize = 8.2, fontface = "bold"),
  row_title_gp = gpar(fontsize = 7.5, fontface = "bold"),
  row_title_rot = 0,
  border = "#334155",
  heatmap_legend_param = list(direction = "horizontal", title_gp = gpar(fontsize = 7.8, fontface = "bold"), labels_gp = gpar(fontsize = 7.2))
)
p2d <- embed_complex_heatmap_panel(
  ht_f2, width_px = 2700, height_px = 1950, tag_lbl = "D",
  title_txt = "Sorted CRC Cell-Fraction Matrix",
  sub_txt = sprintf("GSE39396 matched primary colorectal fractions (N = %d, %d arrays)", n_facs, n_arrays)
)

# Panel 2E: Cross-Cohort Endothelial Localization Dot-Heatmap (HLiCA N=96 & GSE39396 N=6; 0 errorbar clutter)
feat_keep_2e <- c(
  "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
  "FLT1", "CD34", "VWF", "PECAM1", "PLVAP", "STAB2", "LYVE1"
)
feat_disp_2e <- c(
  "SOS_Capillarization_8G" = "8-Gene Score",
  "SOS_Capillarization_7G_NoFLT1" = "7-Gene Subscore",
  "LSEC_Fenestration_5G" = "5-Gene LSEC",
  "FLT1" = "FLT1",
  "CD34" = "CD34",
  "VWF" = "VWF",
  "PECAM1" = "PECAM1",
  "PLVAP" = "PLVAP",
  "STAB2" = "STAB2",
  "LYVE1" = "LYVE1"
)

col_hlica <- sprintf("HLiCA LSEC vs Vasc. EC (N=%d)", n_pairs)
col_facs  <- sprintf("CRC CD31+ vs Non-EC (N=%d)", n_facs)

hlica_2e <- read_tsv(file.path(proj_dir, "plot_data/Gate2/HLiCA_compartment_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(feature %in% feat_keep_2e) %>%
  transmute(
    feature,
    comp_lbl = col_hlica,
    dz_val = paired_cohen_dz,
    p_val = paired_t_p
  )

facs_2e <- read_tsv(file.path(proj_dir, "plot_data/Gate2/FACS_localization_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(feature %in% feat_keep_2e) %>%
  transmute(
    feature,
    comp_lbl = col_facs,
    dz_val = paired_cohen_dz,
    p_val = sign_flip_p_exact_two_sided
  )

d_flt1_h <- tc_num("S4-008", "estimate")
p_flt1_h <- tc_num("S4-008", "P")

f2e_df <- bind_rows(hlica_2e, facs_2e) %>%
  mutate(
    asinh_dz = asinh(dz_val),
    comp_lbl = factor(comp_lbl, levels = c(col_hlica, col_facs)),
    feat_lbl = factor(unname(feat_disp_2e[feature]), levels = rev(unname(feat_disp_2e[feat_keep_2e])))
  )

p2e_base <- plot_effect_dot_heatmap(
  df = f2e_df,
  row_col = "feat_lbl",
  col_col = "comp_lbl",
  effect_col = "asinh_dz",
  p_col = "p_val",
  effect_lim = 4.20,
  effect_name = "asinh(dz)"
) +
  theme(
    axis.text.y = element_text(face = "bold", size = 8.0, colour = pal$dark),
    axis.text.x = element_text(angle = 16, hjust = 1, face = "bold", size = 7.9, colour = pal$dark)
  )
p2e <- style_sci_panel(
  p2e_base, "E", "Paired Compartment Localization",
  subtitle_text = sprintf("HLiCA FLT1 Δ=+%.2f log2(CPM+1) (%s)", d_flt1_h, fmt_p(p_flt1_h))
)

# Panel 2F: Patient-Paired FACS Trajectory (independent S4-047 & S4-033 lookups + log2 RMA)
d_facs_8g   <- tc_num("S4-047", "estimate")
p_facs_8g   <- tc_num("S4-047", "P_signflip")
d_facs_flt1 <- tc_num("S4-033", "estimate")
p_facs_flt1 <- tc_num("S4-033", "P_signflip")

p2f_raw <- ggplot(facs_pat, aes(x = frac_grp, y = SOS_Capillarization_8G)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.45) +
  geom_line(aes(group = patient_id), colour = "#94A3B8", linewidth = 0.55, alpha = 0.85) +
  geom_boxplot(width = 0.36, outlier.shape = NA, fill = alpha("white", 0.85), colour = pal$dark, linewidth = 0.45) +
  geom_point(aes(colour = frac_grp == "CD31+"), size = 2.35) +
  scale_colour_manual(values = c("TRUE" = pal$injury, "FALSE" = pal$protect), guide = "none") +
  annotate(
    "text", x = 0.58, y = 2.34, hjust = 0, vjust = 1,
    label = sprintf(
      "CD31+ vs non-EC (N=%d):\n8-Gene Δ=+%.2f z (P=%.5f)\nFLT1 Δ=+%.2f log2 RMA (P=%.5f)",
      n_facs, d_facs_8g, p_facs_8g, d_facs_flt1, p_facs_flt1
    ),
    size = 2.38, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(ylim = c(-0.85, 2.42)) +
  labs(x = sprintf("FACS-Sorted Colorectal Fractions (N = %d, %d Arrays)", n_facs, n_arrays), y = "8-Gene Capillarization Score (z)") +
  theme_panel_card(base_size = 8.6, legend_pos = "none")
p2f <- style_sci_panel(p2f_raw, "F", "Paired CD31+ Fraction Trajectory", subtitle_text = "Exact patient-matched sign-flip contrasts")

fig2 <- assemble_sci_bento(list(p2a, p2b, p2c, p2d, p2e, p2f), preset = "bento_6_spatial")

ggsave(file.path(out_dir, "Figure_2.pdf"), fig2, width = 16.6, height = 11.6, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_2.png"), fig2, width = 16.6, height = 11.6, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_2 (.pdf & .png)")
