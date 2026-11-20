#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(gtable)
  library(grid)
  library(scales)
  library(dplyr)
  library(tidyr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
proj_dir <- if (length(args) >= 1L) args[[1L]] else Sys.getenv("CRC_SOS_PROJECT_DIR", unset = ".")
out_dir <- file.path(proj_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Shared styling and panel-tag alignment helper
# ---------------------------------------------------------------------------
pal <- list(
  injury   = "#B83B2B",
  protect  = "#1F5A8A",
  lsec     = "#177E72",
  neutral  = "#64748B",
  amber    = "#C47D1A",
  purple   = "#6D28D9",
  dark     = "#0F172A",
  grid     = "#E2E8F0",
  ref      = "#94A3B8"
)

theme_sci_base <- function(base_size = 9.5) {
  theme_bw(base_size = base_size, base_family = "sans") +
    theme(
      plot.background   = element_rect(fill = "white", color = NA),
      panel.background  = element_rect(fill = "white", color = "#334155", linewidth = 0.5),
      panel.grid.major  = element_line(color = "#F1F5F9", linewidth = 0.35),
      panel.grid.minor  = element_blank(),
      plot.title        = element_text(hjust = 0.5, face = "bold", size = base_size + 0.8,
                                       color = pal$dark, margin = margin(b = 5, t = 2)),
      plot.subtitle     = element_blank(),
      axis.title        = element_text(size = base_size - 0.3, color = pal$dark, face = "bold"),
      axis.text         = element_text(size = base_size - 1.0, color = "#1E293B"),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key        = element_rect(fill = "white", color = NA),
      legend.title      = element_text(size = base_size - 0.8, face = "bold", color = pal$dark),
      legend.text       = element_text(size = base_size - 1.2, color = "#1E293B"),
      strip.background  = element_rect(fill = "#F8FAFC", color = "#CBD5E1", linewidth = 0.4),
      strip.text        = element_text(face = "bold", size = base_size - 0.9, color = pal$dark),
      plot.margin       = margin(t = 8, r = 9, b = 6, l = 14)
    )
}

style_sci_panel <- function(p, tag_letter) {
  p_clean <- p + theme(plot.tag = element_blank())
  gt <- ggplot2::ggplotGrob(p_clean)
  title_rows <- gt$layout[gt$layout$name == "title", , drop = FALSE]
  t_top <- if (nrow(title_rows) > 0) title_rows$t[1] else 2L
  t_bot <- if (nrow(title_rows) > 0) title_rows$b[1] else 2L
  tag_grob <- grid::textGrob(
    label = tag_letter,
    x = grid::unit(1.5, "mm"),
    y = grid::unit(0.55, "npc"),
    just = c("left", "center"),
    gp = grid::gpar(fontfamily = "sans", fontface = "bold", fontsize = 13, col = pal$dark)
  )
  gt <- gtable::gtable_add_grob(
    gt,
    grobs = tag_grob,
    t = t_top, b = t_bot, l = 1L, r = 2L,
    clip = "off",
    name = paste0("panel_tag_", tag_letter)
  )
  gt$layout$clip[gt$layout$name == paste0("panel_tag_", tag_letter)] <- "off"
  patchwork::wrap_elements(full = gt)
}

save_figure <- function(comp_plot, stem, width, height) {
  pdf_path <- file.path(out_dir, paste0(stem, ".pdf"))
  png_path <- file.path(out_dir, paste0(stem, ".png"))
  ggsave(pdf_path, comp_plot, width = width, height = height, units = "in", bg = "white", device = cairo_pdf)
  ggsave(png_path, comp_plot, width = width, height = height, units = "in", dpi = 350, bg = "white")
  message(sprintf("Rendered %s (.pdf & .png)", stem))
}

# ===========================================================================
# FIGURE 1: Host non-tumor liver sinusoidal capillarization (GSE32384)
# ===========================================================================
gse32384_pat <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/GSE32384_patient_level_plot_data.tsv"),
  show_col_types = FALSE
)

gse32384_exp <- gse32384_pat %>%
  filter(oxaliplatin_exposed == TRUE) %>%
  mutate(
    exposed_group = factor(
      if_else(group == "Grade3", "Grade 3 SOS\n(n = 9)", "Grade 0 exposed\n(n = 10)"),
      levels = c("Grade 0 exposed\n(n = 10)", "Grade 3 SOS\n(n = 9)")
    ),
    exposed_legend = factor(
      if_else(group == "Grade3", "Grade 3 SOS (n = 9)", "Grade 0 exposed (n = 10)"),
      levels = c("Grade 0 exposed (n = 10)", "Grade 3 SOS (n = 9)")
    )
  )

p1a <- ggplot(gse32384_exp, aes(x = exposed_group, y = SOS_Capillarization_8G_exposed_N19, color = exposed_group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = pal$ref, linewidth = 0.45) +
  geom_boxplot(width = 0.42, outlier.shape = NA, fill = "#F8FAFC", linewidth = 0.6) +
  geom_jitter(width = 0.11, size = 2.5, alpha = 0.92) +
  scale_color_manual(values = c(
    "Grade 0 exposed\n(n = 10)" = pal$protect,
    "Grade 3 SOS\n(n = 9)" = pal$injury
  ), guide = "none") +
  annotate("segment", x = 1, xend = 2, y = 1.48, yend = 1.48, color = pal$dark, linewidth = 0.5) +
  annotate("text", x = 1.5, y = 1.66, label = "Hedges' g = 1.40, P = 0.0057 (q = 0.023)",
           size = 2.75, fontface = "bold", color = pal$dark) +
  scale_y_continuous(limits = c(-1.25, 1.88), breaks = seq(-1, 1.5, by = 0.5)) +
  labs(
    title = "Exposed liver biopsies (N = 19)",
    x = NULL,
    y = "8-gene capillarization score (z, N = 19)"
  ) +
  theme_sci_base()

p1b <- ggplot(gse32384_exp, aes(x = LSEC_Fenestration_5G_exposed_N19, y = SOS_Capillarization_8G_exposed_N19)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = pal$grid, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = pal$grid, linewidth = 0.4) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, color = pal$dark, fill = "#CBD5E1", linewidth = 0.7) +
  geom_point(aes(color = exposed_legend), size = 2.5, alpha = 0.92) +
  scale_color_manual(values = c(
    "Grade 0 exposed (n = 10)" = pal$protect,
    "Grade 3 SOS (n = 9)" = pal$injury
  ), name = NULL) +
  annotate("label", x = 1.33, y = 1.48, hjust = 1, vjust = 1,
           fill = alpha("white", 0.92), linewidth = 0, label.padding = unit(0.18, "lines"),
           label = "N = 19 oxaliplatin-exposed\nSpearman ρ = −0.52 (P = 0.023); r = −0.48",
           size = 2.65, color = pal$dark, fontface = "bold") +
  scale_y_continuous(limits = c(-1.15, 1.58), breaks = seq(-1, 1.5, by = 0.5)) +
  labs(
    title = "Inverse fenestration coupling",
    x = "5-gene LSEC fenestration score (z)",
    y = "8-gene capillarization score (z)"
  ) +
  theme_sci_base() +
  theme(
    legend.position = "bottom",
    legend.box.margin = margin(-4, 0, 0, 0)
  )

host_eff <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/host_effect_sizes_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  filter(contrast == "grade3_vs_grade0", feature_class == "gene") %>%
  mutate(
    axis_group = case_when(
      feature %in% c("CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1") ~ "Capillarization (8)",
      feature %in% c("STAB2", "FCGR2B", "LYVE1", "CLEC4G", "DNASE1L3") ~ "LSEC fenestration (5)",
      feature %in% c("MKI67", "TOP2A", "PCNA", "CCNB1") ~ "Cell-cycle control (4)",
      TRUE ~ "Housekeeping control (3)"
    ),
    axis_group = factor(axis_group, levels = c(
      "Capillarization (8)", "LSEC fenestration (5)", "Cell-cycle control (4)", "Housekeeping control (3)"
    )),
    feat_disp = if_else(wilcoxon_bh_within_family < 0.05, paste0(feature, "*"), feature)
  ) %>%
  arrange(axis_group, hedges_g) %>%
  mutate(feat_disp = factor(feat_disp, levels = feat_disp))

p1c <- ggplot(host_eff, aes(x = hedges_g, y = feat_disp, color = axis_group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = pal$ref, linewidth = 0.5) +
  geom_linerange(aes(xmin = hedges_g_ci95_low, xmax = hedges_g_ci95_high), linewidth = 0.65) +
  geom_point(size = 2.1) +
  scale_color_manual(values = c(
    "Capillarization (8)" = pal$injury,
    "LSEC fenestration (5)" = pal$lsec,
    "Cell-cycle control (4)" = pal$amber,
    "Housekeeping control (3)" = pal$neutral
  ), name = "Gene set") +
  annotate("label", x = 0.05, y = -1.35, hjust = 0.5, vjust = 0.5,
           fill = "white", linewidth = 0, label.padding = unit(0.20, "lines"),
           label = "Permutation Δ|d|: vs HK = 1.35 (P = 0.0018); vs CC = 0.61 (P = 0.14)\nDual-control OLS β = 0.94 (P = 0.0064)   *20-gene BH q < 0.05",
           size = 2.4, color = pal$dark, fontface = "bold") +
  scale_x_continuous(limits = c(-2.3, 2.85), breaks = seq(-2, 2.5, by = 1)) +
  scale_y_discrete(expand = expansion(add = c(3.6, 0.7))) +
  labs(
    title = "Gene-level effect profile (N = 19)",
    x = "Hedges' g (Grade 3 vs Grade 0, 95% CI)",
    y = NULL
  ) +
  theme_sci_base() +
  theme(
    axis.text.y = element_text(face = "italic", size = 7.8),
    legend.position = "bottom",
    legend.box.margin = margin(-4, 0, 0, 0)
  ) +
  guides(color = guide_legend(nrow = 2))

secact_lig <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/SecAct_ligand_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  filter(contrast == "grade3_vs_grade0", feature %in% c("PGF", "ANGPT2", "THBS1", "ANGPT1", "VEGFA")) %>%
  left_join(
    read_tsv(file.path(proj_dir, "plot_data/Gate2/SecAct_axis_associations_plot_data.tsv"), show_col_types = FALSE) %>%
      filter(sample_scope == "oxaliplatin_exposed", score == "SOS_Capillarization_8G") %>%
      select(ligand, pearson_r, pearson_p),
    by = c("feature" = "ligand")
  ) %>%
  mutate(
    sig_lbl = if_else(adj.P.Val < 0.05, "BH q < 0.05", "BH q ≥ 0.05"),
    feature_lbl = sprintf("%s (r = %.2f)", feature, pearson_r)
  ) %>%
  arrange(activity_z_difference) %>%
  mutate(feature_lbl = factor(feature_lbl, levels = feature_lbl))

p1d <- ggplot(secact_lig, aes(x = activity_z_difference, y = feature_lbl, color = sig_lbl)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = pal$ref, linewidth = 0.5) +
  geom_linerange(aes(xmin = activity_z_ci95_low, xmax = activity_z_ci95_high), linewidth = 0.85) +
  geom_point(size = 2.7) +
  scale_color_manual(values = c("BH q < 0.05" = pal$purple, "BH q ≥ 0.05" = pal$neutral), name = "Ligand FDR") +
  annotate("label", x = 23.2, y = 1.0, hjust = 1, fill = alpha("white", 0.92), linewidth = 0,
           label = "Bulk VEGFA: P = 0.713",
           size = 2.65, color = pal$neutral, fontface = "bold") +
  labs(
    title = "Inferred secreted ligand activity",
    x = "Inferred SecAct activity z difference (95% CI)",
    y = NULL
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0))

fig1 <- (style_sci_panel(p1a, "A") | style_sci_panel(p1b, "B")) /
        (style_sci_panel(p1c, "C") | style_sci_panel(p1d, "D")) +
  plot_layout(heights = c(1.02, 1.35))
save_figure(fig1, "Figure_1", width = 10.6, height = 8.5)

# ===========================================================================
# FIGURE 2: Endothelial bed localization in HLiCA & GSE39396
# ===========================================================================
umap_bins <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/HLiCA_native_UMAP_binned_plot_data.tsv.gz"),
  show_col_types = FALSE
) %>%
  mutate(
    bed_label = case_when(
      endothelial_bed_group %in% c("Sinusoidal LSEC", "Broad LSEC") ~ "Sinusoidal / broad LSEC",
      TRUE ~ "Non-sinusoidal vascular EC"
    )
  )

p2a <- ggplot(umap_bins, aes(x = UMAP_1, y = UMAP_2, color = bed_label, size = n_cells)) +
  geom_point(alpha = 0.84) +
  scale_color_manual(values = c(
    "Sinusoidal / broad LSEC" = pal$lsec,
    "Non-sinusoidal vascular EC" = pal$injury
  ), name = "Display bed") +
  scale_size_continuous(range = c(1.1, 4.2), breaks = c(25, 250, 1000), name = "Cells / bin") +
  scale_x_continuous(limits = c(-6.4, 5.6), breaks = seq(-6, 5, by = 3)) +
  scale_y_continuous(limits = c(-8.8, 9.2), breaks = seq(-5, 5, by = 5)) +
  labs(
    title = "Healthy liver endothelial UMAP",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_sci_base() +
  theme(legend.position = "right")

p2b <- ggplot(umap_bins, aes(x = UMAP_1, y = UMAP_2, color = capillarization_8G_mean_log1p_cp10k, size = n_cells)) +
  geom_point(alpha = 0.88) +
  scale_color_viridis_c(option = "inferno", direction = -1, name = "8-gene mean\n(log1p CP10K)") +
  scale_size_continuous(range = c(1.1, 4.2), guide = "none") +
  scale_x_continuous(limits = c(-6.4, 5.6), breaks = seq(-6, 5, by = 3)) +
  scale_y_continuous(limits = c(-8.8, 9.2), breaks = seq(-5, 5, by = 5)) +
  annotate("label", x = -6.2, y = 8.9, hjust = 0, vjust = 1,
           fill = alpha("white", 0.90), linewidth = 0, label.padding = unit(0.15, "lines"),
           label = "57,358 ECs (443 bins, N = 103)\nDescriptive manifold only",
           size = 2.55, color = pal$dark, fontface = "bold") +
  labs(
    title = "UMAP capillarization expression",
    x = "UMAP 1",
    y = "UMAP 2"
  ) +
  theme_sci_base() +
  theme(legend.position = "right")

hlica_comp <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/HLiCA_compartment_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  filter(feature %in% c(
    "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1",
    "LSEC_Fenestration_5G", "FLT1", "CD34", "VWF", "STAB2", "LYVE1"
  )) %>%
  mutate(
    scale_group = factor(
      if_else(feature %in% c("SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G"),
              "Composite scores (z)", "Single genes (log2 CPM+1)"),
      levels = c("Composite scores (z)", "Single genes (log2 CPM+1)")
    ),
    feat_label = recode(
      feature,
      "SOS_Capillarization_8G" = "8-gene score",
      "SOS_Capillarization_7G_NoFLT1" = "7-gene subscore",
      "LSEC_Fenestration_5G" = "5-gene LSEC",
      "FLT1" = "FLT1",
      "CD34" = "CD34",
      "VWF" = "VWF",
      "STAB2" = "STAB2",
      "LYVE1" = "LYVE1"
    ),
    direction = if_else(paired_mean_difference > 0, "Enriched in sinusoidal LSEC", "Enriched in continuous EC")
  ) %>%
  arrange(scale_group, paired_mean_difference) %>%
  mutate(feat_label = factor(feat_label, levels = unique(feat_label)))

p2c <- ggplot(hlica_comp, aes(x = paired_mean_difference, y = feat_label, color = direction)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = pal$ref, linewidth = 0.5) +
  geom_linerange(aes(xmin = paired_mean_ci95_low, xmax = paired_mean_ci95_high), linewidth = 0.85) +
  geom_point(size = 2.4) +
  facet_wrap(~ scale_group, scales = "free", ncol = 2) +
  scale_color_manual(values = c(
    "Enriched in sinusoidal LSEC" = pal$lsec,
    "Enriched in continuous EC" = pal$injury
  ), name = NULL) +
  labs(
    title = "Paired healthy donor beds (N = 96)",
    x = "Paired donor Δ (explicit sinusoidal LSEC − continuous EC, 95% CI)",
    y = NULL
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0)) +
  guides(color = guide_legend(nrow = 1))

facs_pat <- read_tsv(
  file.path(proj_dir, "plot_data/Gate2/GSE39396_6patient_sorts_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    sort_label = factor(
      recode(sort, "CD31" = "CD31+\nendothelial", "Epcam" = "EpCAM+\nepithelial",
             "CD45" = "CD45+\nleukocyte", "FAP" = "FAP+\nstromal"),
      levels = c("EpCAM+\nepithelial", "CD45+\nleukocyte", "FAP+\nstromal", "CD31+\nendothelial")
    ),
    is_endo = if_else(sort == "CD31", "CD31+", "Non-endothelial")
  )

p2d <- ggplot(facs_pat, aes(x = sort_label, y = SOS_Capillarization_8G)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = pal$grid, linewidth = 0.45) +
  geom_line(aes(group = patient_id), color = "#94A3B8", linewidth = 0.55, alpha = 0.8) +
  geom_boxplot(width = 0.36, outlier.shape = NA, fill = alpha("#F8FAFC", 0.7), color = pal$dark, linewidth = 0.45) +
  geom_point(aes(color = is_endo), size = 2.4) +
  scale_color_manual(values = c("CD31+" = pal$injury, "Non-endothelial" = pal$protect), guide = "none") +
  annotate("label", x = 0.62, y = 2.24, hjust = 0, vjust = 1,
           fill = alpha("white", 0.94), linewidth = 0, label.padding = unit(0.18, "lines"),
           label = "CD31+ vs non-endothelial mean:\nΔ = +2.00 z units (exact P = 0.031)",
           size = 2.6, fontface = "bold", color = pal$dark) +
  scale_y_continuous(limits = c(-0.85, 2.36), breaks = c(-0.5, 0, 0.5, 1.0, 1.5, 2.0)) +
  labs(
    title = "Purified colorectal sorts (N = 6)",
    x = NULL,
    y = "8-gene capillarization score (z)"
  ) +
  theme_sci_base()

fig2 <- (style_sci_panel(p2a, "A") | style_sci_panel(p2b, "B")) /
        (style_sci_panel(p2c, "C") | style_sci_panel(p2d, "D")) +
  plot_layout(heights = c(1.0, 1.05))
save_figure(fig2, "Figure_2", width = 11.2, height = 8.4)

# ===========================================================================
# FIGURE 3: First-line oxaliplatin tumor objective response (GSE104645)
# ===========================================================================
quad_df <- read_tsv(
  file.path(proj_dir, "plot_data/Gate3_5/B014_safety_quadrants_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  filter(
    feature %in% c(
      "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
      "CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1"
    )
  ) %>%
  mutate(
    feat_type = case_when(
      feature == "SOS_Capillarization_8G" ~ "8-gene capillarization score",
      feature == "LSEC_Fenestration_5G" ~ "5-gene LSEC fenestration score",
      feature == "SOS_Capillarization_7G_NoFLT1" ~ "7-gene capillarization subscore",
      TRUE ~ "Capillarization gene"
    ),
    lx = case_when(
      feature == "SOS_Capillarization_8G" ~ 2.02,
      feature == "LSEC_Fenestration_5G" ~ -1.32,
      feature == "CD34" ~ 2.05,
      feature == "VWF" ~ 1.50,
      feature == "PLVAP" ~ 0.98,
      feature == "THBS1" ~ 0.12,
      TRUE ~ NA_real_
    ),
    ly = case_when(
      feature == "SOS_Capillarization_8G" ~ -0.18,
      feature == "LSEC_Fenestration_5G" ~ -0.22,
      feature == "CD34" ~ 0.15,
      feature == "VWF" ~ 0.25,
      feature == "PLVAP" ~ -0.35,
      feature == "THBS1" ~ 0.25,
      TRUE ~ NA_real_
    ),
    disp_lbl = case_when(
      feature == "SOS_Capillarization_8G" ~ "8-gene score",
      feature == "LSEC_Fenestration_5G" ~ "5-gene LSEC",
      feature %in% c("CD34", "VWF", "PLVAP", "THBS1") ~ feature,
      TRUE ~ NA_character_
    )
  )

quad_lbls <- quad_df %>% filter(!is.na(disp_lbl))

p3a <- ggplot(quad_df, aes(x = hedges_g, y = log_or, color = feat_type)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = pal$ref, linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = pal$ref, linewidth = 0.45) +
  geom_linerange(aes(xmin = hedges_g_ci95_low, xmax = hedges_g_ci95_high), alpha = 0.30, linewidth = 0.45) +
  geom_linerange(aes(ymin = log_ci95_low, ymax = log_ci95_high), alpha = 0.30, linewidth = 0.45) +
  geom_segment(data = quad_lbls, aes(x = hedges_g, y = log_or, xend = lx, yend = ly),
               color = "#64748B", linewidth = 0.35, inherit.aes = FALSE) +
  geom_point(aes(size = feat_type == "8-gene capillarization score")) +
  geom_label(
    data = quad_lbls,
    aes(x = lx, y = ly, label = disp_lbl, color = feat_type),
    size = 2.5, fontface = "bold", fill = alpha("white", 0.92),
    linewidth = 0.15, label.padding = unit(0.15, "lines"), show.legend = FALSE
  ) +
  scale_size_manual(values = c("FALSE" = 2.2, "TRUE" = 3.5), guide = "none") +
  scale_color_manual(values = c(
    "8-gene capillarization score" = pal$injury,
    "7-gene capillarization subscore" = pal$amber,
    "5-gene LSEC fenestration score" = pal$lsec,
    "Capillarization gene" = pal$protect
  ), name = NULL) +
  annotate("label", x = 1.50, y = -0.60, hjust = 0.5, fill = alpha("white", 0.92), linewidth = 0,
           label = "8-gene score: aOR = 0.93 (P = 0.72)\nLog OR half-width = 0.408 (> 0.40)",
           size = 2.55, color = pal$injury, fontface = "bold") +
  scale_x_continuous(limits = c(-1.85, 2.82)) +
  labs(
    title = "Host liver vs tumor response",
    x = "Host hepatic injury effect (Hedges' g, N = 19)",
    y = "Tumor response log OR per SD (N = 113)"
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0)) +
  guides(color = guide_legend(nrow = 2))

tumor_for <- read_tsv(
  file.path(proj_dir, "plot_data/Gate3_5/Tumor_ORR_forest_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  filter(
    (scope == "any_first_line_oxaliplatin" & model_role == "adjusted_projection" &
       feature %in% c("SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
                      "CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1")) |
      (scope == "strict_FOLFOX_pair" & model_role == "score_by_bev_interaction" &
         feature == "SOS_Capillarization_8G")
  ) %>%
  mutate(
    row_label = case_when(
      model_role == "score_by_bev_interaction" ~ "8-gene × bevacizumab (N = 97)",
      feature == "SOS_Capillarization_8G" ~ "8-gene capillarization (N = 113)",
      feature == "SOS_Capillarization_7G_NoFLT1" ~ "7-gene subscore, no FLT1 (N = 113)",
      feature == "LSEC_Fenestration_5G" ~ "5-gene LSEC score (N = 113)",
      TRUE ~ feature
    ),
    row_group = case_when(
      model_role == "score_by_bev_interaction" ~ "Interaction (N = 97)",
      feature_class == "prespecified_score" ~ "Composite (N = 113)",
      TRUE ~ "Single gene (N = 113)"
    )
  ) %>%
  arrange(desc(row_group == "Interaction (N = 97)"), desc(row_group == "Composite (N = 113)"), or) %>%
  mutate(row_label = factor(row_label, levels = row_label))

p3b <- ggplot(tumor_for, aes(x = or, y = row_label, color = row_group)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = pal$ref, linewidth = 0.5) +
  geom_linerange(aes(xmin = or_ci95_low, xmax = or_ci95_high), linewidth = 0.7) +
  geom_point(size = 2.4) +
  scale_x_log10(limits = c(0.28, 2.1), breaks = c(0.35, 0.5, 0.75, 1.0, 1.5, 2.0)) +
  scale_color_manual(values = c(
    "Composite (N = 113)" = pal$injury,
    "Single gene (N = 113)" = pal$protect,
    "Interaction (N = 97)" = pal$purple
  ), name = NULL) +
  labs(
    title = "Adjusted response odds ratios",
    x = "Adjusted OR per SD (log scale, 95% CI)",
    y = NULL
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0)) +
  guides(color = guide_legend(nrow = 2))

folfox_reg <- read_tsv(
  file.path(proj_dir, "plot_data/Gate3_5/FOLFOX_regimen_plot_data.tsv"),
  show_col_types = FALSE
)
bt1 <- binom.test(folfox_reg$responses_FOLFOX[1], folfox_reg$n_FOLFOX[1])
bt2 <- binom.test(folfox_reg$responses_FOLFOX_Bev[1], folfox_reg$n_FOLFOX_Bev[1])
reg_df <- tibble(
  regimen = factor(
    c(
      sprintf("FOLFOX alone\n(31/54, n = %d)", folfox_reg$n_FOLFOX[1]),
      sprintf("FOLFOX + Bev\n(26/43, n = %d)", folfox_reg$n_FOLFOX_Bev[1])
    ),
    levels = c(
      sprintf("FOLFOX alone\n(31/54, n = %d)", folfox_reg$n_FOLFOX[1]),
      sprintf("FOLFOX + Bev\n(26/43, n = %d)", folfox_reg$n_FOLFOX_Bev[1])
    )
  ),
  prop = 100 * c(folfox_reg$response_fraction_FOLFOX[1], folfox_reg$response_fraction_FOLFOX_Bev[1]),
  lo   = 100 * c(bt1$conf.int[1], bt2$conf.int[1]),
  hi   = 100 * c(bt1$conf.int[2], bt2$conf.int[2])
)

p3c <- ggplot(reg_df, aes(x = regimen, y = prop, color = regimen)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.85, linewidth = 0.9) +
  geom_text(aes(label = sprintf("%.1f%%", prop)), nudge_x = 0.22, size = 3.0, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c(pal$neutral, pal$protect), guide = "none") +
  scale_y_continuous(limits = c(0, 96), breaks = seq(0, 80, by = 20)) +
  annotate("label", x = 1.5, y = 89, fill = alpha("white", 0.92), linewidth = 0,
           label = sprintf("Adjusted aOR = %.2f (95%% CI %.2f–%.2f, P = %.2f)\nNon-randomized FOLFOX subset",
                           folfox_reg$or[1], folfox_reg$or_ci95_low[1], folfox_reg$or_ci95_high[1], folfox_reg$p_two_sided[1]),
           size = 2.55, color = pal$dark, fontface = "bold") +
  labs(
    title = "Two-regimen FOLFOX subset (N = 97)",
    x = NULL,
    y = "Observed objective response rate (%)"
  ) +
  theme_sci_base()

fig3 <- (style_sci_panel(p3a, "A") | style_sci_panel(p3b, "B") | style_sci_panel(p3c, "C")) +
  plot_layout(widths = c(1.16, 1.28, 0.92))
save_figure(fig3, "Figure_3", width = 13.5, height = 5.4)

# ===========================================================================
# FIGURE 4: Real-world pharmacovigilance in FAERS and JADER
# ===========================================================================
faers_bal <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_balance_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(scope == "FAERS_nonJP") %>%
  mutate(cohort = "FAERS")
jader_bal <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/JADER_balance_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(scope == "JADER_202610", drug != "UDCA") %>%
  mutate(cohort = "JADER")

bal_df <- bind_rows(faers_bal, jader_bal) %>%
  mutate(
    drug_label = recode(drug, "bevacizumab" = "Bevacizumab", "ACEi_ARB" = "ACEi / ARB",
                        "statins" = "Statins", "antiplatelets" = "Antiplatelets"),
    row_lbl = paste0(drug_label, " (", cohort, ")"),
    balanced = postweight_max_ASMD < 0.10
  ) %>%
  arrange(balanced, preweight_max_ASMD) %>%
  mutate(row_lbl = factor(row_lbl, levels = row_lbl))

bal_pts <- bind_rows(
  bal_df %>% transmute(row_lbl, asmd = preweight_max_ASMD, state = "Unweighted"),
  bal_df %>% transmute(row_lbl, asmd = postweight_max_ASMD,
                       state = if_else(balanced, "Post-IPTW (< 0.10)", "Post-IPTW (≥ 0.10)"))
) %>%
  mutate(state = factor(state, levels = c("Unweighted", "Post-IPTW (< 0.10)", "Post-IPTW (≥ 0.10)")))

p4a <- ggplot(bal_df, aes(y = row_lbl)) +
  geom_vline(xintercept = 0.10, linetype = "dashed", color = pal$injury, linewidth = 0.55) +
  geom_segment(aes(x = preweight_max_ASMD, xend = postweight_max_ASMD, yend = row_lbl),
               color = "#64748B", linewidth = 0.65) +
  geom_point(data = bal_pts, aes(x = asmd, y = row_lbl, color = state, shape = state), size = 2.6) +
  scale_color_manual(values = c(
    "Unweighted" = pal$neutral,
    "Post-IPTW (< 0.10)" = pal$lsec,
    "Post-IPTW (≥ 0.10)" = pal$injury
  ), name = NULL) +
  scale_shape_manual(values = c(
    "Unweighted" = 1,
    "Post-IPTW (< 0.10)" = 16,
    "Post-IPTW (≥ 0.10)" = 17
  ), name = NULL) +
  annotate("text", x = 0.125, y = 6.45, hjust = 0, label = "0.10 balance cutoff",
           size = 2.55, color = pal$injury, fontface = "bold") +
  labs(
    title = "Maximum covariate ASMD",
    x = "Maximum ASMD across 13 design columns",
    y = NULL
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0)) +
  guides(color = guide_legend(nrow = 1), shape = guide_legend(nrow = 1))

faers_or <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_report_OR_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(
    drug == "bevacizumab",
    estimate_status == "ESTIMATED",
    estimator %in% c("aOR", "IPTW_OR"),
    (scope == "FAERS_nonJP" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all", "generic_DILI_separate")) |
      (scope == "FAERS_nonJP_complete_age_sex" & endpoint %in% c("SOS_VOD", "generic_DILI_separate")) |
      (scope == "FAERS_US" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union"))
  ) %>%
  mutate(
    item_label = case_when(
      scope == "FAERS_nonJP" & endpoint == "SOS_VOD" ~ "Non-JP: SOS/VOD (201 events)",
      scope == "FAERS_nonJP" & endpoint == "specific_SOS_or_vascular_PT_union" ~ "Non-JP: Vascular injury composite (334)",
      scope == "FAERS_nonJP" & endpoint == "portal_hypertension_all" ~ "Non-JP: Portal hypertension (215)",
      scope == "FAERS_nonJP" & endpoint == "generic_DILI_separate" ~ "Non-JP: General DILI comparator (170)",
      scope == "FAERS_nonJP_complete_age_sex" & endpoint == "SOS_VOD" ~ "Complete age/sex: SOS/VOD (109)",
      scope == "FAERS_nonJP_complete_age_sex" & endpoint == "generic_DILI_separate" ~ "Complete age/sex: General DILI",
      scope == "FAERS_US" & endpoint == "SOS_VOD" ~ "US subset: SOS/VOD (75)",
      scope == "FAERS_US" & endpoint == "specific_SOS_or_vascular_PT_union" ~ "US subset: Vascular injury composite (137)"
    ),
    est_label = recode(estimator, "aOR" = "Firth aOR", "IPTW_OR" = "IPTW OR")
  )
lvl_4b <- rev(c(
  "Non-JP: SOS/VOD (201 events)",
  "Non-JP: Vascular injury composite (334)",
  "Non-JP: Portal hypertension (215)",
  "Non-JP: General DILI comparator (170)",
  "Complete age/sex: SOS/VOD (109)",
  "Complete age/sex: General DILI",
  "US subset: SOS/VOD (75)",
  "US subset: Vascular injury composite (137)"
))
faers_or <- faers_or %>% mutate(item_label = factor(item_label, levels = lvl_4b))

p4b <- ggplot(faers_or, aes(x = or, y = item_label, color = est_label, shape = est_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = pal$ref, linewidth = 0.5) +
  geom_linerange(aes(xmin = or_ci95_low, xmax = or_ci95_high),
                 position = position_dodge(width = 0.45), linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.45), size = 2.2) +
  scale_x_log10(limits = c(0.18, 1.65), breaks = c(0.25, 0.4, 0.6, 1.0, 1.5)) +
  scale_color_manual(values = c("Firth aOR" = pal$protect, "IPTW OR" = pal$purple), name = NULL) +
  scale_shape_manual(values = c("Firth aOR" = 16, "IPTW OR" = 17), name = NULL) +
  labs(
    title = "FAERS non-Japanese discovery",
    x = "Bevacizumab report odds ratio (log scale, 95% CI)",
    y = NULL
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0))

faers_spec <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_specificity_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(drug == "bevacizumab", estimate_status == "ESTIMATED", scope == "FAERS_nonJP") %>%
  mutate(
    ep_lbl = recode(
      vascular_endpoint,
      "SOS_VOD" = "SOS/VOD vs general DILI",
      "specific_SOS_or_vascular_PT_union" = "Vascular injury composite vs DILI",
      "portal_hypertension_all" = "Portal hypertension vs general DILI"
    ),
    ep_lbl = factor(ep_lbl, levels = c(
      "Portal hypertension vs general DILI",
      "Vascular injury composite vs DILI",
      "SOS/VOD vs general DILI"
    ))
  )

p4c <- ggplot(faers_spec, aes(x = or, y = ep_lbl)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = pal$ref, linewidth = 0.55) +
  geom_linerange(aes(xmin = or_ci95_low, xmax = or_ci95_high), color = pal$neutral, linewidth = 0.85) +
  geom_point(color = pal$dark, size = 2.7) +
  geom_label(aes(x = 0.72, label = sprintf("Ratio = %.2f (P = %.2f)", or, p_two_sided)),
             nudge_y = 0.30, size = 2.6, color = pal$dark, fontface = "bold",
             fill = alpha("white", 0.94), linewidth = 0, label.padding = unit(0.14, "lines")) +
  scale_x_log10(limits = c(0.4, 1.6), breaks = c(0.4, 0.6, 0.8, 1.0, 1.4)) +
  scale_y_discrete(expand = expansion(add = c(0.55, 0.75))) +
  labs(
    title = "Paired vascular vs DILI ratio",
    x = "Within-report IPTW OR ratio (95% CI)",
    y = NULL
  ) +
  theme_sci_base()

jader_or <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/JADER_report_OR_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(
    drug == "bevacizumab",
    estimate_status == "ESTIMATED",
    estimator %in% c("aOR", "IPTW_OR"),
    (scope == "JADER_202610" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all")) |
      (scope == "JADER_complete_age_sex" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union")) |
      (scope == "JADER_2018_and_later" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union"))
  ) %>%
  mutate(
    item_label = case_when(
      scope == "JADER_202610" & endpoint == "SOS_VOD" ~ "Full JADER: SOS/VOD (84 events)",
      scope == "JADER_202610" & endpoint == "specific_SOS_or_vascular_PT_union" ~ "Full JADER: Vascular injury composite",
      scope == "JADER_202610" & endpoint == "portal_hypertension_all" ~ "Full JADER: Portal hypertension (54)",
      scope == "JADER_complete_age_sex" & endpoint == "SOS_VOD" ~ "Complete age/sex: SOS/VOD",
      scope == "JADER_complete_age_sex" & endpoint == "specific_SOS_or_vascular_PT_union" ~ "Complete age/sex: Vascular injury composite",
      scope == "JADER_2018_and_later" & endpoint == "SOS_VOD" ~ "2018 onward: SOS/VOD (66 events)",
      scope == "JADER_2018_and_later" & endpoint == "specific_SOS_or_vascular_PT_union" ~ "2018 onward: Vascular injury composite"
    ),
    est_label = recode(estimator, "aOR" = "Firth aOR", "IPTW_OR" = "IPTW OR")
  )
lvl_4d <- rev(c(
  "Full JADER: SOS/VOD (84 events)",
  "Full JADER: Vascular injury composite",
  "Complete age/sex: SOS/VOD",
  "Complete age/sex: Vascular injury composite",
  "2018 onward: SOS/VOD (66 events)",
  "2018 onward: Vascular injury composite",
  "Full JADER: Portal hypertension (54)"
))
jader_or <- jader_or %>% mutate(item_label = factor(item_label, levels = lvl_4d))

p4d <- ggplot(jader_or, aes(x = or, y = item_label, color = est_label, shape = est_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = pal$ref, linewidth = 0.5) +
  geom_linerange(aes(xmin = or_ci95_low, xmax = or_ci95_high),
                 position = position_dodge(width = 0.45), linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.45), size = 2.2) +
  scale_x_log10(limits = c(0.22, 3.3), breaks = c(0.25, 0.5, 1.0, 2.0, 3.0)) +
  scale_color_manual(values = c("Firth aOR" = pal$protect, "IPTW OR" = pal$purple), name = NULL) +
  scale_shape_manual(values = c("Firth aOR" = 16, "IPTW OR" = 17), name = NULL) +
  labs(
    title = "JADER supportive evaluation",
    x = "Bevacizumab report odds ratio (log scale, 95% CI)",
    y = NULL
  ) +
  theme_sci_base() +
  theme(legend.position = "bottom", legend.box.margin = margin(-4, 0, 0, 0))

fig4 <- (style_sci_panel(p4a, "A") | style_sci_panel(p4b, "B")) /
        (style_sci_panel(p4c, "C") | style_sci_panel(p4d, "D")) +
  plot_layout(heights = c(1.1, 1.05))
save_figure(fig4, "Figure_4", width = 11.8, height = 8.4)
