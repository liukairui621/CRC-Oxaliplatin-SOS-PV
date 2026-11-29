#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_3.R (FIG v2.0 / v3.3 Bento Asymmetric Quad Composite)
# Host Liver Injury vs First-Line Oxaliplatin Tumor Objective Response (GSE104645)
# 100% dynamic lookup; uncropped MKI67 CI; 0 single-cohort sensitivity pseudo-forests!
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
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

theme_panel_card <- function(base_size = 8.7, legend_pos = "bottom") {
  theme_sci_pub(base_size = base_size, legend_pos = legend_pos) +
    theme(
      panel.background = element_rect(fill = "#F8FAFC", colour = "#CBD5E1", linewidth = 0.42),
      panel.grid.major.y = element_line(colour = "#E2E8F0", linewidth = 0.34),
      panel.grid.major.x = element_line(colour = "#EDF2F7", linewidth = 0.28)
    )
}

n_host     <- as.integer(tc_num("S1-002", "N"))
n_tum      <- as.integer(tc_num("S1-013", "N"))
n_resp     <- as.integer(tc_num("S1-013", "responses"))
n_nonresp  <- as.integer(tc_num("S1-014", "nonresponses"))
n_folfox97 <- as.integer(tc_num("S1-015", "N"))
n_f54      <- as.integer(tc_num("S1-017", "N"))
n_fb43     <- as.integer(tc_num("S1-019", "N"))
bench_hw   <- 0.40

quad_all <- read_tsv(
  file.path(proj_dir, "plot_data/Gate3_5/B014_safety_quadrants_plot_data.tsv"),
  show_col_types = FALSE
) %>%
  mutate(
    mod_cat = case_when(
      feature %in% c("SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1") ~ "Capillarization Composite",
      feature == "LSEC_Fenestration_5G" ~ "LSEC Fenestration Composite",
      feature %in% c("CellCycle_Ctrl_4G", "Housekeeping_Ctrl_3G") ~ "Control Composite",
      feature %in% c("CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1") ~ "Capillarization Gene",
      feature %in% c("STAB2", "FCGR2B", "LYVE1", "CLEC4G", "DNASE1L3") ~ "LSEC Gene",
      TRUE ~ "Control Gene"
    ),
    lbl_show = case_when(
      feature == "SOS_Capillarization_8G" ~ "8-Gene Score",
      feature == "SOS_Capillarization_7G_NoFLT1" ~ "7-Gene Subscore",
      feature == "LSEC_Fenestration_5G" ~ "5-Gene LSEC",
      feature %in% c("CD34", "VWF", "PECAM1", "PLVAP", "FLT1", "THBS1", "TOP2A", "MKI67") ~ feature,
      TRUE ~ NA_character_
    )
  )

or_8g_tum <- tc_num("S5-042", "OR")
lo_8g_tum <- tc_num("S5-042", "ci_low")
hi_8g_tum <- tc_num("S5-042", "ci_high")
p_8g_tum  <- tc_num("S5-042", "P")
hw_8g_tum <- tc_num("S5-042", "log_ci_halfwidth")
q_8g_tum  <- tc_num("S5-042", "q")

# Panel 3A (Top-Left in asymmetric_quad_4): Diverging Precision Margin Bar Around 0.40 Benchmark
lbl_prec_ok <- sprintf("Half-width ≤ %.2f", bench_hw)
lbl_prec_hi <- sprintf("Half-width > %.2f", bench_hw)

prec_df <- quad_all %>%
  filter(feature %in% c(
    "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
    "CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1"
  )) %>%
  mutate(
    feat_lbl = recode(
      feature,
      "SOS_Capillarization_8G" = "8-Gene Score",
      "SOS_Capillarization_7G_NoFLT1" = "7-Gene Subscore",
      "LSEC_Fenestration_5G" = "5-Gene LSEC"
    ),
    prec_flag = if_else(log_ci95_halfwidth <= bench_hw, lbl_prec_ok, lbl_prec_hi),
    x_min_bar = pmin(bench_hw, log_ci95_halfwidth),
    x_max_bar = pmax(bench_hw, log_ci95_halfwidth)
  ) %>%
  arrange(log_ci95_halfwidth) %>%
  mutate(row_idx = seq_len(n()))
zebra_3a <- prec_df[prec_df$row_idx %% 2L == 0L, , drop = FALSE]
prec_cols <- setNames(c(pal$lsec, pal$amber), c(lbl_prec_ok, lbl_prec_hi))

p3a_raw <- ggplot(prec_df, aes(y = row_idx)) +
  geom_rect(
    data = zebra_3a,
    aes(ymin = row_idx - 0.45, ymax = row_idx + 0.45, xmin = 0.365, xmax = 0.434),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  geom_rect(
    aes(xmin = x_min_bar, xmax = x_max_bar, ymin = row_idx - 0.28, ymax = row_idx + 0.28, fill = prec_flag),
    alpha = 0.74
  ) +
  geom_vline(xintercept = bench_hw, linetype = "dashed", colour = pal$injury, linewidth = 0.55) +
  geom_point(aes(x = log_ci95_halfwidth, colour = prec_flag), size = 2.40) +
  geom_text(
    aes(
      x = ifelse(log_ci95_halfwidth <= bench_hw, log_ci95_halfwidth - 0.0022, log_ci95_halfwidth + 0.0022),
      hjust = ifelse(log_ci95_halfwidth <= bench_hw, 1, 0),
      label = sprintf("%.3f", log_ci95_halfwidth)
    ),
    size = 2.42, fontface = "bold", colour = pal$dark, show.legend = FALSE
  ) +
  scale_fill_manual(values = prec_cols, name = NULL) +
  scale_colour_manual(values = prec_cols, name = NULL) +
  scale_x_continuous(limits = c(0.365, 0.434), breaks = c(0.37, 0.39, 0.40, 0.42), expand = c(0, 0)) +
  scale_y_continuous(breaks = prec_df$row_idx, labels = prec_df$feat_lbl, expand = expansion(add = c(0.55, 0.55))) +
  labs(x = sprintf("Natural-Log OR 95%% CI Half-Width (N = %d)", n_tum), y = NULL) +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 8.1), panel.grid.major.y = element_blank())
p3a <- style_sci_panel(p3a_raw, "A", "Interval Precision Benchmark", subtitle_text = sprintf("Divergence from %.2f half-width benchmark", bench_hw))

# Hero Panel 3B (Top-Right Wide 1.42x in asymmetric_quad_4): 25-Feature Host vs Tumor Quadrant Map
cap_genes_df <- quad_all %>% filter(mod_cat == "Capillarization Gene")
p3b_raw <- ggplot(quad_all, aes(x = hedges_g, y = log_or, colour = mod_cat)) +
  annotate("rect", xmin = 0, xmax = 2.85, ymin = -0.68, ymax = 0, fill = alpha("#E0F2FE", 0.40)) +
  geom_mark_hull(
    data = cap_genes_df,
    aes(x = hedges_g, y = log_or, group = mod_cat),
    inherit.aes = FALSE, fill = pal$protect, colour = pal$protect,
    alpha = 0.10, linewidth = 0.40, concavity = 5, expand = unit(2.0, "mm"), radius = unit(2.0, "mm")
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.45) +
  geom_linerange(aes(xmin = hedges_g_ci95_low, xmax = hedges_g_ci95_high), alpha = 0.28, linewidth = 0.45) +
  geom_linerange(aes(ymin = log_ci95_low, ymax = log_ci95_high), alpha = 0.28, linewidth = 0.45) +
  geom_point(aes(size = grepl("Composite", mod_cat)), alpha = 0.92) +
  ggrepel::geom_label_repel(
    data = filter(quad_all, !is.na(lbl_show)),
    aes(label = lbl_show), size = 2.55, fontface = "bold",
    fill = alpha("white", 0.92), linewidth = 0.16, box.padding = 0.28, max.overlaps = Inf, seed = 42, show.legend = FALSE
  ) +
  scale_size_manual(values = c("FALSE" = 2.3, "TRUE" = 3.7), guide = "none") +
  scale_colour_manual(values = c(
    "Capillarization Composite" = pal$injury,
    "LSEC Fenestration Composite" = pal$lsec,
    "Control Composite" = pal$amber,
    "Capillarization Gene" = pal$protect,
    "LSEC Gene" = "#0D9488",
    "Control Gene" = pal$neutral
  ), name = NULL) +
  annotate(
    "text", x = -1.80, y = 0.83, hjust = 0, vjust = 1,
    label = sprintf(
      "8-Gene Score (N=%d): aOR=%.2f (%.2f–%.2f, %s, q=%.3f)\nLog OR 95%% CI half-width = %.3f (> %.2f)",
      n_tum, or_8g_tum, lo_8g_tum, hi_8g_tum, fmt_p(p_8g_tum), q_8g_tum, hw_8g_tum, bench_hw
    ),
    size = 2.52, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(xlim = c(-1.86, 2.78), ylim = c(-0.66, 0.86)) +
  labs(
    x = sprintf("Host Hepatic Sinusoidal Injury (Hedges' g, GSE32384 N = %d)", n_host),
    y = sprintf("1st-Line Tumor Response Log aOR per SD (GSE104645 N = %d)", n_tum)
  ) +
  theme_panel_card(base_size = 8.8, legend_pos = "bottom") +
  guides(colour = guide_legend(nrow = 2))
p3b <- style_sci_panel(
  p3b_raw, "B", "Host Sinusoidal vs Tumor Quadrant",
  subtitle_text = sprintf("%d responders vs %d non-responders across 25 pre-specified features", n_resp, n_nonresp)
)

# Panel 3C (Bottom-Left Wide 1.22x): Multi-Scope Tumor Objective-Response Effect Dot-Heatmap
tumor_all <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/Tumor_ORR_forest_plot_data.tsv"), show_col_types = FALSE)

sc_1 <- sprintf("All 1st-Line (N=%d)", n_tum)
sc_2 <- sprintf("Regimen-Adj (N=%d)", n_tum)
sc_3 <- sprintf("2-Regimen FOLFOX (N=%d)", n_folfox97)
sc_4 <- sprintf("FOLFOX Alone (n=%d)", n_f54)
sc_5 <- sprintf("FOLFOX + Bev (n=%d)", n_fb43)

feat_keep_3c <- c(
  "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
  "CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1"
)
feat_disp_3c <- c(
  "SOS_Capillarization_8G" = "8-Gene Score",
  "SOS_Capillarization_7G_NoFLT1" = "7-Gene No FLT1",
  "LSEC_Fenestration_5G" = "5-Gene LSEC",
  "CD34" = "CD34", "VWF" = "VWF", "PECAM1" = "PECAM1", "PLVAP" = "PLVAP",
  "TIE1" = "TIE1", "ESM1" = "ESM1", "FLT1" = "FLT1", "THBS1" = "THBS1"
)

f3c_df <- bind_rows(
  tumor_all %>% filter(scope == "any_first_line_oxaliplatin", model_role == "adjusted_projection", feature %in% feat_keep_3c) %>% mutate(col_lbl = sc_1),
  tumor_all %>% filter(scope == "any_first_line_oxaliplatin", model_role == "original_regimen_covariate_sensitivity", feature %in% feat_keep_3c) %>% mutate(col_lbl = sc_2),
  tumor_all %>% filter(scope == "strict_FOLFOX_pair", model_role == "adjusted_projection", feature %in% feat_keep_3c) %>% mutate(col_lbl = sc_3),
  tumor_all %>% filter(scope == "FOLFOX", model_role == "adjusted_projection", feature %in% feat_keep_3c) %>% mutate(col_lbl = sc_4),
  tumor_all %>% filter(scope == "FOLFOX+Bev", model_role == "adjusted_projection", feature %in% feat_keep_3c) %>% mutate(col_lbl = sc_5)
) %>%
  mutate(
    col_lbl = factor(col_lbl, levels = c(sc_1, sc_2, sc_3, sc_4, sc_5)),
    feat_lbl = factor(unname(feat_disp_3c[feature]), levels = rev(unname(feat_disp_3c[feat_keep_3c])))
  )

p3c_base <- plot_effect_dot_heatmap(
  df = f3c_df,
  row_col = "feat_lbl",
  col_col = "col_lbl",
  effect_col = "log_or",
  p_col = "p_two_sided",
  effect_lim = 1.00,
  effect_name = "Log aOR"
) +
  theme(
    axis.text.y = element_text(face = "bold", size = 8.0, colour = pal$dark),
    axis.text.x = element_text(angle = 18, hjust = 1, face = "bold", size = 7.9, colour = pal$dark)
  )
p3c <- style_sci_panel(
  p3c_base, "C", "Multi-Scope Tumor Response Matrix",
  subtitle_text = "Log aOR per SD across primary & FOLFOX models (* nominal P < 0.05; no BH FDR < 0.05)"
)

# Panel 3D (Bottom-Right): Non-Randomized Two-Regimen FOLFOX Subset & Interaction Summary
folfox_reg <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FOLFOX_regimen_plot_data.tsv"), show_col_types = FALSE)
int_row <- tumor_all %>%
  filter(scope == "strict_FOLFOX_pair", model_role == "score_by_bev_interaction", feature == "SOS_Capillarization_8G")

bt1 <- binom.test(folfox_reg$responses_FOLFOX[1], folfox_reg$n_FOLFOX[1])
bt2 <- binom.test(folfox_reg$responses_FOLFOX_Bev[1], folfox_reg$n_FOLFOX_Bev[1])
lbl_f1 <- sprintf("FOLFOX alone\n(%d/%d)", folfox_reg$responses_FOLFOX[1], folfox_reg$n_FOLFOX[1])
lbl_f2 <- sprintf("FOLFOX + Bevacizumab\n(%d/%d)", folfox_reg$responses_FOLFOX_Bev[1], folfox_reg$n_FOLFOX_Bev[1])

reg_df <- tibble(
  regimen = factor(c(lbl_f1, lbl_f2), levels = c(lbl_f1, lbl_f2)),
  prop = 100 * c(folfox_reg$response_fraction_FOLFOX[1], folfox_reg$response_fraction_FOLFOX_Bev[1]),
  lo   = 100 * c(bt1$conf.int[1], bt2$conf.int[1]),
  hi   = 100 * c(bt1$conf.int[2], bt2$conf.int[2])
)

p3d_raw <- ggplot(reg_df, aes(x = regimen, y = prop, colour = regimen)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.90, linewidth = 0.95) +
  geom_text(aes(label = sprintf("%.1f%%", prop)), nudge_x = 0.22, size = 3.0, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(pal$neutral, pal$protect), guide = "none") +
  scale_y_continuous(limits = c(0, 96), breaks = seq(0, 80, by = 20)) +
  annotate(
    "text", x = 1.5, y = 94, hjust = 0.5, vjust = 1,
    label = sprintf(
      "Bevacizumab aOR=%.2f (%.2f–%.2f, %s; N=%d)\n8-Gene × Bev interaction OR=%.2f (%.2f–%.2f, %s)",
      folfox_reg$or[1], folfox_reg$or_ci95_low[1], folfox_reg$or_ci95_high[1], fmt_p(folfox_reg$p_two_sided[1]), folfox_reg$n_total[1],
      int_row$or[1], int_row$or_ci95_low[1], int_row$or_ci95_high[1], fmt_p(int_row$p_two_sided[1])
    ),
    size = 2.48, fontface = "italic", colour = pal$dark
  ) +
  labs(x = NULL, y = "Objective Response Rate (%)") +
  theme_panel_card(base_size = 8.7, legend_pos = "none")
p3d <- style_sci_panel(p3d_raw, "D", "Two-Regimen FOLFOX Response", subtitle_text = "Exact Clopper-Pearson 95% bounds & regimen interaction")

fig3 <- assemble_sci_bento(list(p3a, p3b, p3c, p3d), preset = "asymmetric_quad_4")

ggsave(file.path(out_dir, "Figure_3.pdf"), fig3, width = 16.0, height = 10.6, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_3.png"), fig3, width = 16.0, height = 10.6, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_3 (.pdf & .png)")
