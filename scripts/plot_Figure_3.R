#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_3.R (FIG v3.1 Native Laser-Aligned Asymmetric Composite)
# Host Liver Injury vs First-Line Oxaliplatin Tumor Objective Response (GSE104645)
# 100% dynamic lookup; uncropped MKI67 CI; diverging benchmark bar (0 lollipops)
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

build_single_zebra_forest <- function(df, xlab_txt, null_val = 1.0, xlims = NULL, xbreaks = waiver(), tag_lbl = NULL, title_txt = NULL, sub_txt = NULL) {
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
    geom_linerange(aes(xmin = low, xmax = high, colour = sig_flag), linewidth = 0.68) +
    geom_point(aes(x = est, colour = sig_flag), size = 2.45, shape = 18) +
    scale_colour_manual(values = c("Sig" = "#B91C1C", "NS" = "#334155")) +
    scale_x_log10(limits = xlims, breaks = xbreaks, labels = label_number(accuracy = 0.01, drop0trailing = TRUE), expand = c(0, 0)) +
    scale_y_continuous(
      breaks = df$row_idx,
      labels = df$disp_lbl,
      sec.axis = sec_axis(~., breaks = df$row_idx, labels = df$right_col),
      expand = expansion(add = c(0.55, 0.55))
    ) +
    labs(x = xlab_txt, y = NULL) +
    theme_panel_card(base_size = 8.7, legend_pos = "none") +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y.left = element_text(hjust = 1, face = "bold", size = 7.9, colour = pal$dark),
      axis.text.y.right = element_text(hjust = 0, size = 7.5, colour = "#1E293B"),
      panel.grid.major.y = element_blank()
    )
  style_sci_panel(p, tag_lbl, title_txt, subtitle_text = sub_txt)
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

# Hero Panel 3A: 25-Feature Host vs Tumor Quadrant Map (uncropped MKI67 upper CI 0.7305!)
cap_genes_df <- quad_all %>% filter(mod_cat == "Capillarization Gene")
p3a_raw <- ggplot(quad_all, aes(x = hedges_g, y = log_or, colour = mod_cat)) +
  annotate("rect", xmin = 0, xmax = 2.85, ymin = -0.68, ymax = 0, fill = alpha("#E0F2FE", 0.40)) +
  geom_mark_hull(
    data = cap_genes_df,
    aes(x = hedges_g, y = log_or, group = mod_cat),
    inherit.aes = FALSE, fill = pal$protect, colour = pal$protect,
    alpha = 0.10, linewidth = 0.38, concavity = 5, expand = unit(2.0, "mm"), radius = unit(2.0, "mm")
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.45) +
  geom_linerange(aes(xmin = hedges_g_ci95_low, xmax = hedges_g_ci95_high), alpha = 0.28, linewidth = 0.45) +
  geom_linerange(aes(ymin = log_ci95_low, ymax = log_ci95_high), alpha = 0.28, linewidth = 0.45) +
  geom_point(aes(size = grepl("Composite", mod_cat)), alpha = 0.92) +
  ggrepel::geom_label_repel(
    data = filter(quad_all, !is.na(lbl_show)),
    aes(label = lbl_show), size = 2.50, fontface = "bold",
    fill = alpha("white", 0.92), linewidth = 0.16, box.padding = 0.28, max.overlaps = Inf, seed = 42, show.legend = FALSE
  ) +
  scale_size_manual(values = c("FALSE" = 2.2, "TRUE" = 3.6), guide = "none") +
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
      "8-Gene Score (N=%d): aOR=%.2f (%.2f–%.2f, %s)\nLog OR 95%% CI half-width = %.3f (> %.2f)",
      n_tum, or_8g_tum, lo_8g_tum, hi_8g_tum, fmt_p(p_8g_tum), hw_8g_tum, bench_hw
    ),
    size = 2.55, fontface = "italic", colour = pal$dark
  ) +
  coord_cartesian(xlim = c(-1.86, 2.78), ylim = c(-0.66, 0.86)) +
  labs(
    x = sprintf("Host Hepatic Sinusoidal Injury (Hedges' g, GSE32384 N = %d)", n_host),
    y = sprintf("1st-Line Tumor Response Log aOR per SD (GSE104645 N = %d)", n_tum)
  ) +
  theme_panel_card(base_size = 8.8, legend_pos = "bottom") +
  guides(colour = guide_legend(nrow = 2))
p3a <- style_sci_panel(
  p3a_raw, "A", "Host Sinusoidal vs Tumor Quadrant",
  subtitle_text = sprintf("%d responders vs %d non-responders across 25 pre-specified features", n_resp, n_nonresp)
)

# Panel 3B: Diverging Precision Margin Bar Around 0.40 Benchmark (zero lollipop sticks)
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
zebra_3b <- prec_df[prec_df$row_idx %% 2L == 0L, , drop = FALSE]
prec_cols <- setNames(c(pal$lsec, pal$amber), c(lbl_prec_ok, lbl_prec_hi))

p3b_raw <- ggplot(prec_df, aes(y = row_idx)) +
  geom_rect(
    data = zebra_3b,
    aes(ymin = row_idx - 0.45, ymax = row_idx + 0.45, xmin = 0.365, xmax = 0.432),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  geom_rect(
    aes(xmin = x_min_bar, xmax = x_max_bar, ymin = row_idx - 0.28, ymax = row_idx + 0.28, fill = prec_flag),
    alpha = 0.72
  ) +
  geom_vline(xintercept = bench_hw, linetype = "dashed", colour = pal$injury, linewidth = 0.55) +
  geom_point(aes(x = log_ci95_halfwidth, colour = prec_flag), size = 2.35) +
  geom_text(
    aes(
      x = ifelse(log_ci95_halfwidth <= bench_hw, log_ci95_halfwidth - 0.0022, log_ci95_halfwidth + 0.0022),
      hjust = ifelse(log_ci95_halfwidth <= bench_hw, 1, 0),
      label = sprintf("%.3f", log_ci95_halfwidth)
    ),
    size = 2.38, fontface = "bold", colour = pal$dark, show.legend = FALSE
  ) +
  scale_fill_manual(values = prec_cols, name = NULL) +
  scale_colour_manual(values = prec_cols, name = NULL) +
  scale_x_continuous(limits = c(0.365, 0.432), breaks = c(0.37, 0.39, 0.40, 0.42), expand = c(0, 0)) +
  scale_y_continuous(breaks = prec_df$row_idx, labels = prec_df$feat_lbl, expand = expansion(add = c(0.55, 0.55))) +
  labs(x = sprintf("Natural-Log OR 95%% CI Half-Width (N = %d)", n_tum), y = NULL) +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 8.0), panel.grid.major.y = element_blank())
p3b <- style_sci_panel(p3b_raw, "B", "Interval Precision Benchmark", subtitle_text = sprintf("Divergence from %.2f half-width benchmark", bench_hw))

# Panel 3C: Zebra Table-Forest of Primary Adjusted Tumor Response (N=113)
tumor_all <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/Tumor_ORR_forest_plot_data.tsv"), show_col_types = FALSE)

f3c_df <- tumor_all %>%
  filter(
    scope == "any_first_line_oxaliplatin", model_role == "adjusted_projection",
    feature %in% c(
      "SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1", "LSEC_Fenestration_5G",
      "CD34", "VWF", "PECAM1", "PLVAP", "TIE1", "ESM1", "FLT1", "THBS1"
    )
  ) %>%
  mutate(
    disp_lbl = recode(
      feature,
      "SOS_Capillarization_8G" = "8-Gene Score",
      "SOS_Capillarization_7G_NoFLT1" = "7-Gene No FLT1",
      "LSEC_Fenestration_5G" = "5-Gene LSEC"
    ),
    est = or, low = or_ci95_low, high = or_ci95_high,
    p_txt = fmt_p(p_two_sided)
  )
ord_3c <- c("8-Gene Score", "7-Gene No FLT1", "5-Gene LSEC", "CD34", "VWF", "THBS1", "ESM1", "FLT1", "TIE1", "PECAM1", "PLVAP")
f3c_df <- f3c_df %>% slice(match(ord_3c, disp_lbl))
p3c <- build_single_zebra_forest(
  f3c_df, xlab_txt = sprintf("Adjusted OR per SD (N = %d)", n_tum), null_val = 1.0,
  xlims = c(0.50, 1.70), xbreaks = c(0.6, 0.8, 1.0, 1.3, 1.6),
  tag_lbl = "C", title_txt = "Primary Tumor Response Forest",
  sub_txt = "Adjusted for sex, primary site, and bevacizumab"
)

# Panel 3D: Regimen & Subgroup Sensitivity Table-Forest (Two-regimen FOLFOX fixing P1-08!)
f3d_df <- bind_rows(
  tumor_all %>%
    filter(scope == "any_first_line_oxaliplatin", model_role == "original_regimen_covariate_sensitivity", feature %in% c("SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1")) %>%
    mutate(disp_lbl = if_else(feature == "SOS_Capillarization_8G", sprintf("8-Gene: Regimen-Adj (N=%d)", n_tum), sprintf("7-Gene: Regimen-Adj (N=%d)", n_tum))),
  tumor_all %>%
    filter(scope == "strict_FOLFOX_pair", model_role == "adjusted_projection", feature == "SOS_Capillarization_8G") %>%
    mutate(disp_lbl = sprintf("8-Gene: Two-regimen FOLFOX (N=%d)", n_folfox97)),
  tumor_all %>%
    filter(scope == "FOLFOX", model_role == "adjusted_projection", feature == "SOS_Capillarization_8G") %>%
    mutate(disp_lbl = sprintf("8-Gene: FOLFOX Alone (n=%d)", n_f54)),
  tumor_all %>%
    filter(scope == "FOLFOX+Bev", model_role == "adjusted_projection", feature == "SOS_Capillarization_8G") %>%
    mutate(disp_lbl = sprintf("8-Gene: FOLFOX+Bev (n=%d)", n_fb43)),
  tumor_all %>%
    filter(scope == "strict_FOLFOX_pair", model_role == "score_by_bev_interaction", feature %in% c("SOS_Capillarization_8G", "SOS_Capillarization_7G_NoFLT1")) %>%
    mutate(disp_lbl = if_else(feature == "SOS_Capillarization_8G", sprintf("8-Gene × Bev Int. (N=%d)", n_folfox97), sprintf("7-Gene × Bev Int. (N=%d)", n_folfox97)))
) %>%
  mutate(est = or, low = or_ci95_low, high = or_ci95_high, p_txt = fmt_p(p_two_sided))

p3d <- build_single_zebra_forest(
  f3d_df, xlab_txt = "Sensitivity OR (95% CI)", null_val = 1.0,
  xlims = c(0.27, 2.20), xbreaks = c(0.3, 0.5, 1.0, 1.5, 2.0),
  tag_lbl = "D", title_txt = "Regimen & Subgroup Sensitivity",
  sub_txt = "Full regimen indicators and two-regimen FOLFOX subset"
)

# Panel 3E: Non-Randomized Two-Regimen FOLFOX Subset (0-96% axis)
folfox_reg <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FOLFOX_regimen_plot_data.tsv"), show_col_types = FALSE)
bt1 <- binom.test(folfox_reg$responses_FOLFOX[1], folfox_reg$n_FOLFOX[1])
bt2 <- binom.test(folfox_reg$responses_FOLFOX_Bev[1], folfox_reg$n_FOLFOX_Bev[1])
lbl_f1 <- sprintf("FOLFOX alone\n(%d/%d)", folfox_reg$responses_FOLFOX[1], folfox_reg$n_FOLFOX[1])
lbl_f2 <- sprintf("FOLFOX + Bev\n(%d/%d)", folfox_reg$responses_FOLFOX_Bev[1], folfox_reg$n_FOLFOX_Bev[1])

reg_df <- tibble(
  regimen = factor(c(lbl_f1, lbl_f2), levels = c(lbl_f1, lbl_f2)),
  prop = 100 * c(folfox_reg$response_fraction_FOLFOX[1], folfox_reg$response_fraction_FOLFOX_Bev[1]),
  lo   = 100 * c(bt1$conf.int[1], bt2$conf.int[1]),
  hi   = 100 * c(bt1$conf.int[2], bt2$conf.int[2])
)

p3e_raw <- ggplot(reg_df, aes(x = regimen, y = prop, colour = regimen)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.85, linewidth = 0.90) +
  geom_text(aes(label = sprintf("%.1f%%", prop)), nudge_x = 0.25, size = 2.85, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(pal$neutral, pal$protect), guide = "none") +
  scale_y_continuous(limits = c(0, 96), breaks = seq(0, 80, by = 20)) +
  annotate(
    "text", x = 1.5, y = 93, hjust = 0.5, vjust = 1,
    label = sprintf("Adjusted aOR=%.2f (%.2f–%.2f)\n%s (N=%d)", folfox_reg$or[1], folfox_reg$or_ci95_low[1], folfox_reg$or_ci95_high[1], fmt_p(folfox_reg$p_two_sided[1]), folfox_reg$n_total[1]),
    size = 2.48, fontface = "italic", colour = pal$dark
  ) +
  labs(x = NULL, y = "Objective Response Rate (%)") +
  theme_panel_card(base_size = 8.6, legend_pos = "none")
p3e <- style_sci_panel(p3e_raw, "E", "Two-Regimen FOLFOX Response", subtitle_text = "Exact Clopper-Pearson 95% bounds")

top_f3 <- (p3a | p3b) + plot_layout(widths = c(1.86, 1.02))
bot_f3 <- (p3c | p3d | p3e) + plot_layout(widths = c(1.16, 1.22, 0.80))
fig3 <- (top_f3 / bot_f3) + plot_layout(heights = c(1.10, 1.05))

ggsave(file.path(out_dir, "Figure_3.pdf"), fig3, width = 16.2, height = 10.0, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_3.png"), fig3, width = 16.2, height = 10.0, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_3 (.pdf & .png)")
