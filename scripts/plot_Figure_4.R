#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_4.R (FIG v3.1 Native Laser-Aligned Asymmetric Composite)
# Cross-Registry Pharmacovigilance Diagnostics in FAERS & JADER
# 100% dynamic lookup; JADER 2018+ margins withheld per complementary mask; 0 lollipops
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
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

build_single_zebra_forest <- function(df, xlab_txt, null_val = 1.0, xlims = NULL, xbreaks = waiver()) {
  df <- df[seq_len(nrow(df)), , drop = FALSE]
  df$row_idx <- rev(seq_len(nrow(df)))
  df$sig_flag <- ifelse((df$low > null_val) | (df$high < null_val), "Sig", "NS")
  df$right_col <- paste0(sprintf("%.2f (%.2f–%.2f)", df$est, df$low, df$high), "  ", df$p_txt)
  zebra_df <- df[df$row_idx %% 2L == 0L, , drop = FALSE]
  zebra_df$x_lo <- xlims[1]
  zebra_df$x_hi <- xlims[2]

  ggplot(df, aes(y = row_idx)) +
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
    theme_panel_card(base_size = 8.6, legend_pos = "none") +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y.left = element_text(hjust = 1, face = "bold", size = 7.9, colour = pal$dark),
      axis.text.y.right = element_text(hjust = 0, size = 7.5, colour = "#1E293B"),
      panel.grid.major.y = element_blank()
    )
}

build_dual_zebra_forest <- function(df, xlab_txt, xlims, xbreaks, tag_lbl, title_txt, sub_txt = NULL) {
  lvls <- unique(as.character(df$row_label))
  map_y <- setNames(rev(seq_along(lvls)), lvls)
  df$y_num <- unname(map_y[as.character(df$row_label)])
  df$y_dodged <- df$y_num + ifelse(df$est_label == "Firth aOR", 0.16, -0.16)

  row_meta <- df %>%
    group_by(row_label, y_num) %>%
    summarise(right_txt = dplyr::first(right_txt), .groups = "drop") %>%
    arrange(desc(y_num))
  zebra_rows <- row_meta %>%
    filter(y_num %% 2L == 0L) %>%
    mutate(x_lo = xlims[1], x_hi = xlims[2])

  p <- ggplot(df, aes(y = y_dodged)) +
    geom_rect(
      data = zebra_rows,
      aes(ymin = y_num - 0.46, ymax = y_num + 0.46, xmin = x_lo, xmax = x_hi),
      inherit.aes = FALSE, fill = "#E2E8F0"
    ) +
    geom_vline(xintercept = 1.0, linetype = "dashed", colour = pal$ref, linewidth = 0.50) +
    geom_linerange(aes(xmin = or_ci95_low, xmax = or_ci95_high, colour = est_label), linewidth = 0.65) +
    geom_point(aes(x = or, colour = est_label, shape = est_label), size = 2.15) +
    scale_x_log10(limits = xlims, breaks = xbreaks, labels = label_number(accuracy = 0.01, drop0trailing = TRUE), expand = c(0, 0)) +
    scale_y_continuous(
      breaks = row_meta$y_num,
      labels = row_meta$row_label,
      sec.axis = sec_axis(~., breaks = row_meta$y_num, labels = row_meta$right_txt),
      expand = expansion(add = c(0.55, 0.55))
    ) +
    scale_colour_manual(values = c("Firth aOR" = pal$protect, "IPTW OR" = pal$purple), name = NULL) +
    scale_shape_manual(values = c("Firth aOR" = 16, "IPTW OR" = 17), name = NULL) +
    labs(x = xlab_txt, y = NULL) +
    theme_panel_card(base_size = 8.8, legend_pos = "bottom") +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y.left = element_text(hjust = 1, face = "bold", size = 7.9, colour = pal$dark),
      axis.text.y.right = element_text(hjust = 0, size = 7.5, colour = "#1E293B"),
      panel.grid.major.y = element_blank()
    )
  style_sci_panel(p, tag_lbl, title_txt, subtitle_text = sub_txt)
}

# Dynamic denominators and published event margins from TRUTH_CARD.tsv
n_faers      <- as.integer(tc_num("S1-021", "N"))
n_faers_us   <- as.integer(tc_num("S1-022", "N"))
n_faers_comp <- as.integer(tc_num("S1-023", "N"))
n_jader      <- as.integer(tc_num("S1-032", "N"))
n_jader_comp <- as.integer(tc_num("S1-033", "N"))

ev_f_sos   <- as.integer(tc_num("S8-002", "events"))
ev_f_vasc  <- as.integer(tc_num("S8-006", "events"))
ev_f_ph    <- as.integer(tc_num("S8-010", "events"))
ev_f_dili  <- as.integer(tc_num("S8-014", "events"))
ev_fc_sos  <- as.integer(tc_num("S8-130", "events"))
ev_fu_sos  <- as.integer(tc_num("S8-066", "events"))
ev_fu_vasc <- as.integer(tc_num("S8-070", "events"))
ev_fu_ph   <- as.integer(tc_num("S8-074", "events"))
ev_j_sos   <- as.integer(tc_num("S9-018", "events"))
ev_j_ph    <- as.integer(tc_num("S9-026", "events"))

asmd_cut <- 0.10
faers_bal <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_balance_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(scope == "FAERS_nonJP") %>%
  mutate(cohort = "FAERS")
jader_bal <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/JADER_balance_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(scope == "JADER_202610", drug != "UDCA") %>%
  mutate(cohort = "JADER")
n_ind_main <- as.integer(faers_bal$PS_covariate_columns_n[1])

bal_df <- bind_rows(faers_bal, jader_bal) %>%
  mutate(
    drug_label = recode(
      drug,
      "bevacizumab" = "Bevacizumab",
      "ACEi_ARB" = "ACEi / ARB",
      "statins" = "Statins",
      "antiplatelets" = "Antiplatelets"
    ),
    row_lbl = paste0(drug_label, " (", cohort, ")"),
    balanced = postweight_max_ASMD < asmd_cut
  ) %>%
  arrange(balanced, preweight_max_ASMD) %>%
  mutate(row_idx = seq_len(n()))

lbl_bal_ok <- sprintf("Post-IPTW (< %.2f)", asmd_cut)
lbl_bal_hi <- sprintf("Post-IPTW (≥ %.2f)", asmd_cut)
bal_pts <- bind_rows(
  bal_df %>% transmute(row_idx, asmd = preweight_max_ASMD, state = "Unweighted"),
  bal_df %>% transmute(row_idx, asmd = postweight_max_ASMD, state = if_else(balanced, lbl_bal_ok, lbl_bal_hi))
) %>%
  mutate(state = factor(state, levels = c("Unweighted", lbl_bal_ok, lbl_bal_hi)))

zebra_4a <- bal_df[bal_df$row_idx %% 2L == 0L, , drop = FALSE]
cols_4a <- setNames(c(pal$neutral, pal$lsec, pal$injury), c("Unweighted", lbl_bal_ok, lbl_bal_hi))
shps_4a <- setNames(c(21, 16, 17), c("Unweighted", lbl_bal_ok, lbl_bal_hi))
fills_4a <- setNames(c("#FFFFFF", pal$lsec, pal$injury), c("Unweighted", lbl_bal_ok, lbl_bal_hi))

# Panel 4A: Directional Covariate Balance Shift Dumbbell
p4a_raw <- ggplot(bal_df, aes(y = row_idx)) +
  geom_rect(
    data = zebra_4a,
    aes(ymin = row_idx - 0.44, ymax = row_idx + 0.44, xmin = 0, xmax = 1.45),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  annotate("rect", xmin = 0, xmax = asmd_cut, ymin = 0.4, ymax = 8.6, fill = alpha("#CCFBF1", 0.48)) +
  geom_vline(xintercept = asmd_cut, linetype = "dashed", colour = pal$injury, linewidth = 0.55) +
  geom_segment(
    aes(x = preweight_max_ASMD, xend = postweight_max_ASMD, y = row_idx, yend = row_idx),
    colour = "#475569", linewidth = 0.72,
    arrow = arrow(length = unit(1.7, "mm"), type = "open")
  ) +
  geom_point(data = bal_pts, aes(x = asmd, y = row_idx, colour = state, fill = state, shape = state), size = 2.65, stroke = 0.85) +
  scale_colour_manual(values = cols_4a, name = NULL) +
  scale_fill_manual(values = fills_4a, name = NULL) +
  scale_shape_manual(values = shps_4a, name = NULL) +
  scale_x_continuous(limits = c(0, 1.45), breaks = c(0, 0.1, 0.5, 1.0, 1.4), expand = c(0, 0)) +
  scale_y_continuous(breaks = bal_df$row_idx, labels = bal_df$row_lbl, expand = expansion(add = c(0.55, 0.55))) +
  annotate("text", x = asmd_cut + 0.03, y = 6.45, hjust = 0, label = sprintf("%.2f cutoff", asmd_cut), size = 2.45, colour = pal$injury, fontface = "italic") +
  labs(x = sprintf("Maximum ASMD Across %d Design Indicators", n_ind_main), y = NULL) +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 7.9), panel.grid.major.y = element_blank()) +
  guides(colour = guide_legend(nrow = 2), fill = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
p4a <- style_sci_panel(
  p4a_raw, "A", "Covariate Balance Shift (ASMD)",
  subtitle_text = sprintf("Primary FAERS (N = %s) and JADER (N = %s)", format(n_faers, big.mark = ","), format(n_jader, big.mark = ","))
)

# Panel 4B: Horizontal Log-Scale Exposed Kish ESS Bar (zero lollipop sticks)
ess_df <- bal_df %>%
  mutate(
    ess_grp = if_else(balanced, "Balanced Bevacizumab", "Sparse Active Comparator"),
    ess_floor = 100
  )
p4b_raw <- ggplot(ess_df, aes(y = row_idx)) +
  geom_rect(
    data = zebra_4a,
    aes(ymin = row_idx - 0.44, ymax = row_idx + 0.44, xmin = 100, xmax = 125000),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  geom_rect(
    aes(xmin = ess_floor, xmax = ESS_exposed, ymin = row_idx - 0.28, ymax = row_idx + 0.28, fill = ess_grp),
    alpha = 0.78
  ) +
  geom_point(aes(x = ESS_exposed, colour = ess_grp), size = 2.2) +
  geom_text(
    aes(
      x = ESS_exposed * 1.12,
      label = ifelse(
        cohort == "FAERS" | drug == "bevacizumab",
        sprintf("ESS=%.0f (wt %.2f–%.2f)", ESS_exposed, IPTW_truncation_lower, IPTW_truncation_upper),
        sprintf("ESS=%.0f", ESS_exposed)
      )
    ),
    hjust = 0, size = 2.32, fontface = "bold", colour = pal$dark, show.legend = FALSE
  ) +
  scale_x_log10(limits = c(100, 125000), breaks = c(200, 1000, 5000, 25000), labels = comma, expand = c(0, 0)) +
  scale_y_continuous(breaks = ess_df$row_idx, labels = ess_df$row_lbl, expand = expansion(add = c(0.55, 0.55))) +
  scale_fill_manual(values = c("Balanced Bevacizumab" = pal$lsec, "Sparse Active Comparator" = pal$amber), name = NULL) +
  scale_colour_manual(values = c("Balanced Bevacizumab" = pal$lsec, "Sparse Active Comparator" = pal$amber), guide = "none") +
  labs(x = "Stabilized Kish Exposed ESS (Log Scale)", y = NULL) +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 7.9), panel.grid.major.y = element_blank())
p4b <- style_sci_panel(p4b_raw, "B", "Exposed Sample Size & Weights", subtitle_text = "Kish effective exposed reports and stabilized IPTW bounds")

# Panel 4C: Sparse-Comparator Opposite-Sign Divergence (100% dynamic ESS lookup)
ess_map <- setNames(faers_bal$ESS_exposed, faers_bal$drug)
lbl_c_bev  <- sprintf("Bevacizumab\n(ESS=%s)", format(round(ess_map[["bevacizumab"]]), big.mark = ","))
lbl_c_acei <- sprintf("ACEi / ARB\n(ESS=%s)", format(round(ess_map[["ACEi_ARB"]]), big.mark = ","))
lbl_c_stat <- sprintf("Statins\n(ESS=%s)", format(round(ess_map[["statins"]]), big.mark = ","))

faers_raw <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_report_OR_plot_data.tsv"), show_col_types = FALSE)
sign_flip_df <- faers_raw %>%
  filter(
    scope == "FAERS_nonJP",
    endpoint == "SOS_VOD",
    (drug == "bevacizumab" & estimator %in% c("aOR", "IPTW_OR", "ROR")) |
      (drug == "statins" & estimator %in% c("aOR", "IPTW_OR", "ROR")) |
      (drug == "ACEi_ARB" & estimator %in% c("aOR", "IPTW_OR"))
  ) %>%
  mutate(
    drug_grp = factor(
      case_when(
        drug == "bevacizumab" ~ lbl_c_bev,
        drug == "ACEi_ARB" ~ lbl_c_acei,
        TRUE ~ lbl_c_stat
      ),
      levels = c(lbl_c_stat, lbl_c_acei, lbl_c_bev)
    ),
    est_type = factor(
      recode(estimator, "aOR" = "Firth aOR", "IPTW_OR" = "Stabilized IPTW OR", "ROR" = "Crude ROR"),
      levels = c("Firth aOR", "Stabilized IPTW OR", "Crude ROR")
    )
  )

p4c_raw <- ggplot(sign_flip_df, aes(x = or, y = drug_grp, colour = est_type, shape = est_type)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = pal$ref, linewidth = 0.55) +
  geom_linerange(aes(xmin = or_ci95_low, xmax = or_ci95_high), position = position_dodge(width = 0.58), linewidth = 0.72) +
  geom_point(position = position_dodge(width = 0.58), size = 2.45) +
  scale_x_log10(limits = c(0.14, 8.5), breaks = c(0.25, 0.5, 1.0, 2.0, 4.0, 8.0)) +
  scale_colour_manual(values = c("Firth aOR" = pal$protect, "Stabilized IPTW OR" = pal$purple, "Crude ROR" = pal$injury), name = NULL) +
  scale_shape_manual(values = c("Firth aOR" = 16, "Stabilized IPTW OR" = 17, "Crude ROR" = 15), name = NULL) +
  labs(x = "FAERS Non-JP SOS/VOD Odds Ratio (Log Scale)", y = NULL) +
  theme_panel_card(base_size = 8.6, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 7.9)) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))
p4c <- style_sci_panel(p4c_raw, "C", "Sparse-Comparator Sign Flip", subtitle_text = "Firth vs IPTW concordance requires adequate exposed ESS")

# Hero Panel 4D: FAERS Multi-Scope Dual-Estimator Zebra Table-Forest (dynamic event margins)
r4d_1 <- sprintf("Non-JP: SOS/VOD (%d)", ev_f_sos)
r4d_2 <- sprintf("Non-JP: Vascular Composite (%d)", ev_f_vasc)
r4d_3 <- sprintf("Non-JP: Portal HTN (%d)", ev_f_ph)
r4d_4 <- sprintf("Non-JP: General DILI (%d)", ev_f_dili)
r4d_5 <- sprintf("Complete Age/Sex: SOS/VOD (%d)", ev_fc_sos)
r4d_6 <- "Complete Age/Sex: General DILI"
r4d_7 <- sprintf("US Subset: SOS/VOD (%d)", ev_fu_sos)
r4d_8 <- sprintf("US Subset: Vascular Comp. (%d)", ev_fu_vasc)
r4d_9 <- sprintf("US Subset: Portal HTN (%d)", ev_fu_ph)

faers_bev <- faers_raw %>%
  filter(
    drug == "bevacizumab", estimate_status == "ESTIMATED", estimator %in% c("aOR", "IPTW_OR"),
    (scope == "FAERS_nonJP" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all", "generic_DILI_separate")) |
      (scope == "FAERS_nonJP_complete_age_sex" & endpoint %in% c("SOS_VOD", "generic_DILI_separate")) |
      (scope == "FAERS_US" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all"))
  ) %>%
  mutate(
    row_label = case_when(
      scope == "FAERS_nonJP" & endpoint == "SOS_VOD" ~ r4d_1,
      scope == "FAERS_nonJP" & endpoint == "specific_SOS_or_vascular_PT_union" ~ r4d_2,
      scope == "FAERS_nonJP" & endpoint == "portal_hypertension_all" ~ r4d_3,
      scope == "FAERS_nonJP" & endpoint == "generic_DILI_separate" ~ r4d_4,
      scope == "FAERS_nonJP_complete_age_sex" & endpoint == "SOS_VOD" ~ r4d_5,
      scope == "FAERS_nonJP_complete_age_sex" & endpoint == "generic_DILI_separate" ~ r4d_6,
      scope == "FAERS_US" & endpoint == "SOS_VOD" ~ r4d_7,
      scope == "FAERS_US" & endpoint == "specific_SOS_or_vascular_PT_union" ~ r4d_8,
      scope == "FAERS_US" & endpoint == "portal_hypertension_all" ~ r4d_9
    ),
    est_label = recode(estimator, "aOR" = "Firth aOR", "IPTW_OR" = "IPTW OR")
  )
ord_4d <- c(r4d_1, r4d_2, r4d_3, r4d_4, r4d_5, r4d_6, r4d_7, r4d_8, r4d_9)
aor_4d_txt <- faers_bev %>%
  filter(est_label == "Firth aOR") %>%
  transmute(row_label, right_txt = sprintf("aOR %.2f (%.2f–%.2f) %s", or, or_ci95_low, or_ci95_high, fmt_p(p_two_sided)))
faers_bev <- faers_bev %>%
  left_join(aor_4d_txt, by = "row_label") %>%
  mutate(row_label = factor(row_label, levels = ord_4d)) %>%
  arrange(row_label, est_label)

p4d <- build_dual_zebra_forest(
  faers_bev, xlab_txt = "Bevacizumab OR (Log Scale, 95% CI)",
  xlims = c(0.10, 1.75), xbreaks = c(0.15, 0.3, 0.5, 1.0, 1.5),
  tag_lbl = "D", title_txt = "FAERS Outcome & Subgroup Table",
  sub_txt = sprintf("Non-JP (N = %s), complete age/sex (N = %s), US (N = %s)", format(n_faers, big.mark = ","), format(n_faers_comp, big.mark = ","), format(n_faers_us, big.mark = ","))
)

# Panel 4E: Paired Within-Report Vascular vs General DILI Ratio + Shrinkage IC Callout
faers_spec <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_specificity_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(drug == "bevacizumab", estimate_status == "ESTIMATED", scope == "FAERS_nonJP") %>%
  mutate(
    disp_lbl = recode(
      vascular_endpoint,
      "SOS_VOD" = "SOS/VOD vs DILI",
      "specific_SOS_or_vascular_PT_union" = "Vascular Comp. vs DILI",
      "portal_hypertension_all" = "Portal HTN vs DILI"
    ),
    est = or, low = or_ci95_low, high = or_ci95_high,
    p_txt = fmt_p(p_two_sided)
  )
ord_4e <- c("SOS/VOD vs DILI", "Vascular Comp. vs DILI", "Portal HTN vs DILI")
faers_spec <- faers_spec %>% slice(match(ord_4e, disp_lbl))

ic_f    <- tc_num("S8-005", "IC")
ic_f_lo <- tc_num("S8-005", "IC025")
ic_f_hi <- tc_num("S8-005", "IC975")
ic_j    <- tc_num("S9-021", "IC")
ic_j_lo <- tc_num("S9-021", "IC025")
ic_j_hi <- tc_num("S9-021", "IC975")

p4e_base <- build_single_zebra_forest(
  faers_spec, xlab_txt = "Within-Report IPTW OR Ratio", null_val = 1.0,
  xlims = c(0.32, 1.85), xbreaks = c(0.4, 0.6, 1.0, 1.5)
) +
  coord_cartesian(ylim = c(-0.25, 3.55), clip = "off") +
  annotate(
    "label", x = 0.72, y = -0.12, hjust = 0.5, vjust = 0,
    label = sprintf(
      "Bayesian IC (SOS/VOD):\nFAERS %.2f (%.2f to %.2f)\nJADER %.2f (%.2f to %.2f)",
      ic_f, ic_f_lo, ic_f_hi, ic_j, ic_j_lo, ic_j_hi
    ),
    size = 2.26, fontface = "italic", fill = "#F8FAFC", linewidth = 0, label.padding = unit(0.12, "lines"), colour = pal$dark
  )
p4e <- style_sci_panel(p4e_base, "E", "Paired Vascular vs DILI Ratio", subtitle_text = "Within-report influence-function covariance on FAERS")

# Panel 4F: JADER Supportive Evaluation, Post-2018 Era Shift & PH Divergence (2018+ margins withheld!)
r4f_1 <- sprintf("Full JADER: SOS/VOD (%d)", ev_j_sos)
r4f_2 <- "Full JADER: Vascular Comp."
r4f_3 <- "Complete Age/Sex: SOS/VOD"
r4f_4 <- "Complete Age/Sex: Vasc. Comp."
r4f_5 <- "2018+ Era: SOS/VOD"
r4f_6 <- "2018+ Era: Vascular Comp."
r4f_7 <- sprintf("Full JADER: Portal HTN (%d)", ev_j_ph)
r4f_8 <- "2018+ Era: Portal HTN"

jader_raw <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/JADER_report_OR_plot_data.tsv"), show_col_types = FALSE)
jader_bev <- jader_raw %>%
  filter(
    drug == "bevacizumab", estimate_status == "ESTIMATED", estimator %in% c("aOR", "IPTW_OR"),
    (scope == "JADER_202610" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all")) |
      (scope == "JADER_complete_age_sex" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union")) |
      (scope == "JADER_2018_and_later" & endpoint %in% c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all"))
  ) %>%
  mutate(
    row_label = case_when(
      scope == "JADER_202610" & endpoint == "SOS_VOD" ~ r4f_1,
      scope == "JADER_202610" & endpoint == "specific_SOS_or_vascular_PT_union" ~ r4f_2,
      scope == "JADER_complete_age_sex" & endpoint == "SOS_VOD" ~ r4f_3,
      scope == "JADER_complete_age_sex" & endpoint == "specific_SOS_or_vascular_PT_union" ~ r4f_4,
      scope == "JADER_2018_and_later" & endpoint == "SOS_VOD" ~ r4f_5,
      scope == "JADER_2018_and_later" & endpoint == "specific_SOS_or_vascular_PT_union" ~ r4f_6,
      scope == "JADER_202610" & endpoint == "portal_hypertension_all" ~ r4f_7,
      scope == "JADER_2018_and_later" & endpoint == "portal_hypertension_all" ~ r4f_8
    ),
    est_label = recode(estimator, "aOR" = "Firth aOR", "IPTW_OR" = "IPTW OR")
  )
ord_4f <- c(r4f_1, r4f_2, r4f_3, r4f_4, r4f_5, r4f_6, r4f_7, r4f_8)
aor_4f_txt <- jader_bev %>%
  filter(est_label == "Firth aOR") %>%
  transmute(row_label, right_txt = sprintf("aOR %.2f (%.2f–%.2f) %s", or, or_ci95_low, or_ci95_high, fmt_p(p_two_sided)))
jader_bev <- jader_bev %>%
  left_join(aor_4f_txt, by = "row_label") %>%
  mutate(row_label = factor(row_label, levels = ord_4f)) %>%
  arrange(row_label, est_label)

p4f <- build_dual_zebra_forest(
  jader_bev, xlab_txt = "JADER OR (Log Scale, 95% CI)",
  xlims = c(0.22, 4.0), xbreaks = c(0.3, 0.5, 1.0, 2.0, 3.5),
  tag_lbl = "F", title_txt = "JADER Era Stratification & Divergence",
  sub_txt = sprintf("Full (N = %s), complete age/sex (N = %s), and 2018+ subset", format(n_jader, big.mark = ","), format(n_jader_comp, big.mark = ","))
)

top_f4 <- (p4a | p4b | p4c) + plot_layout(widths = c(1.02, 1.14, 1.08))
bot_f4 <- (p4d | p4e | p4f) + plot_layout(widths = c(1.25, 0.88, 1.22))
fig4 <- (top_f4 / bot_f4) + plot_layout(heights = c(0.96, 1.25))

ggsave(file.path(out_dir, "Figure_4.pdf"), fig4, width = 17.4, height = 11.4, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_4.png"), fig4, width = 17.4, height = 11.4, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_4 (.pdf & .png)")
