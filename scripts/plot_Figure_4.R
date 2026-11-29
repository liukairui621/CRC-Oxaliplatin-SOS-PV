#!/usr/bin/env Rscript
# ==============================================================================
# plot_Figure_4.R (FIG v2.0 / v3.3 Bento 2D-Spanning Composite)
# Cross-Registry Pharmacovigilance Diagnostics in FAERS & JADER
# 100% dynamic lookup; JADER 2018+ margins withheld; 0 forest clones; 1 dumbbell!
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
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

# Dynamic denominators and published event margins from TRUTH_CARD.tsv
n_faers      <- as.integer(tc_num("S1-021", "N"))
n_faers_us   <- as.integer(tc_num("S1-022", "N"))
n_faers_comp <- as.integer(tc_num("S1-023", "N"))
n_jader      <- as.integer(tc_num("S1-032", "N"))
n_jader_comp <- as.integer(tc_num("S1-033", "N"))

ev_f_sos  <- as.integer(tc_num("S8-002", "events"))
ev_f_vasc <- as.integer(tc_num("S8-006", "events"))
ev_f_ph   <- as.integer(tc_num("S8-010", "events"))
ev_f_dili <- as.integer(tc_num("S8-014", "events"))
ev_j_sos  <- as.integer(tc_num("S9-018", "events"))
ev_j_ph   <- as.integer(tc_num("S9-026", "events"))

asmd_cut <- 0.10
faers_bal <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_balance_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(scope == "FAERS_nonJP") %>%
  mutate(cohort = "FAERS")
jader_bal <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/JADER_balance_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(scope == "JADER_202610", drug != "UDCA") %>%
  mutate(
    across(c(common_support_share, ESS_Kish, ESS_exposed, ESS_unexposed), as.numeric),
    cohort = "JADER"
  )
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
  arrange(desc(balanced), preweight_max_ASMD)

# Hero Panel 4A (Top-Left spanning 2 sub-rows in bento_6_spatial): Covariate Balance Shift Dumbbell
# Uses canonical plot_dumbbell_shift (the SINGLE dumbbell panel across the entire manuscript!)
p4a_base <- plot_dumbbell_shift(
  df = bal_df,
  label_col = "row_lbl",
  raw_col = "preweight_max_ASMD",
  adj_col = "postweight_max_ASMD",
  raw_label = "Pre-IPTW Unweighted",
  adj_label = "Post-IPTW Stabilized",
  null_val = asmd_cut,
  xlab = sprintf("Maximum Covariate ASMD Across %d Design Indicators", n_ind_main)
) +
  annotate("rect", xmin = 0, xmax = asmd_cut, ymin = -Inf, ymax = Inf, fill = alpha("#CCFBF1", 0.35)) +
  geom_vline(xintercept = asmd_cut, linetype = "dashed", colour = pal$injury, linewidth = 0.60) +
  annotate(
    "text", x = asmd_cut + 0.03, y = 7.42, hjust = 0,
    label = sprintf("Target ASMD < %.2f\n(Bevacizumab: %.4f & %.4f)", asmd_cut, min(bal_df$postweight_max_ASMD[bal_df$cohort == "FAERS"]), min(bal_df$postweight_max_ASMD[bal_df$cohort == "JADER"])),
    size = 2.50, colour = pal$injury, fontface = "italic"
  ) +
  scale_x_continuous(limits = c(0, 1.48), breaks = c(0, 0.1, 0.5, 1.0, 1.4), expand = c(0, 0)) +
  theme_legend_inside("topright", ncol = 1, text_size = 7.8)

p4a <- style_sci_panel(
  p4a_base, "A", "Covariate Balance Shift (ASMD)",
  subtitle_text = sprintf("Primary FAERS (N = %s) and JADER (N = %s)", format(n_faers, big.mark = ","), format(n_jader, big.mark = ","))
)

# Panel 4B (Top-Right Upper): Horizontal Log-Scale Exposed Kish ESS Bar (zero lollipops/errorbars)
ess_df <- bal_df %>%
  mutate(
    row_idx = rev(seq_len(n())),
    ess_grp = if_else(balanced, "Balanced Bevacizumab", "Sparse Active Comparator"),
    ess_floor = 100
  )
zebra_4b <- ess_df[ess_df$row_idx %% 2L == 0L, , drop = FALSE]

p4b_raw <- ggplot(ess_df, aes(y = row_idx)) +
  geom_rect(
    data = zebra_4b,
    aes(ymin = row_idx - 0.44, ymax = row_idx + 0.44, xmin = 100, xmax = 145000),
    inherit.aes = FALSE, fill = "#E2E8F0"
  ) +
  geom_rect(
    aes(xmin = ess_floor, xmax = ESS_exposed, ymin = row_idx - 0.28, ymax = row_idx + 0.28, fill = ess_grp),
    alpha = 0.78
  ) +
  geom_point(aes(x = ESS_exposed, colour = ess_grp), size = 2.15) +
  geom_text(
    aes(
      x = ESS_exposed * 1.14,
      label = ifelse(
        cohort == "FAERS" | drug == "bevacizumab",
        sprintf("ESS=%.0f (wt %.2f–%.2f)", ESS_exposed, IPTW_truncation_lower, IPTW_truncation_upper),
        sprintf("ESS=%.0f", ESS_exposed)
      )
    ),
    hjust = 0, size = 2.28, fontface = "bold", colour = pal$dark, show.legend = FALSE
  ) +
  scale_x_log10(limits = c(100, 145000), breaks = c(200, 1000, 5000, 25000), labels = comma, expand = c(0, 0)) +
  scale_y_continuous(breaks = ess_df$row_idx, labels = ess_df$row_lbl, expand = expansion(add = c(0.55, 0.55))) +
  scale_fill_manual(values = c("Balanced Bevacizumab" = pal$lsec, "Sparse Active Comparator" = pal$amber), name = NULL) +
  scale_colour_manual(values = c("Balanced Bevacizumab" = pal$lsec, "Sparse Active Comparator" = pal$amber), guide = "none") +
  labs(x = "Stabilized Kish Exposed ESS (Log Scale)", y = NULL) +
  theme_panel_card(base_size = 8.4, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 7.7), panel.grid.major.y = element_blank())
p4b <- style_sci_panel(p4b_raw, "B", "Exposed Sample Size & Weights", subtitle_text = "Kish effective exposed reports and stabilized IPTW bounds")

# Panel 4C (Top-Right Lower): 2D Firth-vs-IPTW Concordance & Sparse-Comparator Sign-Flip Plane
faers_raw <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_report_OR_plot_data.tsv"), show_col_types = FALSE)
jader_raw <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/JADER_report_OR_plot_data.tsv"), show_col_types = FALSE)

ess_f_map <- setNames(faers_bal$ESS_exposed, faers_bal$drug)
ess_j_bev <- jader_bal$ESS_exposed[jader_bal$drug == "bevacizumab"][1]

c_f_pairs <- faers_raw %>%
  filter(scope == "FAERS_nonJP", endpoint == "SOS_VOD", drug %in% c("bevacizumab", "statins", "ACEi_ARB"), estimator %in% c("aOR", "IPTW_OR")) %>%
  select(drug, estimator, or) %>%
  pivot_wider(names_from = estimator, values_from = or) %>%
  mutate(
    cohort = "FAERS",
    ess_val = unname(ess_f_map[drug]),
    grp_role = if_else(drug == "bevacizumab", "Balanced Bevacizumab (Concordant)", "Imbalanced Comparator (Sign Flip)"),
    pt_lbl = case_when(
      drug == "bevacizumab" ~ sprintf("Bevacizumab (FAERS)\naOR=%.2f, IPTW=%.2f", aOR, IPTW_OR),
      drug == "statins" ~ sprintf("Statins (ESS=%.0f)\naOR=%.2f vs IPTW=%.2f", ess_val, aOR, IPTW_OR),
      TRUE ~ sprintf("ACEi/ARB (ESS=%.0f)\naOR=%.2f vs IPTW=%.2f", ess_val, aOR, IPTW_OR)
    )
  )

c_j_bev <- jader_raw %>%
  filter(scope == "JADER_202610", endpoint == "SOS_VOD", drug == "bevacizumab", estimator %in% c("aOR", "IPTW_OR")) %>%
  select(drug, estimator, or) %>%
  pivot_wider(names_from = estimator, values_from = or) %>%
  mutate(
    cohort = "JADER",
    ess_val = ess_j_bev,
    grp_role = "Balanced Bevacizumab (Concordant)",
    pt_lbl = sprintf("Bevacizumab (JADER)\naOR=%.2f, IPTW=%.2f", aOR, IPTW_OR)
  )

plane_4c <- bind_rows(c_f_pairs, c_j_bev)

p4c_raw <- ggplot(plane_4c, aes(x = aOR, y = IPTW_OR, colour = grp_role, fill = grp_role)) +
  annotate("rect", xmin = 1.0, xmax = 6.2, ymin = 0.18, ymax = 1.0, fill = alpha("#FEF3C7", 0.55)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#475569", linewidth = 0.55) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = pal$ref, linewidth = 0.48) +
  geom_hline(yintercept = 1.0, linetype = "dashed", colour = pal$ref, linewidth = 0.48) +
  geom_point(shape = 21, size = 3.5, colour = pal$dark, stroke = 0.65) +
  ggrepel::geom_label_repel(
    aes(label = pt_lbl),
    size = 2.30, fontface = "bold", fill = alpha("white", 0.92), colour = pal$dark,
    linewidth = 0.16, box.padding = 0.34, seed = 42, show.legend = FALSE
  ) +
  annotate("text", x = 5.8, y = 0.21, hjust = 1, vjust = 0, label = "Opposite-sign instability zone", size = 2.28, fontface = "italic", colour = pal$amber) +
  scale_x_log10(limits = c(0.28, 6.2), breaks = c(0.3, 0.5, 1.0, 2.0, 4.0), labels = label_number(accuracy = 0.01, drop0trailing = TRUE)) +
  scale_y_log10(limits = c(0.18, 2.2), breaks = c(0.25, 0.5, 1.0, 2.0), labels = label_number(accuracy = 0.01, drop0trailing = TRUE)) +
  scale_colour_manual(values = c("Balanced Bevacizumab (Concordant)" = pal$lsec, "Imbalanced Comparator (Sign Flip)" = pal$injury), name = NULL) +
  scale_fill_manual(values = c("Balanced Bevacizumab (Concordant)" = pal$lsec, "Imbalanced Comparator (Sign Flip)" = pal$injury), name = NULL) +
  labs(x = "Multivariable Firth aOR on SOS/VOD (Log Scale)", y = "Stabilized IPTW OR (Log Scale)") +
  theme_panel_card(base_size = 8.4, legend_pos = "bottom")
p4c <- style_sci_panel(p4c_raw, "C", "Firth vs IPTW Sign-Flip Plane", subtitle_text = "Bevacizumab concordance vs two sparse-comparator sign flips")

# Hero Panel 4D (Bottom-Left Wide 1.38x): Cross-Registry & Stratum Bevacizumab Signal Dot-Heatmap
# Replaces BOTH giant FAERS & JADER pseudo-forests; marks suppressed 1-9 DILI cells as ND; zero 2018+ margins!
sc_f1 <- sprintf("FAERS Non-JP (N=%s)", format(n_faers, big.mark = ","))
sc_f2 <- sprintf("FAERS Comp. Age/Sex (N=%s)", format(n_faers_comp, big.mark = ","))
sc_f3 <- sprintf("FAERS US (N=%s)", format(n_faers_us, big.mark = ","))
sc_j1 <- sprintf("Full JADER (N=%s)", format(n_jader, big.mark = ","))
sc_j2 <- sprintf("JADER Comp. Age/Sex (N=%s)", format(n_jader_comp, big.mark = ","))
sc_j3 <- "JADER 2018+ Subset"

ep_keep <- c("SOS_VOD", "specific_SOS_or_vascular_PT_union", "portal_hypertension_all", "generic_DILI_separate")
ep_disp <- c(
  "SOS_VOD" = "Exact SOS/VOD",
  "specific_SOS_or_vascular_PT_union" = "Vascular Composite",
  "portal_hypertension_all" = "Portal Hypertension",
  "generic_DILI_separate" = "General DILI (Neg. Ctrl)"
)

pv_grid <- bind_rows(
  faers_raw %>%
    filter(drug == "bevacizumab", estimator == "aOR", scope %in% c("FAERS_nonJP", "FAERS_nonJP_complete_age_sex", "FAERS_US"), endpoint %in% ep_keep) %>%
    select(scope, endpoint, estimate_status, or, p_two_sided),
  jader_raw %>%
    filter(drug == "bevacizumab", estimator == "aOR", scope %in% c("JADER_202610", "JADER_complete_age_sex", "JADER_2018_and_later"), endpoint %in% ep_keep) %>%
    select(scope, endpoint, estimate_status, or, p_two_sided)
) %>%
  mutate(
    scope_lbl = factor(
      case_when(
        scope == "FAERS_nonJP" ~ sc_f1,
        scope == "FAERS_nonJP_complete_age_sex" ~ sc_f2,
        scope == "FAERS_US" ~ sc_f3,
        scope == "JADER_202610" ~ sc_j1,
        scope == "JADER_complete_age_sex" ~ sc_j2,
        TRUE ~ sc_j3
      ),
      levels = c(sc_f1, sc_f2, sc_f3, sc_j1, sc_j2, sc_j3)
    ),
    ep_lbl = factor(unname(ep_disp[endpoint]), levels = rev(unname(ep_disp[ep_keep]))),
    is_nd = estimate_status != "ESTIMATED",
    log2_aor = ifelse(is_nd, NA_real_, log2(or)),
    p_clean = ifelse(is_nd, NA_real_, p_two_sided)
  )

p4d_base <- plot_effect_dot_heatmap(
  df = pv_grid,
  row_col = "ep_lbl",
  col_col = "scope_lbl",
  effect_col = "log2_aor",
  p_col = "p_clean",
  nd_col = "is_nd",
  effect_lim = 2.40,
  effect_name = "log2(aOR)"
) +
  theme(
    axis.text.y = element_text(face = "bold", size = 8.2, colour = pal$dark),
    axis.text.x = element_text(angle = 20, hjust = 1, face = "bold", size = 7.9, colour = pal$dark)
  )
p4d <- style_sci_panel(
  p4d_base, "D", "Cross-Registry Bevacizumab Signal Matrix",
  subtitle_text = sprintf(
    "FAERS: %d SOS/VOD, %d vasc., %d PH, %d DILI\nJADER: %d SOS/VOD, %d PH (ND = suppressed 1–9)",
    ev_f_sos, ev_f_vasc, ev_f_ph, ev_f_dili, ev_j_sos, ev_j_ph
  )
)

# Panel 4E (Bottom-Middle): Four-Estimator Primary SOS/VOD Concordance Across FAERS & JADER
ic_f <- tc_num("S8-005", "IC")
ic_j <- tc_num("S9-021", "IC")

est_f <- faers_raw %>%
  filter(scope == "FAERS_nonJP", drug == "bevacizumab", endpoint == "SOS_VOD", estimator %in% c("aOR", "IPTW_OR", "ROR")) %>%
  transmute(
    registry = "Primary FAERS Non-JP",
    method_lbl = recode(estimator, "aOR" = "Firth log2(aOR)", "IPTW_OR" = "IPTW log2(OR)", "ROR" = "Crude log2(ROR)"),
    log2_val = log2(or),
    val_txt = sprintf("OR=%.2f", or)
  )
est_j <- jader_raw %>%
  filter(scope == "JADER_202610", drug == "bevacizumab", endpoint == "SOS_VOD", estimator %in% c("aOR", "IPTW_OR", "ROR")) %>%
  transmute(
    registry = "Full Japanese JADER",
    method_lbl = recode(estimator, "aOR" = "Firth log2(aOR)", "IPTW_OR" = "IPTW log2(OR)", "ROR" = "Crude log2(ROR)"),
    log2_val = log2(or),
    val_txt = sprintf("OR=%.2f", or)
  )
est_ic <- tibble(
  registry = c("Primary FAERS Non-JP", "Full Japanese JADER"),
  method_lbl = c("Gamma-Poisson IC", "Gamma-Poisson IC"),
  log2_val = c(ic_f, ic_j),
  val_txt = c(sprintf("IC=%.2f", ic_f), sprintf("IC=%.2f", ic_j))
)

est_4e <- bind_rows(est_f, est_j, est_ic) %>%
  mutate(
    method_lbl = factor(method_lbl, levels = rev(c("Firth log2(aOR)", "IPTW log2(OR)", "Crude log2(ROR)", "Gamma-Poisson IC"))),
    registry = factor(registry, levels = c("Primary FAERS Non-JP", "Full Japanese JADER"))
  )

p4e_raw <- ggplot(est_4e, aes(x = log2_val, y = method_lbl, fill = registry)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = pal$ref, linewidth = 0.50) +
  geom_col(position = position_dodge(width = 0.72), width = 0.62, alpha = 0.88) +
  geom_text(
    aes(x = log2_val - 0.035, label = val_txt, group = registry),
    position = position_dodge(width = 0.72), hjust = 1, size = 2.28, fontface = "bold", colour = pal$dark
  ) +
  scale_fill_manual(values = c("Primary FAERS Non-JP" = pal$protect, "Full Japanese JADER" = pal$lsec), name = NULL) +
  scale_x_continuous(limits = c(-1.48, 0.22), breaks = c(-1.2, -0.8, -0.4, 0), expand = c(0, 0)) +
  labs(x = "Log2 Disproportionality Metric (< 0 Inverse)", y = NULL) +
  theme_panel_card(base_size = 8.5, legend_pos = "bottom") +
  theme(axis.text.y = element_text(face = "bold", size = 7.9), panel.grid.major.y = element_blank()) +
  guides(fill = guide_legend(nrow = 2))
p4e <- style_sci_panel(p4e_raw, "E", "Four-Estimator SOS/VOD Concordance", subtitle_text = "Consistent direction across frequentist & shrinkage metrics")

# Panel 4F (Bottom-Right): Paired Within-Report Vascular vs General DILI Ratio (no sec_axis!)
faers_spec <- read_tsv(file.path(proj_dir, "plot_data/Gate3_5/FAERS_specificity_plot_data.tsv"), show_col_types = FALSE) %>%
  filter(drug == "bevacizumab", estimate_status == "ESTIMATED", scope == "FAERS_nonJP") %>%
  mutate(
    disp_lbl = factor(
      recode(
        vascular_endpoint,
        "SOS_VOD" = "SOS/VOD vs\nGeneral DILI",
        "specific_SOS_or_vascular_PT_union" = "Vascular Comp. vs\nGeneral DILI",
        "portal_hypertension_all" = "Portal HTN vs\nGeneral DILI"
      ),
      levels = rev(c("SOS/VOD vs\nGeneral DILI", "Vascular Comp. vs\nGeneral DILI", "Portal HTN vs\nGeneral DILI"))
    ),
    stat_lbl = sprintf("OR=%.2f (%.2f–%.2f, %s)", or, or_ci95_low, or_ci95_high, fmt_p(p_two_sided))
  )

p4f_raw <- ggplot(faers_spec, aes(x = or, y = disp_lbl)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", colour = pal$injury, linewidth = 0.55) +
  geom_pointrange(aes(xmin = or_ci95_low, xmax = or_ci95_high), colour = pal$protect, size = 0.65, linewidth = 0.85) +
  geom_text(aes(y = as.numeric(disp_lbl) + 0.28, label = stat_lbl), size = 2.38, fontface = "italic", colour = pal$dark) +
  scale_x_log10(limits = c(0.36, 1.75), breaks = c(0.4, 0.6, 1.0, 1.5), labels = label_number(accuracy = 0.1)) +
  labs(x = sprintf("Paired Within-Report IPTW OR Ratio (FAERS N = %s)", format(n_faers, big.mark = ",")), y = NULL) +
  theme_panel_card(base_size = 8.5, legend_pos = "none") +
  theme(axis.text.y = element_text(face = "bold", size = 8.0))
p4f <- style_sci_panel(p4f_raw, "F", "Paired Vascular vs DILI Ratio", subtitle_text = "Influence-function covariance on identical reports (all CIs cross 1)")

fig4 <- assemble_sci_bento(list(p4a, p4b, p4c, p4d, p4e, p4f), preset = "bento_6_spatial")

ggsave(file.path(out_dir, "Figure_4.pdf"), fig4, width = 17.2, height = 11.8, units = "in", bg = "white", device = cairo_pdf)
ggsave(file.path(out_dir, "Figure_4.png"), fig4, width = 17.2, height = 11.8, units = "in", dpi = 320, bg = "white")
message("[OK] Rendered Figure_4 (.pdf & .png)")
