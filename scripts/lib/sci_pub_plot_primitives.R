#!/usr/bin/env Rscript
# ==============================================================================
# sci_pub_plot_primitives.R (v1.0)
# High-Density CAS Tier-1 / Tier-2-Top Bioinformatics Publication Primitives
# ("重脚本做确定性手脚 + 薄文字做高维科学大脑" — Anti-Dust One-Call Visual Library)
#
# Eliminates monotonous bare dot-whisker / matplotlib stick plots by providing
# 1-call, patchwork-compatible, zero-overlap publication builders:
#   1. SCI_PALETTES & theme_sci_pub()        : NPG / Lancet / JCO / Cell low-saturation palettes
#   2. style_sci_panel()                     : Uppercase A-H or Nature lowercase a-h + centered title
#   3. sci_raincloud_panel()                 : Half-violin density + narrow box + donor jitter/paired lines
#   4. sci_complex_heatmap_grob()            : ComplexHeatmap + clinical top tracks + right forest -> patchwork!
#   5. sci_risk_triad_grob()                 : Waterfall risk + event track + gene heatmap triad
#   6. sci_forest_table_grob()               : Zebra-striped aligned text columns + forest CI bars
#   7. sci_umap_manifold_panel()             : ggrastr velvet micro-cloud OR Nebulosa/2D kernel density glow
#   8. sci_chord_network_grob()              : circlize chord diagram (ZERO overlapping edge numbers!)
#   9. sci_roc_with_inset_table()            : Merged ROC + bottom-right Delta-AUC/DeLong mini-table
#  10. sci_embed_external_image_panel()      : Losslessly embed headless PyMOL 3D / WSI / HPA into patchwork
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(grid)
  library(ggrepel)
  library(ggdist)
})

SCI_PALETTES <- list(
  npg = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000", "#7E6148"),
  lancet = c("#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6"),
  jco = c("#0073C2", "#EFC000", "#868686", "#CD534C", "#7AA6DC", "#003C67", "#8F7700", "#3B3B3B"),
  teal_coral = c("#0F766E", "#C2410C", "#1D4ED8", "#7E22CE", "#B45309", "#374151", "#be123c", "#15803d")
)

get_sci_palette <- function(name = "npg", n = NULL) {
  pal <- SCI_PALETTES[[name]]
  if (is.null(pal)) pal <- SCI_PALETTES$npg
  if (is.null(n)) return(pal)
  if (n <= length(pal)) return(pal[seq_len(n)])
  grDevices::colorRampPalette(pal)(n)
}

theme_sci_pub <- function(base_size = 9.5, legend_pos = "bottom") {
  theme_classic(base_size = base_size, base_family = "sans") +
    theme(
      axis.line = element_line(colour = "#1F2937", linewidth = 0.45),
      axis.ticks = element_line(colour = "#1F2937", linewidth = 0.4),
      axis.text = element_text(colour = "#111827", size = base_size * 0.90),
      axis.title = element_text(colour = "#111827", face = "bold", size = base_size * 0.98),
      panel.grid.major.y = element_line(colour = "#F1F5F9", linewidth = 0.35),
      panel.grid.major.x = element_blank(),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.background = element_rect(fill = "white", colour = NA),
      legend.position = legend_pos,
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.title = element_text(face = "bold", size = base_size * 0.88),
      legend.text = element_text(size = base_size * 0.85),
      legend.margin = margin(t = 1, r = 2, b = 1, l = 2),
      strip.background = element_rect(fill = "#F8FAFC", colour = "#CBD5E1", linewidth = 0.4),
      strip.text = element_text(face = "bold", colour = "#0F172A", size = base_size * 0.90)
    )
}

#' Align bold panel tag (A..H or Nature lowercase a..h) horizontally with centered panel title
#' Default `wrap_blackbox = FALSE` keeps native ggplot2 objects so patchwork aligns axes & collects legends!
style_sci_panel <- function(
  p, tag_label, title_text, subtitle_text = NULL,
  lowercase_tag = FALSE, title_size = 10.5, tag_size = 13.5, wrap_blackbox = FALSE
) {
  tag_final <- if (isTRUE(lowercase_tag)) tolower(tag_label) else toupper(tag_label)
  has_sub <- !is.null(subtitle_text) && nzchar(subtitle_text)

  if (!isTRUE(wrap_blackbox)) {
    p_native <- p +
      labs(
        title = title_text,
        subtitle = if (has_sub) subtitle_text else NULL,
        tag = tag_final
      ) +
      theme(
        plot.title.position = "panel",
        plot.title = element_text(
          hjust = 0.5, vjust = 1, face = "bold", size = title_size, colour = "#0F172A",
          margin = margin(t = 1.5, b = if (has_sub) 2 else 5)
        ),
        plot.subtitle = if (has_sub) {
          element_text(hjust = 0.5, size = title_size * 0.80, colour = "#64748B", margin = margin(b = 5))
        } else {
          element_blank()
        },
        plot.tag.location = "plot",
        plot.tag.position = c(0.008, 0.992),
        plot.tag = element_text(face = "bold", size = tag_size, hjust = 0, vjust = 1, colour = "#000000"),
        plot.margin = margin(t = 6, r = 8, b = 5, l = 6)
      )
    return(p_native)
  }

  p_styled <- p +
    labs(title = title_text, subtitle = if (has_sub) subtitle_text else NULL, tag = tag_final) +
    theme(
      plot.title.position = "panel",
      plot.title = element_text(hjust = 0.5, vjust = 0.5, face = "bold", size = title_size, colour = "#0F172A", margin = margin(b = if (has_sub) 2 else 5)),
      plot.subtitle = if (has_sub) element_text(hjust = 0.5, size = title_size * 0.80, colour = "#64748B", margin = margin(b = 5)) else element_blank(),
      plot.tag.position = "topleft",
      plot.tag = element_text(face = "bold", size = tag_size, hjust = 0, vjust = 0.5, colour = "#000000", margin = margin(b = 5)),
      plot.margin = margin(t = 5, r = 8, b = 5, l = 5)
    )
  old_dev <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  on.exit({
    grDevices::dev.off()
    if (old_dev > 1 && old_dev %in% grDevices::dev.list()) grDevices::dev.set(old_dev)
  }, add = TRUE)
  gt <- ggplot2::ggplotGrob(p_styled)
  i_title <- which(gt$layout$name == "title")
  i_tag <- which(gt$layout$name == "tag")
  if (length(i_title) == 1 && length(i_tag) == 1) {
    gt$layout$t[i_tag] <- gt$layout$t[i_title]
    gt$layout$b[i_tag] <- gt$layout$b[i_title]
    gt$layout$l[i_tag] <- 2
    gt$layout$r[i_tag] <- 2
  }
  patchwork::wrap_elements(full = gt)
}

#' 1. Raincloud Plot (Half-eye kernel density + narrow boxplot + individual donor points / optional paired lines)
sci_raincloud_panel <- function(
  df, x_col, y_col, fill_col = NULL, pair_col = NULL,
  xlab = "", ylab = "Expression / Score", stat_note = NULL,
  palette = "npg", tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  if (is.null(fill_col)) fill_col <- x_col
  df[[x_col]] <- as.factor(df[[x_col]])
  df[[fill_col]] <- as.factor(df[[fill_col]])
  n_grp <- length(levels(df[[fill_col]]))
  cols <- get_sci_palette(palette, n_grp)

  p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], fill = .data[[fill_col]], colour = .data[[fill_col]]))
  if (!is.null(pair_col) && pair_col %in% colnames(df)) {
    p <- p + geom_line(aes(group = .data[[pair_col]]), colour = "#94A3B8", alpha = 0.45, linewidth = 0.35, position = position_nudge(x = -0.14))
  }
  p <- p +
    ggdist::stat_halfeye(
      adjust = 0.75, width = 0.48, .width = 0, justification = -0.22,
      point_colour = NA, alpha = 0.78, colour = NA
    ) +
    geom_boxplot(
      width = 0.14, outlier.shape = NA, alpha = 0.92,
      colour = "#1E293B", fill = "white", linewidth = 0.42
    ) +
    geom_point(
      position = position_jitter(width = 0.055, height = 0, seed = 42),
      size = 1.25, alpha = 0.72, shape = 16
    ) +
    scale_fill_manual(values = cols) +
    scale_colour_manual(values = cols) +
    labs(x = xlab, y = ylab) +
    theme_sci_pub(legend_pos = "none")

  if (!is.null(stat_note) && nzchar(stat_note)) {
    y_rng <- range(df[[y_col]], na.rm = TRUE)
    y_top <- y_rng[2] + 0.10 * diff(y_rng)
    p <- p +
      coord_cartesian(ylim = c(y_rng[1], y_rng[2] + 0.16 * diff(y_rng))) +
      annotate("text", x = (n_grp + 1) / 2, y = y_top, label = stat_note, size = 2.9, fontface = "italic", colour = "#1E293B")
  }
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, lowercase_tag = lowercase_tag))
  p
}

#' 2. ComplexHeatmap -> Patchwork Grob Wrapper (with top clinical annotations & optional right effect bars)
sci_complex_heatmap_grob <- function(
  mat, sample_anno_df = NULL, row_effect_vec = NULL, col_split = NULL, row_split = NULL,
  z_lim = 2.2, name_legend = "Z-score", tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
  })
  col_fun <- circlize::colorRamp2(c(-z_lim, 0, z_lim), c("#2166AC", "#F8FAFC", "#B2182B"))

  top_ha <- NULL
  if (!is.null(sample_anno_df) && ncol(sample_anno_df) > 0) {
    anno_cols <- list()
    pal_pool <- c("#0F766E", "#C2410C", "#1D4ED8", "#7E22CE", "#EAB308", "#be123c", "#475569", "#0284c7")
    p_idx <- 1
    for (cn in colnames(sample_anno_df)) {
      v <- sample_anno_df[[cn]]
      if (is.numeric(v)) {
        vr <- range(v, na.rm = TRUE)
        anno_cols[[cn]] <- circlize::colorRamp2(c(vr[1], mean(vr), vr[2]), c("#E2E8F0", "#60A5FA", "#1E3A8A"))
      } else {
        lvls <- unique(as.character(v[!is.na(v)]))
        assigned <- pal_pool[((seq_along(lvls) - 1 + p_idx - 1) %% length(pal_pool)) + 1]
        names(assigned) <- lvls
        anno_cols[[cn]] <- assigned
        p_idx <- p_idx + length(lvls)
      }
    }
    top_ha <- ComplexHeatmap::HeatmapAnnotation(
      df = sample_anno_df,
      col = anno_cols,
      annotation_name_gp = gpar(fontsize = 8, fontface = "bold"),
      simple_anno_size = unit(3.2, "mm"),
      border = FALSE
    )
  }

  right_ha <- NULL
  if (!is.null(row_effect_vec)) {
    bar_cols <- ifelse(row_effect_vec >= 0, "#B2182B", "#2166AC")
    right_ha <- ComplexHeatmap::rowAnnotation(
      Effect = ComplexHeatmap::anno_barplot(
        row_effect_vec, baseline = 0, border = FALSE,
        gp = gpar(fill = bar_cols, col = NA), width = unit(16, "mm")
      ),
      annotation_name_gp = gpar(fontsize = 8, fontface = "bold")
    )
  }

  ht <- ComplexHeatmap::Heatmap(
    mat,
    name = name_legend,
    col = col_fun,
    top_annotation = top_ha,
    right_annotation = right_ha,
    column_split = col_split,
    row_split = row_split,
    show_column_names = (ncol(mat) <= 24),
    row_names_gp = gpar(fontsize = 8.2, fontface = "italic"),
    column_names_gp = gpar(fontsize = 7.5),
    column_title_gp = gpar(fontsize = 8.8, fontface = "bold"),
    row_title_gp = gpar(fontsize = 8.5, fontface = "bold"),
    cluster_columns = is.null(col_split),
    show_row_dend = FALSE,
    show_column_dend = FALSE,
    border = "#334155",
    heatmap_legend_param = list(direction = "horizontal", title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 7.5))
  )

  old_dev <- grDevices::dev.cur()
  grDevices::pdf(NULL)
  g_ht <- grid::grid.grabExpr(ComplexHeatmap::draw(ht, heatmap_legend_side = "bottom", annotation_legend_side = "right", merge_legend = TRUE, background = "transparent"))
  grDevices::dev.off()
  if (old_dev > 1 && old_dev %in% grDevices::dev.list()) grDevices::dev.set(old_dev)
  p_wrap <- ggplot() + annotation_custom(g_ht) + theme_void()
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p_wrap, tag, title, lowercase_tag = lowercase_tag, wrap_blackbox = TRUE))
  patchwork::wrap_elements(full = g_ht)
}

#' 3. Publication Table-Embedded Forest Plot (Zebra-striped text columns + CI forest + optional Meta Diamond)
sci_forest_table_grob <- function(
  df, label_col, sub_col = NULL, n_col = NULL,
  est_col = "est", low_col = "low", high_col = "high", p_col = "p_txt", summary_col = NULL,
  null_val = 1.0, log_scale = FALSE, xlab = "Adjusted Effect (95% CI)",
  subtitle = NULL, tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  df <- df[seq_len(nrow(df)), , drop = FALSE]
  df$row_idx <- rev(seq_len(nrow(df)))
  df$sig_flag <- ifelse((df[[low_col]] > null_val) | (df[[high_col]] < null_val), "Sig", "NS")
  df$is_meta <- if (!is.null(summary_col) && summary_col %in% colnames(df)) as.logical(df[[summary_col]]) else FALSE
  df$est_fmt <- sprintf("%.2f (%.2f–%.2f)", df[[est_col]], df[[low_col]], df[[high_col]])
  df$full_label <- if (!is.null(sub_col) && sub_col %in% colnames(df)) {
    ifelse(nzchar(as.character(df[[sub_col]])), paste0(df[[label_col]], " (", df[[sub_col]], ")"), as.character(df[[label_col]]))
  } else {
    as.character(df[[label_col]])
  }
  if (!is.null(n_col) && n_col %in% colnames(df)) {
    df$full_label <- paste0(df$full_label, " (n=", df[[n_col]], ")")
  }

  zebra_df <- df[df$row_idx %% 2 == 0, , drop = FALSE]
  reg_df <- df[!df$is_meta, , drop = FALSE]
  meta_df <- df[df$is_meta, , drop = FALSE]

  p_forest <- ggplot(df, aes(y = row_idx)) +
    geom_rect(
      data = zebra_df,
      aes(ymin = row_idx - 0.46, ymax = row_idx + 0.46, xmin = -Inf, xmax = Inf),
      inherit.aes = FALSE, fill = "#F1F5F9"
    ) +
    geom_vline(xintercept = null_val, linetype = "dashed", colour = "#64748B", linewidth = 0.45) +
    geom_errorbar(
      data = reg_df,
      aes(xmin = .data[[low_col]], xmax = .data[[high_col]], colour = sig_flag),
      width = 0.22, linewidth = 0.65, orientation = "y"
    ) +
    geom_point(data = reg_df, aes(x = .data[[est_col]], colour = sig_flag), size = 2.4, shape = 18)

  if (nrow(meta_df) > 0) {
    poly_list <- lapply(seq_len(nrow(meta_df)), function(i) {
      r <- meta_df[i, ]
      data.frame(
        grp = i,
        x = c(r[[low_col]], r[[est_col]], r[[high_col]], r[[est_col]]),
        y = c(r$row_idx, r$row_idx + 0.26, r$row_idx, r$row_idx - 0.26)
      )
    })
    poly_df <- do.call(rbind, poly_list)
    p_forest <- p_forest +
      geom_polygon(data = poly_df, aes(x = x, y = y, group = grp), inherit.aes = FALSE, fill = "#0F766E", colour = "#0F172A", linewidth = 0.45)
  }

  p_forest <- p_forest +
    scale_colour_manual(values = c("Sig" = "#B91C1C", "NS" = "#334155")) +
    scale_y_continuous(
      breaks = df$row_idx,
      labels = df$full_label,
      sec.axis = sec_axis(~., breaks = df$row_idx, labels = if (!is.null(p_col) && p_col %in% colnames(df)) paste0(df$est_fmt, "  ", df[[p_col]]) else df$est_fmt)
    ) +
    labs(x = xlab, y = NULL) +
    theme_sci_pub(legend_pos = "none") +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y.left = element_text(hjust = 1, face = "bold", size = 8.2, colour = "#0F172A"),
      axis.text.y.right = element_text(hjust = 0, family = "sans", size = 7.8, colour = "#1E293B"),
      panel.grid.major.y = element_blank()
    )

  if (isTRUE(log_scale)) p_forest <- p_forest + scale_x_log10()
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p_forest, tag, title, subtitle_text = subtitle, lowercase_tag = lowercase_tag))
  p_forest
}

#' 4. Clinical 3-Track Risk Waterfall + Survival/Response Status + Feature Heatmap Triad
sci_risk_triad_grob <- function(
  df, score_col, time_col, event_col, gene_cols,
  cutpoint = NULL, time_ylab = "Follow-up Time",
  tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  ord <- order(df[[score_col]], decreasing = FALSE)
  d <- df[ord, , drop = FALSE]
  d$rank_x <- seq_len(nrow(d))
  if (is.null(cutpoint)) cutpoint <- stats::median(d[[score_col]], na.rm = TRUE)
  d$risk_grp <- ifelse(d[[score_col]] >= cutpoint, "High", "Low")
  cut_x <- sum(d$risk_grp == "Low", na.rm = TRUE) + 0.5

  p1 <- ggplot(d, aes(x = rank_x, y = .data[[score_col]], colour = risk_grp)) +
    geom_point(size = 0.9) +
    geom_hline(yintercept = cutpoint, linetype = "dashed", colour = "#475569", linewidth = 0.4) +
    geom_vline(xintercept = cut_x, linetype = "dotted", colour = "#475569", linewidth = 0.4) +
    scale_colour_manual(values = c("Low" = "#0F766E", "High" = "#B91C1C"), name = "Stratum") +
    labs(x = NULL, y = "Score") +
    theme_sci_pub(base_size = 8.5, legend_pos = "top") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(), plot.margin = margin(2, 6, 1, 6))

  d$ev_lbl <- ifelse(d[[event_col]] == 1, "Event", "Censored / Non-event")
  p2 <- ggplot(d, aes(x = rank_x, y = .data[[time_col]], colour = ev_lbl)) +
    geom_point(size = 0.95, alpha = 0.82) +
    geom_vline(xintercept = cut_x, linetype = "dotted", colour = "#475569", linewidth = 0.4) +
    scale_colour_manual(values = c("Censored / Non-event" = "#3B82F6", "Event" = "#DC2626"), name = NULL) +
    labs(x = NULL, y = time_ylab) +
    theme_sci_pub(base_size = 8.5, legend_pos = "right") +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(), plot.margin = margin(1, 6, 1, 6))

  # Long-format Z-scored gene strip
  g_list <- lapply(gene_cols, function(g) {
    zv <- as.numeric(scale(d[[g]]))
    zv <- pmax(pmin(zv, 2.2), -2.2)
    data.frame(rank_x = d$rank_x, gene = g, z = zv, stringsAsFactors = FALSE)
  })
  gdf <- do.call(rbind, g_list)
  gdf$gene <- factor(gdf$gene, levels = rev(gene_cols))
  p3 <- ggplot(gdf, aes(x = rank_x, y = gene, fill = z)) +
    geom_raster() +
    scale_fill_gradient2(low = "#2166AC", mid = "#F8FAFC", high = "#B2182B", midpoint = 0, name = "Z") +
    labs(x = sprintf("Patients Ordered by Score (N = %d)", nrow(d)), y = NULL) +
    theme_sci_pub(base_size = 8.5, legend_pos = "right") +
    theme(axis.text.y = element_text(face = "italic", size = 7.8), plot.margin = margin(1, 6, 4, 6))

  comb <- (p1 / p2 / p3) + plot_layout(heights = c(1.1, 1.0, 1.25))
  if (!is.null(tag) && !is.null(title)) {
    comb <- comb + plot_annotation(
      title = title, tag_levels = NULL,
      theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 10.5))
    )
    return(patchwork::wrap_elements(full = patchwork::patchworkGrob(comb)) +
      labs(tag = if (isTRUE(lowercase_tag)) tolower(tag) else toupper(tag)) +
      theme(plot.tag = element_text(face = "bold", size = 13.5)))
  }
  comb
}

#' 5. Single-Cell UMAP Manifold (Velvet Raster Micro-Cloud OR Dark/Light Kernel Density Glow like Ref Fig 13)
sci_umap_manifold_panel <- function(
  df, x_col = "UMAP1", y_col = "UMAP2", group_col = "cell_type", score_col = NULL,
  mode = c("velvet_cluster", "kernel_glow"), dark_bg = FALSE,
  palette = "npg", tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  mode <- match.arg(mode)
  xr <- range(df[[x_col]], na.rm = TRUE)
  yr <- range(df[[y_col]], na.rm = TRUE)
  dx <- diff(xr)
  dy <- diff(yr)

  # Cluster centroids for clean direct on-map labels
  cent_df <- NULL
  if (!is.null(group_col) && group_col %in% colnames(df)) {
    sp <- split(df, df[[group_col]])
    cent_df <- do.call(rbind, lapply(names(sp), function(k) {
      sub <- sp[[k]]
      data.frame(
        grp = k,
        cx = stats::median(sub[[x_col]], na.rm = TRUE),
        cy = stats::median(sub[[y_col]], na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    }))
  }

  if (mode == "velvet_cluster") {
    n_g <- length(unique(df[[group_col]]))
    cols <- get_sci_palette(palette, n_g)
    p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], colour = .data[[group_col]]))
    if (requireNamespace("ggrastr", quietly = TRUE)) {
      p <- p + ggrastr::geom_point_rast(size = 0.35, alpha = 0.78, raster.dpi = 300)
    } else {
      p <- p + geom_point(size = 0.35, alpha = 0.78)
    }
    p <- p + scale_colour_manual(values = cols)
    if (!is.null(cent_df)) {
      p <- p + ggrepel::geom_label_repel(
        data = cent_df, aes(x = cx, y = cy, label = grp), inherit.aes = FALSE,
        size = 2.65, fontface = "bold", fill = scales::alpha("white", 0.82),
        label.size = 0.15, colour = "#0F172A", box.padding = 0.2, max.overlaps = Inf, seed = 42
      )
    }
  } else {
    # Kernel density glow (Reference Fig 13 style)
    p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]])) +
      stat_density_2d(aes(fill = after_stat(ndensity)), geom = "raster", contour = FALSE, n = 180) +
      stat_density_2d(colour = if (dark_bg) "white" else "#334155", linetype = "dashed", linewidth = 0.28, bins = 5, alpha = 0.65) +
      scale_fill_viridis_c(option = "magma", name = "Density")
    if (!is.null(cent_df)) {
      p <- p + ggrepel::geom_text_repel(
        data = cent_df, aes(x = cx, y = cy, label = grp), inherit.aes = FALSE,
        size = 2.75, fontface = "bold", colour = if (dark_bg) "white" else "#0F172A",
        bg.color = if (dark_bg) "black" else "white", bg.r = 0.12, seed = 42
      )
    }
  }

  # Minimalist L-shaped UMAP corner arrows (eliminates clunky full axis box)
  ax_x0 <- xr[1] - 0.02 * dx
  ax_y0 <- yr[1] - 0.02 * dy
  arrow_col <- if (dark_bg && mode == "kernel_glow") "white" else "#0F172A"
  bg_col <- if (dark_bg && mode == "kernel_glow") "#09090B" else "white"

  p <- p +
    annotate("segment", x = ax_x0, xend = ax_x0 + 0.18 * dx, y = ax_y0, yend = ax_y0,
             colour = arrow_col, linewidth = 0.55, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    annotate("segment", x = ax_x0, xend = ax_x0, y = ax_y0, yend = ax_y0 + 0.18 * dy,
             colour = arrow_col, linewidth = 0.55, arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
    annotate("text", x = ax_x0 + 0.09 * dx, y = ax_y0 - 0.045 * dy, label = x_col, size = 2.5, fontface = "bold", colour = arrow_col) +
    annotate("text", x = ax_x0 - 0.045 * dx, y = ax_y0 + 0.09 * dy, label = y_col, size = 2.5, fontface = "bold", angle = 90, colour = arrow_col) +
    coord_cartesian(xlim = c(xr[1] - 0.08 * dx, xr[2] + 0.05 * dx), ylim = c(yr[1] - 0.08 * dy, yr[2] + 0.05 * dy), expand = FALSE) +
    theme_void() +
    theme(
      panel.background = element_rect(fill = bg_col, colour = NA),
      plot.background = element_rect(fill = "white", colour = NA),
      legend.position = if (mode == "kernel_glow") "right" else "none",
      legend.title = element_text(size = 8, face = "bold"),
      legend.text = element_text(size = 7.5)
    )

  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, lowercase_tag = lowercase_tag))
  p
}

#' 6. Clean Intercellular Chord Diagram -> Patchwork Grob (ZERO overlapping edge numbers!)
sci_chord_network_grob <- function(
  edge_df, source_col = "source", target_col = "target", weight_col = "weight",
  highlight_sources = NULL, palette = "npg", tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  suppressPackageStartupMessages(library(circlize))
  nodes <- unique(c(as.character(edge_df[[source_col]]), as.character(edge_df[[target_col]])))
  grid_cols <- get_sci_palette(palette, length(nodes))
  names(grid_cols) <- nodes

  link_cols <- grid_cols[as.character(edge_df[[source_col]])]
  if (!is.null(highlight_sources)) {
    is_hi <- as.character(edge_df[[source_col]]) %in% highlight_sources
    link_cols <- ifelse(is_hi, scales::alpha(link_cols, 0.82), scales::alpha("#CBD5E1", 0.35))
  } else {
    link_cols <- scales::alpha(link_cols, 0.72)
  }

  tmp_png <- tempfile(fileext = ".png")
  grDevices::png(tmp_png, width = 1500, height = 1500, res = 300, bg = "white")
  circlize::circos.clear()
  circlize::circos.par(start.degree = 90, gap.degree = 4, track.margin = c(0.01, 0.01))
  circlize::chordDiagram(
    edge_df[, c(source_col, target_col, weight_col)],
    grid.col = grid_cols,
    col = link_cols,
    transparency = 0,
    directional = 1,
    direction.type = c("diffHeight", "arrows"),
    link.arr.type = "big.arrow",
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.08)
  )
  circlize::circos.trackPlotRegion(
    track.index = 1, panel.fun = function(x, y) {
      sector_name <- circlize::get.cell.meta.data("sector.index")
      xlim <- circlize::get.cell.meta.data("xlim")
      circlize::circos.text(mean(xlim), 1.15, sector_name, facing = "bending.inside", niceFacing = TRUE, cex = 0.78, font = 2)
    }, bg.border = NA
  )
  circlize::circos.clear()
  grDevices::dev.off()

  img <- magick::image_read(tmp_png)
  unlink(tmp_png)
  g <- grid::rasterGrob(as.raster(img), interpolate = TRUE)
  p <- ggplot() + annotation_custom(g) + theme_void()
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, lowercase_tag = lowercase_tag, wrap_blackbox = TRUE))
  p
}

#' 7. Merged Multi-Model ROC + Bottom-Right Delta-AUC / DeLong Inset Mini-Table (1 Panel = 2 Views!)
sci_roc_with_inset_table <- function(
  roc_df, model_col = "model", fpr_col = "fpr", tpr_col = "tpr",
  inset_lines = NULL, palette = "npg", tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  models <- unique(as.character(roc_df[[model_col]]))
  cols <- get_sci_palette(palette, length(models))
  p <- ggplot(roc_df, aes(x = .data[[fpr_col]], y = .data[[tpr_col]], colour = .data[[model_col]])) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "#94A3B8", linewidth = 0.45) +
    geom_path(linewidth = 0.85) +
    scale_colour_manual(values = cols, name = NULL) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
    theme_sci_pub(legend_pos = "bottom") +
    guides(colour = guide_legend(ncol = 2))

  if (!is.null(inset_lines) && length(inset_lines) > 0) {
    p <- p + annotate(
      "label", x = 0.97, y = 0.04, hjust = 1, vjust = 0,
      label = paste(inset_lines, collapse = "\n"),
      size = 2.55, fill = scales::alpha("#F8FAFC", 0.92), colour = "#0F172A",
      label.size = 0.25
    )
  }
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, lowercase_tag = lowercase_tag))
  p
}

#' 8. Losslessly Embed External Rendered Sub-Panel (Headless PyMOL 3D / TCGA WSI / Vector SVG)
sci_embed_external_image_panel <- function(img_path, tag = NULL, title = NULL, lowercase_tag = FALSE) {
  stopifnot(file.exists(img_path))
  ext <- tolower(tools::file_ext(img_path))
  if (ext == "svg" && requireNamespace("rsvg", quietly = TRUE)) {
    bmp <- rsvg::rsvg_nativeraster(img_path, width = 2200)
    g <- grid::rasterGrob(bmp, interpolate = TRUE)
  } else {
    im <- magick::image_read(img_path)
    g <- grid::rasterGrob(as.raster(im), interpolate = TRUE)
  }
  p <- ggplot() + annotation_custom(g) + theme_void()
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, lowercase_tag = lowercase_tag, wrap_blackbox = TRUE))
  p
}

#' 9. Stick-Free S-Curve / Hockey-Stick Rank Plot (for Drug / CRISPR / Gene Screens > 30 candidates)
sci_scurve_rank_panel <- function(
  df, score_col, label_col, status_col = NULL, highlight_ids = NULL,
  xlab = "Candidate Rank", ylab = " Perturbation / Mimicry Z-Score",
  hline = NULL, subtitle = NULL, tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  d <- df[order(df[[score_col]], decreasing = TRUE), , drop = FALSE]
  d$rank_idx <- seq_len(nrow(d))
  d$is_hit <- if (!is.null(highlight_ids)) as.character(d[[label_col]]) %in% as.character(highlight_ids) else (d$rank_idx <= 5)

  p <- ggplot(d, aes(x = rank_idx, y = .data[[score_col]]))
  if (!is.null(hline)) {
    p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "#94A3B8", linewidth = 0.42)
  }
  if (!is.null(status_col) && status_col %in% colnames(d)) {
    lvls <- unique(as.character(d[[status_col]]))
    cols <- get_sci_palette("teal_coral", length(lvls))
    p <- p +
      geom_point(data = d[!d$is_hit, , drop = FALSE], aes(colour = .data[[status_col]]), size = 1.35, alpha = 0.55) +
      geom_point(data = d[d$is_hit, , drop = FALSE], colour = "#0F172A", size = 3.8, alpha = 0.22) +
      geom_point(data = d[d$is_hit, , drop = FALSE], aes(colour = .data[[status_col]]), size = 2.65) +
      scale_colour_manual(values = cols, name = NULL)
  } else {
    p <- p +
      geom_point(data = d[!d$is_hit, , drop = FALSE], colour = "#64748B", size = 1.35, alpha = 0.52) +
      geom_point(data = d[d$is_hit, , drop = FALSE], colour = "#7C3AED", size = 4.0, alpha = 0.20) +
      geom_point(data = d[d$is_hit, , drop = FALSE], colour = "#6D28D9", size = 2.65)
  }
  if (any(d$is_hit)) {
    p <- p + ggrepel::geom_label_repel(
      data = d[d$is_hit, , drop = FALSE],
      aes(label = .data[[label_col]]),
      size = 2.65, fontface = "bold", fill = scales::alpha("#FFFFFF", 0.90),
      colour = "#0F172A", label.size = 0.22, box.padding = 0.35, min.segment.length = 0,
      max.overlaps = Inf, seed = 42
    )
  }
  p <- p + labs(x = xlab, y = ylab) + theme_sci_pub(legend_pos = "top")
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, subtitle_text = subtitle, lowercase_tag = lowercase_tag))
  p
}

#' 10. Cross-Modal / Multi-Cohort Effect-Size Dot-Heatmap with Significance Stars & ND Markers
sci_effect_dot_heatmap <- function(
  df, row_col = "gene", col_col = "modality", effect_col = "effect", p_col = "p_val",
  nd_col = NULL, effect_lim = 1.5, effect_name = "Effect (β / log2FC)",
  subtitle = NULL, tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  d <- df
  d$is_nd <- if (!is.null(nd_col) && nd_col %in% colnames(d)) as.logical(d[[nd_col]]) else is.na(d[[effect_col]])
  d$eff_cap <- pmax(pmin(d[[effect_col]], effect_lim), -effect_lim)
  d$neg_log_p <- ifelse(is.na(d[[p_col]]) | d$is_nd, 0.2, pmin(-log10(pmax(d[[p_col]], 1e-12)), 8.0))
  d$star_lbl <- ifelse(
    d$is_nd, "",
    ifelse(d[[p_col]] < 0.001, "***", ifelse(d[[p_col]] < 0.01, "**", ifelse(d[[p_col]] < 0.05, "*", "")))
  )

  obs_d <- d[!d$is_nd, , drop = FALSE]
  nd_d <- d[d$is_nd, , drop = FALSE]

  p <- ggplot(d, aes(x = .data[[col_col]], y = .data[[row_col]])) +
    geom_tile(fill = "#F8FAFC", colour = "#E2E8F0", linewidth = 0.4) +
    geom_point(data = obs_d, aes(size = neg_log_p, fill = eff_cap), shape = 21, colour = "#1E293B", stroke = 0.45) +
    geom_text(data = obs_d, aes(label = star_lbl), vjust = 0.72, size = 3.1, fontface = "bold", colour = "#0F172A") +
    scale_fill_gradient2(low = "#2166AC", mid = "#FFFFFF", high = "#B2182B", midpoint = 0, limits = c(-effect_lim, effect_lim), name = effect_name) +
    scale_size_continuous(range = c(3.2, 8.8), name = expression(-log[10](italic(P)))) +
    labs(x = NULL, y = NULL) +
    theme_sci_pub(legend_pos = "right") +
    theme(
      axis.text.y = element_text(face = "italic", size = 8.5),
      axis.text.x = element_text(angle = 22, hjust = 1, face = "bold", size = 8.2),
      panel.grid.major.y = element_blank()
    )

  if (nrow(nd_d) > 0) {
    p <- p + geom_text(data = nd_d, label = "ND", size = 2.6, fontface = "bold", colour = "#94A3B8")
  }
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, subtitle_text = subtitle, lowercase_tag = lowercase_tag))
  p
}

#' 11. Deconfounded Dumbbell Shift Plot (Hollow Baseline -> Solid Adjusted Effect)
sci_dumbbell_shift_panel <- function(
  df, label_col, raw_col = "raw_eff", adj_col = "adj_eff",
  raw_label = "Unadjusted Baseline", adj_label = "Deconfounded / Adjusted",
  null_val = 0.0, xlab = "Effect Size (β or log-HR)",
  subtitle = NULL, tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  d <- df[seq_len(nrow(df)), , drop = FALSE]
  d$row_idx <- rev(seq_len(nrow(d)))
  zebra_df <- d[d$row_idx %% 2 == 0, , drop = FALSE]

  pts_long <- rbind(
    data.frame(row_idx = d$row_idx, val = d[[raw_col]], state = raw_label, stringsAsFactors = FALSE),
    data.frame(row_idx = d$row_idx, val = d[[adj_col]], state = adj_label, stringsAsFactors = FALSE)
  )
  pts_long$state <- factor(pts_long$state, levels = c(raw_label, adj_label))

  p <- ggplot(d, aes(y = row_idx)) +
    geom_rect(
      data = zebra_df,
      aes(ymin = row_idx - 0.44, ymax = row_idx + 0.44, xmin = -Inf, xmax = Inf),
      inherit.aes = FALSE, fill = "#F1F5F9"
    ) +
    geom_vline(xintercept = null_val, linetype = "dashed", colour = "#64748B", linewidth = 0.45) +
    geom_segment(
      aes(x = .data[[raw_col]], xend = .data[[adj_col]], y = row_idx, yend = row_idx),
      colour = "#475569", linewidth = 0.85,
      arrow = grid::arrow(length = unit(1.8, "mm"), type = "open")
    ) +
    geom_point(
      data = pts_long,
      aes(x = val, y = row_idx, shape = state, fill = state, colour = state),
      size = 3.0, stroke = 0.9
    ) +
    scale_shape_manual(values = stats::setNames(c(21, 19), c(raw_label, adj_label)), name = NULL) +
    scale_fill_manual(values = stats::setNames(c("#FFFFFF", "#0F766E"), c(raw_label, adj_label)), name = NULL) +
    scale_colour_manual(values = stats::setNames(c("#475569", "#0F766E"), c(raw_label, adj_label)), name = NULL) +
    scale_y_continuous(breaks = d$row_idx, labels = d[[label_col]]) +
    labs(x = xlab, y = NULL) +
    theme_sci_pub(legend_pos = "top") +
    theme(
      axis.line.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_text(face = "bold", size = 8.2),
      panel.grid.major.y = element_blank()
    )

  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, subtitle_text = subtitle, lowercase_tag = lowercase_tag))
  p
}

#' 12. Group / PCA Scatter with Honest Envelope (Convex Hull for n=6..14; Normal Ellipse only for n>=15) + Transparent Stat Badge
sci_scatter_hull_panel <- function(
  df, x_col, y_col, group_col, xlab = "PC1", ylab = "PC2",
  stat_lines = NULL, palette = "npg", subtitle = NULL, tag = NULL, title = NULL, lowercase_tag = FALSE
) {
  df[[group_col]] <- as.factor(df[[group_col]])
  lvls <- levels(df[[group_col]])
  cols <- get_sci_palette(palette, length(lvls))
  grp_counts <- table(df[[group_col]])
  min_n <- min(as.integer(grp_counts))

  p <- ggplot(df, aes(x = .data[[x_col]], y = .data[[y_col]], colour = .data[[group_col]], fill = .data[[group_col]]))
  if (min_n >= 15) {
    p <- p + stat_ellipse(geom = "polygon", level = 0.95, alpha = 0.14, linewidth = 0.45)
  } else if (min_n >= 6 && requireNamespace("ggforce", quietly = TRUE)) {
    p <- p + ggforce::geom_mark_hull(aes(group = .data[[group_col]]), concavity = 5, expand = unit(2.2, "mm"), radius = unit(2.2, "mm"), alpha = 0.14, linewidth = 0.42, show.legend = FALSE)
  }
  p <- p +
    geom_point(size = 2.1, alpha = 0.88) +
    scale_colour_manual(values = cols, name = NULL) +
    scale_fill_manual(values = cols, name = NULL) +
    labs(x = xlab, y = ylab) +
    theme_sci_pub(legend_pos = "top")

  if (!is.null(stat_lines) && length(stat_lines) > 0) {
    xr <- range(df[[x_col]], na.rm = TRUE)
    yr <- range(df[[y_col]], na.rm = TRUE)
    p <- p + annotate(
      "text",
      x = xr[2] - 0.02 * diff(xr),
      y = yr[2] - 0.02 * diff(yr),
      hjust = 1, vjust = 1,
      label = paste(stat_lines, collapse = "\n"),
      size = 2.75, fontface = "italic", colour = "#1E293B"
    )
  }
  if (!is.null(tag) && !is.null(title)) return(style_sci_panel(p, tag, title, subtitle_text = subtitle, lowercase_tag = lowercase_tag))
  p
}

# Convenient canonical aliases matching figure-table-standard.md v3.1
wrap_complex_heatmap      <- sci_complex_heatmap_grob
plot_raincloud_box        <- sci_raincloud_panel
plot_table_forest         <- sci_forest_table_grob
plot_risk_triad           <- sci_risk_triad_grob
plot_velvet_umap          <- sci_umap_manifold_panel
plot_clean_chord          <- sci_chord_network_grob
plot_roc_with_delta_inset <- sci_roc_with_inset_table
plot_scurve_rank          <- sci_scurve_rank_panel
plot_effect_dot_heatmap   <- sci_effect_dot_heatmap
plot_dumbbell_shift       <- sci_dumbbell_shift_panel
plot_scatter_hull         <- sci_scatter_hull_panel

