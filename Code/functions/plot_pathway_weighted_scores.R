################################################
# plot_pathway_weighted_scores_annotated_v2()
# Extends the original function with:
#   - beta_col: use beta coefficients instead of t-stats
#   - PDF-aware saving (auto-detected from save_path extension)
################################################

plot_pathway_weighted_scores_annotated_v2 <- function(
    
  df,
  pathway_col,
  color_col,
  color_map     = NULL,
  min_n         = 5,
  fu_levels     = c("6M", "12M", "24M"),
  t_col         = "calerie_t",       # used for weighting when beta_col is NULL
  beta_col      = NULL,              # if supplied, used as the bar value
  se_col        = NULL,              # if supplied, IVW (1/SE^2) used instead of |t| weighting
  fdr_col       = "calerie_fdr05",
  fu_col        = "calerie_fu_label",
  title         = NULL,
  subtitle      = NULL,
  show_subtitle = FALSE,
  save_path     = NULL,
  width         = 12,
  height        = 9,
  dpi           = 300,
  x_limit_override = NULL,
  base_size     = 12
  
) {
  
  # --------------------------------
  # Input checks
  # --------------------------------
  
  stopifnot(is.data.frame(df))
  stopifnot(pathway_col %in% colnames(df))
  stopifnot(color_col   %in% colnames(df))
  stopifnot(t_col       %in% colnames(df))   # still required for weighting
  stopifnot(fdr_col     %in% colnames(df))
  stopifnot(fu_col      %in% colnames(df))
  
  use_beta <- !is.null(beta_col)
  
  if (use_beta) {
    stopifnot(beta_col %in% colnames(df))
    message("Using beta coefficients ('", beta_col, "') as bar values; ",
            "t-statistics ('", t_col, "') used for weighting only.")
  } else {
    message("Using t-statistics ('", t_col, "') as bar values.")
  }
  
  # --------------------------------
  # Rename for internal use
  # --------------------------------
  
  df_work <- df %>%
    dplyr::rename(
      .pathway = !!rlang::sym(pathway_col),
      .color   = !!rlang::sym(color_col),
      .t       = !!rlang::sym(t_col),
      .fdr05   = !!rlang::sym(fdr_col),
      .fu      = !!rlang::sym(fu_col)
    ) %>%
    dplyr::filter(
      !is.na(.pathway),
      .pathway != "",
      .pathway != "-",
      !is.na(.color)
    ) %>%
    dplyr::mutate(
      .fu = factor(.fu, levels = fu_levels)
    )
  
  # Optionally bring in beta
  if (use_beta) {
    df_work$.beta <- df_work[[beta_col]]
  }
  
  if (!is.null(se_col)) {
    stopifnot(se_col %in% colnames(df))
    df_work$.se <- df_work[[se_col]]
  }
  
  # --------------------------------
  # Compute weighted pathway scores
  # --------------------------------
  
  scores_df <- df_work %>%
    dplyr::group_by(.color, .pathway, .fu) %>%
    dplyr::summarise(
      n_metabolites  = dplyr::n(),
      n_sig          = sum(.fdr05, na.rm = TRUE),
      # always weight by |t| for directionality stability
      weighted_score = if (use_beta && !is.null(se_col)) {
        weighted.mean(.beta, w = 1 / (.se^2), na.rm = TRUE)   # IVW
      } else if (use_beta) {
        weighted.mean(.beta, w = abs(.t), na.rm = TRUE)        # |t| weighted beta
      } else {
        weighted.mean(.t,    w = abs(.t), na.rm = TRUE)        # original t-only
      },
      .groups = "drop"
    ) %>%
    dplyr::filter(n_metabolites >= min_n) %>%
    dplyr::mutate(.fu = factor(.fu, levels = fu_levels))
  
  if (nrow(scores_df) == 0) {
    stop("No pathways remain after filtering with min_n = ", min_n,
         ". Try reducing min_n.")
  }
  
  message("Pathways included: ", dplyr::n_distinct(scores_df$.pathway))
  message("Color groups:      ", dplyr::n_distinct(scores_df$.color))
  
  # --------------------------------
  # Row order: color group then 6M weighted score
  # --------------------------------
  
  baseline_fu <- fu_levels[1]
  
  row_order <- scores_df %>%
    dplyr::filter(.fu == baseline_fu) %>%
    dplyr::arrange(.color, weighted_score) %>%
    dplyr::pull(.pathway) %>%
    as.character()
  
  missing_from_baseline <- setdiff(
    unique(as.character(scores_df$.pathway)),
    row_order
  )
  
  if (length(missing_from_baseline) > 0) {
    message("Note: ", length(missing_from_baseline),
            " pathway(s) not present at ", baseline_fu,
            " — appended to end of row order")
    row_order <- c(row_order, missing_from_baseline)
  }
  
  scores_df <- scores_df %>%
    dplyr::mutate(
      .pathway = factor(.pathway, levels = row_order),
      .color   = factor(.color)
    )
  
  # --------------------------------
  # Color map
  # --------------------------------
  
  color_levels <- levels(scores_df$.color)
  
  if (is.null(color_map)) {
    if (!requireNamespace("colorspace", quietly = TRUE)) {
      auto_cols <- grDevices::hcl.colors(
        n       = length(color_levels),
        palette = "Dark 3"
      )
    } else {
      auto_cols <- colorspace::qualitative_hcl(
        n       = length(color_levels),
        palette = "Dark 3"
      )
    }
    color_map <- stats::setNames(auto_cols, color_levels)
    message("Auto-generated color map for ", length(color_levels), " groups")
  } else {
    missing_cols <- setdiff(color_levels, names(color_map))
    if (length(missing_cols) > 0) {
      warning("color_map missing entries for: ",
              paste(missing_cols, collapse = ", "),
              " — these will appear grey")
    }
  }
  
  # --------------------------------
  # Axis limits and x-axis label
  # --------------------------------
  
  score_limit <- if (!is.null(x_limit_override)) {
    x_limit_override
  } else {
    ceiling(max(abs(scores_df$weighted_score), na.rm = TRUE) * 10) / 10
  }
  
  x_limits <- c(-score_limit - 0.05 * score_limit,
                score_limit + 0.05 * score_limit)
  x_breaks <- pretty(c(-score_limit, score_limit), n = 6)
  
  x_axis_label <- if (use_beta && !is.null(se_col)) {
    "IVW pathway score (CR vs. control)\n<-- Decreased with CR                                    Increased with CR -->"
  } else if (use_beta) {
    "|t|-weighted pathway effect size (CR vs. control)\n<-- Decreased with CR                                    Increased with CR -->"
  } else {
    "|t|-weighted pathway t-statistic (CR vs. control)\n<-- Decreased with CR                                    Increased with CR -->"
  }
  
  # --------------------------------
  # Title and subtitle
  # --------------------------------
  
  if (is.null(title)) {
    # title <- paste0("CR-associated metabolite changes (", pathway_col, ")")
  }
  
  if (show_subtitle && is.null(subtitle)) {
    subtitle <- paste0(
      "Numbers in parentheses = N individually significant metabolites (FDR < 0.05)\n",
      pathway_col, " with \u2265 ", min_n, " measured metabolites shown"
    )
  }
  
  # --------------------------------
  # n_sig labels
  # --------------------------------
  
  labels_df <- scores_df %>%
    dplyr::filter(n_sig > 0) %>%
    dplyr::mutate(
      label_x = dplyr::if_else(
        weighted_score >= 0,
        weighted_score + (score_limit * 0.03),
        weighted_score - (score_limit * 0.03)
      ),
      label_hjust = dplyr::if_else(weighted_score >= 0, 0, 1)
    )
  
  # --------------------------------
  # Left annotation panel
  # --------------------------------
  
  anno_df <- scores_df %>%
    dplyr::filter(.fu == baseline_fu) %>%
    dplyr::distinct(.pathway, .color) %>%
    dplyr::mutate(.pathway = factor(.pathway, levels = row_order))
  
  anno_rect_df <- anno_df %>%
    dplyr::mutate(row_idx = as.integer(.pathway)) %>%
    dplyr::group_by(.color) %>%
    dplyr::summarise(
      ymin = min(row_idx) - 0.5,
      ymax = max(row_idx) + 0.5,
      .groups = "drop"
    )
  
  anno_label_df <- anno_rect_df %>%
    dplyr::mutate(
      mid_y         = (ymin + ymax) / 2,
      label_wrapped = stringr::str_wrap(.color, width = 12)
    )
  
  p_anno <- ggplot2::ggplot() +
    ggplot2::geom_rect(
      data = anno_rect_df,
      ggplot2::aes(
        xmin = 0, xmax = 1,
        ymin = ymin, ymax = ymax,
        fill = .color
      ),
      color = "white",
      linewidth = 0.8
    ) +
    ggplot2::geom_text(
      data = anno_label_df,
      ggplot2::aes(
        x     = 0.5,
        y     = mid_y,
        label = label_wrapped
      ),
      size        = base_size * 0.30,
      fontface    = "bold",
      color       = "white",
      hjust       = 0.5,
      lineheight  = 0.85,
      inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(values = color_map, guide = "none") +
    ggplot2::scale_y_continuous(
      limits = c(0.5, length(row_order) + 0.5),
      expand = c(0, 0)
    ) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.margin = ggplot2::margin(0, 2, 0, 0)
    )
  
  # --------------------------------
  # Main bar plot
  # --------------------------------
  
  p_main <- ggplot2::ggplot(
    scores_df,
    ggplot2::aes(
      x    = weighted_score,
      y    = .pathway,
      fill = .color
    )
  ) +
    ggplot2::geom_col(width = 0.75, alpha = 0.85) +
    ggplot2::geom_vline(
      xintercept = 0,
      color      = "grey30",
      linewidth  = 0.35
    ) +
    ggplot2::geom_text(
      data = labels_df,
      ggplot2::aes(
        x     = label_x,
        y     = .pathway,
        hjust = label_hjust,
        label = paste0("(", n_sig, ")")
      ),
      size        = 3.8,
      color       = "grey35",
      fontface    = "plain",
      inherit.aes = FALSE
    ) +
    ggplot2::facet_wrap(
      ~ .fu,
      nrow           = 1,
      strip.position = "top"
    ) +
    ggplot2::scale_fill_manual(
      values = color_map,
      guide  = "none"
    ) +
    ggplot2::scale_x_continuous(
      limits = x_limits,
      breaks = x_breaks,
      oob    = scales::squish   # clips bars at limit rather than dropping them
    ) +
    ggplot2::scale_y_discrete(limits = row_order) +
    ggplot2::labs(
      x        = x_axis_label,
      y        = NULL,
      title    = NULL,
      subtitle = NULL
    ) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      strip.text         = ggplot2::element_text(face = "bold", size = base_size + 2),
      strip.background   = ggplot2::element_rect(fill = "grey95", color = NA),
      axis.text.y        = ggplot2::element_text(size = base_size - 2, color = "grey15",
                                                 lineheight = 0.85),
      axis.text.x        = ggplot2::element_text(size = base_size - 2),
      axis.title.x       = ggplot2::element_text(size = base_size + 4, color = "grey35",
                                                 margin = ggplot2::margin(t = 6)),
      axis.line.y        = ggplot2::element_blank(),
      axis.ticks.y       = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_line(color = "grey92", linewidth = 0.3),
      legend.position    = "none",
      panel.spacing      = ggplot2::unit(0.8, "lines"),
      plot.margin        = ggplot2::margin(0, 5, 0, 0)
    )
  
  # --------------------------------
  # Combine annotation + main plot
  # --------------------------------
  
  p_combined <- patchwork::wrap_plots(
    p_anno, p_main,
    ncol   = 2,
    widths = c(0.15, 1)
  ) +
    patchwork::plot_annotation(
      title    = title,
      subtitle = if (show_subtitle) subtitle else NULL,
      theme    = ggplot2::theme(
        plot.title    = ggplot2::element_text(face = "bold", size = base_size + 8,
                                              hjust = 0),
        plot.subtitle = ggplot2::element_text(size = base_size + 2, color = "grey40",
                                              hjust = 0,
                                              margin = ggplot2::margin(b = 8))
      )
    )
  
  # --------------------------------
  # Save — auto-detect PDF vs raster from extension
  # --------------------------------
  
  if (!is.null(save_path)) {
    ext <- tolower(tools::file_ext(save_path))
    device <- if (ext == "pdf") "pdf" else if (ext == "svg") "svg" else NULL
    
    if (ext == "pdf") {
      # PDF ignores dpi; omit to suppress warnings
      ggplot2::ggsave(
        filename = save_path,
        plot     = p_combined,
        device   = "pdf",
        width    = width,
        height   = height
      )
    } else {
      ggplot2::ggsave(
        filename = save_path,
        plot     = p_combined,
        width    = width,
        height   = height,
        dpi      = dpi
      )
    }
    message("Saved: ", save_path)
  }
  
  invisible(list(
    plot   = p_combined,
    anno   = p_anno,
    main   = p_main,
    scores = scores_df
  ))
  
}