make_external_calerie_tstat_plot <- function(
    compare_df,
    fu_col = "calerie_fu_label",
    
    external_t_col,
    calerie_t_col = "calerie_t",
    
    external_fdr_col,
    calerie_fdr_col = "calerie_fdr05",
    
    metabolite_label_col = "calerie_metabolite_name",
    
    external_name = "External signature",
    calerie_name = "CALERIE FAST_omics_WAS",
    
    x_lab = NULL,
    y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
    plot_title = NULL,
    
    output_file = NULL,
    width = 12,
    height = 5.5,
    dpi = 300,
    
    label_both_fdr = TRUE,
    max_label_overlaps = 30,
    
    alpha_both_fdr = 0.95,
    alpha_other = 0.05
) {
  
  pacman::p_load(dplyr, ggplot2, ggrepel)
  
  # -----------------------------
  # Safety checks
  # -----------------------------
  
  needed_cols <- c(
    fu_col,
    external_t_col,
    calerie_t_col,
    external_fdr_col,
    calerie_fdr_col,
    metabolite_label_col
  )
  
  missing_cols <- setdiff(needed_cols, colnames(compare_df))
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in compare_df: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # -----------------------------
  # Defaults
  # -----------------------------
  
  if (is.null(x_lab)) {
    x_lab <- paste0(external_name, " t-statistic")
  }
  
  if (is.null(plot_title)) {
    plot_title <- paste0(external_name, " vs CALERIE CR plasma effects")
  }
  
  # -----------------------------
  # Prepare dataframe
  # -----------------------------
  
  plot_df <- compare_df %>%
    dplyr::mutate(
      external_t_plot = .data[[external_t_col]],
      calerie_t_plot = .data[[calerie_t_col]],
      external_fdr_plot = .data[[external_fdr_col]],
      calerie_fdr_plot = .data[[calerie_fdr_col]],
      metabolite_label_plot = .data[[metabolite_label_col]],
      fu_plot = .data[[fu_col]],
      
      same_sign_t = sign(external_t_plot) == sign(calerie_t_plot),
      opposite_sign_t = sign(external_t_plot) != sign(calerie_t_plot),
      
      Direction_match_t = dplyr::case_when(
        opposite_sign_t ~ "Opposite direction",
        same_sign_t ~ "Same direction",
        TRUE ~ "NA"
      ),
      Direction_match_t = factor(
        Direction_match_t,
        levels = c("Opposite direction", "Same direction", "NA")
      ),
      
      Sig_group = dplyr::case_when(
        external_fdr_plot & calerie_fdr_plot ~ "Both FDR < 0.05",
        TRUE ~ "Other"
      ),
      Sig_group = factor(
        Sig_group,
        levels = c("Other", "Both FDR < 0.05")
      )
    ) %>%
    dplyr::filter(
      !is.na(external_t_plot),
      !is.na(calerie_t_plot),
      is.finite(external_t_plot),
      is.finite(calerie_t_plot)
    )
  
  # -----------------------------
  # Summary table
  # -----------------------------
  
  safe_cor <- function(x, y, method = "spearman") {
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 3) return(NA_real_)
    cor(x[ok], y[ok], method = method)
  }
  
  safe_cor_p <- function(x, y, method = "spearman") {
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 3) return(NA_real_)
    cor.test(x[ok], y[ok], method = method, exact = FALSE)$p.value
  }
  
  safe_binom_p <- function(x, n) {
    if (is.na(x) || is.na(n) || n < 1) return(NA_real_)
    binom.test(x, n, p = 0.5)$p.value
  }
  
  summary_df <- plot_df %>%
    dplyr::group_by(fu_plot) %>%
    dplyr::summarise(
      n_overlap = dplyr::n(),
      
      n_opposite_sign_t = sum(opposite_sign_t, na.rm = TRUE),
      prop_opposite_sign_t = mean(opposite_sign_t, na.rm = TRUE),
      
      n_same_sign_t = sum(same_sign_t, na.rm = TRUE),
      prop_same_sign_t = mean(same_sign_t, na.rm = TRUE),
      
      n_external_fdr05 = sum(external_fdr_plot, na.rm = TRUE),
      n_calerie_fdr05 = sum(calerie_fdr_plot, na.rm = TRUE),
      n_both_fdr05 = sum(external_fdr_plot & calerie_fdr_plot, na.rm = TRUE),
      n_other = sum(!(external_fdr_plot & calerie_fdr_plot), na.rm = TRUE),
      
      spearman_rho_t = safe_cor(
        external_t_plot,
        calerie_t_plot,
        method = "spearman"
      ),
      spearman_p_t = safe_cor_p(
        external_t_plot,
        calerie_t_plot,
        method = "spearman"
      ),
      
      pearson_r_t = safe_cor(
        external_t_plot,
        calerie_t_plot,
        method = "pearson"
      ),
      pearson_p_t = safe_cor_p(
        external_t_plot,
        calerie_t_plot,
        method = "pearson"
      ),
      
      p_binom_opposite_t = safe_binom_p(n_opposite_sign_t, n_overlap),
      
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      spearman_p_t_bh = p.adjust(spearman_p_t, method = "BH"),
      pearson_p_t_bh = p.adjust(pearson_p_t, method = "BH"),
      p_binom_opposite_t_bh = p.adjust(p_binom_opposite_t, method = "BH"),
      count_str_t = sprintf(
        "n=%d | opposite=%d/%d | rho=%.2f | p=%.2g",
        n_overlap,
        n_opposite_sign_t,
        n_overlap,
        spearman_rho_t,
        spearman_p_t
      )
    )
  
  # -----------------------------
  # Join summary back for facet labels
  # -----------------------------
  
  plot_df <- plot_df %>%
    dplyr::left_join(
      summary_df %>%
        dplyr::select(fu_plot, count_str_t),
      by = "fu_plot"
    )
  
  # -----------------------------
  # Labels: only both-FDR hits
  # -----------------------------
  
  label_df <- plot_df %>%
    dplyr::filter(Sig_group == "Both FDR < 0.05") %>%
    dplyr::mutate(label = metabolite_label_plot)
  
  # -----------------------------
  # Alpha map: only Both-FDR vs Other
  # -----------------------------
  
  alpha_values <- c(
    "Other" = alpha_other,
    "Both FDR < 0.05" = alpha_both_fdr
  )
  
  # -----------------------------
  # Plot
  # -----------------------------
  
  p <- ggplot(
    plot_df,
    aes(
      x = external_t_plot,
      y = calerie_t_plot,
      color = Direction_match_t,
      alpha = Sig_group
    )
  ) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4) +
    geom_point(size = 2.0)
  
  if (label_both_fdr && nrow(label_df) > 0) {
    p <- p +
      ggrepel::geom_label_repel(
        data = label_df,
        aes(label = label),
        size = 2.6,
        box.padding = 0.4,
        point.padding = 0.2,
        max.overlaps = max_label_overlaps,
        min.segment.length = 0,
        force = 4,
        label.size = 0.1,
        label.r = unit(0.05, "lines"),
        label.padding = unit(0.1, "lines"),
        show.legend = FALSE
      )
  }
  
  p <- p +
    facet_wrap(~ fu_plot + count_str_t) +
    scale_color_manual(
      values = c(
        "Opposite direction" = "red",
        "Same direction" = "blue",
        "NA" = "grey80"
      )
    ) +
    scale_alpha_manual(values = alpha_values, drop = FALSE) +
    labs(
      title = plot_title,
      x = x_lab,
      y = y_lab,
      color = "Signed direction",
      alpha = "FDR significance"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14),
      plot.subtitle = element_text(size = 11),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      axis.text.x = element_text(size = 10),
      axis.text.y = element_text(size = 10),
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks.x = element_line(color = "black", linewidth = 0.4),
      axis.ticks.y = element_line(color = "black", linewidth = 0.4),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 10),
      legend.key.size = unit(0.35, "cm"),
      legend.position = "bottom",
      strip.text.x = element_text(size = 11)
    )
  
  # -----------------------------
  # Save
  # -----------------------------
  
  if (!is.null(output_file)) {
    dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
    safe_ggsave(
      output_file,
      p,
      width = width,
      height = height,
      dpi = dpi
    )
  }
  
  # return useful objects
  list(
    plot = p,
    summary = summary_df,
    plot_df = plot_df,
    label_df = label_df
  )
}