####################################
# Fig_04_MCA.R
#
# Metabolomic concordance analysis: CALERIE CR vs external MWAS signatures.
#
# ONE inclusion list is defined up front (SECTION 1). Everything downstream —
# individual correlations, FDR correction, and meta-analysis — operates on that
# same set. Nothing that is excluded from the main figure can enter the
# meta-analysis.
#
#   PATH A — Individual correlations (main figure)
#            15 signatures x 3 timepoints = 45 comparisons, BH-corrected
#
#   PATH B — Random-effects meta-analysis (k >= 3 within an outcome)
#            Built from the PATH A set only. Pooled p-values BH-corrected
#            within their own, separate family.
####################################

####################################
# Record the start time
####################################
start_time <- proc.time()


# ============================================================
# SETUP
# ============================================================

possible_code_dirs <- c(
  "/Users/as8146/Library/CloudStorage/OneDrive2-ColumbiaUniversityIrvingMedicalCenter/GCC - Anirudh_Sridharan/Projects/CALERIE/Project1/Code"
)

code_dir <- possible_code_dirs[file.exists(possible_code_dirs)][1]
if (is.na(code_dir)) {
  stop("Could not find CALERIE Project1/Code directory on this computer.")
}
setwd(code_dir)
message("Working directory set to: ", getwd())

source(file.path(code_dir, "00_setup", "00_paths.R"))
source(file.path(code_dir, "00_setup", "01_packages.R"))
source(file.path(code_dir, "00_setup", "02_source_functions.R"))


# ============================================================
# LOAD OBJECTS
# ============================================================

fig3_export <- readRDS(
  "../Output/Data/02_external_signatures/Fig3_export_objects.rds"
)
list2env(fig3_export, envir = .GlobalEnv)


# ============================================================
# SECTION 1 — INCLUSION (the single source of truth)
# ============================================================

# ---- 1.1 Study label renames -------------------------------
study_label_map <- c(
  "Survival (Monti)"     = "Mortality (Monti)",
  "CVD mortality (Wang)" = "Mortality-CVD (Wang)",
  "Longevity (Wang)"     = "Survival (Wang)"
)

spearman_summary_df <- spearman_summary_df %>%
  dplyr::mutate(
    study_label = as.character(dplyr::recode(study_label, !!!study_label_map))
  )

# ---- 1.2 The signatures reported in this paper --------------
# Ordered by OUTCOME, with publications nested inside each outcome.
# This vector sets the analysis set, the FDR family, and the panel order.

included_signatures <- c(
  # --- Ageing / survival ---
  "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)", "Age (Li)",
  "Survival (Wang)",
  
  # --- Cardiometabolic disease ---
  "BMI (Li)", "BMI (Tessier)",
  "T2D (Li)", "T2D (Morze)",
  "GFR (Ghosh)", "GFR (Sekula)",
  
  # --- Behaviour ---
  "Sedentary lifestyle (Li)", "Sedentary lifestyle (Tessier)",
  "Smoking (Li)", "Smoking (Tessier)"
)

# ---- 1.3 Excluded signatures, with reasons ------------------
# Kept here as documentation. These never enter any analysis below.
#
#   Age (Monti), Longevity (Monti), Mortality (Monti)   - LLFS families selected
#   Mortality (Wang), Mortality-CVD (Wang)                for exceptional survival /
#                                                         overlapping mortality endpoints
#   Alcohol (Li), Alcohol (Tessier)                     - Tessier contrast is
#                                                         non-monotonic (low-moderate
#                                                         vs all others); dropped with
#                                                         Li for symmetry
#   SIE/MIE 0h/3h (+trained) (Olsen)  x8                - acute exercise response,
#                                                         different question, not in
#                                                         the main figure

excluded_signatures <- setdiff(
  unique(spearman_summary_df$study_label),
  included_signatures
)
message("Excluded signatures (", length(excluded_signatures), "): ",
        paste(excluded_signatures, collapse = ", "))

# ---- 1.4 Hard filter: mca_df is the only input downstream ---
missing_sigs <- setdiff(included_signatures, unique(spearman_summary_df$study_label))
if (length(missing_sigs) > 0) {
  stop("Signatures listed in included_signatures but absent from the data: ",
       paste(missing_sigs, collapse = ", "))
}

mca_df <- spearman_summary_df %>%
  dplyr::filter(study_label %in% included_signatures) %>%
  dplyr::mutate(
    study_label = factor(study_label, levels = included_signatures),
    fu_plot     = factor(fu_plot, levels = c("6M", "12M", "24M"))
  )

message("mca_df: ", dplyr::n_distinct(mca_df$study_label), " signatures x ",
        dplyr::n_distinct(mca_df$fu_plot), " timepoints = ", nrow(mca_df), " comparisons")


# ============================================================
# SECTION 2 — MAPS AND LABELS (included signatures only)
# ============================================================

# ---- 2.1 Phenotype groups + colours ------------------------
phenotype_map <- c(
  "Age (Darst)"                   = "Aging",
  "Age (Bunning)"                 = "Aging",
  "Age (Sebastiani)"              = "Aging",
  "Age (Li)"                      = "Aging",
  "Survival (Wang)"               = "Survival",
  "T2D (Li)"                      = "Cardiometabolic",
  "T2D (Morze)"                   = "Cardiometabolic",
  "GFR (Ghosh)"                   = "Cardiometabolic",
  "GFR (Sekula)"                  = "Cardiometabolic",
  "BMI (Li)"                      = "Obesity",
  "BMI (Tessier)"                 = "Obesity",
  "Sedentary lifestyle (Li)"      = "Lifestyle",
  "Sedentary lifestyle (Tessier)" = "Lifestyle",
  "Smoking (Li)"                  = "Lifestyle",
  "Smoking (Tessier)"             = "Lifestyle"
)

phenotype_cols <- c(
  "Obesity"         = "#2B2B2B",
  "Cardiometabolic" = "#A50026",
  "Lifestyle"       = "#B8860B",
  "Aging"           = "#2D6A4F",
  "Survival"        = "#1A6B8A"
)

meta_phenotype_cols <- c(
  "Cardiometabolic" = "#A50026",
  "Lifestyle"       = "#B8860B",
  "Aging"           = "#2D6A4F"
)

# ---- 2.2 Panel (facet) labels for PATH A -------------------
facet_label_map_indiv <- c(
  # Ageing / survival
  "Age (Darst)"                   = "CR vs Age (Darst)",
  "Age (Bunning)"                 = "CR vs Age (Bunning)",
  "Age (Sebastiani)"              = "CR vs Age (Sebastiani)",
  "Age (Li)"                      = "CR vs Age (Li)",
  "Survival (Wang)"               = "CR vs Survival (Wang)",
  # Obesity
  "BMI (Li)"                      = "CR vs BMI (Li)",
  "BMI (Tessier)"                 = "CR vs BMI (Tessier)",
  # Cardiometabolic disease
  "T2D (Li)"                      = "CR vs T2D (Li)",
  "T2D (Morze)"                   = "CR vs T2D (Morze)",
  "GFR (Ghosh)"                   = "CR vs GFR (Ghosh)",
  "GFR (Sekula)"                  = "CR vs GFR (Sekula)",
  # Behaviour
  "Sedentary lifestyle (Li)"      = "CR vs Sedentary\nlifestyle (Li)",
  "Sedentary lifestyle (Tessier)" = "CR vs Sedentary\nlifestyle (Tessier)",
  "Smoking (Li)"                  = "CR vs Smoking (Li)",
  "Smoking (Tessier)"             = "CR vs Smoking\n(Tessier)"
)

stopifnot(setequal(names(facet_label_map_indiv), included_signatures))

# ---- 2.3 Outcome map for PATH B ----------------------------
# Signatures with no entry here (Survival (Wang), k = 1) cannot be pooled
# and are reported individually only.
outcome_map_meta <- c(
  "Age (Darst)"                   = "Chronological age",
  "Age (Bunning)"                 = "Chronological age",
  "Age (Sebastiani)"              = "Chronological age",
  "Age (Li)"                      = "Chronological age",
  "BMI (Li)"                      = "BMI",
  "BMI (Tessier)"                 = "BMI",
  "T2D (Li)"                      = "T2D",
  "T2D (Morze)"                   = "T2D",
  "GFR (Ghosh)"                   = "GFR",
  "GFR (Sekula)"                  = "GFR",
  "Sedentary lifestyle (Li)"      = "Sedentary lifestyle",
  "Sedentary lifestyle (Tessier)" = "Sedentary lifestyle",
  "Smoking (Li)"                  = "Smoking",
  "Smoking (Tessier)"             = "Smoking"
)

facet_label_map_meta <- c(
  "Chronological age"   = "CR vs Chronological age",
  "T2D"                 = "CR vs T2D",
  "GFR"                 = "CR vs GFR",
  "BMI"                 = "CR vs BMI",
  "Sedentary lifestyle" = "CR vs Sedentary lifestyle",
  "Smoking"             = "CR vs Smoking"
)

meta_phenotype_map <- c(
  "Chronological age"   = "Aging",
  "T2D"                 = "Cardiometabolic",
  "GFR"                 = "Cardiometabolic",
  "BMI"                 = "Obesity",
  "Sedentary lifestyle" = "Lifestyle",
  "Smoking"             = "Lifestyle"
)

# Preferred left-to-right panel order; intersected with what survives k >= 3
outcome_order_pref <- c(
  "Chronological age", "BMI", "GFR", "T2D", "Sedentary lifestyle", "Smoking"
)

# ---- 2.4 Legend helper for PATH A bar plots ----------------
all_phenotype_breaks <- names(phenotype_cols)

dummy_df <- data.frame(
  phenotype = factor(all_phenotype_breaks, levels = all_phenotype_breaks)
)


# ============================================================
# SECTION 3 — PATH A: INDIVIDUAL CORRELATIONS (main figure)
# ============================================================

# ---- A1. Significance marks --------------------------------
# One BH family: every signature x timepoint in mca_df.
# SIG_MODE controls what the asterisks mean:
#   "fdr"  - BH-corrected q-values only           (recommended)
#   "raw"  - uncorrected p-values
#   "both" - "*" for q < 0.05, "+" for nominal P < 0.05 only
SIG_MODE <- "fdr"

indiv_df <- mca_df %>%
  dplyr::mutate(
    fdr_t = stats::p.adjust(spearman_p_t, method = "BH")
  )

message("PATH A FDR family: ", nrow(indiv_df), " tests")

indiv_df <- indiv_df %>%
  dplyr::mutate(
    sig_label = switch(
      SIG_MODE,
      "fdr" = dplyr::case_when(
        fdr_t < 0.001 ~ "***",
        fdr_t < 0.01  ~ "**",
        fdr_t < 0.05  ~ "*",
        TRUE          ~ ""
      ),
      "raw" = dplyr::case_when(
        spearman_p_t < 0.001 ~ "***",
        spearman_p_t < 0.01  ~ "**",
        spearman_p_t < 0.05  ~ "*",
        TRUE                 ~ ""
      ),
      "both" = dplyr::case_when(
        fdr_t        < 0.05 ~ "*",
        spearman_p_t < 0.05 ~ "+",
        TRUE                ~ ""
      ),
      stop("SIG_MODE must be one of 'fdr', 'raw', 'both'")
    )
  )

# ---- A2. Build the bar plot dataframe ----------------------
bar_plot_df <- indiv_df %>%
  dplyr::mutate(
    phenotype = unname(phenotype_map[as.character(study_label)]),
    phenotype = factor(phenotype, levels = names(phenotype_cols)),
    panel_label = unname(facet_label_map_indiv[as.character(study_label)]),
    panel_label = factor(panel_label, levels = unname(facet_label_map_indiv))
  )

if (any(is.na(bar_plot_df$phenotype)) || any(is.na(bar_plot_df$panel_label))) {
  stop("phenotype_map / facet_label_map_indiv do not cover every included signature.")
}

# ---- A3. Metabolite counts per comparison ------------------
n_lab_indiv <- bar_plot_df %>%
  dplyr::group_by(panel_label) %>%
  dplyr::summarise(
    n_lo = min(n_overlap),
    n_hi = max(n_overlap),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    label = dplyr::if_else(
      n_lo == n_hi,
      sprintf("%d shared mets", n_lo),
      sprintf("%d-%d shared mets", n_lo, n_hi)
    )
  )

# returns a geom, filtered + releveled to match whichever panel it joins
n_label_layer <- function(keep_labels, y_pos = -0.85) {
  d <- n_lab_indiv %>%
    dplyr::filter(as.character(panel_label) %in% keep_labels) %>%
    dplyr::mutate(panel_label = factor(panel_label, levels = keep_labels))
  ggplot2::geom_text(
    data = d,
    ggplot2::aes(x = 0.45, y = y_pos, label = label),
    inherit.aes = FALSE,
    hjust = 0, vjust = 0, size = 2.1, colour = "grey20"
  )
}

# ---- A4. Shared bar plot theme -----------------------------
bar_plot_theme <- function() {
  ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      strip.text         = ggplot2::element_text(size = 8, face = "bold"),
      strip.background   = ggplot2::element_rect(fill = "grey95", color = NA),
      axis.text.x        = ggplot2::element_text(size = 7, face = "bold"),
      axis.text.y        = ggplot2::element_text(size = 8),
      axis.title.y       = ggplot2::element_text(face = "bold", size = 9),
      axis.line.x        = ggplot2::element_blank(),
      axis.ticks.x       = ggplot2::element_blank(),
      panel.grid.major   = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.spacing.x    = ggplot2::unit(0.6, "lines"),
      panel.spacing.y    = ggplot2::unit(0.6, "lines"),
      legend.position    = "bottom",
      legend.title       = ggplot2::element_text(size = 9, face = "bold"),
      legend.text        = ggplot2::element_text(size = 8),
      legend.key.size    = ggplot2::unit(0.5, "cm")
    )
}

# ---- A5. Helper: build one bar panel -----------------------
make_bar_panel <- function(keep_labels, nrow = 1,
                           show_fill_legend = FALSE,
                           add_legend_dummy = FALSE) {
  
  d <- bar_plot_df %>%
    dplyr::filter(as.character(panel_label) %in% keep_labels) %>%
    dplyr::mutate(panel_label = factor(panel_label, levels = keep_labels))
  
  p <- ggplot2::ggplot(
    d,
    ggplot2::aes(x = fu_plot, y = spearman_rho_t, fill = phenotype, alpha = fu_plot)
  )
  
  # zero-width bars so the full fill legend renders even when a panel
  # contains only a subset of the phenotype groups
  if (add_legend_dummy) {
    p <- p + ggplot2::geom_col(
      data = dummy_df,
      ggplot2::aes(x = "6M", y = 0, fill = phenotype),
      width = 0, inherit.aes = FALSE
    )
  }
  
  p +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::geom_hline(yintercept = 0, color = "grey30", linewidth = 0.3) +
    ggplot2::geom_text(
      ggplot2::aes(
        label = sig_label,
        y     = dplyr::if_else(spearman_rho_t >= 0,
                               spearman_rho_t + 0.03,
                               spearman_rho_t - 0.03),
        vjust = dplyr::if_else(spearman_rho_t >= 0, 0, 1)
      ),
      size = 5, colour = "black", alpha = 1, show.legend = FALSE
    ) +
    n_label_layer(keep_labels) +
    ggplot2::facet_wrap(~ panel_label, nrow = nrow) +
    ggplot2::scale_fill_manual(
      values = phenotype_cols,
      name   = "External MWAS Group",
      breaks = all_phenotype_breaks,
      drop   = FALSE,
      guide  = if (show_fill_legend) "legend" else "none"
    ) +
    ggplot2::scale_alpha_manual(
      values = c("6M" = 1.0, "12M" = 0.65, "24M" = 0.35),
      name   = "CALERIE follow-up",
      guide  = ggplot2::guide_legend(override.aes = list(fill = "grey50"))
    ) +
    ggplot2::scale_y_continuous(
      limits = c(-0.90, 0.45),
      breaks = seq(-0.6, 0.4, by = 0.2),
      labels = function(x) sprintf("%.1f", x)
    ) +
    ggplot2::labs(x = NULL, y = "Spearman rho") +
    bar_plot_theme()
}

# ---- A6. Panel label groups --------------------------------
aging_labels <- unname(facet_label_map_indiv[c(
  "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)", "Age (Li)"
)])

survival_labels <- unname(facet_label_map_indiv["Survival (Wang)"])

cardio_labels <- unname(facet_label_map_indiv[c(
  "BMI (Li)", "BMI (Tessier)",
  "GFR (Ghosh)", "GFR (Sekula)",
  "T2D (Li)", "T2D (Morze)",
  "Sedentary lifestyle (Li)", "Sedentary lifestyle (Tessier)",
  "Smoking (Li)", "Smoking (Tessier)"
)])

stopifnot(
  length(c(aging_labels, survival_labels, cardio_labels)) ==
    length(included_signatures)
)

# ---- A7. Build panels --------------------------------------
p_bar_cardio   <- make_bar_panel(cardio_labels,   nrow = 2,
                                 show_fill_legend = TRUE,
                                 add_legend_dummy = TRUE)
p_bar_aging    <- make_bar_panel(aging_labels,    nrow = 1)
p_bar_survival <- make_bar_panel(survival_labels, nrow = 1)

# ---- A8. Combined layout -----------------------------------
p_bar_aging_row <- patchwork::wrap_plots(
  p_bar_aging, p_bar_survival,
  ncol   = 2,
  widths = c(4, 1)
)

p_bar_all <- patchwork::wrap_plots(
  p_bar_cardio,
  p_bar_aging_row,
  ncol    = 1,
  heights = c(2, 1)
) +
  patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

# ---- A9. Save ----------------------------------------------
# ggplot2::ggsave(
#   "../Output/Manuscript/01_figs/Fig_MCA_individual.pdf",
#   p_bar_all, width = 9, height = 5, device = "pdf"
# )
ggplot2::ggsave(
  "../Output/Manuscript/01_figs/Fig_4_MCA.png",
  p_bar_all, width = 9, height = 5, dpi = 300
)

# Survival panel on its own (inset version)
p_bar_survival_single <- p_bar_survival +
  ggplot2::theme(
    legend.position  = "none",
    legend.direction = "horizontal",
    legend.title     = ggplot2::element_text(size = 5, face = "bold"),
    legend.text      = ggplot2::element_text(size = 5),
    legend.key.size  = ggplot2::unit(0.25, "cm"),
    legend.margin    = ggplot2::margin(t = -2),
    strip.text       = ggplot2::element_text(size = 6, face = "bold",
                                             lineheight = 0.95),
    plot.margin      = ggplot2::margin(4, 6, 4, 4)
  )

# ggplot2::ggsave(
#   "../Output/Manuscript/01_figs/Fig_MCA_individual_survival.pdf",
#   p_bar_survival_single, width = 1.5, height = 1.8, device = "pdf"
# )
# ggplot2::ggsave(
#   "../Output/Manuscript/01_figs/Fig_MCA_individual_survival.png",
#   p_bar_survival_single, width = 1.5, height = 1.8, dpi = 300
# )

# ---- A10. Source data --------------------------------------
# fdr_t was adjusted over all 45 comparisons in this file; state that in the
# figure legend so a reviewer recomputing BH from these rows gets the same q.
source_data_indiv <- indiv_df %>%
  dplyr::arrange(study_label, fu_plot) %>%
  dplyr::select(
    study_label, comparison_label, fu_plot,
    n_overlap,
    spearman_rho_t, spearman_p_t, fdr_t,
    n_external_fdr05, n_calerie_fdr05, n_both_fdr05,
    count_str_t
  )

write.csv(
  source_data_indiv,
  "../Output/Manuscript/03_supplementary/SourceData_Fig_4_MCA.csv",
  row.names = FALSE
)


# ============================================================
# SECTION 4 — PATH B: META-ANALYSIS (k >= 3, PATH A set only)
# ============================================================

# ---- B1. Assemble meta input from mca_df -------------------
# Lookup (not dplyr::recode) so unmapped signatures become NA and are dropped,
# rather than silently passing through as their own label.
meta_input_df <- mca_df %>%
  dplyr::mutate(
    outcome = unname(outcome_map_meta[as.character(study_label)])
  ) %>%
  dplyr::filter(!is.na(outcome)) %>%
  dplyr::group_by(outcome, fu_plot) %>%
  dplyr::filter(dplyr::n() >= 3) %>%   # k < 3 is reported individually only
  dplyr::ungroup()

meta_k_summary <- meta_input_df %>%
  dplyr::count(outcome, fu_plot, name = "k")
print(meta_k_summary)

if (nrow(meta_input_df) == 0) {
  warning("No outcome reaches k >= 3; skipping PATH B.")
} else {
  
  # ---- B2. Random-effects meta-analysis per outcome x timepoint ----
  meta_results <- meta_input_df %>%
    dplyr::group_by(outcome, fu_plot) %>%
    dplyr::group_modify(~ {
      fit <- metafor::rma(
        yi     = atanh(.x$spearman_rho_t),
        sei    = 1 / sqrt(.x$n_overlap - 3),
        method = "REML",
        test = "knha"   # Knapp-Hartung; widens CIs, safer at small k
      )
      tibble::tibble(
        n_signatures   = nrow(.x),
        pooled_z       = fit$beta[1],
        pooled_z_ci_lo = fit$ci.lb,
        pooled_z_ci_hi = fit$ci.ub,
        pooled_rho     = tanh(fit$beta[1]),
        pooled_rho_lo  = tanh(fit$ci.lb),
        pooled_rho_hi  = tanh(fit$ci.ub),
        p_value        = fit$pval,
        Q_stat         = fit$QE,
        Q_pval         = fit$QEp,
        I2             = fit$I2
      )
    }) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(
      # Separate BH family from PATH A: these are pooled estimates, and they
      # are not independent of the individual comparisons they summarise.
      fdr = stats::p.adjust(p_value, method = "BH"),
      sig_label = dplyr::case_when(
        fdr < 0.001 ~ "***",
        fdr < 0.01  ~ "**",
        fdr < 0.05  ~ "*",
        TRUE        ~ ""
      ),
      meta_phenotype = unname(meta_phenotype_map[outcome]),
      excl0          = pooled_rho_lo > 0 | pooled_rho_hi < 0
    )
  
  message("PATH B FDR family: ", nrow(meta_results), " pooled tests")
  
  outcome_levels_meta <- intersect(outcome_order_pref, unique(meta_results$outcome))
  
  # ---- B3. Meta-analysis panel -----------------------------
  make_meta_panel <- function(outcome_levels, nrow = 1,
                              ncol = length(outcome_levels)) {
    
    meta_results %>%
      dplyr::filter(outcome %in% outcome_levels) %>%
      dplyr::mutate(outcome = factor(outcome, levels = outcome_levels)) %>%
      ggplot2::ggplot(
        ggplot2::aes(x = pooled_rho, y = fu_plot, color = meta_phenotype)
      ) +
      ggplot2::geom_vline(
        xintercept = 0, linetype = "dashed",
        color = "grey40", linewidth = 0.4
      ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(xmin = pooled_rho_lo, xmax = pooled_rho_hi),
        width = 0.18, linewidth = 0.6, orientation = "y"
      ) +
      ggplot2::geom_point(
        ggplot2::aes(shape = excl0),
        fill = "white", size = 1.8, stroke = 0.8
      ) +
      ggplot2::geom_text(
        ggplot2::aes(x = pooled_rho_hi + 0.06, label = sig_label),
        size = 3.5, hjust = 0, show.legend = FALSE
      ) +
      ggplot2::facet_wrap(
        ~ outcome,
        nrow     = nrow,
        ncol     = ncol,
        labeller = ggplot2::labeller(outcome = facet_label_map_meta)
      ) +
      ggplot2::scale_color_manual(
        values = meta_phenotype_cols,
        name   = "External MWAS Group"
      ) +
      ggplot2::scale_shape_manual(
        values = c(`TRUE` = 16, `FALSE` = 21),
        labels = c(`TRUE` = "CI excludes 0", `FALSE` = "CI includes 0"),
        name   = NULL
      ) +
      ggplot2::guides(
        color = ggplot2::guide_legend(
          order = 1, ncol = 2,
          override.aes = list(shape = 16, size = 3)
        ),
        shape = ggplot2::guide_legend(
          order = 2,
          override.aes = list(color = "grey30", size = 2.8)
        )
      ) +
      ggplot2::scale_y_discrete(limits = rev(c("6M", "12M", "24M"))) +
      ggplot2::scale_x_continuous(
        limits = c(-0.7, 0.9),
        breaks = seq(-0.6, 1.0, by = 0.2),
        labels = function(x) sprintf("%.1f", x)
      ) +
      ggplot2::labs(x = "Pooled Spearman rho (95% CI)", y = NULL) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(
        strip.text           = ggplot2::element_text(size = 8, face = "bold"),
        strip.background     = ggplot2::element_rect(fill = "grey95", color = NA),
        axis.text.y          = ggplot2::element_text(size = 8, face = "bold"),
        axis.text.x          = ggplot2::element_text(size = 7, angle = 45, hjust = 1),
        axis.title.x         = ggplot2::element_text(size = 8, face = "bold",
                                                     margin = ggplot2::margin(t = 10)),
        panel.grid.major.x   = ggplot2::element_line(color = "grey92", linewidth = 0.3),
        panel.grid.major.y   = ggplot2::element_blank(),
        panel.grid.minor     = ggplot2::element_blank(),
        panel.spacing.y      = ggplot2::unit(0.3, "lines"),
        panel.spacing.x      = ggplot2::unit(0.5, "lines"),
        plot.margin          = ggplot2::margin(4, 25, 4, 4),
        legend.position      = "none",
        legend.box           = "vertical",
        legend.box.spacing   = ggplot2::unit(12, "pt"),
        legend.spacing.y     = ggplot2::unit(8, "pt"),
        legend.margin        = ggplot2::margin(4, 0, 4, 0),
        legend.key.spacing.x = ggplot2::unit(4, "pt"),
        legend.key.spacing.y = ggplot2::unit(4, "pt"),
        legend.key.width     = ggplot2::unit(0.3, "cm"),
        legend.key.size      = ggplot2::unit(0.5, "cm"),
        legend.title         = ggplot2::element_text(size = 9, face = "bold"),
        legend.text          = ggplot2::element_text(size = 8,
                                                     margin = ggplot2::margin(l = 1, r = 4))
      )
  }
  
  p_meta_all <- make_meta_panel(outcome_levels_meta, nrow = 1)
  
  # ---- B4. Save --------------------------------------------
  meta_w <- max(2.5, 2.0 * length(outcome_levels_meta))
  
  # ggplot2::ggsave(
  #   "../Output/Manuscript/03_supplementary/SF_MCA_meta.pdf",
  #   p_meta_all, width = meta_w, height = 1.5, dpi = 300
  # )
  ggplot2::ggsave(
    "../Output/Manuscript/03_supplementary/00_tbd/SF_xx_MCA_meta.png",
    p_meta_all, width = meta_w, height = 1.5, dpi = 300
  )
  
  # ---- B5. Source data -------------------------------------
  source_data_meta <- meta_results %>%
    dplyr::arrange(factor(outcome, levels = outcome_levels_meta), fu_plot) %>%
    dplyr::select(
      outcome, fu_plot, n_signatures,
      pooled_rho, pooled_rho_lo, pooled_rho_hi,
      pooled_z, pooled_z_ci_lo, pooled_z_ci_hi,
      p_value, fdr,
      Q_stat, Q_pval, I2
    )
  
  # write.csv(
  #   source_data_meta,
  #   "../Output/Manuscript/03_supplementary/SourceData_SF_xx_MCA_meta.csv",
  #   row.names = FALSE
  # )
}


# ============================================================
# SECTION 5 — VERIFICATION
# ============================================================

cat("\n--- MCA run summary ---\n")
cat("Signatures included:        ", length(included_signatures), "\n")
cat("Signatures excluded:        ", length(excluded_signatures), "\n")
cat("PATH A comparisons (BH fam):", nrow(indiv_df), "\n")
cat("PATH A q < 0.05:            ", sum(indiv_df$fdr_t < 0.05), "\n")
cat("PATH A nominal P < 0.05:    ", sum(indiv_df$spearman_p_t < 0.05), "\n")
if (exists("meta_results")) {
  cat("PATH B pooled outcomes:     ", dplyr::n_distinct(meta_results$outcome), "\n")
  cat("PATH B tests (BH family):   ", nrow(meta_results), "\n")
  cat("PATH B q < 0.05:            ", sum(meta_results$fdr < 0.05), "\n")
}
cat("Significance mode:          ", SIG_MODE, "\n\n")


####################################
# Record the end time
####################################
end_time   <- proc.time()
time_taken <- end_time - start_time
print(time_taken)