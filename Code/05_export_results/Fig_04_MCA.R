####################################
# Fig_04_MCA.R
#
# Metabolomic concordance analysis: CALERIE CR vs external association profiles.
#
# ONE inclusion list is defined up front (SECTION 1). Everything downstream --
# individual correlations, BH correction, and meta-analysis -- operates on that
# same set. Nothing that is excluded from the main figure can enter the
# meta-analysis.
#
#   PATH A - Individual correlations (main figure)
#            15 profiles x 3 timepoints = 45 comparisons, BH-corrected
#
#   PATH B - Random-effects meta-analysis (k >= 3 within an outcome)
#            Built from the PATH A set only. Pooled p-values BH-corrected
#            within their own, separate family.
#            NOT reported in the manuscript; retained for reviewer queries.
####################################

####################################
# Record the start time
####################################
start_time <- proc.time()


# ============================================================
# SETUP
# ============================================================

# Resolve the Code directory from wherever this is run, so a fresh clone
# of this repository works with no editing. Set CALERIE_CODE to override.
possible_code_dirs <- c(
  Sys.getenv("CALERIE_CODE"),
  file.path(getwd(), "Code"),
  getwd(),
  dirname(getwd()),
  dirname(dirname(getwd()))
)
possible_code_dirs <- possible_code_dirs[nzchar(possible_code_dirs)]
code_dir <- possible_code_dirs[
  file.exists(file.path(possible_code_dirs, "00_setup", "00_paths.R"))][1]
if (is.na(code_dir)) {
  stop("Could not find the Code directory. Run from the repository root, ",
       "or set CALERIE_CODE to its path.")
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
# SECTION 1 - INCLUSION (the single source of truth)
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

# ---- 1.2 The profiles reported in this paper ----------------
# Ordered by OUTCOME, with publications nested inside each outcome.
# This vector sets the analysis set, the BH family, and the panel order.

included_profiles <- c(
  # --- Chronological age / survival ---
  "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)", "Age (Li)",
  "Survival (Wang)",

  # --- Cardiometabolic risk / obesity risk ---
  "BMI (Li)", "BMI (Tessier)",
  "T2D (Li)", "T2D (Morze)",
  "GFR (Ghosh)", "GFR (Sekula)",

  # --- Lifestyle ---
  "Sedentary lifestyle (Li)", "Sedentary lifestyle (Tessier)",
  "Smoking (Li)", "Smoking (Tessier)"
)

# ---- 1.3 Excluded profiles, with reasons --------------------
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

excluded_profiles <- setdiff(
  unique(spearman_summary_df$study_label),
  included_profiles
)
message("Excluded profiles (", length(excluded_profiles), "): ",
        paste(excluded_profiles, collapse = ", "))

# ---- 1.4 Hard filter: mca_df is the only input downstream ---
missing_profiles <- setdiff(included_profiles, unique(spearman_summary_df$study_label))
if (length(missing_profiles) > 0) {
  stop("Profiles listed in included_profiles but absent from the data: ",
       paste(missing_profiles, collapse = ", "))
}

mca_df <- spearman_summary_df %>%
  dplyr::filter(study_label %in% included_profiles) %>%
  dplyr::mutate(
    study_label = factor(study_label, levels = included_profiles),
    fu_plot     = factor(fu_plot, levels = c("6M", "12M", "24M"))
  )

message("mca_df: ", dplyr::n_distinct(mca_df$study_label), " profiles x ",
        dplyr::n_distinct(mca_df$fu_plot), " timepoints = ", nrow(mca_df), " comparisons")


# ============================================================
# SECTION 2 - MAPS AND LABELS (included profiles only)
# ============================================================

# ---- 2.1 Domain groups + colours ---------------------------
# Domain names match Supplementary Table 1 section headings and the
# manuscript text: the domain is "Aging"; "Chronological age" is the
# outcome within it (see outcome_map below).
domain_map <- c(
  "Age (Darst)"                   = "Aging",
  "Age (Bunning)"                 = "Aging",
  "Age (Sebastiani)"              = "Aging",
  "Age (Li)"                      = "Aging",
  "Survival (Wang)"               = "Survival",
  "T2D (Li)"                      = "Cardiometabolic risk",
  "T2D (Morze)"                   = "Cardiometabolic risk",
  "GFR (Ghosh)"                   = "Cardiometabolic risk",
  "GFR (Sekula)"                  = "Cardiometabolic risk",
  "BMI (Li)"                      = "Obesity risk",
  "BMI (Tessier)"                 = "Obesity risk",
  "Sedentary lifestyle (Li)"      = "Lifestyle",
  "Sedentary lifestyle (Tessier)" = "Lifestyle",
  "Smoking (Li)"                  = "Lifestyle",
  "Smoking (Tessier)"             = "Lifestyle"
)

domain_cols <- c(
  "Obesity risk"         = "#2B2B2B",
  "Cardiometabolic risk" = "#A50026",
  "Lifestyle"            = "#B8860B",
  "Aging"                = "#2D6A4F",
  "Survival"             = "#1A6B8A"
)

meta_domain_cols <- c(
  "Cardiometabolic risk" = "#A50026",
  "Lifestyle"            = "#B8860B",
  "Aging"                = "#2D6A4F"
)

# ---- 2.2 Outcome labels (direction-explicit) ----------------
# Positive t in every external profile indicates the adverse direction,
# except survival. Panel labels state that direction so the figure can be
# read without the legend.
outcome_map <- c(
  "Age (Darst)"                   = "Older age",
  "Age (Bunning)"                 = "Older age",
  "Age (Sebastiani)"              = "Older age",
  "Age (Li)"                      = "Older age",
  "Survival (Wang)"               = "Survival to age 85 or older",
  "BMI (Li)"                      = "Higher BMI",
  "BMI (Tessier)"                 = "Higher BMI",
  "T2D (Li)"                      = "Incident type 2 diabetes",
  "T2D (Morze)"                   = "Incident type 2 diabetes",
  "GFR (Ghosh)"                   = "Lower eGFR",
  "GFR (Sekula)"                  = "Lower eGFR",
  "Sedentary lifestyle (Li)"      = "More sedentary behavior",
  "Sedentary lifestyle (Tessier)" = "More sedentary behavior",
  "Smoking (Li)"                  = "Current smoking",
  "Smoking (Tessier)"             = "Current smoking"
)

# ---- 2.3 Panel (facet) labels for PATH A -------------------
facet_label_map_indiv <- c(
  # Chronological age / survival
  "Age (Darst)"                   = "CR vs Older age (Darst)",
  "Age (Bunning)"                 = "CR vs Older age (Bunning)",
  "Age (Sebastiani)"              = "CR vs Older age\n(Sebastiani)",
  "Age (Li)"                      = "CR vs Older age (Li)",
  "Survival (Wang)"               = "CR vs Survival (Wang)",
  # Obesity risk
  "BMI (Li)"                      = "CR vs Higher BMI (Li)",
  "BMI (Tessier)"                 = "CR vs Higher BMI (Tessier)",
  # Cardiometabolic risk
  "T2D (Li)"                      = "CR vs Incident T2D (Li)",
  "T2D (Morze)"                   = "CR vs Incident T2D (Morze)",
  "GFR (Ghosh)"                   = "CR vs Lower eGFR (Ghosh)",
  "GFR (Sekula)"                  = "CR vs Lower eGFR (Sekula)",
  # Lifestyle
  "Sedentary lifestyle (Li)"      = "CR vs More sedentary\nbehavior (Li)",
  "Sedentary lifestyle (Tessier)" = "CR vs More sedentary\nbehavior (Tessier)",
  "Smoking (Li)"                  = "CR vs Current smoking\n(Li)",
  "Smoking (Tessier)"             = "CR vs Current smoking\n(Tessier)"
)

stopifnot(setequal(names(facet_label_map_indiv), included_profiles))
stopifnot(setequal(names(domain_map),            included_profiles))
stopifnot(setequal(names(outcome_map),           included_profiles))

# ---- 2.4 Outcome map for PATH B ----------------------------
# Profiles with no entry here (Survival (Wang), k = 1) cannot be pooled
# and are reported individually only.
outcome_map_meta <- c(
  "Age (Darst)"                   = "Chronological age",
  "Age (Bunning)"                 = "Chronological age",
  "Age (Sebastiani)"              = "Chronological age",
  "Age (Li)"                      = "Chronological age",
  "BMI (Li)"                      = "Higher BMI",
  "BMI (Tessier)"                 = "Higher BMI",
  "T2D (Li)"                      = "Incident type 2 diabetes",
  "T2D (Morze)"                   = "Incident type 2 diabetes",
  "GFR (Ghosh)"                   = "Lower eGFR",
  "GFR (Sekula)"                  = "Lower eGFR",
  "Sedentary lifestyle (Li)"      = "More sedentary behavior",
  "Sedentary lifestyle (Tessier)" = "More sedentary behavior",
  "Smoking (Li)"                  = "Current smoking",
  "Smoking (Tessier)"             = "Current smoking"
)

facet_label_map_meta <- c(
  "Chronological age"        = "CR vs Older age",
  "Incident type 2 diabetes" = "CR vs Incident T2D",
  "Lower eGFR"               = "CR vs Lower eGFR",
  "Higher BMI"               = "CR vs Higher BMI",
  "More sedentary behavior"  = "CR vs More sedentary behavior",
  "Current smoking"          = "CR vs Current smoking"
)

meta_domain_map <- c(
  "Chronological age"        = "Aging",
  "Incident type 2 diabetes" = "Cardiometabolic risk",
  "Lower eGFR"               = "Cardiometabolic risk",
  "Higher BMI"               = "Obesity risk",
  "More sedentary behavior"  = "Lifestyle",
  "Current smoking"          = "Lifestyle"
)

# Preferred left-to-right panel order; intersected with what survives k >= 3
outcome_order_pref <- c(
  "Chronological age", "Higher BMI", "Lower eGFR",
  "Incident type 2 diabetes", "More sedentary behavior", "Current smoking"
)

# ---- 2.5 Legend helper for PATH A bar plots ----------------
all_domain_breaks <- names(domain_cols)

dummy_df <- data.frame(
  domain = factor(all_domain_breaks, levels = all_domain_breaks)
)


# ============================================================
# SECTION 3 - PATH A: INDIVIDUAL CORRELATIONS (main figure)
# ============================================================

# ---- A1. Significance marks --------------------------------
# One BH family: every profile x timepoint in mca_df.
# SIG_MODE controls what the asterisks mean:
#   "fdr"  - BH-adjusted q-values only            (recommended)
#   "raw"  - uncorrected p-values
#   "both" - "*" for q < 0.05, "+" for nominal P < 0.05 only
SIG_MODE <- "fdr"

indiv_df <- mca_df %>%
  dplyr::mutate(
    q_t = stats::p.adjust(spearman_p_t, method = "BH")
  )

message("PATH A BH family: ", nrow(indiv_df), " tests")

indiv_df <- indiv_df %>%
  dplyr::mutate(
    sig_label = switch(
      SIG_MODE,
      "fdr" = dplyr::case_when(
        q_t < 0.001 ~ "***",
        q_t < 0.01  ~ "**",
        q_t < 0.05  ~ "*",
        TRUE        ~ ""
      ),
      "raw" = dplyr::case_when(
        spearman_p_t < 0.001 ~ "***",
        spearman_p_t < 0.01  ~ "**",
        spearman_p_t < 0.05  ~ "*",
        TRUE                 ~ ""
      ),
      "both" = dplyr::case_when(
        q_t          < 0.05 ~ "*",
        spearman_p_t < 0.05 ~ "+",
        TRUE                ~ ""
      ),
      stop("SIG_MODE must be one of 'fdr', 'raw', 'both'")
    )
  )

# ---- A2. Build the bar plot dataframe ----------------------
bar_plot_df <- indiv_df %>%
  dplyr::mutate(
    domain = unname(domain_map[as.character(study_label)]),
    domain = factor(domain, levels = names(domain_cols)),
    panel_label = unname(facet_label_map_indiv[as.character(study_label)]),
    panel_label = factor(panel_label, levels = unname(facet_label_map_indiv))
  )

if (any(is.na(bar_plot_df$domain)) || any(is.na(bar_plot_df$panel_label))) {
  stop("domain_map / facet_label_map_indiv do not cover every included profile.")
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
      legend.position      = "bottom",
      legend.title         = ggplot2::element_text(size = 7.5, face = "bold"),
      legend.text          = ggplot2::element_text(size = 7),
      legend.key.size      = ggplot2::unit(0.32, "cm"),
      legend.key.spacing.x = ggplot2::unit(4, "pt"),
      legend.spacing.x     = ggplot2::unit(6, "pt"),
      legend.box.spacing   = ggplot2::unit(4, "pt"),
      legend.margin        = ggplot2::margin(2, 0, 0, 0)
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
    ggplot2::aes(x = fu_plot, y = spearman_rho_t, fill = domain, alpha = fu_plot)
  )

  # zero-width bars so the full fill legend renders even when a panel
  # contains only a subset of the domains
  if (add_legend_dummy) {
    p <- p + ggplot2::geom_col(
      data = dummy_df,
      ggplot2::aes(x = "6M", y = 0, fill = domain),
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
      values = domain_cols,
      name   = "External metabolomic profile",
      breaks = all_domain_breaks,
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
    length(included_profiles)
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
# safe_ggsave(
#   "../Output/Manuscript/01_figs/Fig_MCA_individual.pdf",
#   p_bar_all, width = 9, height = 5, device = "pdf"
# )
safe_ggsave(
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

# safe_ggsave(
#   "../Output/Manuscript/01_figs/Fig_MCA_individual_survival.pdf",
#   p_bar_survival_single, width = 1.5, height = 1.8, device = "pdf"
# )
# safe_ggsave(
#   "../Output/Manuscript/01_figs/Fig_MCA_individual_survival.png",
#   p_bar_survival_single, width = 1.5, height = 1.8, dpi = 300
# )

# ---- A10. Source data --------------------------------------
# q_t was adjusted over all 45 comparisons in this file; state that in the
# figure legend so a reviewer recomputing BH from these rows gets the same q.
source_data_indiv <- indiv_df %>%
  dplyr::mutate(
    domain  = unname(domain_map[as.character(study_label)]),
    outcome = unname(outcome_map[as.character(study_label)])
  ) %>%
  dplyr::arrange(study_label, fu_plot) %>%
  dplyr::select(
    study_label, domain, outcome, fu_plot,
    n_overlap,
    spearman_rho_t, spearman_p_t, q_t,
    # The count of metabolites moving opposite ways used to exist only
    # inside the `count_str_t` plot label ("opposite=208/501"), where a
    # reader had to parse it out of a string. It is a result, so it gets
    # a column.
    n_opposite_sign_t,
    n_external_q05 = n_external_fdr05,
    n_calerie_q05  = n_calerie_fdr05,
    n_both_q05     = n_both_fdr05
  )

stopifnot(!anyNA(source_data_indiv$domain), !anyNA(source_data_indiv$outcome))

write.csv(
  source_data_indiv,
  "../Output/Manuscript/03_supplementary/SourceData_Fig_4_MCA.csv",
  row.names = FALSE
)


# ============================================================
# SECTION 4 - PATH B: META-ANALYSIS (k >= 3, PATH A set only)
#
# Not reported in the manuscript. Retained so the analysis can be
# produced on request during review.
# ============================================================

# ---- B1. Assemble meta input from mca_df -------------------
# Lookup (not dplyr::recode) so unmapped profiles become NA and are dropped,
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
        test   = "knha"   # Knapp-Hartung; widens CIs, safer at small k
      )
      tibble::tibble(
        n_profiles     = nrow(.x),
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
      q = stats::p.adjust(p_value, method = "BH"),
      sig_label = dplyr::case_when(
        q < 0.001 ~ "***",
        q < 0.01  ~ "**",
        q < 0.05  ~ "*",
        TRUE      ~ ""
      ),
      meta_domain = unname(meta_domain_map[outcome]),
      excl0       = pooled_rho_lo > 0 | pooled_rho_hi < 0
    )

  message("PATH B BH family: ", nrow(meta_results), " pooled tests")

  outcome_levels_meta <- intersect(outcome_order_pref, unique(meta_results$outcome))

  # ---- B3. Meta-analysis panel -----------------------------
  make_meta_panel <- function(outcome_levels, nrow = 1,
                              ncol = length(outcome_levels)) {

    meta_results %>%
      dplyr::filter(outcome %in% outcome_levels) %>%
      dplyr::mutate(outcome = factor(outcome, levels = outcome_levels)) %>%
      ggplot2::ggplot(
        ggplot2::aes(x = pooled_rho, y = fu_plot, color = meta_domain)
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
        values = meta_domain_cols,
        name   = "External metabolomic profile"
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
        panel.grid.major     = ggplot2::element_blank(),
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

  safe_ggsave(
    "../Output/Manuscript/03_supplementary/00_tbd/SF_xx_MCA_meta.png",
    p_meta_all, width = meta_w, height = 1.5, dpi = 300
  )

  # ---- B5. Source data -------------------------------------
  source_data_meta <- meta_results %>%
    dplyr::arrange(factor(outcome, levels = outcome_levels_meta), fu_plot) %>%
    dplyr::select(
      outcome, fu_plot, n_profiles,
      pooled_rho, pooled_rho_lo, pooled_rho_hi,
      pooled_z, pooled_z_ci_lo, pooled_z_ci_hi,
      p_value, q,
      Q_stat, Q_pval, I2
    )

  # write.csv(
  #   source_data_meta,
  #   "../Output/Manuscript/03_supplementary/00_tbd/SourceData_SF_xx_MCA_meta.csv",
  #   row.names = FALSE
  # )
}


# ============================================================
# SECTION 5 - VERIFICATION
# ============================================================

cat("\n--- MCA run summary ---\n")
cat("Profiles included:          ", length(included_profiles), "\n")
cat("Profiles excluded:          ", length(excluded_profiles), "\n")
cat("PATH A comparisons (BH fam):", nrow(indiv_df), "\n")
cat("PATH A q < 0.05:            ", sum(indiv_df$q_t < 0.05), "\n")
cat("PATH A nominal P < 0.05:    ", sum(indiv_df$spearman_p_t < 0.05), "\n")
if (exists("meta_results")) {
  cat("PATH B pooled outcomes:     ", dplyr::n_distinct(meta_results$outcome), "\n")
  cat("PATH B tests (BH family):   ", nrow(meta_results), "\n")
  cat("PATH B q < 0.05:            ", sum(meta_results$q < 0.05), "\n")
}
cat("Significance mode:          ", SIG_MODE, "\n\n")


####################################
# Record the end time
####################################
end_time   <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
