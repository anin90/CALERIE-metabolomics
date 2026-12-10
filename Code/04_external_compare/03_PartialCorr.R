####################################
# Fig_PartialCorr_v2.R
#
# Partial concordance: CR vs chronological-age signatures,
# adjusted for cardiometabolic / lifestyle signatures.
#
# Revision of ED_PartialCor_CR_vs_Age_allFU following Dan's comments:
#   - Age (Monti) dropped (it tracks the Monti longevity signature, rho = 0.96)
#   - Covariates restricted to T2D (Li), BMI (Li), Sedentary (Li)
#   - Three estimates shown per comparison:
#       MCA rho        = Fig.4b estimate, full CALERIE-by-age overlap
#       Unconditional  = same quantity on the three-way overlap
#       Partial        = adjusted for the covariate signature
#   - No minimum-n filter (n printed on every row instead)
#
# Does not supersede the exploratory script, which retains the
# eGFR and mortality covariates and all five age signatures.
#
# Outputs:
#   ST_PartialCor_CR_vs_Age_three_estimates.csv
#   ED_PartialCor_three_estimates.pdf/.png
#   ED_PartialCor_delta_v2.pdf/.png
####################################

start_time <- proc.time()

#################################
# Setup
#################################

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
source(file.path(code_dir, "functions", "partial_corr_helpers.R"))

set.seed(20261014)
n_boot    <- 1000
min_n     <- 20    # hard floor: Fisher z undefined below this

################################################
# Load
################################################

sf1_export <- readRDS("../Output/Data/02_external_signatures/SF1_export_objects.rds")

calerie_tstats <- sf1_export$all_calerie_external_compare %>%
  dplyr::distinct(refmet_standardized_name, calerie_fu_label, calerie_t)

# age signatures (Monti excluded by design)
darst_age_sig   <- readRDS("../Output/Data/02_external_signatures/Darst2019_age_signature_refmet_1per.rds")
bunning_age_sig <- readRDS("../Output/Data/02_external_signatures/Bunning2019_adult_age_signature_refmet_1per.rds")
seb_age_sig     <- readRDS("../Output/Data/02_external_signatures/Sebastiani2024_LLFS_age_signature_refmet_1per.rds")

li_trait_all <- readRDS("../Output/Data/02_external_signatures/Li2026_Trait_signature_refmet_1per.rds")
li_age_sig   <- li_trait_all %>% dplyr::filter(li_trait == "age")
li_bmi_sig   <- li_trait_all %>% dplyr::filter(li_trait == "bmi")
li_t2d_sig   <- readRDS("../Output/Data/02_external_signatures/Li2026_T2D_signature_refmet_1per.rds")

morze_t2d_sig        <- readRDS("../Output/Data/02_external_signatures/Morze2022_T2D_signature_refmet_1per.rds")
tessier_bmi_sig      <- readRDS("../Output/Data/02_external_signatures/Tessier2024_bmi_signature_refmet_1per.rds")
tessier_activity_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_activity_signature_refmet_1per.rds")

# sedentary — confirm the trait name before using it
message("Li traits available: ", paste(unique(li_trait_all$li_trait), collapse = ", "))
li_sed_trait <- grep("sedent|physical|activity|\\bpa\\b",
                     unique(li_trait_all$li_trait),
                     ignore.case = TRUE, value = TRUE)
if (length(li_sed_trait) != 1) {
  stop("Could not identify the Li sedentary/PA trait. Found: ",
       paste(li_sed_trait, collapse = ", "), ". Set li_sed_trait manually.")
}
message("Using Li sedentary trait: ", li_sed_trait)
li_sed_sig <- li_trait_all %>% dplyr::filter(li_trait == li_sed_trait)

# original MCA estimates (Fig.4b) — full CALERIE-by-age overlap
fig3_export <- readRDS("../Output/Data/02_external_signatures/Fig3_export_objects.rds")

################################################
# Analysis grid
################################################

age_sigs <- list(
  "Age (Darst)"      = darst_age_sig,
  "Age (Sebastiani)" = seb_age_sig,
  "Age (Bunning)"    = bunning_age_sig
  # "Age (Li)"         = li_age_sig
)

cov_sets <- list(
  "T2D (Li)"            = list(li_t2d_sig),
  "T2D (Morze)"         = list(morze_t2d_sig),
  "BMI (Li)"            = list(li_bmi_sig),
  "BMI (Tessier)"       = list(tessier_bmi_sig),
  "Sedentary (Li)"      = list(li_sed_sig),
  "Sedentary (Tessier)" = list(tessier_activity_sig)
)

fu_labels  <- c("6M", "12M", "24M")
age_levels <- names(age_sigs)
# cov_levels <- names(cov_sets)
cov_levels <- c("T2D (Li)", "BMI (Li)", "Sedentary (Li)",
                "T2D (Morze)", "BMI (Tessier)", "Sedentary (Tessier)")

run_grid <- function(cov_list_named, age_list_named) {
  purrr::map_dfr(fu_labels, function(fu) {
    purrr::map_dfr(names(age_list_named), function(age_name) {
      purrr::map_dfr(names(cov_list_named), function(cov_name) {
        d <- assemble_data(fu, age_list_named[[age_name]],
                           cov_list_named[[cov_name]], calerie_tstats)
        if (nrow(d) < min_n) {
          message("SKIP ", age_name, " | ", cov_name, " at ", fu, ": n = ", nrow(d))
          return(NULL)
        }
        message(age_name, " | ", cov_name, " at ", fu, ": ", nrow(d), " metabolites")
        partial_with_boot(d, B = n_boot) %>%
          dplyr::mutate(fu_plot = fu, age_sig = age_name,
                        covariate_set = cov_name, .before = 1)
      })
    })
  })
}

message("Running grid...")
partial_res <- run_grid(cov_sets, age_sigs)

################################################
# Join MCA estimates + analytic CIs
# Fisher z; assumes independent metabolites, as elsewhere
################################################

mca_df <- fig3_export$spearman_summary_df %>%
  dplyr::filter(study_label %in% age_levels) %>%
  dplyr::transmute(
    age_sig = as.character(study_label),
    fu_plot = as.character(fu_plot),
    mca_rho = spearman_rho_t,
    mca_n   = n_overlap,
    mca_lo  = tanh(atanh(spearman_rho_t) - 1.96 / sqrt(n_overlap - 3)),
    mca_hi  = tanh(atanh(spearman_rho_t) + 1.96 / sqrt(n_overlap - 3))
  )

est_df <- partial_res %>%
  dplyr::left_join(mca_df, by = c("age_sig", "fu_plot")) %>%
  dplyr::mutate(
    uncond_lo  = tanh(atanh(rho_unconditional) - 1.96 / sqrt(n_metabolites - 3)),
    uncond_hi  = tanh(atanh(rho_unconditional) + 1.96 / sqrt(n_metabolites - 3)),
    partial_lo = tanh(atanh(rho_partial) - 1.96 / sqrt(n_metabolites - 3 - k_covariates)),
    partial_hi = tanh(atanh(rho_partial) + 1.96 / sqrt(n_metabolites - 3 - k_covariates))
  )

if (any(is.na(est_df$mca_rho))) {
  warning("Some age x timepoint combinations had no matching MCA estimate.")
}

readr::write_csv(
  est_df,
  "../Output/Data/02_external_signatures/ST_PartialCor_CR_vs_Age_three_estimates.csv"
)

################################################
# Figure 1 — three estimates
################################################

est_levels <- c("MCA (full overlap)", "Unconditional", "Partial")

cov_levels_three <- c(
  "T2D (Li)", "T2D (Morze)",
  "BMI (Li)", "BMI (Tessier)",
  "Sedentary (Li)", "Sedentary (Tessier)"
)

est_labs <- c(
  "MCA (full overlap)" = "MCA (full overlap)",
  "Unconditional"      = "Unconditional",
  "Partial"            = "Partial"
)

three_long <- est_df %>%
  tidyr::pivot_longer(
    cols = c(mca_rho, rho_unconditional, rho_partial),
    names_to = "estimate", values_to = "rho"
  ) %>%
  dplyr::mutate(
    lo = dplyr::case_when(
      estimate == "mca_rho"           ~ mca_lo,
      estimate == "rho_unconditional" ~ uncond_lo,
      TRUE                            ~ partial_lo
    ),
    hi = dplyr::case_when(
      estimate == "mca_rho"           ~ mca_hi,
      estimate == "rho_unconditional" ~ uncond_hi,
      TRUE                            ~ partial_hi
    ),
    excl0 = lo > 0 | hi < 0,
    pt_fill = dplyr::case_when(
      !excl0                          ~ "white",
      estimate == "mca_rho"           ~ "#4A4A4A",
      estimate == "rho_unconditional" ~ "#2D6A4F",
      TRUE                            ~ "#B8860B"
    ),
    estimate = factor(
      dplyr::recode(estimate,
                    mca_rho           = "MCA (full overlap)",
                    rho_unconditional = "Unconditional",
                    rho_partial       = "Partial"),
      levels = est_levels
    ),
    
    # construct FIRST, from the raw covariate_set
    construct = dplyr::case_when(
      grepl("T2D", covariate_set) ~ "T2D",
      grepl("BMI", covariate_set) ~ "BMI",
      TRUE                        ~ "Sedentary"
    ),
    construct = factor(construct, levels = c("T2D", "BMI", "Sedentary")),
    
    age_sig       = factor(age_sig, levels = age_levels),
    covariate_set = factor(covariate_set, levels = cov_levels_three,
                           labels = c("Li", "Morze", "Li", "Tessier", "Li", "Tessier")),
    fu_plot       = factor(fu_plot, levels = rev(fu_labels))
  )

# three_long <- three_long %>%
#   dplyr::mutate(
#     construct = dplyr::case_when(
#       grepl("T2D", covariate_set)       ~ "T2D",
#       grepl("BMI", covariate_set)       ~ "BMI",
#       TRUE                              ~ "Sedentary"
#     ),
#     construct = factor(construct, levels = c("T2D", "BMI", "Sedentary"))
#   )

n_lab_three <- est_df %>%
  dplyr::group_by(age_sig, covariate_set) %>%
  dplyr::summarise(
    n_mca = dplyr::first(mca_n),
    n_lo  = min(n_metabolites),
    n_hi  = max(n_metabolites),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    label = dplyr::if_else(
      n_lo == n_hi,
      sprintf("CR & age: %d mets\nCR & age & cov: %d mets",
              n_mca, n_lo),
      sprintf("CR & age: %d mets\nCR & age & cov: %d-%d mets",
              n_mca, n_lo, n_hi)
    ),
    
    # construct FIRST, from the raw covariate_set
    construct = dplyr::case_when(
      grepl("T2D", covariate_set) ~ "T2D",
      grepl("BMI", covariate_set) ~ "BMI",
      TRUE                        ~ "Sedentary"
    ),
    construct = factor(construct, levels = c("T2D", "BMI", "Sedentary")),
    
    age_sig       = factor(age_sig, levels = age_levels),
    covariate_set = factor(covariate_set, levels = cov_levels_three,
                           labels = c("Li", "Morze", "Li", "Tessier", "Li", "Tessier"))
  )

p_three <- ggplot2::ggplot(
  three_long,
  ggplot2::aes(x = rho, y = fu_plot,
               colour = estimate, shape = estimate,
               group = estimate)          # <-- add this
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                      colour = "grey50", linewidth = 0.35) +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = lo, xmax = hi),
    width = 0, linewidth = 0.5, orientation = "y",
    position = ggplot2::position_dodge(width = 0.65)
  ) +
  ggplot2::geom_point(
    ggplot2::aes(fill = pt_fill),
    size = 2, stroke = 0.7,
    position = ggplot2::position_dodge(width = 0.65)
  ) +
  ggplot2::geom_label(                                     # <-- was geom_text
    data = n_lab_three,
    ggplot2::aes(x = -0.58, y = 0.15, label = label),
    inherit.aes = FALSE, hjust = 0, vjust = 0,
    size = 1.9, lineheight = 0.95, colour = "grey30",
    fill = "white", label.size = 0,
    label.padding = grid::unit(1.2, "pt")
  ) +
  # ggplot2::facet_grid(covariate_set ~ age_sig) +
  ggh4x::facet_nested(
    construct + covariate_set ~ age_sig,
    labeller = ggplot2::labeller(
      age_sig   = function(x) paste0("CR ~ ", x),
      construct = function(x) paste0("Covariate: ", x)
    )
  ) +
  ggplot2::scale_colour_manual(
    values = c("MCA (full overlap)" = "#4A4A4A",
               "Unconditional"      = "#2D6A4F",
               "Partial"            = "#B8860B"),
    labels = est_labs, name = NULL
  ) +
  ggplot2::scale_shape_manual(
    values = c("MCA (full overlap)" = 22,
               "Unconditional"      = 21,
               "Partial"            = 24),
    labels = est_labs, name = NULL
  ) +
  ggplot2::scale_fill_identity() +
  ggplot2::guides(
    colour = ggplot2::guide_legend(
      override.aes = list(fill = c("#4A4A4A", "#2D6A4F", "#B8860B"))
    )
  ) +
  ggplot2::scale_y_discrete(expand = ggplot2::expansion(add = c(1.1, 0.6))) +
  ggplot2::scale_x_continuous(breaks = seq(-0.4, 0.4, 0.2)) +
  ggplot2::coord_cartesian(xlim = c(-0.6, 0.6)) +
  ggplot2::labs(x = "Spearman rho (95% CI)", y = NULL) +
  ggplot2::theme_bw(base_size = 9) +
  ggplot2::theme(
    strip.text         = ggplot2::element_text(size = 7.5, face = "bold"),
    strip.background   = ggplot2::element_rect(fill = "grey95", colour = NA),
    axis.text.y        = ggplot2::element_text(size = 7.5, face = "bold"),
    axis.text.x        = ggplot2::element_text(size = 7),
    panel.grid.minor   = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.spacing      = ggplot2::unit(0.4, "lines"),
    legend.position    = "bottom",
    legend.text        = ggplot2::element_text(size = 7.5),
    legend.key.size    = ggplot2::unit(0.35, "cm")
  )

ggplot2::ggsave(
  "../Output/Figures/02_external_signatures/00_summary/ED_PartialCor_three_estimates.pdf",
  p_three, width = 8, height = 12, device = 'pdf'
)
# ggplot2::ggsave(
#   "../Output/Figures/02_external_signatures/00_summary/ED_PartialCor_three_estimates.png",
#   p_three, width = 9.5, height = 6, dpi = 300, type = "cairo"
# )

################################################
# Figure 2 — delta only
################################################

fu_offset <- c("6M" = 0.22, "12M" = 0, "24M" = -0.22)

delta_df <- partial_res %>%
  dplyr::mutate(
    excl0         = delta_hi < 0 | delta_lo > 0,
    fu_plot       = factor(fu_plot, levels = fu_labels),
    covariate_set = factor(covariate_set, levels = cov_levels,
                           labels = paste0("CR ~ age | ", cov_levels)),
    y             = match(age_sig, rev(age_levels)) + fu_offset[as.character(fu_plot)]
  )

n_lab_delta <- partial_res %>%
  dplyr::group_by(age_sig, covariate_set) %>%
  dplyr::summarise(n_lo = min(n_metabolites), n_hi = max(n_metabolites),
                   .groups = "drop") %>%
  tidyr::complete(age_sig = age_levels, covariate_set = cov_levels) %>%
  dplyr::mutate(
    label = dplyr::case_when(
      is.na(n_lo)  ~ "not estimable",
      n_lo == n_hi ~ sprintf("CR & age & cov: %d mets", n_lo),
      TRUE         ~ sprintf("CR & age & cov: %d-%d mets", n_lo, n_hi)
    ),
    covariate_set = factor(covariate_set, levels = cov_levels,
                           labels = paste0("CR ~ age | ", cov_levels)),
    y = match(age_sig, rev(age_levels))
  )

p_delta <- ggplot2::ggplot(delta_df) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                      colour = "grey50", linewidth = 0.35) +
  ggplot2::geom_segment(
    ggplot2::aes(x = delta_lo, xend = delta_hi, y = y, yend = y, colour = fu_plot),
    linewidth = 0.55
  ) +
  ggplot2::geom_point(
    ggplot2::aes(x = delta, y = y, colour = fu_plot, shape = excl0),
    fill = "white", size = 2, stroke = 0.7
  ) +
  ggplot2::geom_text(
    data = n_lab_delta,
    ggplot2::aes(x = 0.14, y = y, label = label),
    hjust = 0, size = 2.1, colour = "grey45"
  ) +
  ggplot2::facet_wrap(~ covariate_set, nrow = 2) +
  ggplot2::scale_colour_manual(
    values = c("6M" = "#0B3C5D", "12M" = "#328CC1", "24M" = "#9CC9E8"),
    name = "Follow-up"
  ) +
  ggplot2::scale_shape_manual(
    values = c(`TRUE` = 16, `FALSE` = 21),
    labels = c(`TRUE` = "CI excludes 0", `FALSE` = "CI includes 0"),
    name = NULL
  ) +
  ggplot2::scale_y_continuous(
    breaks = seq_along(age_levels),
    labels = rev(age_levels),
    expand = ggplot2::expansion(add = 0.5)
  ) +
  ggplot2::scale_x_continuous(breaks = c(-0.4, -0.2, 0, 0.2)) +
  ggplot2::coord_cartesian(xlim = c(-0.55, 0.72)) +
  ggplot2::labs(
    x = "Change in rho (partial - unconditional) with 95% bootstrap CIs, 1,000 metabolite resamples",
    y = NULL
  ) +
  ggplot2::theme_bw(base_size = 9) +
  ggplot2::theme(
    axis.title.x = ggplot2::element_text(size = 8, lineheight = 1.1),
    strip.text         = ggplot2::element_text(size = 8, face = "bold"),
    strip.background   = ggplot2::element_rect(fill = "grey95", colour = NA),
    panel.grid.minor   = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    legend.position    = "bottom"
  )

ggplot2::ggsave(
  "../Output/Figures/02_external_signatures/00_summary/ED_PartialCor_delta.pdf",
  p_delta, width = 8, height = 4, device = "pdf"
)
ggplot2::ggsave(
  "../Output/Figures/02_external_signatures/00_summary/ED_PartialCor_delta.png",
  p_delta, width = 8, height = 4, dpi = 300
)

#################################
# Record the end time
#################################
end_time <- proc.time()
print(end_time - start_time)