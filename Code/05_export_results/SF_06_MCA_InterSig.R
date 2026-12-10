################################################################################
# SF_06_MCA_InterSig.R
#
# Supplementary Fig. 6 — correlations between published chronological-age
# signatures and signatures of BMI, T2D risk and sedentary lifestyle.
#
# Computation lives in InterSig_Age_vs_cardiometabolic.R, which writes
# intersig_stats (all 30 age-by-outcome comparisons, FDR-corrected together).
# This script only loads that object and renders the figure.
#
# Output: ../Output/Manuscript/03_supplementary/
#           SF_6_MCA_age_vs_other.png
#           SourceData_SF_6_MCA_age_vs_other.csv
################################################################################

################################################################################
# Record the start time
################################################################################
start_time <- proc.time()

################################################################################
# Setup
################################################################################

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

################################################################################
# Paths
################################################################################

path_intersig <- file.path(
  "../Output/Data/02_external_signatures",
  "InterSig_Age_vs_cardiometabolic.rds"
)

supp_dir <- "../Output/Manuscript/03_supplementary"
fig_dir  <- "../Output/Figures/02_external_signatures/00_summary"

if (!file.exists(path_intersig)) {
  stop("Missing ", path_intersig,
       " — run InterSig_Age_vs_cardiometabolic.R first.")
}
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
message("Inter-signature stats found; output dirs ready.")

################################################################################
# Load objects
################################################################################

intersig_stats <- readRDS(path_intersig)

domain_from_outcome <- c(
  "Age vs BMI"                 = "Obesity risk",
  "Age vs T2D"                 = "Cardiometabolic risk",
  "Age vs GFR"                 = "Cardiometabolic risk",
  "Age vs Sedentary lifestyle" = "Lifestyle",
  "Age vs Smoking"             = "Lifestyle"
)

domain_cols <- c(
  "Obesity risk"         = "#2B2B2B",
  "Cardiometabolic risk" = "#A50026",
  "Lifestyle"            = "#B8860B"
)

intersig_stats <- intersig_stats %>%
  dplyr::mutate(
    domain = factor(unname(domain_from_outcome[as.character(outcome_group)]),
                    levels = names(domain_cols))
  )

stopifnot(!anyNA(intersig_stats$domain))

message("Comparisons loaded: ", nrow(intersig_stats))
message("Age signatures:     ",
        paste(levels(droplevels(intersig_stats$sig1)), collapse = ", "))
message("Outcome signatures: ",
        dplyr::n_distinct(intersig_stats$sig2))

# all 30 comparisons were FDR-corrected together upstream
stopifnot(nrow(intersig_stats) == 30)

################################################################################
# Colours and plot helper
################################################################################

intersig_cols <- c(
  "Age vs BMI"                 = "#2B2B2B",
  "Age vs T2D"                 = "#A50026",
  "Age vs GFR"                 = "#A50026",
  "Age vs Sedentary lifestyle" = "#B8860B",
  "Age vs Smoking"             = "#B8860B"
)

make_intersig_plot <- function(dat, n_row = 2, n_label_x = 0.45) {

  ggplot2::ggplot(
    dat,
    ggplot2::aes(x = spearman_rho, y = sig1, colour = domain)
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted",
                        colour = "grey20", linewidth = 0.3) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = rho_lo, xmax = rho_hi),
      width = 0.25, linewidth = 0.6, orientation = "y"
    ) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::geom_text(
      ggplot2::aes(x = rho_hi + 0.06, label = sig_label),
      size = 4, colour = "black", hjust = 0, show.legend = FALSE
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = n_label_x, label = paste0("n=", n_overlap)),
      size = 2, hjust = -0.1, colour = "black", show.legend = FALSE
    ) +
    ggplot2::facet_wrap(~ sig2, nrow = n_row, dir = "v") +
    ggplot2::scale_colour_manual(values = domain_cols,
                                 name = "External metabolomic profile") +
    ggplot2::scale_y_discrete(limits = rev(levels(droplevels(dat$sig1)))) +
    ggplot2::scale_x_continuous(
      limits = c(-0.7, 0.9),
      breaks = seq(-0.6, 0.8, by = 0.2),
      labels = function(x) sprintf("%.1f", x)
    ) +
    ggplot2::labs(x = "Spearman rho (95% CI)", y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(
      strip.text         = ggplot2::element_text(size = 8, face = "bold"),
      strip.background   = ggplot2::element_rect(fill = "grey95", colour = NA),
      axis.text.y        = ggplot2::element_text(size = 8, face = "bold"),
      axis.text.x        = ggplot2::element_text(size = 7),
      axis.title.x       = ggplot2::element_text(size = 8, face = "bold"),
      panel.grid.major   = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.spacing.y    = ggplot2::unit(0.3, "lines"),
      panel.spacing.x    = ggplot2::unit(0.5, "lines"),
      plot.margin        = ggplot2::margin(4, 25, 4, 4),
      legend.position    = "bottom",
      legend.title       = ggplot2::element_text(size = 8, face = "bold"),
      legend.text        = ggplot2::element_text(size = 7.5),
      legend.key.size    = ggplot2::unit(0.35, "cm"),
      legend.box.spacing = ggplot2::unit(4, "pt"),
      legend.margin      = ggplot2::margin(2, 0, 0, 0)
    )
}

################################################################################
# SF_6 — BMI, T2D and sedentary lifestyle panels
################################################################################

SF6_OUTCOMES <- c("Age vs BMI", "Age vs T2D", "Age vs Sedentary lifestyle")

intersig_plot_main <- intersig_stats %>%
  dplyr::filter(outcome_group %in% SF6_OUTCOMES) %>%
  dplyr::mutate(sig2          = droplevels(sig2),
                outcome_group = droplevels(outcome_group))

message("Panels shown: ", dplyr::n_distinct(intersig_plot_main$sig2),
        "  |  comparisons shown: ", nrow(intersig_plot_main),
        " of ", nrow(intersig_stats))

p_intersig_main <- make_intersig_plot(intersig_plot_main, n_row = 2)

ggplot2::ggsave(
  file.path(supp_dir, "SF_6_MCA_age_vs_other.png"),
  p_intersig_main, width = 6.5, height = 2.3, dpi = 300
)
# ggplot2::ggsave(
#   file.path(fig_dir, "InterSig_Age_vs_bmi_t2d_sl.png"),
#   p_intersig_main, width = 6.5, height = 2.3, dpi = 300
# )

################################################################################
# Source Data — all 30 comparisons, not only the 18 displayed
################################################################################

write.csv(
  intersig_stats,
  file.path(supp_dir, "SourceData_SF_6_MCA_age_vs_other.csv"),
  row.names = FALSE
)

message("Saved SF_6 figure and Source Data to ", supp_dir)

################################################################################
# Record the end time
################################################################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
