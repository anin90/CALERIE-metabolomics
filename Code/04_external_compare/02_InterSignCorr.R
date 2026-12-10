####################################
# InterSig_Age_vs_cardiometabolic.R
#
# Inter-signature correlations: published chronological-age signatures
# against the cardiometabolic and lifestyle signatures used in the MCA.
#
# Motivates the partial concordance analysis: age signatures are not pure
# measures of aging, and in these cohorts they are inversely correlated
# with the T2D signature.
#
# Restricted to signatures that enter the main MCA analysis. Mortality,
# exercise (Olsen), Age (Monti) and Age (Li) are excluded:
#   - mortality and exercise are not in the MCA
#   - Age (Monti) tracks the Monti longevity signature (rho = 0.96)
#   - Age (Li) shares its cohort with the Li covariate signatures, so its
#     pooled estimates mix within- and cross-cohort comparisons
#
# All six outcome groups are computed and FDR-corrected together; the main
# figure plots T2D, BMI and sedentary lifestyle, the supplement plots all six.
####################################

####################################
# Record the start time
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


################################################
# Load objects
################################################

# --------------------------------
# Age signatures
# --------------------------------

darst_age_sig        <- readRDS("../Output/Data/02_external_signatures/Darst2019_age_signature_refmet_1per.rds")
bunning_age_sig      <- readRDS("../Output/Data/02_external_signatures/Bunning2019_adult_age_signature_refmet_1per.rds")
seb_age_sig          <- readRDS("../Output/Data/02_external_signatures/Sebastiani2024_LLFS_age_signature_refmet_1per.rds")

li_trait_all         <- readRDS("../Output/Data/02_external_signatures/Li2026_Trait_signature_refmet_1per.rds")

# --------------------------------
# T2D signatures
# --------------------------------

li_t2d_sig           <- readRDS("../Output/Data/02_external_signatures/Li2026_T2D_signature_refmet_1per.rds")
morze_t2d_sig        <- readRDS("../Output/Data/02_external_signatures/Morze2022_T2D_signature_refmet_1per.rds")

# --------------------------------
# GFR signatures
# --------------------------------

ghosh_gfr_sig        <- readRDS("../Output/Data/02_external_signatures/Ghosh2024_gfr_kidney_signature_refmet_1per.rds")
sekula_gfr_sig       <- readRDS("../Output/Data/02_external_signatures/Sekula2015_GFR_signature_refmet_1per.rds")

# --------------------------------
# Lifestyle signatures
# --------------------------------

li_bmi_sig           <- li_trait_all %>% dplyr::filter(li_trait == "bmi")
tessier_bmi_sig      <- readRDS("../Output/Data/02_external_signatures/Tessier2024_bmi_signature_refmet_1per.rds")

li_pa_sig            <- li_trait_all %>% dplyr::filter(li_trait == "sedentary_lifestyle")
tessier_activity_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_activity_signature_refmet_1per.rds")

li_alcohol_sig       <- li_trait_all %>% dplyr::filter(li_trait == "alcohol")
tessier_alcohol_sig  <- readRDS("../Output/Data/02_external_signatures/Tessier2024_alcohol_signature_refmet_1per.rds")

li_smoking_sig       <- li_trait_all %>% dplyr::filter(li_trait == "current_smoking")
tessier_smoking_sig  <- readRDS("../Output/Data/02_external_signatures/Tessier2024_smoking_signature_refmet_1per.rds")


################################################
# Helper — inter-signature compare
################################################

make_intersig_compare <- function(sig1_df, sig2_df, sig1_label, sig2_label) {
  sig1_df %>%
    dplyr::select(refmet_standardized_name,
                  sig1_t     = external_t,
                  sig1_fdr05 = external_fdr05) %>%
    dplyr::inner_join(
      sig2_df %>%
        dplyr::select(refmet_standardized_name,
                      sig2_t     = external_t,
                      sig2_fdr05 = external_fdr05),
      by = "refmet_standardized_name"
    ) %>%
    dplyr::mutate(
      sig1 = sig1_label,
      sig2 = sig2_label
    )
}


################################################
# Signature sets
################################################

age_sigs <- list(
  "Age (Darst)"      = darst_age_sig,
  "Age (Bunning)"    = bunning_age_sig,
  "Age (Sebastiani)" = seb_age_sig
)

comp_sigs <- list(
  "BMI (Li)"                      = li_bmi_sig,
  "BMI (Tessier)"                 = tessier_bmi_sig,
  "T2D (Li)"                      = li_t2d_sig,
  "T2D (Morze)"                   = morze_t2d_sig,
  "GFR (Ghosh)"                   = ghosh_gfr_sig,
  "GFR (Sekula)"                  = sekula_gfr_sig,
  "Sedentary lifestyle (Li)"      = li_pa_sig,
  "Sedentary lifestyle (Tessier)" = tessier_activity_sig,
  # "Alcohol (Li)"                  = li_alcohol_sig,
  # "Alcohol (Tessier)"             = tessier_alcohol_sig,
  "Smoking (Li)"                  = li_smoking_sig,
  "Smoking (Tessier)"             = tessier_smoking_sig
)


################################################
# All pairwise comparisons
################################################

intersig_compare_list <- purrr::map(
  names(age_sigs), function(age_name) {
    purrr::map(names(comp_sigs), function(comp_name) {
      df <- make_intersig_compare(
        age_sigs[[age_name]],
        comp_sigs[[comp_name]],
        age_name,
        comp_name
      )
      message(age_name, " vs ", comp_name, ": ", nrow(df), " metabolites")
      df
    }) %>% dplyr::bind_rows()
  }
) %>% dplyr::bind_rows()

message("Total rows: ", nrow(intersig_compare_list))
message("Unique pairs: ",
        dplyr::n_distinct(paste(intersig_compare_list$sig1,
                                intersig_compare_list$sig2)))


################################################
# Spearman rho per pair
################################################

intersig_spearman <- intersig_compare_list %>%
  dplyr::group_by(sig1, sig2) %>%
  dplyr::summarise(
    n_overlap    = dplyr::n(),
    spearman_rho = cor(sig1_t, sig2_t, method = "spearman"),
    spearman_p   = suppressWarnings(
      cor.test(sig1_t, sig2_t, method = "spearman")$p.value
    ),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    outcome_group = dplyr::case_when(
      stringr::str_detect(sig2, "T2D")       ~ "Age vs T2D",
      stringr::str_detect(sig2, "GFR")       ~ "Age vs GFR",
      stringr::str_detect(sig2, "BMI")       ~ "Age vs BMI",
      stringr::str_detect(sig2, "Sedentary") ~ "Age vs Sedentary lifestyle",
      # stringr::str_detect(sig2, "Alcohol")   ~ "Age vs Alcohol",
      stringr::str_detect(sig2, "Smoking")   ~ "Age vs Smoking",
      TRUE                                   ~ NA_character_
    )
  )

if (any(is.na(intersig_spearman$outcome_group))) {
  warning("Unassigned outcome_group for: ",
          paste(unique(intersig_spearman$sig2[is.na(intersig_spearman$outcome_group)]),
                collapse = ", "))
}

print(intersig_spearman, n = Inf)


################################################
# Per-pair Spearman rho with Fisher z CI
# FDR corrected across all comparisons
################################################

intersig_stats <- intersig_spearman %>%
  dplyr::filter(!is.na(outcome_group)) %>%
  dplyr::mutate(
    rho_lo = tanh(atanh(spearman_rho) - 1.96 / sqrt(n_overlap - 3)),
    rho_hi = tanh(atanh(spearman_rho) + 1.96 / sqrt(n_overlap - 3)),
    fdr    = p.adjust(spearman_p, method = "BH"),
    sig_label = dplyr::case_when(
      fdr < 0.001 ~ "***",
      fdr < 0.01  ~ "**",
      fdr < 0.05  ~ "*",
      TRUE        ~ ""
    ),
    sig1 = factor(sig1, levels = c(
      "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)"
    )),
    sig2 = factor(sig2, levels = names(comp_sigs)),
    outcome_group = factor(outcome_group, levels = c(
      "Age vs T2D", "Age vs GFR", "Age vs BMI",
      "Age vs Sedentary lifestyle", "Age vs Smoking"
    ))
  )

print(intersig_stats, n = Inf)

saveRDS(
  intersig_stats,
  "../Output/Data/02_external_signatures/InterSig_Age_vs_cardiometabolic.rds"
)

readr::write_csv(
  intersig_stats,
  "../Output/Data/02_external_signatures/InterSig_Age_vs_cardiometabolic.csv"
)


#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)