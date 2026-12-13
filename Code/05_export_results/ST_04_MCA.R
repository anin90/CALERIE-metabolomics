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

st1_export <- readRDS(
  "../Output/Data/02_external_signatures/ST1_export_objects.rds"
)
list2env(st1_export, envir = .GlobalEnv)

################################################
# ST2 - Supplementary Table 2
################################################

# --------------------------------
# n_overlap_df
# --------------------------------

n_overlap_df <- spearman_summary_df %>%
  dplyr::filter(fu_plot == "6M") %>%
  dplyr::mutate(
    signature_label = dplyr::case_when(
      study_label == "Physical activity (Li)"  ~ "Sedentary lifestyle (Li)",
      study_label == "GFR (Sekula)"            ~ "GFR (Sekula)",
      study_label == "SIE 0h (Olsen)"          ~ "SIE 0h (Olsen)",
      study_label == "MIE 0h (Olsen)"          ~ "MIE 0h (Olsen)",
      study_label == "SIE 3h (Olsen)"          ~ "SIE 3h (Olsen)",
      study_label == "MIE 3h (Olsen)"          ~ "MIE 3h (Olsen)",
      study_label == "SIE 0h trained (Olsen)"  ~ "SIE 0h trained (Olsen)",
      study_label == "MIE 0h trained (Olsen)"  ~ "MIE 0h trained (Olsen)",
      study_label == "SIE 3h trained (Olsen)"  ~ "SIE 3h trained (Olsen)",
      study_label == "MIE 3h trained (Olsen)"  ~ "MIE 3h trained (Olsen)",
      study_label == "Survival (Monti)"         ~ "Mortality (Monti)",
      TRUE                                      ~ study_label
    )
  ) %>%
  dplyr::select(signature_label, n_overlap_calerie = n_overlap)


# --------------------------------
# n_mets_df
# --------------------------------

n_mets_df <- tibble::tribble(
  ~signature_label,                ~n_mets_in_signature,
  "Age (Darst)",                   nrow(darst_age_sig),
  "Age (Bunning)",                 nrow(bunning_age_sig),
  "Age (Sebastiani)",              nrow(seb_age_sig),
  "Age (Li)",                      nrow(li_age_sig),
  "Smoking (Li)",                  nrow(li_smoking_sig),
  "Alcohol (Li)",                  nrow(li_alcohol_sig),
  "GFR (Ghosh)",                   nrow(ghosh_gfr_sig),
  "GFR (Sekula)",                  nrow(sekula_gfr_sig),
  "Sedentary lifestyle (Li)",      nrow(li_pa_sig),
  "T2D (Li)",                      nrow(li_t2d_sig),
  "T2D (Morze)",                   nrow(morze_t2d_sig),
  "BMI (Li)",                      nrow(li_bmi_sig),
  "Age (Monti)",                   nrow(monti_age_sig),
  "Longevity (Monti)",             nrow(monti_el_sig),
  "Mortality (Monti)",             nrow(monti_survival_sig),
  "Mortality (Wang)",              nrow(wang_mortality_sig),
  "Longevity (Wang)",              nrow(wang_longevity_sig),
  "BMI (Tessier)",                 nrow(tessier_bmi_sig),
  "Sedentary lifestyle (Tessier)", nrow(tessier_activity_sig),
  "Alcohol (Tessier)",             nrow(tessier_alcohol_sig),
  "Smoking (Tessier)",             nrow(tessier_smoking_sig),
  "SIE 0h (Olsen)",                nrow(olsen_sie_0h_sig),
  "MIE 0h (Olsen)",                nrow(olsen_mie_0h_sig),
  "SIE 3h (Olsen)",                nrow(olsen_sie_3h_sig),
  "MIE 3h (Olsen)",                nrow(olsen_mie_3h_sig),
  "SIE 0h trained (Olsen)",        nrow(olsen_sie_0h_trained_sig),
  "MIE 0h trained (Olsen)",        nrow(olsen_mie_0h_trained_sig),
  "SIE 3h trained (Olsen)",        nrow(olsen_sie_3h_trained_sig),
  "MIE 3h trained (Olsen)",        nrow(olsen_mie_3h_trained_sig)
)

# --------------------------------
# external_sig_static
# --------------------------------

external_sig_static <- tibble::tribble(

  ~signature_label,                ~study,           ~cohort,                                      ~n_participants,  ~n_cases_outcome,        ~platform,                                       ~exposure_contrast,                                ~comparison_groups,                                        ~high_metabolite_means,                              ~statistical_model,                                                                        ~effect_measure,        ~how_external_t_computed,                                                              ~data_source,

  # Mortality
  "Mortality (Wang)",              "Wang 2023",       "NHS/NHSII/HPFS (USA)",                       "11,634",         "4,288 deaths",          "Broad Institute LC-MS (plasma)",                "All-cause mortality",                             "Died vs survived (prospective follow-up)",                "Higher all-cause mortality risk",                   "CoxPH: mortality ~ metabolite + age + BMI + smoking + PA + diet + covariates",            "log(HR)",              "log(HR) back-calculated from HR (95% CI); no sign flip (positive = higher mortality risk)",  "Supplementary Data 1 (41467_2023_41515_MOESM4_ESM.xlsx)",
  "Mortality (Monti)",             "Monti 2026",      "NECS (New England Centenarian Study)",        "213",            "N/A (survival endpoint)", "Metabolon untargeted (serum, LC/MS)",          "Post-collection survival",                        "Shorter vs longer post-collection survival (CoxPH)",      "Higher mortality risk",                             "CoxPH: h(t) ~ metabolite + age + sex + serum_storage + education + batch",                "log(HR)",              "log(HR) / SE (positive = higher mortality risk)",                                           "Supplementary Material 7 (11357_2026_2174_MOESM7_ESM.xlsx)",

  # T2D
  "T2D (Li)",                      "Li 2026",         "UK Biobank + replication cohorts",            "~250,000",       "T2D incidence",         "Metabolon untargeted (plasma, fasting)",        "Incident T2D risk",                               "Developed T2D vs did not (prospective)",                  "Higher incident T2D risk",                          "Cox regression: T2D ~ metabolite + age + sex + BMI + covariates",                        "log(HR)",              "log(HR) / SE back-calculated from HR and p-value",                                          "Supplementary Tables S2, S3 (41591_2025_4105_MOESM3_ESM.xlsx)",
  "T2D (Morze)",                   "Morze 2022",      "Meta-analysis (61 reports, 44 cohorts)",      "71,196",         "11,771 T2D cases",      "Multiple platforms (MS + NMR, plasma + serum)", "Incident T2D risk",                               "Developed T2D vs did not (prospective meta-analysis)",    "Higher incident T2D risk",                          "Random-effects meta-analysis (REML), per 1-SD increase",                                  "Pooled SRR (95% CI)",  "log(SRR) / ((log(CI_hi) - log(CI_lo)) / (2 * 1.96))",                                      "Supplementary Table 7 (T2D_Metabolites_Supplement_01_01_22.pdf)",

  # Kidney function
  "GFR (Ghosh)",                   "Ghosh 2024",      "SCAPIS + MDC (Sweden)",                       "~10,000",        "N/A",                   "Metabolon untargeted (plasma/serum, fasting)",  "Estimated eGFR (kidney function)",                "Higher vs lower eGFR (cross-sectional)",                  "Worse kidney function (lower eGFR)",                "Linear regression: metabolite ~ eGFR + age + sex + covariates",                          "Beta",                 "beta / SE; FDR computed in-house (BH)",                                                     "Supplementary Table 4 (41598_2024_59388_MOESM2_ESM.xlsx)",
  "GFR (Sekula)",                  "Sekula 2015",     "KORA F4 (Germany)",                           "1,726",          "N/A",                   "Metabolon untargeted (serum, GC/MS + LC/MS)",   "Creatinine-based eGFR (kidney function)",         "Higher vs lower eGFRcr (cross-sectional)",                "Worse kidney function (lower eGFR)",                "Pearson correlation: r(metabolite, eGFRcr)",                                              "Pearson r",            "t = r*sqrt(N-2)/sqrt(1-r^2); sign flipped (positive = better kidney function)",             "Supplementary Table 2 (ASN.2014111099_ASN2014111099SupplementaryData2.xlsx)",

  # Lifestyle — Li
  "BMI (Li)",                      "Li 2026",         "UK Biobank + replication cohorts",            "~250,000",       "N/A",                   "Metabolon untargeted (plasma, fasting)",        "BMI",                                             "Higher vs lower BMI (cross-sectional)",                   "Higher BMI",                                        "Linear regression: metabolite ~ BMI + age + sex + covariates",                           "Beta",                 "beta / SE",                                                                                 "Supplementary Table S16 (41591_2025_4105_MOESM3_ESM.xlsx)",
  "Sedentary lifestyle (Li)",      "Li 2026",         "UK Biobank + replication cohorts",            "~250,000",       "N/A",                   "Metabolon untargeted (plasma, fasting)",        "Physical activity (sign-flipped)",                "Less active vs more active (sign-flipped)",               "More sedentary lifestyle",                          "Linear regression: metabolite ~ physical_activity + covariates",                          "Beta",                 "beta / SE; sign flipped to represent sedentary lifestyle direction",                        "Supplementary Table S16 (41591_2025_4105_MOESM3_ESM.xlsx)",
  "Alcohol (Li)",                  "Li 2026",         "UK Biobank + replication cohorts",            "~250,000",       "N/A",                   "Metabolon untargeted (plasma, fasting)",        "Alcohol intake",                                  "Higher vs lower alcohol intake (cross-sectional)",        "Higher alcohol intake",                             "Linear regression: metabolite ~ alcohol_intake + covariates",                             "Beta",                 "beta / SE",                                                                                 "Supplementary Table S16 (41591_2025_4105_MOESM3_ESM.xlsx)",
  "Smoking (Li)",                  "Li 2026",         "UK Biobank + replication cohorts",            "~250,000",       "N/A",                   "Metabolon untargeted (plasma, fasting)",        "Current smoking",                                 "Current smokers vs non-smokers (cross-sectional)",        "Current smoking",                                   "Linear regression: metabolite ~ smoking_status + covariates",                             "Beta",                 "beta / SE",                                                                                 "Supplementary Table S16 (41591_2025_4105_MOESM3_ESM.xlsx)",

  # Lifestyle — Tessier
  "BMI (Tessier)",                 "Tessier 2024",    "NHS/NHSII/HPFS (USA)",                        "11,487",         "N/A",                   "Broad Institute LC-MS (plasma)",                "Normal BMI (18.5-24.9); sign-flipped",            "Overweight/obese vs normal BMI (sign-flipped)",           "Higher/unhealthier BMI",                            "Logistic regression: normal_BMI ~ metabolite + age + fasting + ethnicity + covariates",   "log(OR)",              "log(OR) back-calculated from OR (95% CI); sign flipped to represent high BMI direction",    "Supplementary Table S5 (NIHMS1962992-supplement-4.xlsx)",
  "Sedentary lifestyle (Tessier)", "Tessier 2024",    "NHS/NHSII/HPFS (USA)",                        "11,487",         "N/A",                   "Broad Institute LC-MS (plasma)",                "Moderate-vigorous PA (sign-flipped)",             "Sedentary vs active (sign-flipped)",                      "More sedentary lifestyle",                          "Logistic regression: active ~ metabolite + age + fasting + ethnicity + covariates",       "log(OR)",              "log(OR) back-calculated from OR (95% CI); sign flipped to represent sedentary direction",   "Supplementary Table S8 (NIHMS1962992-supplement-7.xlsx)",
  "Alcohol (Tessier)",             "Tessier 2024",    "NHS/NHSII/HPFS (USA)",                        "11,487",         "N/A",                   "Broad Institute LC-MS (plasma)",                "Low-moderate alcohol (sign-flipped)",             "Heavy vs low-moderate drinkers (sign-flipped)",           "Higher alcohol intake",                             "Logistic regression: low_alcohol ~ metabolite + age + fasting + ethnicity + covariates",  "log(OR)",              "log(OR) back-calculated from OR (95% CI); sign flipped to represent high alcohol direction","Supplementary Table S7 (NIHMS1962992-supplement-6.xlsx)",
  "Smoking (Tessier)",             "Tessier 2024",    "NHS/NHSII/HPFS (USA)",                        "11,487",         "N/A",                   "Broad Institute LC-MS (plasma)",                "Never smoking (sign-flipped)",                    "Current smokers vs never smokers (sign-flipped)",         "Current smoking",                                   "Logistic regression: never_smoking ~ metabolite + age + fasting + ethnicity + covariates","log(OR)",              "log(OR) back-calculated from OR (95% CI); sign flipped to represent current smoking",      "Supplementary Table S9 (NIHMS1962992-supplement-8.xlsx)",

  # Chronological age
  "Age (Darst)",                   "Darst 2019",      "WRAP (Wisconsin)",                            "1,212",          "N/A",                   "Metabolon untargeted (plasma, fasting)",        "Chronological age",                               "Older vs younger adults (cross-sectional)",               "Older chronological age",                           "Linear mixed model: metabolite ~ age + sex + covariates + (1|subject)",                   "Beta",                 "beta / SE; FDR computed in-house (BH)",                                                     "Supplementary Table S1 (aging-11-101837-s003.xlsx)",
  "Age (Bunning)",                 "Bunning 2019",    "TwinsUK",                                     "~450 adults",    "N/A",                   "Metabolon untargeted (plasma)",                 "Adult chronological age (>=16 years)",            "Older vs younger adults >=16y (cross-sectional)",         "Older chronological age",                           "Linear mixed model: metabolite ~ age + sex + BMI + (1|pair_id), fit in-house",            "Beta",                 "beta / SE from in-house model; FDR computed in-house (BH)",                                 "Raw data (ACEL-19-e13073-s002.xlsx)",
  "Age (Sebastiani)",              "Sebastiani 2024", "LLFS (Long Life Family Study)",               "~4,000",         "N/A",                   "Metabolon untargeted (plasma)",                 "Chronological age",                               "Older vs younger adults (cross-sectional)",               "Older chronological age",                           "Linear mixed model, family-based design",                                                 "Beta + FDR-adj p",     "sign(beta) * qnorm(p_adj / 2); SE not provided",                                            "Supplementary Table S1 (NIHMS2038904-supplement-2.xlsx)",
  "Age (Li)",                      "Li 2026",         "UK Biobank + replication cohorts",            "~250,000",       "N/A",                   "Metabolon untargeted (plasma, fasting)",        "Chronological age",                               "Older vs younger adults (cross-sectional)",               "Older chronological age",                           "Linear regression: metabolite ~ age + covariates",                                        "Beta",                 "beta / SE",                                                                                 "Supplementary Table S16 (41591_2025_4105_MOESM3_ESM.xlsx)",
  "Age (Monti)",                   "Monti 2026",      "NECS (New England Centenarian Study)",        "213",            "N/A",                   "Metabolon untargeted (serum, LC/MS)",           "Chronological age",                               "Older vs younger adults (cross-sectional)",               "Older chronological age",                           "Linear regression: log2(metabolite) ~ age + sex + serum_storage + education + batch",     "Beta",                 "beta / SE",                                                                                 "Supplementary Material 7 (11357_2026_2174_MOESM7_ESM.xlsx)",

  # Longevity
  "Longevity (Monti)",             "Monti 2026",      "NECS (New England Centenarian Study)",        "213",            "70 centenarians",       "Metabolon untargeted (serum, LC/MS)",           "Extreme longevity (centenarians vs controls)",    "Centenarians vs age-matched controls",                    "Metabolome resembles centenarians",                 "Linear regression: log2(metabolite) ~ EL_status + offspring_status + covariates",       "Beta",                 "beta / SE",                                                                                 "Supplementary Material 7 (11357_2026_2174_MOESM7_ESM.xlsx)",
  "Longevity (Wang)",              "Wang 2023",       "NHS/NHSII/HPFS (USA)",                        "5,297",          "3,067 reached age 85",  "Broad Institute LC-MS (plasma)",                "Longevity (reaching age 85)",                     "Survived to age 85 vs died before 85 (prospective)",      "Associated with reaching age 85",                   "Logistic regression: longevity ~ metabolite + age + BMI + smoking + PA + diet + covariates", "log(OR)",           "log(OR) back-calculated from OR (95% CI); no sign flip (positive = longevity-protective)",  "Supplementary Data 6 (41467_2023_41515_MOESM4_ESM.xlsx)",

  # Exercise — Olsen
  "SIE 0h (Olsen)",                "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Sprint-interval exercise, pre vs 0h (untrained)", "Post-exercise vs pre-exercise (untrained, 0h)",           "Acute exercise response",                           "limma with duplicateCorrelation for repeated measures",                                "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "MIE 0h (Olsen)",                "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Moderate-intensity exercise, pre vs 0h (untrained)", "Post-exercise vs pre-exercise (untrained, 0h)",        "Acute exercise response",                           "limma with duplicateCorrelation for repeated measures",                             "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "SIE 3h (Olsen)",                "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Sprint-interval exercise, pre vs 3h (untrained)", "Post-exercise vs pre-exercise (untrained, 3h)",           "Exercise recovery response",                        "limma with duplicateCorrelation for repeated measures",                                "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "MIE 3h (Olsen)",                "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Moderate-intensity exercise, pre vs 3h (untrained)", "Post-exercise vs pre-exercise (untrained, 3h)",        "Exercise recovery response",                        "limma with duplicateCorrelation for repeated measures",                             "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "SIE 0h trained (Olsen)",        "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Sprint-interval exercise, pre vs 0h (trained)",   "Post-exercise vs pre-exercise (trained, 0h)",             "Acute exercise response",                           "limma with duplicateCorrelation for repeated measures",                                   "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "MIE 0h trained (Olsen)",        "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Moderate-intensity exercise, pre vs 0h (trained)", "Post-exercise vs pre-exercise (trained, 0h)",            "Acute exercise response",                           "limma with duplicateCorrelation for repeated measures",                              "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "SIE 3h trained (Olsen)",        "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Sprint-interval exercise, pre vs 3h (trained)",   "Post-exercise vs pre-exercise (trained, 3h)",             "Exercise recovery response",                        "limma with duplicateCorrelation for repeated measures",                                   "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)",
  "MIE 3h trained (Olsen)",        "Olsen 2026",      "Multi-cohort exercise intervention",          "~50",            "N/A",                   "IQ-X Orbitrap LC-MS (plasma)",                  "Moderate-intensity exercise, pre vs 3h (trained)", "Post-exercise vs pre-exercise (trained, 3h)",            "Exercise recovery response",                        "limma with duplicateCorrelation for repeated measures",                              "t-statistic",          "t-statistic extracted directly from limma output",                                          "Supplementary Table S2 (1-s2.0-S2666379126004052-mmc3.xlsx)"
)

# rm certain columns
external_sig_static <- external_sig_static %>%
  dplyr::select(-n_cases_outcome)

# --------------------------------
# Add phenotype group columns
# --------------------------------
outcome_lookup <- c(
  "Age (Darst)"                   = "Chronological age",
  "Age (Bunning)"                 = "Chronological age",
  "Age (Sebastiani)"              = "Chronological age",
  "Age (Li)"                      = "Chronological age",
  "Age (Monti)"                   = "Chronological age",
  "Longevity (Monti)"             = "Longevity",
  "Longevity (Wang)"              = "Longevity",
  "Mortality (Monti)"             = "Mortality",
  "Mortality (Wang)"              = "Mortality",
  "BMI (Li)"                      = "BMI",
  "BMI (Tessier)"                 = "BMI",
  "Sedentary lifestyle (Li)"      = "Sedentary lifestyle",
  "Sedentary lifestyle (Tessier)" = "Sedentary lifestyle",
  "Alcohol (Li)"                  = "Alcohol",
  "Alcohol (Tessier)"             = "Alcohol",
  "Smoking (Li)"                  = "Smoking",
  "Smoking (Tessier)"             = "Smoking",
  "T2D (Li)"                      = "T2D",
  "T2D (Morze)"                   = "T2D",
  "GFR (Ghosh)"                   = "GFR",
  "GFR (Sekula)"                  = "GFR",
  "SIE 0h (Olsen)"                = "Exercise",
  "MIE 0h (Olsen)"                = "Exercise",
  "SIE 3h (Olsen)"                = "Exercise",
  "MIE 3h (Olsen)"                = "Exercise",
  "SIE 0h trained (Olsen)"        = "Exercise",
  "MIE 0h trained (Olsen)"        = "Exercise",
  "SIE 3h trained (Olsen)"        = "Exercise",
  "MIE 3h trained (Olsen)"        = "Exercise"
)

broad_group_map <- c(
  "Chronological age"   = "Aging",
  "Longevity"           = "Longevity",
  "Mortality"           = "Mortality",
  "BMI"                 = "Lifestyle",
  "Sedentary lifestyle" = "Lifestyle",
  "Alcohol"             = "Lifestyle",
  "Smoking"             = "Lifestyle",
  "T2D"                 = "T2D",
  "GFR"                 = "Kidney",
  "Exercise"            = "Exercise"
)

external_sig_static <- external_sig_static %>%
  dplyr::mutate(
    outcome_group = outcome_lookup[signature_label],
    broad_group   = broad_group_map[outcome_group]
  ) %>%
  dplyr::relocate(broad_group, outcome_group, .before = signature_label)


# --------------------------------
# Join static + dynamic + order
# --------------------------------

external_sig_table <- external_sig_static %>%
  dplyr::left_join(n_mets_df,    by = "signature_label") %>%
  dplyr::left_join(n_overlap_df, by = "signature_label") %>%
  dplyr::mutate(
    signature_label = factor(
      signature_label,
      levels = c(
        "Mortality (Wang)", "Mortality (Monti)",
        "T2D (Li)", "T2D (Morze)",
        "GFR (Ghosh)", "GFR (Sekula)",
        "BMI (Li)", "BMI (Tessier)",
        "Sedentary lifestyle (Li)", "Sedentary lifestyle (Tessier)",
        "Alcohol (Li)", "Alcohol (Tessier)",
        "Smoking (Li)", "Smoking (Tessier)",
        "SIE 0h (Olsen)", "MIE 0h (Olsen)",
        "SIE 3h (Olsen)", "MIE 3h (Olsen)",
        "SIE 0h trained (Olsen)", "MIE 0h trained (Olsen)",
        "SIE 3h trained (Olsen)", "MIE 3h trained (Olsen)",
        "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)", "Age (Li)", "Age (Monti)",
        "Longevity (Monti)", "Longevity (Wang)"
      )
    )
  ) %>%
  dplyr::arrange(signature_label)

message("Rows: ", nrow(external_sig_table))
message("Any missing n_overlap: ", anyNA(external_sig_table$n_overlap_calerie))
message("Any missing n_mets: ",    anyNA(external_sig_table$n_mets_in_signature))

# --------------------------------
# Helper: clean a compare df for export
# --------------------------------

clean_compare_df <- function(df) {
  df %>%
    dplyr::select(
      refmet_standardized_name,
      calerie_metabolite_name,
      external_metabolite_name,
      external_effect,
      external_se,
      external_t,
      external_p,
      external_fdr,
      calerie_fu_label,
      calerie_effect,
      calerie_se,
      calerie_t,
      calerie_p,
      calerie_fdr,
      same_sign_t,
      dplyr::any_of(c("metabolon_super_pathway", "metabolon_sub_pathway"))
    ) %>%
    dplyr::arrange(calerie_fu_label, dplyr::desc(abs(calerie_t)))
}

# --------------------------------
# Sheet data list
# --------------------------------

sheet_data <- list(
  "1_External_datasets"            = external_sig_table,
  "2_Wang_Mortality_vs_CALERIE"    = clean_compare_df(wang_mortality_calerie_compare),
  "3_Monti_Mortality_vs_CALERIE"   = clean_compare_df(monti_survival_calerie_compare),
  "4_Li_T2D_vs_CALERIE"            = clean_compare_df(li_t2d_calerie_compare),
  "5_Morze_T2D_vs_CALERIE"         = clean_compare_df(morze_t2d_calerie_compare),
  "6_Ghosh_GFR_vs_CALERIE"         = clean_compare_df(ghosh_gfr_calerie_compare),
  "7_Sekula_GFR_vs_CALERIE"        = clean_compare_df(sekula_gfr_calerie_compare),
  "8_Li_BMI_vs_CALERIE"            = clean_compare_df(li_bmi_calerie_compare),
  "9_Tessier_BMI_vs_CALERIE"       = clean_compare_df(tessier_bmi_calerie_compare),
  "10_Li_PA_vs_CALERIE"            = clean_compare_df(li_pa_calerie_compare),
  "11_Tessier_PA_vs_CALERIE"       = clean_compare_df(tessier_activity_calerie_compare),
  "12_Li_Alcohol_vs_CALERIE"       = clean_compare_df(li_alcohol_calerie_compare),
  "13_Tessier_Alcohol_vs_CALERIE"  = clean_compare_df(tessier_alcohol_calerie_compare),
  "14_Li_Smoking_vs_CALERIE"       = clean_compare_df(li_smoking_calerie_compare),
  "15_Tessier_Smoking_vs_CALERIE"  = clean_compare_df(tessier_smoking_calerie_compare),
  "16_Olsen_SIE_0h_vs_CALERIE"     = clean_compare_df(olsen_sie_0h_calerie_compare),
  "17_Olsen_MIE_0h_vs_CALERIE"     = clean_compare_df(olsen_mie_0h_calerie_compare),
  "18_Olsen_SIE_3h_vs_CALERIE"     = clean_compare_df(olsen_sie_3h_calerie_compare),
  "19_Olsen_MIE_3h_vs_CALERIE"     = clean_compare_df(olsen_mie_3h_calerie_compare),
  "20_Olsen_SIE_0h_trained_vs_CAL" = clean_compare_df(olsen_sie_0h_trained_calerie_compare),
  "21_Olsen_MIE_0h_trained_vs_CAL" = clean_compare_df(olsen_mie_0h_trained_calerie_compare),
  "22_Olsen_SIE_3h_trained_vs_CAL" = clean_compare_df(olsen_sie_3h_trained_calerie_compare),
  "23_Olsen_MIE_3h_trained_vs_CAL" = clean_compare_df(olsen_mie_3h_trained_calerie_compare),
  "24_Darst_vs_CALERIE"            = clean_compare_df(darst_calerie_compare),
  "25_Bunning_vs_CALERIE"          = clean_compare_df(bunning_calerie_compare),
  "26_Sebastiani_vs_CALERIE"       = clean_compare_df(seb_age_calerie_compare),
  "27_Li_Age_vs_CALERIE"           = clean_compare_df(li_age_calerie_compare),
  "28_Monti_Age_vs_CALERIE"        = clean_compare_df(monti_age_calerie_compare),
  "29_Monti_EL_vs_CALERIE"         = clean_compare_df(monti_EL_calerie_compare),
  "30_Wang_Longevity_vs_CALERIE"   = clean_compare_df(wang_longevity_calerie_compare)
)

# --------------------------------
# Formatting styles
# --------------------------------

style_title <- openxlsx::createStyle(
  fontSize = 11, fontName = "Arial",
  fontColour = "#FFFFFF", fgFill = "#2C3E50",
  halign = "LEFT", valign = "center",
  textDecoration = "bold", wrapText = TRUE
)

style_header <- openxlsx::createStyle(
  fontSize = 10, fontName = "Arial",
  fontColour = "#FFFFFF", fgFill = "#4A6FA5",
  halign = "CENTER", valign = "center",
  textDecoration = "bold", wrapText = TRUE,
  border = "TopBottomLeftRight",
  borderColour = "#FFFFFF", borderStyle = "thin"
)

style_odd <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  fgFill = "#FFFFFF", halign = "LEFT", valign = "top",
  wrapText = TRUE,
  border = "TopBottomLeftRight",
  borderColour = "#D5D8DC", borderStyle = "thin"
)

style_even <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  fgFill = "#EBF5FB", halign = "LEFT", valign = "top",
  wrapText = TRUE,
  border = "TopBottomLeftRight",
  borderColour = "#D5D8DC", borderStyle = "thin"
)

# P and q span 1e-11 to 1. At "0.0000" the smallest ten of the 45 values
# all display as 0.0000, so the figures the Results text cites could not be
# found in this table. Scientific notation keeps them legible.
style_sci <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  halign = "CENTER", valign = "top",
  numFmt = "0.00E+00", wrapText = FALSE
)

style_numeric <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  halign = "CENTER", valign = "top",
  numFmt = "0.0000", wrapText = FALSE
)

style_integer <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  halign = "CENTER", valign = "top",
  numFmt = "0", wrapText = FALSE
)

style_highlight <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  fontColour = "#1A5276", textDecoration = "bold",
  fgFill = "#D6EAF8", halign = "LEFT", valign = "top",
  wrapText = TRUE
)

# --------------------------------
# write_formatted_sheet function
# --------------------------------

write_formatted_sheet <- function(wb, sheet_name, df,
                                  title_text    = NULL,
                                  freeze_row    = 3,
                                  highlight_col = NULL) {

  openxlsx::addWorksheet(
    wb, sheet_name,
    tabColour = "#4A6FA5",
    gridLines = FALSE
  )

  if (!is.null(title_text)) {
    openxlsx::writeData(wb, sheet_name, title_text, startRow = 1, startCol = 1)
    openxlsx::addStyle(wb, sheet_name, style_title,
                       rows = 1, cols = 1:ncol(df), gridExpand = TRUE)
    openxlsx::mergeCells(wb, sheet_name, cols = 1:ncol(df), rows = 1)
    openxlsx::setRowHeights(wb, sheet_name, rows = 1, heights = 28)
    openxlsx::setRowHeights(wb, sheet_name, rows = 2, heights = 4)
    data_start_row <- 3
  } else {
    data_start_row <- 2
  }

  openxlsx::writeData(
    wb, sheet_name, df,
    startRow    = data_start_row,
    startCol    = 1,
    headerStyle = style_header,
    borders     = "all",
    borderStyle = "thin",
    borderColour = "#D5D8DC"
  )

  n_rows <- nrow(df)
  for (i in seq_len(n_rows)) {
    sty <- if (i %% 2 == 0) style_even else style_odd
    openxlsx::addStyle(
      wb, sheet_name, sty,
      rows = data_start_row + i, cols = 1:ncol(df),
      gridExpand = TRUE, stack = FALSE
    )
  }

  if (!is.null(highlight_col)) {
    col_idx <- which(colnames(df) == highlight_col)
    if (length(col_idx) > 0) {
      openxlsx::addStyle(
        wb, sheet_name, style_highlight,
        rows = (data_start_row + 1):(data_start_row + n_rows),
        cols = col_idx, gridExpand = TRUE, stack = TRUE
      )
    }
  }

  decimal_cols <- which(colnames(df) %in% c(
    "Spearman rho",
    "external_effect", "external_se", "external_t",
    "calerie_effect", "calerie_se", "calerie_t"
  ))
  if (length(decimal_cols) > 0) {
    openxlsx::addStyle(
      wb, sheet_name, style_numeric,
      rows = (data_start_row + 1):(data_start_row + n_rows),
      cols = decimal_cols, gridExpand = TRUE, stack = TRUE
    )
  }

  sci_cols <- which(colnames(df) %in% c(
    "P", "BH-adjusted P (q)",
    "external_p", "external_fdr", "calerie_p", "calerie_fdr"
  ))
  if (length(sci_cols) > 0) {
    openxlsx::addStyle(
      wb, sheet_name, style_sci,
      rows = (data_start_row + 1):(data_start_row + n_rows),
      cols = sci_cols, gridExpand = TRUE, stack = TRUE
    )
  }

  integer_cols <- which(colnames(df) %in% c(
    "Metabolites in common", "Metabolites opposite in direction",
    "Significant in external profile", "Significant in CALERIE",
    "Significant in both",
    "n_mets_in_signature", "n_overlap_calerie"
  ))
  if (length(integer_cols) > 0) {
    openxlsx::addStyle(
      wb, sheet_name, style_integer,
      rows = (data_start_row + 1):(data_start_row + n_rows),
      cols = integer_cols, gridExpand = TRUE, stack = TRUE
    )
  }

  openxlsx::freezePane(wb, sheet_name, firstActiveRow = freeze_row + 1)

  col_widths <- sapply(seq_len(ncol(df)), function(i) {
    col_data <- df[[i]]
    col_name_width <- nchar(colnames(df)[i])
    if (is.numeric(col_data)) {
      max(col_name_width, 10)
    } else if (is.logical(col_data)) {
      max(col_name_width, 8)
    } else {
      content_width <- max(nchar(as.character(col_data), allowNA = TRUE), na.rm = TRUE)
      min(max(col_name_width, content_width, 10), 40)
    }
  })
  openxlsx::setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = col_widths)
}

# --------------------------------
# Build workbook
# --------------------------------

wb <- openxlsx::createWorkbook()
openxlsx::modifyBaseFont(wb, fontSize = 10, fontName = "Arial")

# --------------------------------
# One sheet: the correlations themselves
#
# This table used to carry one sheet per profile of metabolite-level
# inputs: ~500 rows x 17 columns x 15 sheets, and nowhere in it the
# correlation that Fig. 4 actually reports. The figure's result is 45
# numbers, so that is what the table holds.
#
# Read from the figure's own source data rather than recomputed here, so
# the table and the figure cannot drift apart. The per-metabolite inputs
# remain available in `sheet_data` above if a reviewer asks for them.
# --------------------------------
ST_NUMBER <- 3   # manuscript numbering; also names the output file

mca_source_file <-
  "../Output/Manuscript/03_supplementary/SourceData_Fig_4_MCA.csv"
if (!file.exists(mca_source_file)) {
  stop("Run Fig_04_MCA.R first; it writes ", mca_source_file)
}

# Eight columns: what Fig. 4 reports and what the text cites. The source
# CSV also carries per-profile counts of metabolites moving oppositely and
# of metabolites significant in each dataset; neither the figure nor the
# manuscript uses them, so they stay in the source data and out of the
# table rather than being columns no reader has a use for.
mca_results <- utils::read.csv(mca_source_file, check.names = FALSE) %>%
  dplyr::transmute(
    `Profile`               = study_label,
    `Domain`                = domain,
    `Positive t indicates`  = outcome,
    `CALERIE follow-up`     = fu_plot,
    `Metabolites in common` = n_overlap,
    `Spearman rho`          = spearman_rho_t,
    `P`                     = spearman_p_t,
    `BH-adjusted P (q)`     = q_t
  )

# 15 profiles x 3 follow-ups. A different number means the figure and this
# table were built from different sets of profiles.
stopifnot(nrow(mca_results) == 45)
message("Supplementary Table ", ST_NUMBER, ": ", nrow(mca_results),
        " correlations (", dplyr::n_distinct(mca_results$Profile),
        " profiles x ", dplyr::n_distinct(mca_results$`CALERIE follow-up`),
        " follow-ups)")

write_formatted_sheet(
  wb,
  sheet_name    = "MCA_results",
  df            = mca_results,
  title_text    = sprintf(
    "Supplementary Table %d. Metabolomic concordance analysis (MCA) results.",
    ST_NUMBER),
  highlight_col = "Profile"
)

# --------------------------------
# Save
# --------------------------------

dir.create(
  "../Output/Manuscript/03_supplementary/",
  recursive = TRUE, showWarnings = FALSE
)

openxlsx::saveWorkbook(
  wb,
  file      = sprintf(
    "../Output/Manuscript/03_supplementary/Supplementary_Table_ST%d.xlsx",
    ST_NUMBER),
  overwrite = TRUE
)


####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
