####################################
# Record the start time
####################################
start_time <- proc.time()

#################################
# Load necessary libraries & fn()
#################################

# ----------------------------------
# Setup
# ----------------------------------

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
# Load standardized objects for comparison
################################################

calerie_fast_sig <- readRDS("../Output/Data/01_CALERIE_primary/CALERIE_FASTomicsWAS_refmet_tstats.rds")
abou_age_sig <- readRDS("../Output/Data/02_external_signatures/AbouElhassan2025_Fig4A_CR_signature_refmet_1per.rds")
darst_age_sig <- readRDS("../Output/Data/02_external_signatures/Darst2019_age_signature_refmet_1per.rds")
bunning_age_sig <- readRDS("../Output/Data/02_external_signatures/Bunning2019_adult_age_signature_refmet_1per.rds")
jankowski_age_sig <- readRDS("../Output/Data/02_external_signatures/Jankowski2025_mouse_serum_age_signature_refmet_1per.rds")
ghosh_gfr_sig <- readRDS("../Output/Data/02_external_signatures/Ghosh2024_gfr_kidney_signature_refmet_1per.rds")
seb_age_sig <- readRDS("../Output/Data/02_external_signatures/Sebastiani2024_LLFS_age_signature_refmet_1per.rds")
li_t2d_sig <- readRDS("../Output/Data/02_external_signatures/Li2026_T2D_signature_refmet_1per.rds")
li_trait_sig <- readRDS("../Output/Data/02_external_signatures/Li2026_Trait_signature_refmet_1per.rds")
morze_t2d_sig <- readRDS("../Output/Data/02_external_signatures/Morze2022_T2D_signature_refmet_1per.rds")
sekula_gfr_sig <- readRDS("../Output/Data/02_external_signatures/Sekula2015_GFR_signature_refmet_1per.rds")
monti_age_sig <- readRDS("../Output/Data/02_external_signatures/Monti2026_NECS_age_signature_refmet_1per.rds")
monti_el_sig <- readRDS("../Output/Data/02_external_signatures/Monti2026_NECS_EL_signature_refmet_1per.rds")
monti_survival_sig <- readRDS("../Output/Data/02_external_signatures/Monti2026_NECS_survival_signature_refmet_1per.rds")
wang_mortality_sig <- readRDS("../Output/Data/02_external_signatures/Wang2023_mortality_signature_refmet_1per.rds")
wang_cvd_sig <- readRDS("../Output/Data/02_external_signatures/Wang2023_cvd_mortality_signature_refmet_1per.rds")
wang_longevity_sig <- readRDS("../Output/Data/02_external_signatures/Wang2023_longevity_signature_refmet_1per.rds")
tessier_bmi_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_bmi_signature_refmet_1per.rds")
tessier_activity_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_activity_signature_refmet_1per.rds")
tessier_alcohol_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_alcohol_signature_refmet_1per.rds")
tessier_smoking_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_smoking_signature_refmet_1per.rds")
tessier_diet_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_diet_signature_refmet_1per.rds")
tessier_lifestyle_sig <- readRDS("../Output/Data/02_external_signatures/Tessier2024_lifestyle_signature_refmet_1per.rds")
olsen_sie_0h_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_SIE_0h_signature_refmet_1per.rds")
olsen_mie_0h_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_MIE_0h_signature_refmet_1per.rds")
olsen_sie_3h_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_SIE_3h_signature_refmet_1per.rds")
olsen_mie_3h_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_MIE_3h_signature_refmet_1per.rds")
olsen_sie_0h_trained_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_SIE_0h_trained_signature_refmet_1per.rds")
olsen_mie_0h_trained_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_MIE_0h_trained_signature_refmet_1per.rds")
olsen_sie_3h_trained_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_SIE_3h_trained_signature_refmet_1per.rds")
olsen_mie_3h_trained_sig <- readRDS("../Output/Data/02_external_signatures/Olsen2026_MIE_3h_trained_signature_refmet_1per.rds")
cao_frailty_sig   <- readRDS("../Output/Data/02_external_signatures/Cao2026_frailty_signature_refmet_1per.rds")
cao_le8_sig       <- readRDS("../Output/Data/02_external_signatures/Cao2026_LE8_signature_refmet_1per.rds")
cao_bmi_sig       <- readRDS("../Output/Data/02_external_signatures/Cao2026_BMI_signature_refmet_1per.rds")
cala_cachexia_sig <- readRDS("../Output/Data/02_external_signatures/Cala2018_cachexia_signature_refmet_1per.rds")
more_cachexia_sig <- readRDS("../Output/Data/02_external_signatures/More2024_cachexia_signature_refmet_1per.rds")


################################################
# Abou Elhassan 2025 rhesus CR vs CALERIE CR
################################################

abou_cr_calerie_compare <- abou_age_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

abou_cr_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = abou_cr_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Abou Elhassan",
  plot_title = "Abou Elhassan (2025) rhesus monkey CR signature vs CALERIE human CR effects",
  x_lab = "Abou Elhassan (2025) rhesus CR t-statistic",
  y_lab = "CALERIE FAST_omics_WAS human CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/AbouElhassan2025_rhesusCR_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = 25,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Darst 2019 human aging vs CALERIE CR
################################################

darst_calerie_compare <- darst_age_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

darst_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = darst_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Darst",
  plot_title = "Darst (2019) aging signature vs CALERIE CR effects",
  x_lab = "Darst (2019) age t-statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/Darst2019_age_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = 25,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Bunning 2019 human aging vs CALERIE CR
################################################

bunning_calerie_compare <- bunning_age_sig %>%
  dplyr::filter(
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != "",
    !is.na(external_t),
    !is.na(external_fdr05)
  ) %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

bunning_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = bunning_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Bunning",
  plot_title = "Bunning (2019) adult-aging signature vs CALERIE CR effects",
  x_lab = "Bunning (2019) adult-age t-statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/Bunning2019_adultAge_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = 25,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Jankowski 2025 mouse serum aging vs CALERIE CR
################################################

jankowski_calerie_compare <- jankowski_age_sig %>%
  dplyr::filter(
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != ""
  ) %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

jankowski_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = jankowski_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Jankowski",
  plot_title = "Jankowski (2025) mouse aging signature vs CALERIE CR effects",
  x_lab = "Jankowski (2025) mouse age t-statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/Jankowski2025_mouseSerumAge_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = 25,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Ghosh 2024 GFR/kidney-function vs CALERIE CR
################################################

ghosh_gfr_calerie_compare <- ghosh_gfr_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

ghosh_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = ghosh_gfr_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Ghosh",
  plot_title = "Ghosh (2024) GFR/kidney-function signature vs CALERIE CR effects",
  x_lab = "Ghosh (2024) GFR/kidney-function t-statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Ghosh2024_GFR_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = Inf,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Sebastiani 2024 aging vs CALERIE CR
################################################

seb_age_calerie_compare <- seb_age_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

seb_age_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = seb_age_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Sebastiani",
  plot_title = "Sebastiani (2024) LLFS chronological-age signature vs CALERIE CR effects",
  x_lab = "Sebastiani (2024) LLFS age signed statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/Sebastiani2024_LLFS_age_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = Inf,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Li 2026 incident T2D risk vs CALERIE CR
################################################

li_t2d_calerie_compare <- li_t2d_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    
    # For T2D-risk signature:
    # opposite sign = CALERIE moves opposite to T2D-risk direction
    calerie_opposite_t2d_risk_direction = opposite_sign_t,
    calerie_same_t2d_risk_direction = same_sign_t
  )

li_t2d_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = li_t2d_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Li",
  plot_title = "Li (2026) incident T2D-risk signature vs CALERIE CR effects",
  x_lab = "Li (2026) incident T2D-risk signed statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Li2026_T2D_risk_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = Inf,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Li 2026 BMI-associated metabolites vs CALERIE CR
################################################

li_bmi_sig <- li_trait_sig %>%
  dplyr::filter(li_trait == "bmi")

li_bmi_calerie_compare <- li_bmi_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    
    # For BMI:
    # opposite sign = CALERIE moves opposite to higher-BMI-associated direction
    calerie_opposite_bmi_direction = opposite_sign_t,
    calerie_same_bmi_direction = same_sign_t
  )

li_bmi_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = li_bmi_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Li BMI",
  plot_title = "Li (2026) BMI-associated signature vs CALERIE CR effects",
  x_lab = "Li (2026) BMI-associated metabolite t-statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Li2026_BMI_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = Inf,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Li 2026 sedentary-lifestyle-associated metabolites vs CALERIE CR
################################################

li_pa_sig <- li_trait_sig %>%
  dplyr::filter(li_trait == "sedentary_lifestyle")

li_pa_calerie_compare <- li_pa_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    
    # For sedentary lifestyle:
    # same sign = CALERIE resembles higher-sedentary_lifestyle-associated metabolite profile
    calerie_same_pa_direction = same_sign_t,
    calerie_opposite_pa_direction = opposite_sign_t
  )

li_pa_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df = li_pa_calerie_compare,
  fu_col = "calerie_fu_label",
  external_t_col = "external_t",
  calerie_t_col = "calerie_t",
  external_fdr_col = "external_fdr05",
  calerie_fdr_col = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name = "Li PA",
  plot_title = "Li (2026) sedentary-lifestyle-associated signature vs CALERIE CR effects",
  x_lab = "Li (2026) sedentary-lifestyle-associated metabolite t-statistic",
  y_lab = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Li2026_SedentaryLifestyle_vs_CALERIE_tstat_concordance.png",
  width = 12,
  height = 5.5,
  dpi = 300,
  label_both_fdr = TRUE,
  max_label_overlaps = Inf,
  alpha_both_fdr = 0.95,
  alpha_other = 0.05
)


################################################
# Li 2026 age-associated metabolites vs CALERIE CR
################################################

li_age_sig <- li_trait_sig %>%
  dplyr::filter(li_trait == "age")

li_age_calerie_compare <- li_age_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

li_age_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = li_age_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Li Age",
  plot_title           = "Li (2026) age-associated signature vs CALERIE CR effects",
  x_lab                = "Li (2026) age-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/Li2026_Age_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Li 2026 current-smoking-associated metabolites vs CALERIE CR
################################################

li_smoking_sig <- li_trait_sig %>%
  dplyr::filter(li_trait == "current_smoking")

li_smoking_calerie_compare <- li_smoking_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    # For smoking: opposite = CALERIE moves away from smoking-associated direction
    calerie_opposite_smoking_direction = opposite_sign_t,
    calerie_same_smoking_direction     = same_sign_t
  )

li_smoking_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = li_smoking_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Li Smoking",
  plot_title           = "Li (2026) smoking-associated signature vs CALERIE CR effects",
  x_lab                = "Li (2026) smoking-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Li2026_Smoking_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Li 2026 alcohol-associated metabolites vs CALERIE CR
################################################

li_alcohol_sig <- li_trait_sig %>%
  dplyr::filter(li_trait == "alcohol")

li_alcohol_calerie_compare <- li_alcohol_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_opposite_alcohol_direction = opposite_sign_t,
    calerie_same_alcohol_direction     = same_sign_t
  )

li_alcohol_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = li_alcohol_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Li Alcohol",
  plot_title           = "Li (2026) alcohol-associated signature vs CALERIE CR effects",
  x_lab                = "Li (2026) alcohol-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Li2026_Alcohol_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Morze 2022 T2D meta-analysis vs CALERIE CR
################################################

morze_t2d_calerie_compare <- morze_t2d_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    # For T2D risk: opposite = CALERIE moves opposite to T2D-risk direction
    calerie_opposite_t2d_risk_direction = opposite_sign_t,
    calerie_same_t2d_risk_direction     = same_sign_t
  )

morze_t2d_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = morze_t2d_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Morze T2D",
  plot_title           = "Morze (2022) incident T2D risk signature vs CALERIE CR effects",
  x_lab                = "Morze (2022) T2D risk t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Morze2022_T2D_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Sekula 2015 GFR/kidney-function vs CALERIE CR
################################################

sekula_gfr_calerie_compare <- sekula_gfr_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

sekula_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = sekula_gfr_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Sekula",
  plot_title           = "Sekula (2015) GFR/kidney-function signature vs CALERIE CR effects",
  x_lab                = "Sekula (2015) GFR/kidney-function t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Sekula2015_GFR_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Monti 2026 NECS age vs CALERIE CR
################################################

monti_age_calerie_compare <- monti_age_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

monti_age_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = monti_age_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Monti Age",
  plot_title           = "Monti (2026) NECS chronological-age signature vs CALERIE CR effects",
  x_lab                = "Monti (2026) NECS age t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/01_aging_vs_CALERIE/Monti2026_NECS_age_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Monti 2026 NECS EL vs CALERIE CR
################################################

monti_EL_calerie_compare <- monti_el_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

monti_EL_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = monti_EL_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Monti EL",
  plot_title           = "Monti (2026) NECS extreme longevity signature vs CALERIE CR effects",
  x_lab                = "Monti (2026) NECS extreme longevity t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Monti2026_NECS_EL_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Monti 2026 NECS Mortality vs CALERIE CR
################################################

monti_survival_calerie_compare <- monti_survival_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

monti_survival_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = monti_survival_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Monti Survival",
  plot_title           = "Monti (2026) NECS mortality signature vs CALERIE CR effects",
  x_lab                = "Monti (2026) NECS mortality t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Monti2026_NECS_survival_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Wang 2023 all-cause mortality vs CALERIE CR
################################################

wang_mortality_calerie_compare <- wang_mortality_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

wang_mortality_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = wang_mortality_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Wang Mortality",
  plot_title           = "Wang (2023) all-cause mortality signature vs CALERIE CR effects",
  x_lab                = "Wang (2023) all-cause mortality t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Wang2023_mortality_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Wang 2023 CVD mortality vs CALERIE CR
################################################

wang_cvd_calerie_compare <- wang_cvd_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

wang_cvd_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = wang_cvd_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Wang CVD",
  plot_title           = "Wang (2023) cardiovascular mortality signature vs CALERIE CR effects",
  x_lab                = "Wang (2023) CVD mortality t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Wang2023_cvd_mortality_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Wang 2023 longevity vs CALERIE CR
################################################

wang_longevity_calerie_compare <- wang_longevity_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

wang_longevity_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = wang_longevity_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Wang Longevity",
  plot_title           = "Wang (2023) longevity signature (reaching age 85) vs CALERIE CR effects",
  x_lab                = "Wang (2023) longevity t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Wang2023_longevity_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Tessier 2024 BMI vs CALERIE CR
################################################

tessier_bmi_calerie_compare <- tessier_bmi_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_opposite_bmi_direction = opposite_sign_t,
    calerie_same_bmi_direction     = same_sign_t
  )

tessier_bmi_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = tessier_bmi_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Tessier BMI",
  plot_title           = "Tessier (2024) BMI-associated signature vs CALERIE CR effects",
  x_lab                = "Tessier (2024) BMI-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Tessier2024_BMI_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Tessier 2024 Sedentary Lifestyle vs CALERIE CR
################################################

tessier_activity_calerie_compare <- tessier_activity_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_same_activity_direction     = same_sign_t,
    calerie_opposite_activity_direction = opposite_sign_t
  )

tessier_activity_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = tessier_activity_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Tessier Sedentary",
  plot_title           = "Tessier (2024) sedentary lifestyle-associated signature vs CALERIE CR effects",
  x_lab                = "Tessier (2024) sedentary lifestyle-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Tessier2024_Activity_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Tessier 2024 Alcohol vs CALERIE CR
################################################

tessier_alcohol_calerie_compare <- tessier_alcohol_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_same_alcohol_direction     = same_sign_t,
    calerie_opposite_alcohol_direction = opposite_sign_t
  )

tessier_alcohol_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = tessier_alcohol_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Tessier Alcohol",
  plot_title           = "Tessier (2024) alcohol-associated signature vs CALERIE CR effects",
  x_lab                = "Tessier (2024) alcohol-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Tessier2024_Alcohol_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Tessier 2024 Smoking vs CALERIE CR
################################################

tessier_smoking_calerie_compare <- tessier_smoking_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_opposite_smoking_direction = opposite_sign_t,
    calerie_same_smoking_direction     = same_sign_t
  )

tessier_smoking_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = tessier_smoking_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Tessier Smoking",
  plot_title           = "Tessier (2024) smoking-associated signature vs CALERIE CR effects",
  x_lab                = "Tessier (2024) smoking-associated metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Tessier2024_Smoking_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Tessier 2024 Diet vs CALERIE CR
################################################

tessier_diet_calerie_compare <- tessier_diet_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_same_diet_direction     = same_sign_t,
    calerie_opposite_diet_direction = opposite_sign_t
  )

tessier_diet_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = tessier_diet_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Tessier Diet",
  plot_title           = "Tessier (2024) diet-associated signature vs CALERIE CR effects",
  x_lab                = "Tessier (2024) healthier diet metabolite t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Tessier2024_Diet_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Tessier 2024 Healthy Lifestyle Score vs CALERIE CR
################################################

tessier_lifestyle_calerie_compare <- tessier_lifestyle_sig %>%
  dplyr::inner_join(
    calerie_fast_sig,
    by = "refmet_standardized_name"
  ) %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t),
    calerie_same_lifestyle_direction     = same_sign_t,
    calerie_opposite_lifestyle_direction = opposite_sign_t
  )

tessier_lifestyle_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = tessier_lifestyle_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Tessier Lifestyle",
  plot_title           = "Tessier (2024) un-healthy lifestyle score signature vs CALERIE CR effects",
  x_lab                = "Tessier (2024) un-healthy lifestyle score t-statistic",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Tessier2024_Lifestyle_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Olsen 2026 SIE 0h vs CALERIE CR
################################################
olsen_sie_0h_calerie_compare <- olsen_sie_0h_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_sie_0h_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_sie_0h_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen SIE 0h",
  plot_title           = "Olsen (2026) sprint-interval exercise (0h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) SIE metabolite t-statistic (pre vs 0h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_SIE_0h_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Olsen 2026 MIE 0h vs CALERIE CR
################################################
olsen_mie_0h_calerie_compare <- olsen_mie_0h_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_mie_0h_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_mie_0h_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen MIE 0h",
  plot_title           = "Olsen (2026) moderate-intensity exercise (0h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) MIE metabolite t-statistic (pre vs 0h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_MIE_0h_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Olsen 2026 SIE 3h vs CALERIE CR
################################################
olsen_sie_3h_calerie_compare <- olsen_sie_3h_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_sie_3h_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_sie_3h_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen SIE 3h",
  plot_title           = "Olsen (2026) sprint-interval exercise (3h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) SIE metabolite t-statistic (pre vs 3h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_SIE_3h_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Olsen 2026 MIE 3h vs CALERIE CR
################################################
olsen_mie_3h_calerie_compare <- olsen_mie_3h_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_mie_3h_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_mie_3h_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen MIE 3h",
  plot_title           = "Olsen (2026) moderate-intensity exercise (3h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) MIE metabolite t-statistic (pre vs 3h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_MIE_3h_vs_CALERIE_tstat_concordance.png",
  width                = 12,
  height               = 5.5,
  dpi                  = 300,
  label_both_fdr       = TRUE,
  max_label_overlaps   = Inf,
  alpha_both_fdr       = 0.95,
  alpha_other          = 0.05
)


################################################
# Olsen 2026 SIE 0h trained vs CALERIE CR
################################################
olsen_sie_0h_trained_calerie_compare <- olsen_sie_0h_trained_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_sie_0h_trained_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_sie_0h_trained_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen SIE 0h trained",
  plot_title           = "Olsen (2026) sprint-interval exercise trained (0h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) SIE trained metabolite t-statistic (pre vs 0h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_SIE_0h_trained_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Olsen 2026 MIE 0h trained vs CALERIE CR
################################################
olsen_mie_0h_trained_calerie_compare <- olsen_mie_0h_trained_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_mie_0h_trained_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_mie_0h_trained_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen MIE 0h trained",
  plot_title           = "Olsen (2026) moderate-intensity exercise trained (0h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) MIE trained metabolite t-statistic (pre vs 0h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_MIE_0h_trained_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Olsen 2026 SIE 3h trained vs CALERIE CR
################################################
olsen_sie_3h_trained_calerie_compare <- olsen_sie_3h_trained_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_sie_3h_trained_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_sie_3h_trained_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen SIE 3h trained",
  plot_title           = "Olsen (2026) sprint-interval exercise trained (3h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) SIE trained metabolite t-statistic (pre vs 3h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_SIE_3h_trained_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Olsen 2026 MIE 3h trained vs CALERIE CR
################################################
olsen_mie_3h_trained_calerie_compare <- olsen_mie_3h_trained_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

olsen_mie_3h_trained_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = olsen_mie_3h_trained_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Olsen MIE 3h trained",
  plot_title           = "Olsen (2026) moderate-intensity exercise trained (3h) vs CALERIE CR effects",
  x_lab                = "Olsen (2026) MIE trained metabolite t-statistic (pre vs 3h)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Olsen2026_MIE_3h_trained_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Cao 2026 frailty index vs CALERIE CR
################################################
cao_frailty_calerie_compare <- cao_frailty_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

cao_frailty_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = cao_frailty_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Cao frailty index",
  plot_title           = "Cao (2026) frailty index vs CALERIE CR effects",
  x_lab                = "Cao (2026) metabolite t-statistic (higher frailty index)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Cao2026_frailty_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Cao 2026 worse cardiovascular health (LE8) vs CALERIE CR
################################################
cao_le8_calerie_compare <- cao_le8_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

cao_le8_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = cao_le8_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Cao worse cardiovascular health",
  plot_title           = "Cao (2026) worse cardiovascular health (LE8) vs CALERIE CR effects",
  x_lab                = "Cao (2026) metabolite t-statistic (worse cardiovascular health, LE8 reverse-coded)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Cao2026_LE8_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Cao 2026 BMI vs CALERIE CR
################################################
cao_bmi_calerie_compare <- cao_bmi_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

cao_bmi_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = cao_bmi_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Cao BMI",
  plot_title           = "Cao (2026) BMI vs CALERIE CR effects",
  x_lab                = "Cao (2026) metabolite t-statistic (higher BMI)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Cao2026_BMI_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# Cala 2018 cancer cachexia vs CALERIE CR
# NOTE: external statistic is log2(FC), not a t-statistic.
#       external_fdr05 is NA for this signature (the
#       reported p column mixes raw and BH values), so
#       external_nominal_p05 is used for the significance
#       flag. All rows are significant by construction.
################################################
cala_cachexia_calerie_compare <- cala_cachexia_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

cala_cachexia_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = cala_cachexia_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_nominal_p05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "Cala cancer cachexia",
  plot_title           = "Cala (2018) cancer cachexia vs CALERIE CR effects",
  x_lab                = "Cala (2018) metabolite log2 fold change (cachexia vs non-cachectic cancer)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/Cala2018_cachexia_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)

################################################
# More 2024 cancer cachexia vs CALERIE CR
# NOTE: external statistic is log2(FC), not a t-statistic.
#       All rows are FDR-significant by construction
#       (Table S1 reports the significant subset only).
################################################
more_cachexia_calerie_compare <- more_cachexia_sig %>%
  dplyr::inner_join(calerie_fast_sig, by = "refmet_standardized_name") %>%
  dplyr::mutate(
    same_sign_t     = sign(external_t) == sign(calerie_t),
    opposite_sign_t = sign(external_t) != sign(calerie_t)
  )

more_cachexia_t_plot_res <- make_external_calerie_tstat_plot(
  compare_df           = more_cachexia_calerie_compare,
  fu_col               = "calerie_fu_label",
  external_t_col       = "external_t",
  calerie_t_col        = "calerie_t",
  external_fdr_col     = "external_fdr05",
  calerie_fdr_col      = "calerie_fdr05",
  metabolite_label_col = "calerie_metabolite_name",
  external_name        = "More cancer cachexia",
  plot_title           = "More (2024) cancer cachexia vs CALERIE CR effects",
  x_lab                = "More (2024) metabolite log2 fold change (cachexia vs non-cachectic cancer)",
  y_lab                = "CALERIE FAST_omics_WAS CR t-statistic",
  output_file          = "../Output/Figures/02_external_signatures/02_other_vs_CALERIE/More2024_cachexia_vs_CALERIE_tstat_concordance.png",
  width                = 12, height = 5.5, dpi = 300,
  label_both_fdr = TRUE, max_label_overlaps = Inf,
  alpha_both_fdr = 0.95, alpha_other = 0.05
)


################################################
# Metabolites significant in CALERIE and external studies
################################################

all_calerie_external_compare <- dplyr::bind_rows(
  darst_calerie_compare,
  bunning_calerie_compare,
  seb_age_calerie_compare,
  ghosh_gfr_calerie_compare,
  li_t2d_calerie_compare,
  li_bmi_calerie_compare,
  li_pa_calerie_compare,
  li_age_calerie_compare,
  li_smoking_calerie_compare,
  li_alcohol_calerie_compare,
  morze_t2d_calerie_compare,
  sekula_gfr_calerie_compare,
  monti_age_calerie_compare,
  monti_EL_calerie_compare,
  monti_survival_calerie_compare,
  wang_mortality_calerie_compare,
  wang_cvd_calerie_compare,
  wang_longevity_calerie_compare,
  tessier_bmi_calerie_compare,
  tessier_activity_calerie_compare,
  tessier_alcohol_calerie_compare,
  tessier_smoking_calerie_compare,
  olsen_sie_0h_calerie_compare,
  olsen_mie_0h_calerie_compare,
  olsen_sie_3h_calerie_compare,        # was missing
  olsen_mie_3h_calerie_compare,        # was missing
  olsen_sie_0h_trained_calerie_compare,
  olsen_mie_0h_trained_calerie_compare,
  olsen_sie_3h_trained_calerie_compare,
  olsen_mie_3h_trained_calerie_compare,
  cao_frailty_calerie_compare,
  cao_le8_calerie_compare,
  cao_bmi_calerie_compare,
  cala_cachexia_calerie_compare,       # external_t = log2FC
  more_cachexia_calerie_compare        # external_t = log2FC
)

both_fdr05_hits <- all_calerie_external_compare %>%
  dplyr::filter(
    calerie_fdr05,
    external_fdr05
  ) %>%
  dplyr::mutate(
    sign_concordance = dplyr::case_when(
      sign(external_t) == sign(calerie_t) ~ "same_direction",
      sign(external_t) != sign(calerie_t) ~ "opposite_direction",
      TRUE ~ NA_character_
    ),
    external_study_label = dplyr::case_when(
      external_study == "Darst 2019"                                                             ~ "Age (Darst)",
      external_study == "Bunning 2019"                                                           ~ "Age (Bunning)",
      external_study == "Sebastiani 2024"                                                        ~ "Age (Sebastiani)",
      external_study == "Ghosh 2024"                                                             ~ "GFR (Ghosh)",
      external_study == "Li 2026" & stringr::str_detect(external_contrast, "T2D")                ~ "T2D (Li)",
      external_study == "Li 2026" & stringr::str_detect(external_contrast, "BMI|bmi")            ~ "BMI (Li)",
      external_study == "Li 2026" & stringr::str_detect(external_contrast, "sedentary|Sedentary")  ~ "Sedentary lifestyle (Li)",
      external_study == "Li 2026" & stringr::str_detect(external_contrast, "age")                ~ "Age (Li)",
      external_study == "Li 2026" & stringr::str_detect(external_contrast, "smoking|Smoking")    ~ "Smoking (Li)",
      external_study == "Li 2026" & stringr::str_detect(external_contrast, "alcohol|Alcohol")    ~ "Alcohol (Li)",
      external_study == "Morze 2022"                                                             ~ "T2D (Morze)",
      external_study == "Sekula2015"                                                             ~ "GFR (Sekula)",
      external_study == "Monti2026" & stringr::str_detect(external_contrast, "age")              ~ "Age (Monti)",
      external_study == "Monti2026" & stringr::str_detect(external_contrast, "EL")               ~ "Longevity (Monti)",
      external_study == "Monti2026" & stringr::str_detect(external_contrast, "survival")         ~ "Survival (Monti)",
      
      external_study == "Wang2023" & stringr::str_detect(external_contrast, "mortality")         ~ "Mortality (Wang)",
      external_study == "Wang2023" & stringr::str_detect(external_contrast, "cvd")               ~ "CVD (Wang)",
      external_study == "Wang2023" & stringr::str_detect(external_contrast, "longevity")         ~ "Longevity (Wang)",
      
      external_study == "Tessier2024" & stringr::str_detect(external_contrast, "bmi|BMI")           ~ "BMI (Tessier)",
      external_study == "Tessier2024" & stringr::str_detect(external_contrast, "activity|Activity")  ~ "Sedentary lifestyle (Tessier)",
      external_study == "Tessier2024" & stringr::str_detect(external_contrast, "alcohol|Alcohol")    ~ "Alcohol (Tessier)",
      external_study == "Tessier2024" & stringr::str_detect(external_contrast, "smoking|Smoking")    ~ "Smoking (Tessier)",
      
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "SIE untrained.*0h")    ~ "SIE 0h (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "MIE untrained.*0h")    ~ "MIE 0h (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "SIE untrained.*3h")    ~ "SIE 3h (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "MIE untrained.*3h")    ~ "MIE 3h (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "SIE trained.*0h")      ~ "SIE 0h trained (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "MIE trained.*0h")      ~ "MIE 0h trained (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "SIE trained.*3h")      ~ "SIE 3h trained (Olsen)",
      external_study == "Olsen2026" & stringr::str_detect(external_contrast, "MIE trained.*3h")      ~ "MIE 3h trained (Olsen)",
      
      external_study == "Cao2026" & stringr::str_detect(external_contrast, "frailty|Frailty")        ~ "Frailty (Cao)",
      external_study == "Cao2026" & stringr::str_detect(external_contrast, "LE8|cardiovascular")     ~ "Poor cardiovascular health (Cao)",
      external_study == "Cao2026" & stringr::str_detect(external_contrast, "BMI")                    ~ "BMI (Cao)",
      
      external_study == "Cala2018"                                                                   ~ "Cachexia (Cala)",
      external_study == "More2024"                                                                   ~ "Cachexia (More)",
      
      TRUE ~ external_study
    )
  )


################################################
# Collect Spearman correlations across all external comparisons
################################################

extract_spearman_summary <- function(plot_res, study_label, comparison_label) {
  plot_res$summary %>%
    dplyr::mutate(
      study_label      = study_label,
      comparison_label = comparison_label,
      .before = 1
    )
}

spearman_summary_df <- dplyr::bind_rows(
  
  extract_spearman_summary(
    darst_t_plot_res,
    study_label      = "Age (Darst)",
    comparison_label = "Human age vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    bunning_t_plot_res,
    study_label      = "Age (Bunning)",
    comparison_label = "Human adult age vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    seb_age_t_plot_res,
    study_label      = "Age (Sebastiani)",
    comparison_label = "Human chronological age vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    li_age_t_plot_res,
    study_label      = "Age (Li)",
    comparison_label = "Human age-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    ghosh_t_plot_res,
    study_label      = "GFR (Ghosh)",
    comparison_label = "Human GFR/kidney function vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    li_t2d_t_plot_res,
    study_label      = "T2D (Li)",
    comparison_label = "Human T2D-risk vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    li_bmi_t_plot_res,
    study_label      = "BMI (Li)",
    comparison_label = "Human BMI-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    li_pa_t_plot_res,
    study_label      = "Sedentary lifestyle (Li)",
    comparison_label = "Human sedentary lifestyle metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    li_smoking_t_plot_res,
    study_label      = "Smoking (Li)",
    comparison_label = "Human smoking-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    li_alcohol_t_plot_res,
    study_label      = "Alcohol (Li)",
    comparison_label = "Human alcohol-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    morze_t2d_t_plot_res,
    study_label      = "T2D (Morze)",
    comparison_label = "Human T2D risk meta-analysis vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    sekula_t_plot_res,
    study_label      = "GFR (Sekula)",
    comparison_label = "Human GFR/kidney function vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    monti_age_t_plot_res,
    study_label      = "Age (Monti)",
    comparison_label = "Human chronological age vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    monti_EL_t_plot_res,
    study_label      = "Longevity (Monti)",
    comparison_label = "Human extreme longevity vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    monti_survival_t_plot_res,
    study_label      = "Survival (Monti)",
    comparison_label = "Human mortality risk vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    wang_mortality_t_plot_res,
    study_label      = "Mortality (Wang)",
    comparison_label = "Human mortality risk vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    wang_cvd_t_plot_res,
    study_label      = "CVD mortality (Wang)",
    comparison_label = "Human CVD mortality vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    wang_longevity_t_plot_res,
    study_label      = "Longevity (Wang)",
    comparison_label = "Human longevity vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    tessier_bmi_t_plot_res,
    study_label      = "BMI (Tessier)",
    comparison_label = "Human BMI-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    tessier_activity_t_plot_res,
    study_label      = "Sedentary lifestyle (Tessier)",
    comparison_label = "Human sedentary lifestyle metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    tessier_alcohol_t_plot_res,
    study_label      = "Alcohol (Tessier)",
    comparison_label = "Human alcohol-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    tessier_smoking_t_plot_res,
    study_label      = "Smoking (Tessier)",
    comparison_label = "Human smoking-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_sie_0h_t_plot_res,
    study_label      = "SIE 0h (Olsen)",
    comparison_label = "Human sprint-interval exercise metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_mie_0h_t_plot_res,
    study_label      = "MIE 0h (Olsen)",
    comparison_label = "Human moderate-intensity exercise metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_sie_3h_t_plot_res,
    study_label      = "SIE 3h (Olsen)",
    comparison_label = "Human sprint-interval exercise recovery metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_mie_3h_t_plot_res,
    study_label      = "MIE 3h (Olsen)",
    comparison_label = "Human moderate-intensity exercise recovery metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_sie_0h_trained_t_plot_res,
    study_label      = "SIE 0h trained (Olsen)",
    comparison_label = "Human sprint-interval exercise trained metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_mie_0h_trained_t_plot_res,
    study_label      = "MIE 0h trained (Olsen)",
    comparison_label = "Human moderate-intensity exercise trained metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_sie_3h_trained_t_plot_res,
    study_label      = "SIE 3h trained (Olsen)",
    comparison_label = "Human sprint-interval exercise trained recovery metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    olsen_mie_3h_trained_t_plot_res,
    study_label      = "MIE 3h trained (Olsen)",
    comparison_label = "Human moderate-intensity exercise trained recovery metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    cao_frailty_t_plot_res,
    study_label      = "Frailty (Cao)",
    comparison_label = "Human frailty index vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    cao_le8_t_plot_res,
    study_label      = "Poor cardiovascular health (Cao)",
    comparison_label = "Human cardiovascular health (LE8) vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    cao_bmi_t_plot_res,
    study_label      = "BMI (Cao)",
    comparison_label = "Human BMI-associated metabolites vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    cala_cachexia_t_plot_res,
    study_label      = "Cachexia (Cala)",
    comparison_label = "Human cancer cachexia vs CALERIE human CR"
  ),
  
  extract_spearman_summary(
    more_cachexia_t_plot_res,
    study_label      = "Cachexia (More)",
    comparison_label = "Human cancer cachexia vs CALERIE human CR"
  )
  
)



################################################
# Export objects for Fig3 generation
################################################

fig3_export <- list(spearman_summary_df = spearman_summary_df)
saveRDS(fig3_export, "../Output/Data/02_external_signatures/Fig3_export_objects.rds")


################################################
# Export objects for SF1 generation
################################################

sf1_export <- list(
  all_calerie_external_compare    = all_calerie_external_compare,
  both_fdr05_hits                 = both_fdr05_hits
)
saveRDS(sf1_export, "../Output/Data/02_external_signatures/SF1_export_objects.rds")


################################################
# Export objects for SF2 generation
################################################

sf2_export <- list(
  darst_t_plot_res             = darst_t_plot_res,
  bunning_t_plot_res           = bunning_t_plot_res,
  seb_age_t_plot_res           = seb_age_t_plot_res,
  li_age_t_plot_res            = li_age_t_plot_res,
  li_smoking_t_plot_res        = li_smoking_t_plot_res,
  li_alcohol_t_plot_res        = li_alcohol_t_plot_res,
  li_pa_t_plot_res             = li_pa_t_plot_res,
  li_bmi_t_plot_res            = li_bmi_t_plot_res,
  li_t2d_t_plot_res            = li_t2d_t_plot_res,
  morze_t2d_t_plot_res         = morze_t2d_t_plot_res,
  ghosh_t_plot_res             = ghosh_t_plot_res,
  sekula_t_plot_res            = sekula_t_plot_res,
  monti_age_t_plot_res         = monti_age_t_plot_res,
  monti_EL_t_plot_res          = monti_EL_t_plot_res,
  monti_survival_t_plot_res    = monti_survival_t_plot_res,
  wang_mortality_t_plot_res    = wang_mortality_t_plot_res,
  wang_cvd_t_plot_res          = wang_cvd_t_plot_res,
  wang_longevity_t_plot_res    = wang_longevity_t_plot_res,
  tessier_bmi_t_plot_res       = tessier_bmi_t_plot_res,
  tessier_activity_t_plot_res  = tessier_activity_t_plot_res,
  tessier_alcohol_t_plot_res   = tessier_alcohol_t_plot_res,
  tessier_smoking_t_plot_res   = tessier_smoking_t_plot_res,
  olsen_sie_0h_t_plot_res           = olsen_sie_0h_t_plot_res,
  olsen_mie_0h_t_plot_res           = olsen_mie_0h_t_plot_res,
  olsen_sie_3h_t_plot_res           = olsen_sie_3h_t_plot_res,
  olsen_mie_3h_t_plot_res           = olsen_mie_3h_t_plot_res,
  olsen_sie_0h_trained_t_plot_res   = olsen_sie_0h_trained_t_plot_res,
  olsen_mie_0h_trained_t_plot_res   = olsen_mie_0h_trained_t_plot_res,
  olsen_sie_3h_trained_t_plot_res   = olsen_sie_3h_trained_t_plot_res,
  olsen_mie_3h_trained_t_plot_res   = olsen_mie_3h_trained_t_plot_res,
  cao_frailty_t_plot_res            = cao_frailty_t_plot_res,
  cao_le8_t_plot_res                = cao_le8_t_plot_res,
  cao_bmi_t_plot_res                = cao_bmi_t_plot_res,
  cala_cachexia_t_plot_res          = cala_cachexia_t_plot_res,
  more_cachexia_t_plot_res          = more_cachexia_t_plot_res
)

saveRDS(
  sf2_export,
  "../Output/Data/02_external_signatures/SF2_export_objects.rds"
)


################################################
# Export objects for ST1 generation
################################################

st1_export <- list(
  
  # compare dfs
  darst_calerie_compare              = darst_calerie_compare,
  bunning_calerie_compare            = bunning_calerie_compare,
  seb_age_calerie_compare            = seb_age_calerie_compare,
  li_age_calerie_compare             = li_age_calerie_compare,
  li_smoking_calerie_compare         = li_smoking_calerie_compare,
  li_alcohol_calerie_compare         = li_alcohol_calerie_compare,
  li_pa_calerie_compare              = li_pa_calerie_compare,
  li_bmi_calerie_compare             = li_bmi_calerie_compare,
  li_t2d_calerie_compare             = li_t2d_calerie_compare,
  morze_t2d_calerie_compare          = morze_t2d_calerie_compare,
  ghosh_gfr_calerie_compare          = ghosh_gfr_calerie_compare,
  sekula_gfr_calerie_compare         = sekula_gfr_calerie_compare,
  monti_age_calerie_compare          = monti_age_calerie_compare,
  monti_EL_calerie_compare           = monti_EL_calerie_compare,
  monti_survival_calerie_compare     = monti_survival_calerie_compare,  # <-- was missing
  wang_mortality_calerie_compare     = wang_mortality_calerie_compare,
  wang_cvd_calerie_compare           = wang_cvd_calerie_compare,
  wang_longevity_calerie_compare     = wang_longevity_calerie_compare,
  tessier_bmi_calerie_compare        = tessier_bmi_calerie_compare,
  tessier_activity_calerie_compare   = tessier_activity_calerie_compare,
  tessier_alcohol_calerie_compare    = tessier_alcohol_calerie_compare,
  tessier_smoking_calerie_compare    = tessier_smoking_calerie_compare,
  olsen_sie_0h_calerie_compare          = olsen_sie_0h_calerie_compare,
  olsen_mie_0h_calerie_compare          = olsen_mie_0h_calerie_compare,
  olsen_sie_3h_calerie_compare          = olsen_sie_3h_calerie_compare,
  olsen_mie_3h_calerie_compare          = olsen_mie_3h_calerie_compare,
  olsen_sie_0h_trained_calerie_compare  = olsen_sie_0h_trained_calerie_compare,
  olsen_mie_0h_trained_calerie_compare  = olsen_mie_0h_trained_calerie_compare,
  olsen_sie_3h_trained_calerie_compare  = olsen_sie_3h_trained_calerie_compare,
  olsen_mie_3h_trained_calerie_compare  = olsen_mie_3h_trained_calerie_compare,
  cao_frailty_calerie_compare           = cao_frailty_calerie_compare,
  cao_le8_calerie_compare               = cao_le8_calerie_compare,
  cao_bmi_calerie_compare               = cao_bmi_calerie_compare,
  cala_cachexia_calerie_compare         = cala_cachexia_calerie_compare,
  more_cachexia_calerie_compare         = more_cachexia_calerie_compare,
  
  # signature objects (for n_mets_df)
  darst_age_sig          = darst_age_sig,
  bunning_age_sig        = bunning_age_sig,
  seb_age_sig            = seb_age_sig,
  li_age_sig             = li_age_sig,
  li_smoking_sig         = li_smoking_sig,
  li_alcohol_sig         = li_alcohol_sig,
  li_pa_sig              = li_pa_sig,
  li_bmi_sig             = li_bmi_sig,
  li_t2d_sig             = li_t2d_sig,
  morze_t2d_sig          = morze_t2d_sig,
  ghosh_gfr_sig          = ghosh_gfr_sig,
  sekula_gfr_sig         = sekula_gfr_sig,
  monti_age_sig          = monti_age_sig,
  monti_el_sig           = monti_el_sig,
  monti_survival_sig     = monti_survival_sig,   # <-- was missing
  wang_mortality_sig     = wang_mortality_sig,
  wang_cvd_sig           = wang_cvd_sig,
  wang_longevity_sig     = wang_longevity_sig,
  tessier_bmi_sig        = tessier_bmi_sig,
  tessier_activity_sig   = tessier_activity_sig,
  tessier_alcohol_sig    = tessier_alcohol_sig,
  tessier_smoking_sig    = tessier_smoking_sig,
  olsen_sie_0h_sig              = olsen_sie_0h_sig,
  olsen_mie_0h_sig              = olsen_mie_0h_sig,
  olsen_sie_3h_sig              = olsen_sie_3h_sig,
  olsen_mie_3h_sig              = olsen_mie_3h_sig,
  olsen_sie_0h_trained_sig      = olsen_sie_0h_trained_sig,
  olsen_mie_0h_trained_sig      = olsen_mie_0h_trained_sig,
  olsen_sie_3h_trained_sig      = olsen_sie_3h_trained_sig,
  olsen_mie_3h_trained_sig      = olsen_mie_3h_trained_sig,
  cao_frailty_sig               = cao_frailty_sig,
  cao_le8_sig                   = cao_le8_sig,
  cao_bmi_sig                   = cao_bmi_sig,
  cala_cachexia_sig             = cala_cachexia_sig,
  more_cachexia_sig             = more_cachexia_sig,
  
  # spearman summary (for n_overlap_df)
  spearman_summary_df = spearman_summary_df
  
)

saveRDS(
  st1_export,
  "../Output/Data/02_external_signatures/ST1_export_objects.rds"
)



#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)