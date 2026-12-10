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

st2_export <- readRDS(
  "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds"
)
list2env(st2_export, envir = .GlobalEnv)


################################################
# Keep only RefMet-mapped CALERIE metabolites
# one feature per refmet_standardized_name
################################################

# #OLD
# metanno_calerie_refmet_1per_old <- metanno_calerie %>%
#   dplyr::filter(
#     feature_type == "refmet_mapped",
#     !is.na(refmet_standardized_name),
#     refmet_standardized_name != "-",
#     refmet_standardized_name != ""
#   ) %>%
#   dplyr::group_by(refmet_standardized_name) %>%
#   dplyr::arrange(metabolon_chemical_name, .by_group = TRUE) %>%
#   dplyr::slice(1) %>%
#   dplyr::ungroup()

# NEW — select by lowest FDR then largest absolute t-statistic
# First join MWAS results to get FDR and t-statistics per metabolite
metanno_calerie_refmet_1per <- metanno_calerie %>%
  dplyr::filter(
    feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != ""
  ) %>%
  dplyr::left_join(
    res_will %>%
      dplyr::group_by(ANALYTE_NAME) %>%
      dplyr::summarise(
        min_fdr = min(BH_P_VALUE, na.rm = TRUE),
        max_abs_t = max(abs(EFFECT_SIZE / SE), na.rm = TRUE),
        .groups = "drop"
      ),
    by = c("metabolon_chemical_name" = "ANALYTE_NAME")
  ) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::arrange(min_fdr, dplyr::desc(max_abs_t), .by_group = TRUE) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

stopifnot(
  sum(duplicated(metanno_calerie_refmet_1per$refmet_standardized_name)) == 0
)

message("RefMet-mapped metabolites (1 per name): ",
        nrow(metanno_calerie_refmet_1per))

################################################
# Filter CALERIE result tables to 1-per-RefMet
################################################

calerie_keep_analytes <- metanno_calerie_refmet_1per$metabolon_chemical_name
message("Analytes to keep: ", length(calerie_keep_analytes))

# filter res_will
res_will_refmet_1per <- res_will %>%
  dplyr::filter(ANALYTE_NAME %in% calerie_keep_analytes) %>%
  dplyr::left_join(
    metanno_calerie_refmet_1per %>%
      dplyr::select(
        ANALYTE_NAME             = metabolon_chemical_name,
        refmet_standardized_name,
        refmet_super_class,
        refmet_main_class,
        refmet_sub_class,
        metabolon_comp_id,
        metabolon_super_pathway,
        metabolon_sub_pathway,
        feature_type
      ),
    by = "ANALYTE_NAME"
  )

# filter res_limma_simple
res_limma_simple_refmet_1per <- res_limma_simple %>%
  dplyr::filter(ANALYTE_NAME %in% calerie_keep_analytes) %>%
  dplyr::left_join(
    metanno_calerie_refmet_1per %>%
      dplyr::select(
        ANALYTE_NAME             = metabolon_chemical_name,
        refmet_standardized_name,
        refmet_super_class,
        refmet_main_class,
        refmet_sub_class,
        metabolon_comp_id,
        metabolon_super_pathway,
        metabolon_sub_pathway,
        feature_type
      ),
    by = "ANALYTE_NAME"
  )

# sanity checks
message("res_will refmet cols present: ",
        all(c("refmet_super_class", "refmet_main_class",
              "refmet_sub_class") %in% colnames(res_will_refmet_1per)))
message("res_limma_simple refmet cols present: ",
        all(c("refmet_super_class", "refmet_main_class",
              "refmet_sub_class") %in% colnames(res_limma_simple_refmet_1per)))

################################################
# Build CALERIE FAST_omics_WAS t-statistic table
# for external signature comparisons
################################################

calerie_fast <- res_will_refmet_1per %>%
  dplyr::filter(
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != ""
  ) %>%
  dplyr::mutate(
    calerie_fu_label = factor(
      dplyr::case_when(
        FU == 1 ~ "6M",
        FU == 2 ~ "12M",
        FU == 3 ~ "24M",
        TRUE    ~ as.character(FU)
      ),
      levels = c("6M", "12M", "24M")
    ),
    calerie_effect      = EFFECT_SIZE,
    calerie_se          = SE,
    calerie_t           = calerie_effect / calerie_se,
    calerie_p           = P_VALUE,
    calerie_fdr         = BH_P_VALUE,
    calerie_direction   = dplyr::case_when(
      calerie_effect > 0 ~ "UP_in_CR",
      calerie_effect < 0 ~ "DOWN_in_CR",
      TRUE               ~ "NO_CHANGE"
    ),
    calerie_nominal_p05 = calerie_p < 0.05,
    calerie_fdr05       = calerie_fdr < 0.05
  ) %>%
  dplyr::select(
    refmet_standardized_name,
    calerie_metabolite_name  = ANALYTE_NAME,
    calerie_fu               = FU,
    calerie_fu_label,
    calerie_effect,
    calerie_se,
    calerie_t,
    calerie_p,
    calerie_fdr,
    calerie_direction,
    calerie_nominal_p05,
    calerie_fdr05,
    metabolon_comp_id,
    metabolon_super_pathway,
    metabolon_sub_pathway,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class,
    feature_type
  )

message("calerie_fast rows: ", nrow(calerie_fast))
message("calerie_fast unique metabolites: ",
        length(unique(calerie_fast$refmet_standardized_name)))


################################################
# CALERIE-internal BMI signature
# metabolite ~ baseline_bmi + covariates
# at baseline (FU=0), same covariate structure as MWAS
################################################

# load QC objects
calerie_met       <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_metabolome.rds")
calerie_sampleanno <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_sampleanno.rds")

# baseline only
baseline_sampleanno <- calerie_sampleanno %>%
  dplyr::filter(FU == 0)

# align metabolome matrix to baseline samples
baseline_met <- calerie_met[, baseline_sampleanno$SAMPLE_ID]
stopifnot(all(colnames(baseline_met) == baseline_sampleanno$SAMPLE_ID))
message("Baseline samples: ", ncol(baseline_met))

# run BMI association for each metabolite
calerie_bmi_res <- purrr::map_dfr(
  rownames(baseline_met),
  function(met) {
    
    y_vec <- as.numeric(baseline_met[met, ])
    
    df <- baseline_sampleanno %>%
      dplyr::mutate(y = y_vec) %>%
      dplyr::filter(
        !is.na(y),
        !is.na(baseline_bmi),
        !is.na(baseline_age_c38),
        !is.na(FEMALE),
        !is.na(deidsite)
      )
    
    if (nrow(df) < 20) {
      return(tibble::tibble(
        metabolite       = met,
        calerie_bmi_beta = NA_real_,
        calerie_bmi_se   = NA_real_,
        calerie_bmi_t    = NA_real_,
        calerie_bmi_p    = NA_real_
      ))
    }
    
    fit <- tryCatch(
      lm(
        y ~ baseline_bmi + baseline_age_c38 + FEMALE + deidsite,
        data = df
      ),
      error = function(e) NULL
    )
    
    if (is.null(fit)) {
      return(tibble::tibble(
        metabolite       = met,
        calerie_bmi_beta = NA_real_,
        calerie_bmi_se   = NA_real_,
        calerie_bmi_t    = NA_real_,
        calerie_bmi_p    = NA_real_
      ))
    }
    
    coefs <- summary(fit)$coefficients
    
    tibble::tibble(
      metabolite       = met,
      calerie_bmi_beta = coefs["baseline_bmi", "Estimate"],
      calerie_bmi_se   = coefs["baseline_bmi", "Std. Error"],
      calerie_bmi_t    = coefs["baseline_bmi", "t value"],
      calerie_bmi_p    = coefs["baseline_bmi", "Pr(>|t|)"]
    )
  }
)

message("CALERIE BMI t-stats computed: ", nrow(calerie_bmi_res))
message("Non-missing: ", sum(!is.na(calerie_bmi_res$calerie_bmi_t)))

# join RefMet names
calerie_bmi_refmet <- calerie_bmi_res %>%
  dplyr::left_join(
    metanno_calerie_refmet_1per %>%
      dplyr::select(
        metabolite               = metabolon_chemical_name,
        refmet_standardized_name,
        refmet_super_class,
        refmet_main_class,
        refmet_sub_class
      ),
    by = "metabolite"
  ) %>%
  dplyr::filter(
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "",
    refmet_standardized_name != "-",
    !is.na(calerie_bmi_t),
    is.finite(calerie_bmi_t)
  ) %>%
  dplyr::arrange(calerie_bmi_p) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

message("RefMet-mapped CALERIE BMI metabolites: ", nrow(calerie_bmi_refmet))

################################################
# Save
################################################
saveRDS(
  calerie_fast,
  "../Output/Data/01_CALERIE_primary/CALERIE_FASTomicsWAS_refmet_tstats.rds"
)

saveRDS(
  calerie_bmi_refmet,
  "../Output/Data/01_CALERIE_primary/CALERIE_BMI_signature_refmet_1per.rds"
)

message("CALERIE prepare script complete.")


####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)