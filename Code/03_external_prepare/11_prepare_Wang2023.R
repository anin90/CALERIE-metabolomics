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
# Wang 2023 — mortality + CVD mortality + longevity signatures
# Source: Wang et al. Nat Commun 2023;14:5744
# Input: Supplementary Data 1 (all-cause + CVD mortality)
#        Supplementary Data 6 (longevity, reaching age 85)
# Platform: Broad Institute LC-MS (NHS/NHSII/HPFS)
# N: 11,634 (mortality), 5,297 (longevity)
# Follow-up: median 22.6 years
#
# All-cause mortality: Cox HR → log(HR)/SE
# CVD mortality: Cox HR → log(HR)/SE
# Longevity: logistic OR → log(OR)/SE

################################################

# --------------------------------
# Paths
# --------------------------------

wang_file <- file.path(
  "../../Literature", "Wang_2023",
  "41467_2023_41515_MOESM4_ESM.xlsx"
)

wang_mortality_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Wang2023_mortality_refmet_annotations_raw.rds"
)

wang_cvd_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Wang2023_cvd_mortality_refmet_annotations_raw.rds"
)

wang_longevity_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Wang2023_longevity_refmet_annotations_raw.rds"
)

wang_mortality_outfile <- "../Output/Data/02_external_signatures/Wang2023_mortality_signature_refmet_1per.rds"
wang_cvd_outfile        <- "../Output/Data/02_external_signatures/Wang2023_cvd_mortality_signature_refmet_1per.rds"
wang_longevity_outfile  <- "../Output/Data/02_external_signatures/Wang2023_longevity_signature_refmet_1per.rds"

# --------------------------------
# Load raw sheets
# --------------------------------

wang_s1_raw <- readxl::read_excel(
  wang_file,
  sheet = "Supplementary Data 1",
  skip  = 2
) %>%
  janitor::clean_names()

wang_s6_raw <- readxl::read_excel(
  wang_file,
  sheet = "Supplementary Data 6",
  skip  = 2
) %>%
  janitor::clean_names()

message("Wang S1 rows: ", nrow(wang_s1_raw))
message("Wang S6 rows: ", nrow(wang_s6_raw))

# --------------------------------
# Helper: parse "1.12 (1.08, 1.16)" → log(est), SE
# --------------------------------

parse_ratio_ci <- function(ci_string) {
  parsed <- stringr::str_match(
    as.character(ci_string),
    "^([0-9.]+)\\s*\\(([0-9.]+),\\s*([0-9.]+)\\)$"
  )
  point_est <- as.numeric(parsed[2])
  ci_lo     <- as.numeric(parsed[3])
  ci_hi     <- as.numeric(parsed[4])
  log_est   <- log(point_est)
  se        <- (log(ci_hi) - log(ci_lo)) / (2 * 1.96)
  list(log_est = log_est, se = se)
}

# --------------------------------
# Helper: parse p-value strings
# "<0.001" → 0.001, "1E-3" → 0.001
# --------------------------------

parse_p <- function(p_string) {
  p_string <- stringr::str_replace(as.character(p_string), "^<", "")
  as.numeric(p_string)
}

################################################
# ALL-CAUSE MORTALITY SIGNATURE
# S1: hr_95_percent_ci_2 | p_3 | fdr_4
################################################

wang_mortality_parsed <- wang_s1_raw %>%
  dplyr::filter(
    !is.na(metabolite),
    metabolite != "",
    !is.na(hr_95_percent_ci_2)
  ) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    parsed = list(parse_ratio_ci(hr_95_percent_ci_2)),
    log_hr = parsed$log_est,
    se_hr  = parsed$se
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-parsed)

wang_mortality_sig <- wang_mortality_parsed %>%
  dplyr::mutate(
    # NO sign flip
    external_effect      =  log_hr,
    external_se          =  se_hr,
    external_t           =  log_hr / se_hr,
    external_p           =  purrr::map_dbl(p_3,   parse_p),
    external_fdr         =  purrr::map_dbl(fdr_4, parse_p),
    external_fdr05       =  purrr::map_dbl(fdr_4, parse_p) < 0.05,
    external_nominal_p05 =  purrr::map_dbl(p_3,   parse_p) < 0.05,
    external_direction   = dplyr::case_when(
      external_t >  0 ~ "up",
      external_t <  0 ~ "down",
      TRUE            ~ "none"
    ),
    external_study    = "Wang2023",
    external_contrast = "All-cause mortality NHS/NHSII/HPFS",
    refmet_join_key   = metabolite
  ) %>%
  dplyr::filter(
    is.finite(external_t),
    !is.na(external_t),
    external_se > 0
  ) %>%
  dplyr::select(
    external_study,
    external_contrast,
    external_metabolite_name = metabolite,
    refmet_join_key,
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction,
    external_nominal_p05,
    external_fdr05
  )

message("Wang2023 all-cause mortality raw: ", nrow(wang_mortality_sig), " metabolites")
message("FDR < 0.05: ", sum(wang_mortality_sig$external_fdr05, na.rm = TRUE))

################################################
# CARDIOVASCULAR MORTALITY SIGNATURE
# S1: hr_95_percent_ci_5 | p_6 | fdr_7
################################################

wang_cvd_parsed <- wang_s1_raw %>%
  dplyr::filter(
    !is.na(metabolite),
    metabolite != "",
    !is.na(hr_95_percent_ci_5)
  ) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    parsed = list(parse_ratio_ci(hr_95_percent_ci_5)),
    log_hr = parsed$log_est,
    se_hr  = parsed$se
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-parsed)

wang_cvd_sig <- wang_cvd_parsed %>%
  dplyr::mutate(
    # NO sign flip
    external_effect      =  log_hr,
    external_se          =  se_hr,
    external_t           =  log_hr / se_hr,
    external_p           =  purrr::map_dbl(p_6,   parse_p),
    external_fdr         =  purrr::map_dbl(fdr_7, parse_p),
    external_fdr05       =  purrr::map_dbl(fdr_7, parse_p) < 0.05,
    external_nominal_p05 =  purrr::map_dbl(p_6,   parse_p) < 0.05,
    external_direction   = dplyr::case_when(
      external_t >  0 ~ "up",
      external_t <  0 ~ "down",
      TRUE            ~ "none"
    ),
    external_study    = "Wang2023",
    external_contrast = "Cardiovascular mortality NHS/NHSII/HPFS",
    refmet_join_key   = metabolite
  ) %>%
  dplyr::filter(
    is.finite(external_t),
    !is.na(external_t),
    external_se > 0
  ) %>%
  dplyr::select(
    external_study,
    external_contrast,
    external_metabolite_name = metabolite,
    refmet_join_key,
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction,
    external_nominal_p05,
    external_fdr05
  )

message("Wang2023 CVD mortality raw: ", nrow(wang_cvd_sig), " metabolites")
message("FDR < 0.05: ", sum(wang_cvd_sig$external_fdr05, na.rm = TRUE))

################################################
# LONGEVITY SIGNATURE
# S6: or_95_percent_ci | p_3 | fdr_4
################################################

wang_longevity_parsed <- wang_s6_raw %>%
  dplyr::filter(
    !is.na(metabolite),
    metabolite != "",
    !is.na(or_95_percent_ci)
  ) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    parsed = list(parse_ratio_ci(or_95_percent_ci)),
    log_or = parsed$log_est,
    se_or  = parsed$se
  ) %>%
  dplyr::ungroup() %>%
  dplyr::select(-parsed)

wang_longevity_sig <- wang_longevity_parsed %>%
  dplyr::mutate(
    # NO sign flip
    external_effect      =  log_or,
    external_se          =  se_or,
    external_t           =  log_or / se_or,
    external_p           =  purrr::map_dbl(p_3,   parse_p),
    external_fdr         =  purrr::map_dbl(fdr_4, parse_p),
    external_fdr05       =  purrr::map_dbl(fdr_4, parse_p) < 0.05,
    external_nominal_p05 =  purrr::map_dbl(p_3,   parse_p) < 0.05,
    external_direction   = dplyr::case_when(
      external_t >  0 ~ "up",
      external_t <  0 ~ "down",
      TRUE            ~ "none"
    ),
    external_study    = "Wang2023",
    external_contrast = "Longevity reaching age 85 NHS/NHSII/HPFS",
    refmet_join_key   = metabolite
  ) %>%
  dplyr::filter(
    is.finite(external_t),
    !is.na(external_t),
    external_se > 0
  ) %>%
  dplyr::select(
    external_study,
    external_contrast,
    external_metabolite_name = metabolite,
    refmet_join_key,
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction,
    external_nominal_p05,
    external_fdr05
  )

message("Wang2023 longevity raw: ", nrow(wang_longevity_sig), " metabolites")
message("FDR < 0.05: ", sum(wang_longevity_sig$external_fdr05, na.rm = TRUE))

################################################
# RefMet annotation — shared helpers
################################################

run_refmet_annotation <- function(sig_df,
                                  cache_file,
                                  label,
                                  rerun_refmet = FALSE) {
  
  metabolite_list <- sig_df %>%
    dplyr::filter(!is.na(refmet_join_key), refmet_join_key != "") %>%
    dplyr::pull(refmet_join_key) %>%
    unique()
  
  message("Unique metabolites for RefMet (", label, "): ", length(metabolite_list))
  dir.create(external_sig_cache_dir, recursive = TRUE, showWarnings = FALSE)
  
  if (file.exists(cache_file) && !rerun_refmet) {
    message("Loading cached ", label, " RefMet annotations...")
    refmet_annotations <- readRDS(cache_file)
  } else {
    message("Querying RefMet API for ", label, " metabolites...")
    refmet_results <- purrr::map(metabolite_list, fetch_refmet_api)
    refmet_annotations <- dplyr::bind_rows(refmet_results) %>%
      dplyr::mutate(refmet_join_key = Input_Name)
    saveRDS(refmet_annotations, cache_file)
  }
  
  refmet_prefixed <- refmet_annotations %>%
    dplyr::select(-Input_Name)
  
  colnames(refmet_prefixed) <- ifelse(
    colnames(refmet_prefixed) == "refmet_join_key",
    "refmet_join_key",
    paste0("refmet_", colnames(refmet_prefixed))
  )
  
  refmet_prefixed <- refmet_prefixed %>% janitor::clean_names()
  
  sig_refmet <- sig_df %>%
    dplyr::left_join(refmet_prefixed, by = "refmet_join_key") %>%
    dplyr::mutate(
      refmet_feature_type = dplyr::case_when(
        is.na(refmet_standardized_name)  ~ "refmet_no_result",
        refmet_standardized_name == "-"  ~ "refmet_unknown",
        TRUE                             ~ "refmet_mapped"
      )
    )
  
  message(label, " RefMet mapped: ",
          sum(sig_refmet$refmet_feature_type == "refmet_mapped"))
  message(label, " RefMet no result: ",
          sum(sig_refmet$refmet_feature_type == "refmet_no_result"))
  
  sig_refmet
}

make_1per <- function(sig_refmet) {
  sig_refmet %>%
    dplyr::filter(
      refmet_feature_type == "refmet_mapped",
      !is.na(refmet_standardized_name),
      refmet_standardized_name != "-",
      refmet_standardized_name != "",
      !is.na(external_t),
      is.finite(external_t)
    ) %>%
    dplyr::transmute(
      external_study           = external_study,
      external_contrast        = external_contrast,
      external_metabolite_name = external_metabolite_name,
      external_effect          = external_effect,
      external_se              = external_se,
      external_t               = external_t,
      external_p               = external_p,
      external_fdr             = external_fdr,
      external_direction       = external_direction,
      external_nominal_p05     = external_nominal_p05,
      external_fdr05           = external_fdr05,
      refmet_standardized_name = refmet_standardized_name,
      refmet_super_class       = refmet_super_class,
      refmet_main_class        = refmet_main_class,
      refmet_sub_class         = refmet_sub_class
    ) %>%
    dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
    dplyr::group_by(refmet_standardized_name) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()
}

rerun_refmet <- FALSE

################################################
# Annotate — all-cause mortality
################################################

wang_mortality_sig_refmet <- run_refmet_annotation(
  wang_mortality_sig,
  wang_mortality_refmet_cache_file,
  label = "Wang2023 all-cause mortality"
)

wang_mortality_sig_refmet_1per <- make_1per(wang_mortality_sig_refmet)

message("Wang2023 all-cause mortality 1-per-RefMet: ", nrow(wang_mortality_sig_refmet_1per))
message("FDR < 0.05: ", sum(wang_mortality_sig_refmet_1per$external_fdr05, na.rm = TRUE))

saveRDS(wang_mortality_sig_refmet_1per, wang_mortality_outfile)
message("Saved: ", wang_mortality_outfile)

################################################
# Annotate — CVD mortality
################################################

wang_cvd_sig_refmet <- run_refmet_annotation(
  wang_cvd_sig,
  wang_cvd_refmet_cache_file,
  label = "Wang2023 CVD mortality"
)

wang_cvd_sig_refmet_1per <- make_1per(wang_cvd_sig_refmet)

message("Wang2023 CVD mortality 1-per-RefMet: ", nrow(wang_cvd_sig_refmet_1per))
message("FDR < 0.05: ", sum(wang_cvd_sig_refmet_1per$external_fdr05, na.rm = TRUE))

saveRDS(wang_cvd_sig_refmet_1per, wang_cvd_outfile)
message("Saved: ", wang_cvd_outfile)

################################################
# Annotate — longevity
################################################

wang_longevity_sig_refmet <- run_refmet_annotation(
  wang_longevity_sig,
  wang_longevity_refmet_cache_file,
  label = "Wang2023 longevity"
)

wang_longevity_sig_refmet_1per <- make_1per(wang_longevity_sig_refmet)

message("Wang2023 longevity 1-per-RefMet: ", nrow(wang_longevity_sig_refmet_1per))
message("FDR < 0.05: ", sum(wang_longevity_sig_refmet_1per$external_fdr05, na.rm = TRUE))

saveRDS(wang_longevity_sig_refmet_1per, wang_longevity_outfile)
message("Saved: ", wang_longevity_outfile)

####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)