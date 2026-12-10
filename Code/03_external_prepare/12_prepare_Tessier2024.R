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
# Tessier 2024 — healthy lifestyle metabolomic signatures
# Source: Tessier et al. Med 2024;5(3):224-238
# Input: Supplementary Tables S2-S9 (NHS/NHSII/HPFS)
#        Supplementary Table S10 (WHI replication)
# Platform: Broad Institute LC-MS
# N: 11,487 (NHS/NHSII/HPFS), 1,569 (WHI)
# Outcomes:
#   S2: overall healthy lifestyle score (β)
#   S5: BMI 18.5-24.9 (OR)
#   S6: healthier diet (OR)
#   S7: low-moderate alcohol intake (OR)
#   S8: moderate-vigorous physical activity (OR)
#   S9: never smoking (OR)
################################################

# --------------------------------
# Paths
# --------------------------------

tessier_path <- file.path(
  "../../Literature", "Tessier_2024"
)

tessier_outdir <- "../Output/Data/02_external_signatures"

# --------------------------------
# Helper: parse "0.27 (0.25, 0.29)" → point est, SE
# Works for both β (linear) and OR (logistic)
# --------------------------------

parse_est_ci <- function(ci_string, log_transform = FALSE) {
  # handle strings like "0.27 (0.25, 0.29)" or "1.38 (1.31, 1.46)"
  parsed <- stringr::str_match(
    stringr::str_trim(as.character(ci_string)),
    "^(-?[0-9.]+)\\s*\\((-?[0-9.]+),\\s*(-?[0-9.]+)\\)$"
  )
  if (any(is.na(parsed))) return(list(est = NA_real_, se = NA_real_))
  
  point_est <- as.numeric(parsed[2])
  ci_lo     <- as.numeric(parsed[3])
  ci_hi     <- as.numeric(parsed[4])
  
  if (log_transform) {
    # OR: log transform
    log_est <- log(point_est)
    se      <- (log(ci_hi) - log(ci_lo)) / (2 * 1.96)
    list(est = log_est, se = se)
  } else {
    # β: already on linear scale
    se <- (ci_hi - ci_lo) / (2 * 1.96)
    list(est = point_est, se = se)
  }
}

# --------------------------------
# Helper: parse p-value strings
# "<0.001" → 0.001
# --------------------------------

parse_p <- function(p_string) {
  p_string <- stringr::str_replace(
    stringr::str_trim(as.character(p_string)), "^<", ""
  )
  as.numeric(p_string)
}

# --------------------------------
# Helper: read and clean each sheet
# Row 1 = actual column headers embedded in data
# --------------------------------

read_tessier_sheet <- function(filepath) {
  raw <- readxl::read_excel(filepath)
  # row 1 contains true headers
  true_headers <- as.character(raw[1, ])
  df <- raw[-1, ]
  colnames(df) <- c("HMDB", "Metabolite", "Class", "est_ci", "p_value", "bonferroni")
  df <- df %>%
    dplyr::filter(
      !is.na(Metabolite),
      Metabolite != "",
      !is.na(est_ci)
    )
  df
}

################################################
# Build signatures
# S2: β — linear, no log transform
# S5-S9: OR — logistic, log transform
#
# Direction notes:
# S2 lifestyle: β = higher score = healthier → keep as is
# S5 BMI: OR = odds of normal BMI → FLIP so positive = higher/unhealthy BMI
#         consistent with Li 2026 BMI direction
# S6 diet: OR = odds of healthier diet → keep as is (positive = healthier)
# S7 alcohol: OR = odds of moderate alcohol → keep as is
# S8 activity: OR = odds of active lifestyle → keep as is
# S9 smoking: OR = odds of never smoking → FLIP so positive = smoking direction
#             consistent with Li 2026 smoking direction
################################################

# add flip_sign argument to build_sig
build_sig <- function(df,
                      study,
                      contrast,
                      log_transform = FALSE,
                      flip_sign     = FALSE) {
  df %>%
    dplyr::rowwise() %>%
    dplyr::mutate(
      parsed  = list(parse_est_ci(est_ci, log_transform = log_transform)),
      ext_est = parsed$est,
      ext_se  = parsed$se
    ) %>%
    dplyr::ungroup() %>%
    dplyr::filter(
      !is.na(ext_est),
      !is.na(ext_se),
      ext_se > 0,
      is.finite(ext_est / ext_se)
    ) %>%
    dplyr::mutate(
      # flip sign if needed to align directionality
      ext_est              = ext_est * ifelse(flip_sign, -1L, 1L),
      external_effect      = ext_est,
      external_se          = ext_se,
      external_t           = ext_est / ext_se,
      external_p           = purrr::map_dbl(p_value,    parse_p),
      external_fdr         = purrr::map_dbl(bonferroni, parse_p),
      external_fdr05       = purrr::map_dbl(bonferroni, parse_p) < 0.05,
      external_nominal_p05 = purrr::map_dbl(p_value,    parse_p) < 0.05,
      external_direction   = dplyr::case_when(
        external_t > 0 ~ "up",
        external_t < 0 ~ "down",
        TRUE           ~ "none"
      ),
      external_study       = study,
      external_contrast    = contrast,
      refmet_join_key      = Metabolite
    ) %>%
    dplyr::select(
      external_study,
      external_contrast,
      external_metabolite_name = Metabolite,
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
}

# --------------------------------
# Helper: RefMet annotation + 1per
# (same as Wang/Monti pipeline)
# --------------------------------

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
    refmet_results     <- purrr::map(metabolite_list, fetch_refmet_api)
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
# Read all sheets
################################################

s2  <- read_tessier_sheet(file.path(tessier_path, "NIHMS1962992-supplement-1.xlsx"))
s5  <- read_tessier_sheet(file.path(tessier_path, "NIHMS1962992-supplement-4.xlsx"))
s6  <- read_tessier_sheet(file.path(tessier_path, "NIHMS1962992-supplement-5.xlsx"))
s7  <- read_tessier_sheet(file.path(tessier_path, "NIHMS1962992-supplement-6.xlsx"))
s8  <- read_tessier_sheet(file.path(tessier_path, "NIHMS1962992-supplement-7.xlsx"))
s9  <- read_tessier_sheet(file.path(tessier_path, "NIHMS1962992-supplement-8.xlsx"))

message("S2 rows: ", nrow(s2))
message("S5 rows: ", nrow(s5))
message("S6 rows: ", nrow(s6))
message("S7 rows: ", nrow(s7))
message("S8 rows: ", nrow(s8))
message("S9 rows: ", nrow(s9))

################################################
# Build signatures
# S2: β — linear, no log transform
# S5-S9: OR — logistic, log transform
################################################

sig_bmi <- build_sig(s5, "Tessier2024",
                     "BMI 18.5-24.9 NHS/NHSII/HPFS",
                     log_transform = TRUE,
                     flip_sign     = TRUE)   # OR = normal BMI → flip to higher BMI direction

sig_activity <- build_sig(s8, "Tessier2024",
                          "Moderate-vigorous physical activity NHS/NHSII/HPFS",
                          log_transform = TRUE,
                          flip_sign     = TRUE)  # OR = active → flip to sedentary direction

sig_alcohol <- build_sig(s7, "Tessier2024",
                         "Low-moderate alcohol intake NHS/NHSII/HPFS",
                         log_transform = TRUE,
                         flip_sign     = TRUE)  # suggest not flip (although it's flipped now)

sig_smoking <- build_sig(s9, "Tessier2024",
                         "Never smoking NHS/NHSII/HPFS",
                         log_transform = TRUE,
                         flip_sign     = TRUE)   # OR = never smoking → flip to smoking direction

sig_diet <- build_sig(s6, "Tessier2024",
                      "Healthier diet NHS/NHSII/HPFS",
                      log_transform = TRUE,
                      flip_sign     = FALSE)  # don't flip

sig_lifestyle <- build_sig(s2, "Tessier2024",
                           "Healthy lifestyle score NHS/NHSII/HPFS",
                           log_transform = FALSE,
                           flip_sign     = TRUE)

purrr::walk2(
  list(sig_lifestyle, sig_bmi, sig_diet,
       sig_alcohol, sig_activity, sig_smoking),
  c("lifestyle", "bmi", "diet", "alcohol", "activity", "smoking"),
  ~ message(.y, " sig rows: ", nrow(.x),
            " | FDR<0.05: ", sum(.x$external_fdr05, na.rm = TRUE))
)

################################################
# RefMet annotation + 1per for each signature
################################################

process_sig <- function(sig_df, label, outfile) {
  cache_file <- file.path(
    external_sig_cache_dir,
    paste0("Tessier2024_", label, "_refmet_annotations_raw.rds")
  )
  
  sig_refmet <- run_refmet_annotation(
    sig_df, cache_file, paste0("Tessier2024 ", label),
    rerun_refmet = rerun_refmet
  )
  
  sig_1per <- make_1per(sig_refmet)
  message("Tessier2024 ", label, " 1-per-RefMet: ", nrow(sig_1per))
  message("FDR < 0.05: ", sum(sig_1per$external_fdr05, na.rm = TRUE))
  
  saveRDS(sig_1per, outfile)
  message("Saved: ", outfile)
  
  sig_1per
}

tessier_lifestyle_1per <- process_sig(
  sig_lifestyle, "lifestyle",
  file.path(tessier_outdir, "Tessier2024_lifestyle_signature_refmet_1per.rds")
)

tessier_bmi_1per <- process_sig(
  sig_bmi, "bmi",
  file.path(tessier_outdir, "Tessier2024_bmi_signature_refmet_1per.rds")
)

tessier_diet_1per <- process_sig(
  sig_diet, "diet",
  file.path(tessier_outdir, "Tessier2024_diet_signature_refmet_1per.rds")
)

tessier_alcohol_1per <- process_sig(
  sig_alcohol, "alcohol",
  file.path(tessier_outdir, "Tessier2024_alcohol_signature_refmet_1per.rds")
)

tessier_activity_1per <- process_sig(
  sig_activity, "activity",
  file.path(tessier_outdir, "Tessier2024_activity_signature_refmet_1per.rds")
)

tessier_smoking_1per <- process_sig(
  sig_smoking, "smoking",
  file.path(tessier_outdir, "Tessier2024_smoking_signature_refmet_1per.rds")
)




####################################
# Record the end time
####################################
end_time   <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
