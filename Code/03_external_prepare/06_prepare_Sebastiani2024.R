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


###############################################
# Load Sebastiani (2024) data
###############################################

# --------------------------------
# Load Sebastiani path
# --------------------------------

# examine all files in path
literature_root <- file.path(dirname(project_root), "Literature")
sebastiani_dir <- file.path(literature_root, "Sebastiani_2024")
sebastiani_xlsx_files <- list.files(sebastiani_dir, pattern = "\\.xlsx$", full.names = TRUE)

# load Table S1 (supplement-2.xlsx)
file_seb_s1 <- file.path(sebastiani_dir, "NIHMS2038904-supplement-2.xlsx")
seb_s1_raw <- readxl::read_excel(file_seb_s1, sheet = readxl::excel_sheets(file_seb_s1)[1])
seb_s1 <- seb_s1_raw %>% janitor::clean_names()


################################################
# Annotate Sebastiani metabolites through RefMet
################################################

# --------------------------------
# Pull metabolites
# --------------------------------

seb_metabolite_list <- seb_s1 %>%
  dplyr::filter(
    !is.na(compound_name),
    compound_name != ""
  ) %>%
  dplyr::pull(compound_name) %>%
  unique()

# --------------------------------
# Query RefMet, with cache
# --------------------------------

rerun_refmet <- FALSE   # set TRUE to force fresh RefMet API queries
seb_refmet_cache_file <- file.path(external_sig_cache_dir, "Sebastiani2024_refmet_annotations_raw.rds")
dir.create(external_sig_cache_dir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(seb_refmet_cache_file) && !rerun_refmet) {
  message("Loading cached Sebastiani RefMet annotations...")
  seb_refmet_annotations <- readRDS(seb_refmet_cache_file)
} else {
  message("Querying RefMet API for Sebastiani metabolites...")
  seb_refmet_results <- purrr::map(
    seb_metabolite_list,
    fetch_refmet_api
  )
  seb_refmet_annotations <- dplyr::bind_rows(seb_refmet_results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  saveRDS(
    seb_refmet_annotations,
    seb_refmet_cache_file
  )
}

seb_refmet_prefixed <- seb_refmet_annotations %>% dplyr::select(-Input_Name)
colnames(seb_refmet_prefixed) <- ifelse(
  colnames(seb_refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(seb_refmet_prefixed))
)
seb_refmet_prefixed <- seb_refmet_prefixed %>% janitor::clean_names()

# --------------------------------
# Join RefMet annotations back to Sebastiani Table S1
# --------------------------------

seb_s1_refmet <- seb_s1 %>%
  dplyr::mutate(refmet_join_key = compound_name) %>%
  dplyr::left_join(
    seb_refmet_prefixed,
    by = "refmet_join_key"
  ) %>%
  dplyr::mutate(
    refmet_feature_type = dplyr::case_when(
      is.na(refmet_standardized_name) ~ "refmet_no_result",
      refmet_standardized_name == "-" ~ "refmet_unknown",
      TRUE ~ "refmet_mapped"
    )
  )


################################################
# Sebastiani 2024 chronological age signature
################################################

seb_age_sig_refmet_1per <- seb_s1_refmet %>%
  dplyr::filter(
    refmet_feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != "",
    !is.na(age_effect),
    !is.na(age_pval_adj)
  ) %>%
  dplyr::transmute(
    external_study = "Sebastiani 2024",
    external_contrast = "LLFS chronological age association",
    external_metabolite_name = compound_name,
    external_effect = age_effect,
    external_se = NA_real_,
    external_t = sign(external_effect) * qnorm(age_pval_adj / 2, lower.tail = FALSE),
    external_p = age_pval_adj,
    external_fdr = age_pval_adj,
    external_direction = dplyr::case_when(
      external_effect > 0 ~ "UP_with_age",
      external_effect < 0 ~ "DOWN_with_age",
      TRUE ~ "NO_CHANGE"
    ),
    external_nominal_p05 = external_p < 0.05,
    external_fdr05 = age_fdr_05,
    refmet_standardized_name,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class,
    sebastiani_original_standardized_name = standardized_name
  ) %>%
  dplyr::filter(
    is.finite(external_t)
  ) %>%
  dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()




################################################
# Save standardized external signature objects
################################################

saveRDS(seb_age_sig_refmet_1per, "../Output/Data/02_external_signatures/Sebastiani2024_LLFS_age_signature_refmet_1per.rds")



#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)