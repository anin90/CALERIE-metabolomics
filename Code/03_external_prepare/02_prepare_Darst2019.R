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
# Burcu F Darst 2019 WRAP plasma metabolomics
# Source: Table S1
###############################################

# load Table S1
file_darst_s1 <- "../../Literature/Darst_2019/aging-11-101837-s003.xlsx"
readxl::excel_sheets(file_darst_s1)
darst_s1_raw <- readxl::read_excel(file_darst_s1, sheet = 1) %>% janitor::clean_names()

# load sheet 1
darst_s1 <- darst_s1_raw %>%
  mutate(
    age_fdr = p.adjust(p_age, method = "BH"),
    age_direction = case_when(
      b_age > 0 ~ "UP_with_age",
      b_age < 0 ~ "DOWN_with_age",
      TRUE ~ "NO_CHANGE"
    ),
    age_significant = age_fdr < 0.05
  )

################################################
# Darst 2019 age signature
################################################

darst_age_sig <- darst_s1_raw %>%
  dplyr::filter(
    !is.na(biochemical),
    biochemical != "",
    !is.na(b_age),
    !is.na(se_age),
    !is.na(p_age)
  ) %>%
  dplyr::mutate(
    age_fdr = p.adjust(p_age, method = "BH")
  ) %>%
  dplyr::transmute(
    external_study = "Darst 2019",
    external_contrast = "Age association in WRAP",
    external_metabolite_name = biochemical,
    external_super_pathway = super_pathway,
    external_sub_pathway = sub_pathway,
    external_effect = b_age,
    external_se = se_age,
    external_t = external_effect / external_se,
    external_p = p_age,
    external_fdr = age_fdr,
    external_direction = dplyr::case_when(
      external_effect > 0 ~ "UP_with_age",
      external_effect < 0 ~ "DOWN_with_age",
      TRUE ~ "NO_CHANGE"
    ),
    external_nominal_p05 = external_p < 0.05,
    external_fdr05 = external_fdr < 0.05,
    external_significant = external_fdr05,
    comp_id = as.character(comp_id)
  )


################################################
# Annotate Darst metabolites through RefMet
################################################

# --------------------------------
# Pull metabolites
# --------------------------------

darst_metabolite_list <- darst_age_sig %>%
  dplyr::filter(
    !is.na(external_metabolite_name),
    external_metabolite_name != "",
    !is.na(external_super_pathway),
    external_super_pathway != "Unknown"
  ) %>%
  dplyr::pull(external_metabolite_name) %>%
  unique()

# --------------------------------
# Query RefMet, with cache
# --------------------------------

rerun_refmet <- FALSE   # set TRUE to force fresh RefMet API queries

darst_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Darst2019_refmet_annotations_raw.rds"
)

if (file.exists(darst_refmet_cache_file) && !rerun_refmet) {
  
  message("Loading cached Darst 2019 RefMet annotations...")
  darst_refmet_annotations <- readRDS(darst_refmet_cache_file)
  
} else {
  
  message("Querying RefMet API for Darst 2019 metabolites...")
  
  darst_refmet_results <- purrr::map(
    darst_metabolite_list,
    fetch_refmet_api
  )
  
  darst_refmet_annotations <- dplyr::bind_rows(darst_refmet_results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  
  saveRDS(
    darst_refmet_annotations,
    darst_refmet_cache_file
  )
}

# --------------------------------
# Prefix RefMet columns
# --------------------------------

darst_refmet_prefixed <- darst_refmet_annotations %>%
  dplyr::select(-Input_Name)

colnames(darst_refmet_prefixed) <- ifelse(
  colnames(darst_refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(darst_refmet_prefixed))
)

darst_refmet_prefixed <- darst_refmet_prefixed %>%
  janitor::clean_names()

# --------------------------------
# Join RefMet annotations back to Darst
# --------------------------------

darst_age_sig_refmet <- darst_age_sig %>%
  dplyr::mutate(refmet_join_key = external_metabolite_name) %>%
  dplyr::left_join(
    darst_refmet_prefixed,
    by = "refmet_join_key"
  ) %>%
  dplyr::mutate(
    refmet_feature_type = dplyr::case_when(
      external_super_pathway == "Unknown" ~ "external_unknown",
      is.na(refmet_standardized_name) ~ "refmet_no_result",
      refmet_standardized_name == "-" ~ "refmet_unknown",
      TRUE ~ "refmet_mapped"
    )
  )


################################################
# One row per RefMet metabolite
################################################

darst_age_sig_refmet_1per <- darst_age_sig_refmet %>%
  dplyr::filter(
    refmet_feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != "",
    !is.na(external_effect),
    !is.na(external_t),
    !is.na(external_fdr)
  ) %>%
  dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()


################################################
# Save standardized external signature objects
################################################

saveRDS(darst_age_sig_refmet_1per, "../Output/Data/02_external_signatures/Darst2019_age_signature_refmet_1per.rds")


#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)