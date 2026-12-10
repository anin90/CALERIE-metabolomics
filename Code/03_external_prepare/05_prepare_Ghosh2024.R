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
# Load Ghosh 2024 data
################################################

literature_root <- file.path(dirname(project_root), "Literature")

file_ghosh <- file.path(
  literature_root,
  "Ghosh_2024",
  "41598_2024_59388_MOESM2_ESM.xlsx"
)

ghosh_s4 <- readxl::read_excel(
  file_ghosh,
  sheet = "Supplementary Table 4"
) %>%
  janitor::clean_names()


################################################
# Annotate Ghosh metabolites through RefMet
################################################

# --------------------------------
# Pull metabolites
# --------------------------------

ghosh_metabolite_list <- ghosh_s4 %>%
  dplyr::filter(
    !is.na(chemical_name),
    chemical_name != ""
  ) %>%
  dplyr::pull(chemical_name) %>%
  unique()


# --------------------------------
# Query RefMet, with cache
# --------------------------------

rerun_refmet <- FALSE   # set TRUE to force fresh RefMet API queries

ghosh_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Ghosh2024_refmet_annotations_raw.rds"
)

if (file.exists(ghosh_refmet_cache_file) && !rerun_refmet) {
  
  message("Loading cached Ghosh 2024 RefMet annotations...")
  ghosh_refmet_annotations <- readRDS(ghosh_refmet_cache_file)
  
} else {
  
  message("Querying RefMet API for Ghosh 2024 metabolites...")
  
  ghosh_refmet_results <- purrr::map(
    ghosh_metabolite_list,
    fetch_refmet_api
  )
  
  ghosh_refmet_annotations <- dplyr::bind_rows(ghosh_refmet_results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  
  saveRDS(
    ghosh_refmet_annotations,
    ghosh_refmet_cache_file
  )
}


# --------------------------------
# Prefix RefMet columns
# --------------------------------

ghosh_refmet_prefixed <- ghosh_refmet_annotations %>%
  dplyr::select(-Input_Name)

colnames(ghosh_refmet_prefixed) <- ifelse(
  colnames(ghosh_refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(ghosh_refmet_prefixed))
)

ghosh_refmet_prefixed <- ghosh_refmet_prefixed %>%
  janitor::clean_names()


# --------------------------------
# Join RefMet annotations back to Ghosh table
# --------------------------------

ghosh_s4_refmet <- ghosh_s4 %>%
  dplyr::mutate(refmet_join_key = chemical_name) %>%
  dplyr::left_join(
    ghosh_refmet_prefixed,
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
# Ghosh 2024 human aging note
################################################

# Supplementary Table 4 contains beta_age, se_age, and p_val_age columns,
# but these are all NA in the provided supplement.
# Therefore, Ghosh is not used as a human-aging metabolite signature here.
#
# The table does contain usable associations for GFR/kidney function,
# BMI, CRP, smoking, sex, and hemoglobin.


################################################
# Ghosh 2024 GFR / kidney-function signature
################################################

ghosh_gfr_sig_refmet_1per <- ghosh_s4_refmet %>%
  dplyr::mutate(
    beta_gfr = as.numeric(dplyr::na_if(as.character(beta_gfr), "NA")),
    se_gfr = as.numeric(dplyr::na_if(as.character(se_gfr), "NA")),
    p_val_gfr = as.numeric(dplyr::na_if(as.character(p_val_gfr), "NA"))
  ) %>%
  dplyr::filter(
    refmet_feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != "",
    !is.na(beta_gfr),
    !is.na(se_gfr),
    !is.na(p_val_gfr)
  ) %>%
  dplyr::transmute(
    external_study = "Ghosh 2024",
    external_contrast = "GFR association in Swedish population cohorts",
    external_metabolite_name = chemical_name,
    external_effect = beta_gfr,
    external_se = se_gfr,
    external_t = external_effect / external_se,
    external_p = p_val_gfr,
    external_fdr = p.adjust(external_p, method = "BH"),
    external_direction = dplyr::case_when(
      external_effect > 0 ~ "UP_with_higher_GFR",
      external_effect < 0 ~ "DOWN_with_higher_GFR",
      TRUE ~ "NO_CHANGE"
    ),
    external_nominal_p05 = external_p < 0.05,
    external_fdr05 = external_fdr < 0.05,
    refmet_standardized_name,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class
  ) %>%
  dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

# --------------------------------
# Sign flip — align with Sekula convention
# positive t = higher metabolite = better kidney function
# Ghosh beta_gfr is positive for metabolites that increase with higher GFR
# but those metabolites DECREASE with worse kidney function
# flip so positive = worse kidney function markers go negative
# consistent with Sekula orientation
# --------------------------------

ghosh_gfr_sig_refmet_1per <- ghosh_gfr_sig_refmet_1per %>%
  dplyr::mutate(
    external_effect    = -external_effect,
    external_t         = -external_t,
    external_direction = dplyr::case_when(
      external_t >  0 ~ "UP_with_higher_GFR",
      external_t <  0 ~ "DOWN_with_higher_GFR",
      TRUE            ~ "NO_CHANGE"
    )
  )

# verify anchor metabolites after flip
message("Creatinine external_t after flip (should be positive):")
print(ghosh_gfr_sig_refmet_1per %>%
        dplyr::filter(stringr::str_detect(tolower(external_metabolite_name), "creatinine")) %>%
        dplyr::select(external_metabolite_name, external_t, external_direction))



################################################
# Save standardized external signature objects
################################################

saveRDS(ghosh_gfr_sig_refmet_1per, "../Output/Data/02_external_signatures/Ghosh2024_gfr_kidney_signature_refmet_1per.rds")



#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)