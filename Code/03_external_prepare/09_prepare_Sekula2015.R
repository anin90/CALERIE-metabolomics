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
# Load Sekula (2015) data
###############################################

################################################
# Sekula 2015 eGFR MWAS
# Source: Sekula et al. JASN 2015
# doi: 10.1681/ASN.2014111099
# Input: Supplementary Table 2 (ST2) — KORA F4
# Effect: Pearson r (eGFRcr) → t-stat via r*sqrt(N-2)/sqrt(1-r^2)
# Sign flip: multiply by -1 so positive = better kidney function
#            (original: higher metabolite = lower eGFR = negative r)
################################################

# --------------------------------
# Paths
# --------------------------------

sekula_file <- file.path(
  "../../Literature", "Sekula_2015",
  "ASN.2014111099_ASN2014111099SupplementaryData2.xlsx"
)

sekula_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Sekula2015_eGFR_refmet_annotations_raw.rds"
)

sekula_outfile <- "../Output/Data/02_external_signatures/Sekula2015_eGFR_signature_refmet_1per.rds"

# --------------------------------
# Load ST2 — KORA F4 eGFR associations
# --------------------------------

sekula_st2_raw <- readxl::read_excel(
  sekula_file,
  sheet = 2,      # ST2 is second sheet — adjust if needed
  skip  = 4       # skip header rows — adjust after inspecting
) %>%
  janitor::clean_names()

# --------------------------------
# Derive t-statistic from r and N
# r → t: t = r * sqrt(N-2) / sqrt(1 - r^2)
# Sign flip: positive t = better kidney function
# --------------------------------

sekula_sig <- sekula_st2_raw %>%
  
  dplyr::rename(
    metabolite_name = x1,          # metabolite name
    n_kora          = x2,          # N
    r_egfrcr        = gf_rcrea,    # Pearson r with GFRcrea
    p_egfrcr        = p_8,         # p-value GFRcrea KORA F4
    q_egfrcr        = q            # Q value GFRcrea KORA F4
  ) %>%
  
  # convert to numeric — everything loaded as character
  dplyr::mutate(
    n_kora   = as.numeric(n_kora),
    r_egfrcr = as.numeric(r_egfrcr),
    p_egfrcr = as.numeric(p_egfrcr),
    q_egfrcr = as.numeric(q_egfrcr)
  ) %>%
  
  dplyr::filter(
    !is.na(metabolite_name),
    metabolite_name != "",
    !is.na(r_egfrcr),
    !is.na(n_kora),
    n_kora > 2,
    abs(r_egfrcr) < 1
  ) %>%
  
  dplyr::mutate(
    
    # r → t conversion
    t_raw = r_egfrcr * sqrt(n_kora - 2) / sqrt(1 - r_egfrcr^2),
    
    # SIGN FLIP: original r is negative (higher metabolite = lower eGFR)
    # flip so positive = better kidney function (higher metabolite = higher eGFR)
    external_t      = -t_raw,
    external_effect = -r_egfrcr,    # flipped r as standardized effect
    external_se     = sqrt(
      (1 - r_egfrcr^2) / (n_kora - 2)
    ),                               # SE of r (delta method approx)
    
    external_p      = as.numeric(p_egfrcr),
    external_fdr    = as.numeric(q_egfrcr),
    external_fdr05  = external_fdr < 0.05,
    external_nominal_p05 = external_p < 0.05,
    
    external_direction = dplyr::case_when(
      external_t >  0 ~ "up",
      external_t <  0 ~ "down",
      TRUE            ~ "none"
    ),
    
    external_study    = "Sekula2015",
    external_contrast = "eGFR_kidney_function",
    
    # join key for RefMet
    refmet_join_key = metabolite_name
    
  ) %>%
  
  dplyr::filter(
    is.finite(external_t),
    !is.na(external_t)
  ) %>%
  
  dplyr::select(
    external_study,
    external_contrast,
    external_metabolite_name = metabolite_name,
    refmet_join_key,
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction,
    external_nominal_p05,
    external_fdr05,
    n_kora,
    r_egfrcr        # keep original r for reference
  )

message("Sekula2015 eGFR: ", nrow(sekula_sig), " metabolites")
message("FDR < 0.05: ", sum(sekula_sig$external_fdr05, na.rm = TRUE))

################################################
# Annotate through RefMet
################################################

sekula_metabolite_list <- sekula_sig %>%
  dplyr::filter(
    !is.na(refmet_join_key),
    refmet_join_key != ""
  ) %>%
  dplyr::pull(refmet_join_key) %>%
  unique()

message("Unique metabolites for RefMet: ", length(sekula_metabolite_list))

# --------------------------------
# Query RefMet with cache
# --------------------------------

rerun_refmet <- FALSE
dir.create(external_sig_cache_dir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(sekula_refmet_cache_file) && !rerun_refmet) {
  message("Loading cached Sekula RefMet annotations...")
  sekula_refmet_annotations <- readRDS(sekula_refmet_cache_file)
} else {
  message("Querying RefMet API for Sekula metabolites...")
  sekula_refmet_results <- purrr::map(
    sekula_metabolite_list,
    fetch_refmet_api
  )
  sekula_refmet_annotations <- dplyr::bind_rows(sekula_refmet_results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  saveRDS(
    sekula_refmet_annotations,
    sekula_refmet_cache_file
  )
}

# --------------------------------
# Prefix RefMet columns
# --------------------------------

sekula_refmet_prefixed <- sekula_refmet_annotations %>%
  dplyr::select(-Input_Name)

colnames(sekula_refmet_prefixed) <- ifelse(
  colnames(sekula_refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(sekula_refmet_prefixed))
)

sekula_refmet_prefixed <- sekula_refmet_prefixed %>%
  janitor::clean_names()

# --------------------------------
# Join RefMet back to Sekula sig
# --------------------------------

sekula_sig_refmet <- sekula_sig %>%
  dplyr::left_join(
    sekula_refmet_prefixed,
    by = "refmet_join_key"
  ) %>%
  dplyr::mutate(
    refmet_feature_type = dplyr::case_when(
      is.na(refmet_standardized_name)     ~ "refmet_no_result",
      refmet_standardized_name == "-"     ~ "refmet_unknown",
      TRUE                                ~ "refmet_mapped"
    )
  )

message("RefMet mapped: ",
        sum(sekula_sig_refmet$refmet_feature_type == "refmet_mapped"))
message("RefMet no result: ",
        sum(sekula_sig_refmet$refmet_feature_type == "refmet_no_result"))


################################################
# Sekula 2015 eGFR signature — 1 per RefMet name
################################################

sekula_egfr_sig_refmet_1per <- sekula_sig_refmet %>%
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
    n_kora                   = n_kora,
    r_egfrcr                 = r_egfrcr,
    refmet_standardized_name = refmet_standardized_name,
    refmet_super_class       = refmet_super_class,
    refmet_main_class        = refmet_main_class,
    refmet_sub_class         = refmet_sub_class
  ) %>%
  dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

message("Sekula 1-per-RefMet: ", nrow(sekula_egfr_sig_refmet_1per), " metabolites")
message("FDR < 0.05: ", sum(sekula_egfr_sig_refmet_1per$external_fdr05, na.rm = TRUE))


################################################
# Save standardized external signature objects
################################################

saveRDS(sekula_egfr_sig_refmet_1per, "../Output/Data/02_external_signatures/Sekula2015_GFR_signature_refmet_1per.rds")




#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)


