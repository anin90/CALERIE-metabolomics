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
# Load Li (2026) data
###############################################

################################################
# Li 2026 external signatures
# Outputs:
#   1. Li2026_T2D_signature_refmet_1per.rds
#   2. Li2026_Trait_signature_refmet_1per.rds
################################################

# --------------------------------
# Paths
# --------------------------------

li2026_xlsx <- "../../Literature/Li_2026/41591_2025_4105_MOESM3_ESM.xlsx"
li2026_refmet_cache_file <- file.path(external_sig_cache_dir, "Li2026_T2D_refmet_annotations_raw.rds")
li2026_t2d_outfile <- "../Output/Data/02_external_signatures/Li2026_T2D_signature_refmet_1per.rds"
li2026_trait_outfile <- "../Output/Data/02_external_signatures/Li2026_Trait_signature_refmet_1per.rds"


################################################
# Helper functions
################################################

read_li2026_sheet <- function(sheet) {
  
  raw <- readxl::read_excel(
    li2026_xlsx,
    sheet = sheet,
    col_names = FALSE,
    .name_repair = "minimal"
  )
  
  raw <- as.data.frame(raw, check.names = FALSE)
  colnames(raw) <- paste0("V", seq_len(ncol(raw)))
  
  raw <- raw %>%
    janitor::remove_empty(which = c("rows", "cols"))
  
  header_row <- which(
    apply(
      raw,
      1,
      function(x) {
        vals <- as.character(x)
        any(stringr::str_detect(vals, regex("^HMDB\\s*ID$|^HMDBID$", ignore_case = TRUE))) &&
          any(stringr::str_detect(vals, regex("^Metabolite$", ignore_case = TRUE)))
      }
    )
  )[1]
  
  if (is.na(header_row)) {
    stop("Could not find header row for sheet: ", sheet)
  }
  
  header <- as.character(unlist(raw[header_row, ], use.names = FALSE))
  header[is.na(header) | header == ""] <- paste0("blank_", which(is.na(header) | header == ""))
  header <- make.unique(header, sep = "_")
  
  dat <- raw[(header_row + 1):nrow(raw), , drop = FALSE]
  colnames(dat) <- header
  
  dat %>%
    janitor::clean_names() %>%
    tibble::as_tibble()
}


make_signed_hr_signature <- function(df, hr_col, p_col, fdr_col) {
  
  df %>%
    dplyr::mutate(
      external_hr_95ci = .data[[hr_col]],
      external_hr = stringr::str_extract(external_hr_95ci, "^[0-9.]+") %>%
        as.numeric(),
      external_effect = log(external_hr),
      external_p = as.numeric(.data[[p_col]]),
      external_fdr = as.numeric(.data[[fdr_col]]),
      external_z = sign(external_effect) * stats::qnorm(external_p / 2, lower.tail = FALSE),
      external_se = abs(external_effect / external_z),
      external_t = external_effect / external_se,
      external_nominal_p05 = external_p < 0.05,
      external_fdr05 = external_fdr < 0.05
    )
}


annotate_refmet <- function(sig_df, metabolite_col, cache_file, rerun_refmet = FALSE) {
  
  metabolite_list <- sig_df %>%
    dplyr::filter(
      !is.na(.data[[metabolite_col]]),
      .data[[metabolite_col]] != ""
    ) %>%
    dplyr::pull(.data[[metabolite_col]]) %>%
    unique()
  
  dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
  
  if (file.exists(cache_file) && !rerun_refmet) {
    
    message("Loading cached RefMet annotations...")
    refmet_annotations <- readRDS(cache_file)
    
  } else {
    
    message("Querying RefMet API...")
    
    refmet_results <- purrr::map(
      metabolite_list,
      fetch_refmet_api
    )
    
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
  
  refmet_prefixed <- refmet_prefixed %>%
    janitor::clean_names()
  
  sig_df %>%
    dplyr::mutate(refmet_join_key = .data[[metabolite_col]]) %>%
    dplyr::left_join(
      refmet_prefixed,
      by = "refmet_join_key"
    ) %>%
    dplyr::mutate(
      refmet_feature_type = dplyr::case_when(
        is.na(refmet_standardized_name) ~ "refmet_no_result",
        refmet_standardized_name == "-" ~ "refmet_unknown",
        TRUE ~ "refmet_mapped"
      )
    )
}


collapse_1per_refmet <- function(df) {
  
  df %>%
    dplyr::filter(
      refmet_feature_type == "refmet_mapped",
      !is.na(refmet_standardized_name),
      refmet_standardized_name != "-",
      refmet_standardized_name != "",
      !is.na(external_effect),
      !is.na(external_p),
      !is.na(external_fdr),
      is.finite(external_t)
    ) %>%
    dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
    dplyr::group_by(refmet_standardized_name) %>%
    dplyr::slice(1) %>%
    dplyr::ungroup()
}

################################################
# Load Tables S2/S3 and make T2D signature
################################################

li_s2 <- read_li2026_sheet("Table S2")
li_s3 <- read_li2026_sheet("Table S3")

li_s2_clean <- li_s2 %>%
  dplyr::filter(!is.na(hmdbid)) %>%
  dplyr::transmute(
    hmdbid,
    metabolite,
    super_pathway,
    sub_pathway,
    
    main_total_n = as.numeric(main_model_basic_model_bmi_waist_measures),
    main_total_case_n = as.numeric(blank_10),
    main_hr_95ci = blank_11,
    main_p = as.numeric(blank_12),
    main_fdr = as.numeric(blank_13),
    main_het_p = as.numeric(blank_14),
    main_study_subset_n = as.numeric(blank_15),
    main_direction_in_subset = blank_16
  )

li_s3_clean <- li_s3 %>%
  dplyr::filter(!is.na(hmdbid)) %>%
  dplyr::transmute(
    hmdbid,
    new_association_with_incident_t2d,
    prior_study_pmid = reported_association_in_prior_studies,
    reported_metabolite_name = blank_10,
    reported_hmdb = blank_11,
    reported_rr = suppressWarnings(as.numeric(blank_12)),
    reported_p = suppressWarnings(as.numeric(blank_13)),
    reported_fdr = blank_14,
    direction_consistency = blank_15,
    note = blank_16
  )

li2026_t2d_sig <- li_s2_clean %>%
  dplyr::left_join(li_s3_clean, by = "hmdbid") %>%
  make_signed_hr_signature(
    hr_col = "main_hr_95ci",
    p_col = "main_p",
    fdr_col = "main_fdr"
  ) %>%
  dplyr::transmute(
    external_study = "Li 2026",
    external_contrast = "Incident T2D risk, main model",
    external_metabolite_name = metabolite,
    
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction = dplyr::case_when(
      external_effect > 0 ~ "Higher_T2D_risk",
      external_effect < 0 ~ "Lower_T2D_risk",
      TRUE ~ "NO_ASSOC"
    ),
    external_nominal_p05,
    external_fdr05,
    
    external_hr,
    external_hr_95ci,
    external_total_n = main_total_n,
    external_total_case_n = main_total_case_n,
    external_study_subset_n = main_study_subset_n,
    external_direction_in_subset = main_direction_in_subset,
    
    hmdbid,
    external_super_pathway = super_pathway,
    external_sub_pathway = sub_pathway,
    new_association_with_incident_t2d,
    prior_study_pmid,
    reported_metabolite_name,
    reported_hmdb,
    direction_consistency,
    note
  )

li2026_t2d_sig_refmet <- annotate_refmet(
  sig_df = li2026_t2d_sig,
  metabolite_col = "external_metabolite_name",
  cache_file = li2026_refmet_cache_file,
  rerun_refmet = FALSE
)

li2026_t2d_sig_refmet_1per <- li2026_t2d_sig_refmet %>%
  collapse_1per_refmet() %>%
  dplyr::select(
    external_study,
    external_contrast,
    external_metabolite_name,
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction,
    external_nominal_p05,
    external_fdr05,
    external_hr,
    external_hr_95ci,
    external_total_n,
    external_total_case_n,
    external_study_subset_n,
    external_direction_in_subset,
    hmdbid,
    external_super_pathway,
    external_sub_pathway,
    new_association_with_incident_t2d,
    prior_study_pmid,
    reported_metabolite_name,
    reported_hmdb,
    direction_consistency,
    note,
    refmet_standardized_name,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class
  )


################################################
# Table S16 trait signatures
################################################

li_s16 <- read_li2026_sheet("Table S16")

# trait block starts at column 10 and every trait has 4 columns:
# Est, Se, P, FDR
s16_base_cols <- c("hmdbid", "metabolite", "super_pathway", "sub_pathway")

s16_trait_start_cols <- seq(10, ncol(li_s16), by = 4)

s16_trait_names <- colnames(li_s16)[s16_trait_start_cols] %>%
  stringr::str_remove("^metabolites?_") %>%
  stringr::str_replace("^metabolite_", "") %>%
  janitor::make_clean_names()

s16_trait_cols <- purrr::map2(
  s16_trait_start_cols,
  s16_trait_names,
  function(start_col, trait_name) {
    tibble::tibble(
      old_name = colnames(li_s16)[start_col:(start_col + 3)],
      new_name = paste0(trait_name, c("_est", "_se", "_p", "_fdr"))
    )
  }
) %>%
  dplyr::bind_rows()

s16_rename_vec <- stats::setNames(
  s16_trait_cols$old_name,
  s16_trait_cols$new_name
)

li_s16_clean <- li_s16 %>%
  dplyr::filter(!is.na(hmdbid)) %>%
  dplyr::select(
    dplyr::all_of(s16_base_cols),
    dplyr::all_of(s16_trait_cols$old_name)
  ) %>%
  dplyr::rename(!!!s16_rename_vec) %>%
  dplyr::mutate(
    dplyr::across(
      tidyselect::matches("_(est|se|p|fdr)$"),
      ~ suppressWarnings(as.numeric(.x))
    )
  )

li_s16_long <- li_s16_clean %>%
  tidyr::pivot_longer(
    cols = tidyselect::matches("_(est|se|p|fdr)$"),
    names_to = c("li_trait", ".value"),
    names_pattern = "(.+)_(est|se|p|fdr)$"
  ) %>%
  dplyr::rename(
    external_effect = est,
    external_se = se,
    external_p = p,
    external_fdr = fdr
  ) %>%
  dplyr::mutate(
    external_t = external_effect / external_se,
    external_nominal_p05 = external_p < 0.05,
    external_fdr05 = external_fdr < 0.05,
    external_direction = dplyr::case_when(
      external_effect > 0 ~ "Positive_association",
      external_effect < 0 ~ "Negative_association",
      TRUE ~ "NO_ASSOC"
    )
  ) %>%
  dplyr::filter(
    !is.na(external_effect),
    !is.na(external_se),
    !is.na(external_p),
    is.finite(external_t)
  )

li_refmet_map <- li2026_t2d_sig_refmet %>%
  dplyr::filter(
    refmet_feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != ""
  ) %>%
  dplyr::select(
    hmdbid,
    metabolite = external_metabolite_name,
    refmet_standardized_name,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class
  ) %>%
  dplyr::distinct(hmdbid, metabolite, .keep_all = TRUE)

li_s16_trait_sig_refmet_1per <- li_s16_long %>%
  dplyr::left_join(
    li_refmet_map,
    by = c("hmdbid", "metabolite")
  ) %>%
  dplyr::filter(
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != ""
  ) %>%
  dplyr::arrange(li_trait, external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(li_trait, refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    external_study = "Li 2026",
    external_contrast = paste0("Metabolite association with ", li_trait)
  ) %>%
  dplyr::select(
    external_study,
    external_contrast,
    li_trait,
    external_metabolite_name = metabolite,
    external_effect,
    external_se,
    external_t,
    external_p,
    external_fdr,
    external_direction,
    external_nominal_p05,
    external_fdr05,
    hmdbid,
    super_pathway,
    sub_pathway,
    refmet_standardized_name,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class
  )


# ADD this block before the saveRDS calls at the bottom
li_s16_trait_sig_refmet_1per <- li_s16_trait_sig_refmet_1per %>%
  dplyr::mutate(
    # flip physical activity → sedentary lifestyle direction
    # positive now = more sedentary = unhealthy direction
    external_effect = dplyr::if_else(
      li_trait == "physical_activity", -external_effect, external_effect
    ),
    external_t = dplyr::if_else(
      li_trait == "physical_activity", -external_t, external_t
    ),
    external_direction = dplyr::if_else(
      li_trait == "physical_activity",
      dplyr::case_when(
        external_t >  0 ~ "Positive_association",
        external_t <  0 ~ "Negative_association",
        TRUE            ~ "NO_ASSOC"
      ),
      external_direction
    ),
    external_contrast = dplyr::if_else(
      li_trait == "physical_activity",
      "Metabolite association with sedentary_lifestyle (physical_activity sign-flipped)",
      external_contrast
    ),
    # rename trait after flip
    li_trait = dplyr::if_else(
      li_trait == "physical_activity", "sedentary_lifestyle", li_trait
    )
  )



################################################
# Save standardized external signature objects
################################################

saveRDS(li2026_t2d_sig_refmet_1per, "../Output/Data/02_external_signatures/Li2026_T2D_signature_refmet_1per.rds")
saveRDS(li_s16_trait_sig_refmet_1per, "../Output/Data/02_external_signatures/Li2026_Trait_signature_refmet_1per.rds")


#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)