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
# Load Bunning 2019 data
################################################

literature_root <- file.path(dirname(project_root), "Literature")

file_bunning_s1 <- file.path(
  literature_root,
  "Bunning_2019",
  "ACEL-19-e13073-s002.xlsx"
)

# Table S1: metabolite annotation / model flags
bunning_s1_raw <- readxl::read_excel(
  file_bunning_s1,
  sheet = "TableS1"
) %>%
  janitor::clean_names()

# Table S3: metabolite abundance matrix
bunning_s3_raw <- readxl::read_excel(
  file_bunning_s1,
  sheet = "TableS3"
) %>%
  janitor::clean_names()

# Table S2: participant metadata
# first two rows are not normal data; second row contains real column names
bunning_s2_raw <- readxl::read_excel(
  file_bunning_s1,
  sheet = "TableS2",
  col_names = FALSE
)

bunning_s2_header <- bunning_s2_raw %>%
  dplyr::slice(2) %>%
  unlist(use.names = FALSE) %>%
  as.character()

bunning_s2_header[
  is.na(bunning_s2_header) | bunning_s2_header == ""
] <- paste0(
  "unknown_",
  which(is.na(bunning_s2_header) | bunning_s2_header == "")
)

bunning_s2_header <- janitor::make_clean_names(bunning_s2_header)

bunning_s2 <- bunning_s2_raw %>%
  dplyr::slice(-c(1, 2))

names(bunning_s2) <- bunning_s2_header

bunning_s2 <- bunning_s2 %>%
  dplyr::mutate(
    group = as.character(group),
    participant_id = as.character(participant_id),
    participant_id_clean = stringr::str_to_lower(participant_id),
    pair_id = as.character(pair_id),
    age = as.numeric(age),
    sex = as.character(sex),
    bmi = as.numeric(bmi),
    ethnicity = as.character(ethnicity),
    zygosity = as.character(zygosity)
  )

################################################
# Prepare Bunning omics matrix
################################################

bunning_omics <- bunning_s3_raw %>%
  as.data.frame()

rownames(bunning_omics) <- bunning_omics$metabolite_name

bunning_omics <- bunning_omics %>%
  dplyr::select(-metabolite_name) %>%
  as.matrix()

storage.mode(bunning_omics) <- "numeric"

# harmonize one known naming issue
rownames(bunning_omics) <- stringr::str_replace_all(
  rownames(bunning_omics),
  "/",
  "|"
)

stopifnot(sum(is.na(bunning_omics)) == 0)
stopifnot(sum(duplicated(rownames(bunning_omics))) == 0)
stopifnot(sum(duplicated(colnames(bunning_omics))) == 0)


################################################
# Prepare Bunning metabolite annotation
################################################

bunning_metanno <- bunning_s1_raw %>%
  dplyr::mutate(
    metabolite_name = as.character(metabolite_name),
    metabolite_name = stringr::str_replace_all(metabolite_name, "/", "|"),
    compound_id = as.character(compound_id),
    bunning_feature_type = dplyr::case_when(
      msi_confidence_level == 4 ~ "bunning_unknown",
      TRUE ~ "bunning_annotated"
    ),
    bunning_model_type = dplyr::case_when(
      reg_model == 1 & class_model == 1 ~ "regression_and_classification",
      reg_model == 1 ~ "regression_age_model",
      class_model == 1 ~ "classification_pediatric_adult_model",
      TRUE ~ "not_model_selected"
    )
  )


################################################
# Annotate Bunning metabolites through RefMet
################################################

# --------------------------------
# Pull metabolites
# --------------------------------

bunning_metabolite_list <- bunning_metanno %>%
  dplyr::filter(
    !is.na(metabolite_name),
    metabolite_name != ""
  ) %>%
  dplyr::pull(metabolite_name) %>%
  unique()


# --------------------------------
# Query RefMet, with cache
# --------------------------------

rerun_refmet <- FALSE   # set TRUE to force fresh RefMet API queries

bunning_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Bunning2019_refmet_annotations_raw.rds"
)

if (file.exists(bunning_refmet_cache_file) && !rerun_refmet) {
  
  message("Loading cached Bunning 2019 RefMet annotations...")
  bunning_refmet_annotations <- readRDS(bunning_refmet_cache_file)
  
} else {
  
  message("Querying RefMet API for Bunning 2019 metabolites...")
  
  bunning_refmet_results <- purrr::map(
    bunning_metabolite_list,
    fetch_refmet_api
  )
  
  bunning_refmet_annotations <- dplyr::bind_rows(bunning_refmet_results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  
  saveRDS(
    bunning_refmet_annotations,
    bunning_refmet_cache_file
  )
}


# --------------------------------
# Prefix RefMet columns
# --------------------------------

bunning_refmet_prefixed <- bunning_refmet_annotations %>%
  dplyr::select(-Input_Name)

colnames(bunning_refmet_prefixed) <- ifelse(
  colnames(bunning_refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(bunning_refmet_prefixed))
)

bunning_refmet_prefixed <- bunning_refmet_prefixed %>%
  janitor::clean_names()


# --------------------------------
# Join RefMet annotations back to Bunning
# --------------------------------

bunning_metanno_refmet <- bunning_metanno %>%
  dplyr::mutate(refmet_join_key = metabolite_name) %>%
  dplyr::left_join(
    bunning_refmet_prefixed,
    by = "refmet_join_key"
  ) %>%
  dplyr::mutate(
    refmet_feature_type = dplyr::case_when(
      is.na(refmet_standardized_name) ~ "refmet_no_result",
      refmet_standardized_name == "-" ~ "refmet_unknown",
      TRUE ~ "refmet_mapped"
    )
  )

# align annotation to omics row order
bunning_metanno_refmet <- bunning_metanno_refmet %>%
  dplyr::slice(match(rownames(bunning_omics), metabolite_name))

stopifnot(nrow(bunning_metanno_refmet) == nrow(bunning_omics))
stopifnot(all(bunning_metanno_refmet$metabolite_name == rownames(bunning_omics)))


################################################
# Keep RefMet-mapped metabolites and one row per RefMet
################################################

bunning_metanno_refmet_1per <- bunning_metanno_refmet %>%
  dplyr::filter(
    refmet_feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != ""
  ) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::arrange(
    msi_confidence_level,
    dplyr::desc(reg_model),
    dplyr::desc(class_model),
    metabolite_name,
    .by_group = TRUE
  ) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

bunning_omics_refmet_1per <- bunning_omics[
  bunning_metanno_refmet_1per$metabolite_name,
  ,
  drop = FALSE
]

bunning_metanno_refmet_1per <- bunning_metanno_refmet_1per %>%
  dplyr::slice(match(rownames(bunning_omics_refmet_1per), metabolite_name))

stopifnot(nrow(bunning_omics_refmet_1per) == nrow(bunning_metanno_refmet_1per))
stopifnot(all(rownames(bunning_omics_refmet_1per) == bunning_metanno_refmet_1per$metabolite_name))
stopifnot(sum(duplicated(bunning_metanno_refmet_1per$refmet_standardized_name)) == 0)


################################################
# Prepare sample annotation
################################################

bunning_pheno <- bunning_s2 %>%
  dplyr::slice(match(colnames(bunning_omics_refmet_1per), participant_id_clean)) %>%
  dplyr::mutate(
    sample_id = participant_id_clean,
    participant_id = participant_id,
    group = group,
    age = age,
    adult = ifelse(age >= 16, 1, 0),
    female = dplyr::case_when(
      sex == "Female" ~ 1,
      sex == "Male" ~ 0,
      TRUE ~ NA_real_
    ),
    bmi = bmi
  )

stopifnot(all(bunning_pheno$sample_id == colnames(bunning_omics_refmet_1per)))


################################################
# Log2 transform and remove suspect samples
################################################

bunning_omics_log <- log2(bunning_omics_refmet_1per)

stopifnot(sum(is.na(bunning_omics_log)) == 0)
stopifnot(sum(is.infinite(bunning_omics_log)) == 0)

# These samples repeatedly appeared as extreme low-value outliers
# in the original QC inspection.
suspect_samples <- c("p175", "p188")

bunning_omics_log <- bunning_omics_log[
  ,
  !colnames(bunning_omics_log) %in% suspect_samples,
  drop = FALSE
]

bunning_pheno <- bunning_pheno %>%
  dplyr::filter(!sample_id %in% suspect_samples)

stopifnot(all(bunning_pheno$sample_id == colnames(bunning_omics_log)))


################################################
# Adult-only Bunning age model
################################################

bunning_adult_samples <- bunning_pheno %>%
  dplyr::filter(adult == 1)

bunning_omics_adult <- bunning_omics_log[
  ,
  bunning_adult_samples$sample_id,
  drop = FALSE
]

stopifnot(all(colnames(bunning_omics_adult) == bunning_adult_samples$sample_id))

fit_bunning_age_model <- function(metabolite_name) {
  
  y <- as.numeric(bunning_omics_adult[metabolite_name, ])
  
  df <- bunning_adult_samples %>%
    dplyr::mutate(
      y = y,
      age = as.numeric(age),
      female = as.numeric(female),
      bmi = as.numeric(bmi),
      pair_id = factor(pair_id)
    ) %>%
    dplyr::filter(
      !is.na(y),
      !is.na(age),
      !is.na(female),
      !is.na(bmi),
      !is.na(pair_id)
    )
  
  if (nrow(df) < 20 || length(unique(df$age)) < 5) {
    return(
      tibble::tibble(
        metabolite_name = metabolite_name,
        bunning_age_beta = NA_real_,
        bunning_age_se = NA_real_,
        bunning_age_t = NA_real_,
        bunning_age_p = NA_real_,
        model_type = "insufficient_data",
        singular_fit = NA
      )
    )
  }
  
  fit <- tryCatch(
    {
      lmerTest::lmer(
        y ~ age + female + bmi + (1 | pair_id),
        data = df,
        REML = FALSE
      )
    },
    error = function(e) NULL
  )
  
  if (!is.null(fit)) {
    
    coefs <- summary(fit)$coefficients
    
    if ("age" %in% rownames(coefs)) {
      return(
        tibble::tibble(
          metabolite_name = metabolite_name,
          bunning_age_beta = coefs["age", "Estimate"],
          bunning_age_se = coefs["age", "Std. Error"],
          bunning_age_t = coefs["age", "t value"],
          bunning_age_p = coefs["age", "Pr(>|t|)"],
          model_type = "lmer",
          singular_fit = lme4::isSingular(fit)
        )
      )
    }
  }
  
  # fallback to ordinary linear model
  fit_lm <- tryCatch(
    {
      stats::lm(
        y ~ age + female + bmi,
        data = df
      )
    },
    error = function(e) NULL
  )
  
  if (!is.null(fit_lm)) {
    
    coefs <- summary(fit_lm)$coefficients
    
    if ("age" %in% rownames(coefs)) {
      return(
        tibble::tibble(
          metabolite_name = metabolite_name,
          bunning_age_beta = coefs["age", "Estimate"],
          bunning_age_se = coefs["age", "Std. Error"],
          bunning_age_t = coefs["age", "t value"],
          bunning_age_p = coefs["age", "Pr(>|t|)"],
          model_type = "lm_fallback",
          singular_fit = NA
        )
      )
    }
  }
  
  tibble::tibble(
    metabolite_name = metabolite_name,
    bunning_age_beta = NA_real_,
    bunning_age_se = NA_real_,
    bunning_age_t = NA_real_,
    bunning_age_p = NA_real_,
    model_type = "model_failed",
    singular_fit = NA
  )
}


bunning_age_res_lmer <- purrr::map_dfr(
  rownames(bunning_omics_adult),
  fit_bunning_age_model
)

bunning_age_res_lmer <- bunning_age_res_lmer %>%
  dplyr::mutate(
    bunning_age_fdr = p.adjust(bunning_age_p, method = "BH"),
    bunning_age_direction = dplyr::case_when(
      bunning_age_beta > 0 ~ "UP_with_age",
      bunning_age_beta < 0 ~ "DOWN_with_age",
      TRUE ~ "NO_CHANGE"
    ),
    bunning_age_nominal_p05 = bunning_age_p < 0.05,
    bunning_age_fdr05 = bunning_age_fdr < 0.05
  ) %>%
  dplyr::left_join(
    bunning_metanno_refmet_1per %>%
      dplyr::select(
        metabolite_name,
        refmet_standardized_name,
        compound_id,
        class,
        pathway,
        cluster,
        reg_model,
        class_model,
        bunning_model_type,
        msi_confidence_level,
        refmet_super_class,
        refmet_main_class,
        refmet_sub_class
      ),
    by = "metabolite_name"
  )


################################################
# Standardized external signature object
################################################

bunning_age_sig_refmet_1per <- bunning_age_res_lmer %>%
  dplyr::filter(
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != "",
    !is.na(bunning_age_beta),
    !is.na(bunning_age_t),
    !is.na(bunning_age_fdr)
  ) %>%
  dplyr::transmute(
    external_study = "Bunning 2019",
    external_contrast = "Adult age association",
    external_metabolite_name = metabolite_name,
    external_effect = bunning_age_beta,
    external_se = bunning_age_se,
    external_t = bunning_age_t,
    external_p = bunning_age_p,
    external_fdr = bunning_age_fdr,
    external_direction = bunning_age_direction,
    external_nominal_p05 = bunning_age_nominal_p05,
    external_fdr05 = bunning_age_fdr05,
    refmet_standardized_name,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class,
    compound_id,
    class,
    pathway,
    cluster,
    reg_model,
    class_model,
    bunning_model_type,
    msi_confidence_level,
    model_type,
    singular_fit
  ) %>%
  dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()



################################################
# Save standardized external signature objects
################################################

saveRDS(bunning_age_sig_refmet_1per, "../Output/Data/02_external_signatures/Bunning2019_adult_age_signature_refmet_1per.rds")


#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)