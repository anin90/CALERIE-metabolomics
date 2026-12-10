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
# Load Morze (2022) data
###############################################

################################################
# Morze 2022 T2D meta-analysis
# Source: Morze et al. Diabetes Care 2022
# doi: 10.2337/dc21-1705
# Input: T2D_Metabolites_Supplement_01_01_22.pdf (Supplementary Table 7)
# Output: Morze2022_T2D_signature_refmet_1per.rds
################################################

# --------------------------------
# Paths
# --------------------------------

morze_pdf <- "../../Literature/Morze_2022/T2D_Metabolites_Supplement_01_01_22.pdf"
morze_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Morze2022_T2D_refmet_annotations_raw.rds"
)
morze_outfile <- "../Output/Data/02_external_signatures/Morze2022_T2D_signature_refmet_1per.rds"

# --------------------------------
# Extract text from Supplementary Table 7 (PDF pages 18-28)
# --------------------------------

pdf_text_pages    <- pdftools::pdf_text(morze_pdf)
supp_table7_text  <- pdf_text_pages[18:28]
all_lines         <- unlist(stringr::str_split(paste(supp_table7_text, collapse = "\n"), "\n"))

message("Total lines extracted: ", length(all_lines))

# --------------------------------
# Parse data rows
# Pattern: row_no compound HMDB/ChEBI N SRR(CI) P P-FDR I2 tau2
# --------------------------------

parse_morze_line <- function(line) {
  m <- stringr::str_match(
    line,
    "^\\s*(\\d+)\\s+(.+?)\\s+(HMDB\\S+|CHEBI:\\S+|NA)\\s+(\\d+)\\s+([0-9.]+\\s*\\([0-9.;\\s]+\\))\\s+(<?\\.?[0-9.]+|<0\\.001)\\s+(<?\\.?[0-9.]+|<0\\.001)\\s+(\\d+)\\s+([0-9.]+)\\s*$"
  )
  if (is.na(m[1, 1])) return(NULL)
  tibble::tibble(
    row_no     = as.integer(m[1, 2]),
    compound   = stringr::str_trim(m[1, 3]),
    hmdb_chebi = m[1, 4],
    n_studies  = as.integer(m[1, 5]),
    srr_ci_raw = stringr::str_trim(m[1, 6]),
    p_raw      = m[1, 7],
    p_fdr_raw  = m[1, 8],
    i2         = as.numeric(m[1, 9]),
    tau2       = as.numeric(m[1, 10])
  )
}

morze_parsed <- purrr::map_dfr(all_lines, parse_morze_line)
message("Initially parsed rows: ", nrow(morze_parsed))

# --------------------------------
# Fix known parsing edge cases
# --------------------------------

# Row 3: "3-hydroxy-2-ethylpropionate" split across two lines — compound is empty
morze_parsed <- morze_parsed %>%
  dplyr::mutate(
    compound = dplyr::if_else(
      row_no == 3 & compound == "",
      "3-hydroxy-2-ethylpropionate",
      compound
    )
  )

morze_parsed <- morze_parsed %>%
  dplyr::mutate(
    compound = dplyr::if_else(
      row_no == 383 & compound == "",
      "3-carboxy-4-methyl-5-propyl-2-furanpropanoate",
      compound
    )
  )


# Row 32: SDMA+ADMA has split HMDB ID (HMDB03334/HMDB01539) — missed by parser
row_32 <- tibble::tibble(
  row_no     = 32L,
  compound   = "SDMA+ADMA",
  hmdb_chebi = "HMDB03334/HMDB01539",
  n_studies  = 10L,
  srr_ci_raw = "0.97 (0.92; 1.02)",
  p_raw      = "0.206",
  p_fdr_raw  = "0.353",
  i2         = 0,
  tau2       = 0.000
)

morze_parsed <- dplyr::bind_rows(morze_parsed, row_32) %>%
  dplyr::arrange(row_no)

message("Parsed rows after fixes: ", nrow(morze_parsed))

# sanity checks
missing_rows <- setdiff(1:412, morze_parsed$row_no)
message("Missing row numbers: ", length(missing_rows))
if (length(missing_rows) > 0) message("Missing: ", paste(missing_rows, collapse = ", "))
stopifnot(nrow(morze_parsed) == 412)
stopifnot(!any(morze_parsed$compound == "", na.rm = TRUE))
stopifnot(!any(morze_parsed$compound == "", na.rm = TRUE))
message("All compound names filled: OK")

# --------------------------------
# Parse SRR, CI, p-values
# Compute log effect size, SE, t-statistic
# --------------------------------

parse_p <- function(p_str) {
  dplyr::case_when(
    stringr::str_detect(p_str, "^<0\\.001$") ~ 0.0005,
    stringr::str_detect(p_str, "^<")         ~ as.numeric(stringr::str_remove(p_str, "^<")) / 2,
    TRUE                                      ~ suppressWarnings(as.numeric(p_str))
  )
}

morze_sig <- morze_parsed %>%
  dplyr::mutate(
    nums    = stringr::str_extract_all(srr_ci_raw, "[0-9]+\\.?[0-9]*"),
    srr     = purrr::map_dbl(nums, ~ as.numeric(.x[1])),
    ci_lo   = purrr::map_dbl(nums, ~ as.numeric(.x[2])),
    ci_hi   = purrr::map_dbl(nums, ~ as.numeric(.x[3])),
    p_value = purrr::map_dbl(p_raw,     parse_p),
    p_fdr   = purrr::map_dbl(p_fdr_raw, parse_p)
  ) %>%
  dplyr::filter(
    !is.na(srr), !is.na(ci_lo), !is.na(ci_hi),
    srr > 0, ci_lo > 0, ci_hi > 0
  ) %>%
  dplyr::mutate(
    external_study           = "Morze 2022",
    external_contrast        = "Incident T2D risk (meta-analysis)",
    external_metabolite_name = compound,
    external_effect          = log(srr),
    external_se              = (log(ci_hi) - log(ci_lo)) / (2 * 1.96),
    external_t               = external_effect / external_se,
    external_p               = p_value,
    external_fdr             = p_fdr,
    external_nominal_p05     = external_p < 0.05,
    external_fdr05           = external_fdr < 0.05,
    external_direction       = dplyr::case_when(
      external_effect > 0  ~ "Higher_T2D_risk",
      external_effect < 0  ~ "Lower_T2D_risk",
      TRUE                 ~ "NO_ASSOC"
    )
  ) %>%
  dplyr::filter(is.finite(external_t), external_se > 0) %>%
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
    n_studies,
    i2,
    tau2,
    hmdb_chebi
  )

message("Morze sig: ", nrow(morze_sig), " metabolites")
message("FDR < 0.05: ", sum(morze_sig$external_fdr05, na.rm = TRUE))


################################################
# Annotate Morze metabolites through RefMet
################################################

# --------------------------------
# Pull metabolites
# --------------------------------

morze_metabolite_list <- morze_sig %>%
  dplyr::filter(
    !is.na(external_metabolite_name),
    external_metabolite_name != ""
  ) %>%
  dplyr::pull(external_metabolite_name) %>%
  unique()

# --------------------------------
# Query RefMet, with cache
# --------------------------------

rerun_refmet <- FALSE
morze_refmet_cache_file <- file.path(
  external_sig_cache_dir,
  "Morze2022_T2D_refmet_annotations_raw.rds"
)
dir.create(external_sig_cache_dir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(morze_refmet_cache_file) && !rerun_refmet) {
  message("Loading cached Morze RefMet annotations...")
  morze_refmet_annotations <- readRDS(morze_refmet_cache_file)
} else {
  message("Querying RefMet API for Morze metabolites...")
  morze_refmet_results <- purrr::map(
    morze_metabolite_list,
    fetch_refmet_api
  )
  morze_refmet_annotations <- dplyr::bind_rows(morze_refmet_results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  saveRDS(
    morze_refmet_annotations,
    morze_refmet_cache_file
  )
}

morze_refmet_prefixed <- morze_refmet_annotations %>%
  dplyr::select(-Input_Name)

colnames(morze_refmet_prefixed) <- ifelse(
  colnames(morze_refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(morze_refmet_prefixed))
)

morze_refmet_prefixed <- morze_refmet_prefixed %>%
  janitor::clean_names()

# --------------------------------
# Join RefMet annotations back to Morze sig
# --------------------------------

morze_sig_refmet <- morze_sig %>%
  dplyr::mutate(refmet_join_key = external_metabolite_name) %>%
  dplyr::left_join(
    morze_refmet_prefixed,
    by = "refmet_join_key"
  ) %>%
  dplyr::mutate(
    refmet_feature_type = dplyr::case_when(
      is.na(refmet_standardized_name)       ~ "refmet_no_result",
      refmet_standardized_name == "-"       ~ "refmet_unknown",
      TRUE                                  ~ "refmet_mapped"
    )
  )


################################################
# Morze 2022 T2D signature — 1 per RefMet name
################################################

morze_t2d_sig_refmet_1per <- morze_sig_refmet %>%
  dplyr::filter(
    refmet_feature_type == "refmet_mapped",
    !is.na(refmet_standardized_name),
    refmet_standardized_name != "-",
    refmet_standardized_name != "",
    !is.na(external_effect),
    !is.na(external_t),
    is.finite(external_t)
  ) %>%
  dplyr::transmute(
    external_study           = "Morze 2022",
    external_contrast        = "Incident T2D risk (meta-analysis)",
    external_metabolite_name = external_metabolite_name,
    external_effect          = external_effect,
    external_se              = external_se,
    external_t               = external_t,
    external_p               = external_p,
    external_fdr             = external_fdr,
    external_direction       = external_direction,
    external_nominal_p05     = external_nominal_p05,
    external_fdr05           = external_fdr05,
    n_studies                = n_studies,
    i2                       = i2,
    tau2                     = tau2,
    hmdb_chebi               = hmdb_chebi,
    refmet_standardized_name = refmet_standardized_name,
    refmet_super_class       = refmet_super_class,
    refmet_main_class        = refmet_main_class,
    refmet_sub_class         = refmet_sub_class
  ) %>%
  dplyr::arrange(external_fdr, dplyr::desc(abs(external_t))) %>%
  dplyr::group_by(refmet_standardized_name) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

message("Morze 1-per-RefMet: ", nrow(morze_t2d_sig_refmet_1per), " metabolites")
message("FDR < 0.05: ", sum(morze_t2d_sig_refmet_1per$external_fdr05, na.rm = TRUE))



################################################
# Save standardized external signature objects
################################################

saveRDS(morze_t2d_sig_refmet_1per, "../Output/Data/02_external_signatures/Morze2022_T2D_signature_refmet_1per.rds")




#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)