####################################
# 00_prep_metabolome.R
#
# Inventory and first-pass load of the CALERIE metabolome datasets.
# This script LOADS and INSPECTS only — no analysis
#
####################################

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


#################################
# Load CALERIE data
#################################

#################################
# Prepare Metabolome data matrix
#################################
obt <- read.csv(file.path(data_dir, "Metabolomics", "Metabolon RScript for Duke analyses", "OBT.csv"), 
                stringsAsFactors = FALSE, fileEncoding = "latin1", check.names = FALSE)
meta_cols <- 1:24
met_cols  <- 25:ncol(obt)
met_data <- obt[, met_cols]
met_data <- as.matrix(met_data)
myDataOri.mat <- t(met_data)
rownames(myDataOri.mat) <- colnames(met_data)
colnames(myDataOri.mat) <- obt$PARENT_SAMPLE_NAME
myDataOri.mat <- apply(myDataOri.mat, 2, as.numeric)
rownames(myDataOri.mat) <- colnames(met_data)
sum(is.na(myDataOri.mat)) #shd be zero
sum(duplicated(rownames(myDataOri.mat))) #shd be zero
sum(duplicated(colnames(myDataOri.mat))) #shd be zero


################################################
# Annotate CALERIE metabolites through RefMet
################################################

# --------------------------------
# Prepare metabolite annotation matrix
# --------------------------------
ann <- read.csv(file.path(data_dir, "Metabolomics", "Metabolon RScript for Duke analyses", "Ann.csv"), 
                stringsAsFactors = FALSE, fileEncoding = "latin1", check.names = FALSE)
myDataOri.met.ID <- ann[match(rownames(myDataOri.mat), ann$chemical_name), ]
all(myDataOri.met.ID$chemical_name == rownames(myDataOri.mat)) # shd return TRUE

# --------------------------------
# Annotate CALERIE metabolites through RefMet, with cache
# --------------------------------
metabolite_list <- ann %>% 
  dplyr::filter(!is.na(chemical_name), chemical_name != "") %>%
  dplyr::pull(chemical_name) %>% unique()

rerun_refmet <- FALSE   # set TRUE to force fresh RefMet API queries
calerie_refmet_cache_file <- file.path(calerie_cache_dir, "CALERIE_refmet_annotations_raw.rds")
dir.create(calerie_cache_dir, recursive = TRUE, showWarnings = FALSE)

if (file.exists(calerie_refmet_cache_file) && !rerun_refmet) {
  message("Loading cached CALERIE RefMet annotations...")
  refmet_annotations <- readRDS(calerie_refmet_cache_file)
} else {
  message("Querying RefMet API for CALERIE metabolites...")
  results <- purrr::map(
    metabolite_list,
    fetch_refmet_api
  )
  refmet_annotations <- dplyr::bind_rows(results) %>%
    dplyr::mutate(refmet_join_key = Input_Name)
  saveRDS(
    refmet_annotations,
    calerie_refmet_cache_file
  )
}

refmet_prefixed <- refmet_annotations %>% dplyr::select(-Input_Name)
colnames(refmet_prefixed) <- ifelse(
  colnames(refmet_prefixed) == "refmet_join_key",
  "refmet_join_key",
  paste0("refmet_", colnames(refmet_prefixed))
)
refmet_prefixed <- refmet_prefixed %>% janitor::clean_names()

# --------------------------------
# Join RefMet annotations back to CALERIE metabolite annotation
# --------------------------------

ann_prefixed <- ann
colnames(ann_prefixed) <- paste0("metabolon_", colnames(ann_prefixed))

myDataOri.met.ID <- ann_prefixed %>%
  dplyr::mutate(refmet_join_key = metabolon_chemical_name) %>%
  dplyr::left_join(
    refmet_prefixed,
    by = "refmet_join_key"
  ) %>%
  dplyr::mutate(
    feature_type = dplyr::case_when(
      grepl("^X -", metabolon_chemical_name) ~ "metabolon_unknown",
      is.na(refmet_standardized_name) ~ "refmet_no_result",
      refmet_standardized_name == "-" ~ "refmet_unknown",
      TRUE ~ "refmet_mapped"
    ),
    feature_type = factor(
      feature_type,
      levels = c(
        "refmet_mapped",
        "refmet_unknown",
        "refmet_no_result",
        "metabolon_unknown"
      )
    )
  ) %>%
  janitor::clean_names()

all(myDataOri.met.ID$metabolon_chemical_name == rownames(myDataOri.mat)) # shd return TRUE


#################################
# Prepare sample annotation matrix
#################################

myDataOri.sample.ID <- obt[, 1:24]
myDataOri.sample.ID <- myDataOri.sample.ID[match(colnames(myDataOri.mat), myDataOri.sample.ID$PARENT_SAMPLE_NAME),]
clinical_df <- read_csv(file.path(data_dir, "Clinical", "CALERIE_clinical_w_omics_crosswalks.csv"), show_col_types = FALSE)
clinical_core <- clinical_df %>%
  dplyr::select(
    metabolomics_barcode,
    DEID, CR, deidsite,
    agebl, female,
    visit, fu, fumo, pctcr, mbmi, blclinwt, mclinwt, bmistrat)
myDataOri.sample.ID <- myDataOri.sample.ID %>% 
  left_join(clinical_core, by = c("CLIENT_IDENTIFIER" = "metabolomics_barcode"))
myDataOri.sample.ID$Group <- factor(myDataOri.sample.ID$Group,
  levels = c("Baseline", "T_6M", "T_12M", "T_24M")
)
myDataOri.sample.ID$CR <- factor(myDataOri.sample.ID$CR, 
                                 levels = c(0, 1), 
                                 labels = c("Control", "CR"))
all(myDataOri.sample.ID$PARENT_SAMPLE_NAME == colnames(myDataOri.mat)) #shd return true


#################################
# Impute missing & normalize data 
#################################

# --------------------------------
# Keep metabolites truly measured in ≥70% samples
# --------------------------------

# setup
omics_df <- myDataOri.mat
pheno_df <- myDataOri.sample.ID
stopifnot(all(pheno_df$PARENT_SAMPLE_NAME == colnames(omics_df)))
pheno_df <- pheno_df %>%
  mutate(
    SAMPLE_ID = PARENT_SAMPLE_NAME,
    FU = factor(PARAM_TP, levels = c("Baseline", "6M", "12M", "24M"),
                labels = c(0,1,2,3))
  ) %>%
  select(SAMPLE_ID, FU)

# Long format + imputation flag
df_long <- as.data.frame(t(omics_df))
df_long$SAMPLE_ID <- rownames(df_long)
df_long <- df_long %>%
  left_join(pheno_df, by = "SAMPLE_ID") %>%
  pivot_longer(
    cols = all_of(rownames(omics_df)),
    names_to = "metabolite",
    values_to = "value"
  )
df_long <- df_long %>%
  group_by(metabolite) %>%
  mutate(
    min_val = min(value, na.rm = TRUE),
    is_imputed = value == min_val
  ) %>%
  ungroup()

# Detection rate per metabolite
met_qc <- df_long %>%
  group_by(metabolite) %>%
  summarise(
    prop_measured = mean(!is_imputed, na.rm = TRUE),
    .groups = "drop"
  )

# Filter metabolites (≥90% measured)
keep_mets <- met_qc %>%
  filter(prop_measured >= 0.7) %>%
  pull(metabolite)
df_long_filtered <- df_long %>%
  filter(metabolite %in% keep_mets)

# Sample-level imputation (BEFORE vs AFTER)

# BEFORE
sample_imp_before <- df_long %>%
  group_by(SAMPLE_ID, FU) %>%
  summarise(
    prop_imputed = mean(is_imputed, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(stage = "Before filtering")

# AFTER
sample_imp_after <- df_long_filtered %>%
  group_by(SAMPLE_ID, FU) %>%
  summarise(
    prop_imputed = mean(is_imputed, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(stage = "After filtering")

# Combine
sample_imp_all <- bind_rows(sample_imp_before, sample_imp_after) %>%
  mutate(
    stage = factor(stage, levels = c("Before filtering", "After filtering")),
    FU_label = factor(
      FU,
      levels = c(0,1,2,3),
      labels = c("Baseline","6M","12M","24M")
    )
  )


# plot
p <- ggplot(sample_imp_all,
            aes(x = FU_label, y = prop_imputed)) +
  
  geom_boxplot(fill = "#D9D9D9", outlier.shape = NA) +
  
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8) +
  
  facet_wrap(~ stage) +
  
  labs(
    x = "Follow-up timepoint",
    y = "Proportion of imputed (floor) values",
    title = NULL
  ) +
  
  theme_bw(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold")
  )

# save
safe_ggsave("../Output/Figures/00_CALERIE_QC/00_imputation_before_after_filtering.png", p, width = 5.5, height = 3, dpi = 300)

# How many metabolites removed
n_total <- nrow(myDataOri.mat)
n_keep  <- length(keep_mets)
n_removed <- n_total - n_keep
cat("Total metabolites: ", n_total, "\n")
cat("Kept metabolites:  ", n_keep, "\n")
cat("Removed metabolites:", n_removed, "\n")
cat("Percent kept: ", round(100 * n_keep / n_total, 1), "%\n")

# How teh floor values change before and after filtering
qc_floor_summary <- bind_rows(sample_imp_before, sample_imp_after) %>%
  group_by(stage) %>%
  summarise(
    median_floor_prop = median(prop_imputed, na.rm = TRUE),
    mean_floor_prop   = mean(prop_imputed, na.rm = TRUE),
    q25_floor_prop    = quantile(prop_imputed, 0.25, na.rm = TRUE),
    q75_floor_prop    = quantile(prop_imputed, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    median_floor_pct = round(100 * median_floor_prop, 1),
    mean_floor_pct   = round(100 * mean_floor_prop, 1),
    q25_floor_pct    = round(100 * q25_floor_prop, 1),
    q75_floor_pct    = round(100 * q75_floor_prop, 1)
  )

# Filter the original metabolomics matrix
myDataOri.mat.filtered <- myDataOri.mat[keep_mets, ]
myDataOri.met.ID.filtered <- myDataOri.met.ID %>%
  filter(metabolon_chemical_name %in% keep_mets)
stopifnot(all(rownames(myDataOri.mat.filtered) %in% myDataOri.met.ID.filtered$metabolon_chemical_name))
myDataOri.met.ID.filtered <- myDataOri.met.ID.filtered %>%
  slice(match(rownames(myDataOri.mat.filtered), metabolon_chemical_name))

# Impute 0s with half the smallest non-zero value found within that row
# (Missing values already "seem to be" imputed by Metabolon)
# PQN normalize teh data
# PQN is used only for "Raw untargeted LC-MS peak intensities" where sample total abundance varies

# Log transform data matrix
myDataOri.mat.filtered.log <- log2(myDataOri.mat.filtered) #log2transform teh data



################################################
# Prepare data for downstream 
################################################

# build omics
omics <- as.data.frame(myDataOri.mat.filtered.log)

# build metanno
metanno <- myDataOri.met.ID.filtered

# build pheno
pheno <- data.frame(
  SAMPLE_ID      = myDataOri.sample.ID$PARENT_SAMPLE_NAME,
  SUBJECT_ID     = myDataOri.sample.ID$PARAM_SUBJ_ID,
  DEID           = myDataOri.sample.ID$DEID,
  FU             = myDataOri.sample.ID$PARAM_TP,
  TREATMENT_GROUP = myDataOri.sample.ID$CR,
  FEMALE         = myDataOri.sample.ID$PARAM_GENDER,
  
  # Clinical data
  age            = myDataOri.sample.ID$PARAM_AGE,
  bmi            = myDataOri.sample.ID$PARAM_BMI,
  baseline_age   = myDataOri.sample.ID$agebl,
  clinical_bmi   = myDataOri.sample.ID$mbmi,
  pctcr          = myDataOri.sample.ID$pctcr,
  deidsite       = myDataOri.sample.ID$deidsite,
  bmistrat       = myDataOri.sample.ID$bmistrat
)

# FU → numeric 0,1,2,3 first
pheno <- pheno %>%
  dplyr::mutate(
    FU = dplyr::case_when(
      FU == "Baseline" ~ 0,
      FU == "6M"       ~ 1,
      FU == "12M"      ~ 2,
      FU == "24M"      ~ 3,
      TRUE             ~ NA_real_
    )
  )

# Derive baseline BMI while FU is still numeric
pheno <- pheno %>%
  dplyr::group_by(SUBJECT_ID) %>%
  dplyr::mutate(
    baseline_bmi = clinical_bmi[FU == 0][1]
  ) %>%
  dplyr::ungroup()

# Recode treatment, sex; centre baseline age
pheno <- pheno %>%
  dplyr::mutate(
    TREATMENT_GROUP = dplyr::case_when(
      TREATMENT_GROUP == "CR"      ~ 1,
      TREATMENT_GROUP == "Control" ~ 0,
      TRUE                         ~ NA_real_
    ),
    FEMALE = dplyr::case_when(
      FEMALE == "Female" ~ 1,
      FEMALE == "Male"   ~ 0,
      TRUE               ~ NA_real_
    ),
    baseline_age_c38 = baseline_age - 38
  )

# Set factors (all in one place)
pheno <- pheno %>%
  dplyr::mutate(
    FU              = factor(FU, levels = c(0, 1, 2, 3)),
    FEMALE          = factor(FEMALE, levels = c(0, 1)),
    TREATMENT_GROUP = factor(TREATMENT_GROUP, levels = c(0, 1)),
    bmistrat        = factor(bmistrat, levels = c(1, 2)),
    deidsite        = factor(deidsite),
    FU_label = factor(
      FU,
      levels = c(0, 1, 2, 3),
      labels = c("Baseline", "6M", "12M", "24M")
    )
  )

# --------------------------------
# TRUE STARTING N — before any exclusions
# --------------------------------
message("Total participants before exclusion: ", n_distinct(pheno$DEID))
message("Total samples before exclusion: ", nrow(pheno))
message("CR participants: ", pheno %>% filter(FU==0, TREATMENT_GROUP==1) %>% nrow())
message("AL participants: ", pheno %>% filter(FU==0, TREATMENT_GROUP==0) %>% nrow())


# --------------------------------
# Load and join genetic ancestry PCs
# --------------------------------

# load the genetic PCs (1,2,3)
genetic_pcs_raw <- readxl::read_excel(
  file.path(data_dir, "Clinical", "CALERIE_GeneticPCs_20200727.xlsx")
) %>%
  janitor::clean_names()
genetic_pcs <- genetic_pcs_raw %>% dplyr::select(id, pc1, pc2, pc3)

# Join genetic PCs into pheno — id IS the DEID
pheno <- pheno %>%
  dplyr::left_join(
    genetic_pcs %>%
      dplyr::rename(DEID = id),
    by = "DEID"
  )

# Coverage check
n_missing_pc <- sum(is.na(pheno$pc1))
n_total_samples <- nrow(pheno)
message("Samples with PCs: ", n_total_samples - n_missing_pc, " / ", n_total_samples)
message("Missing PC1: ", n_missing_pc)

# 
# # --------------------------------
# # Exclude participants with missing covariates or incomplete longitudinal data
# # --------------------------------
# missing_pcs <- pheno %>%
#   filter(is.na(pc1)) %>%
#   distinct(DEID) %>%
#   pull(DEID)
# 
# missing_bmi <- pheno %>%
#   filter(is.na(baseline_bmi)) %>%
#   distinct(DEID) %>%
#   pull(DEID)
# 
# no_followup <- pheno %>%
#   group_by(DEID) %>%
#   summarise(n_timepoints = n()) %>%
#   filter(n_timepoints < 2) %>%
#   pull(DEID)
# 
# excluded_deids <- union(union(missing_pcs, missing_bmi), no_followup)
# message("Excluding ", length(excluded_deids), " participants: ", 
#         paste(excluded_deids, collapse = ", "))
# 
# pheno <- pheno %>%
#   filter(!DEID %in% excluded_deids)
# 
# omics <- omics[, pheno$SAMPLE_ID]
# 
# message("Participants after exclusion: ", n_distinct(pheno$DEID))
# message("Samples after exclusion: ", nrow(pheno))

# --------------------------------
# Exclusions: participants missing any model covariate, or with
# no baseline / insufficient follow-up
# --------------------------------
model_covars <- c(
  "TREATMENT_GROUP", "FEMALE", "FU",
  "baseline_age_c38", "baseline_bmi", "bmistrat", "deidsite",
  "pc1", "pc2", "pc3"
)

# what's actually missing, before deciding anything
pheno %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(model_covars), ~ sum(is.na(.x)))) %>%
  print()

incomplete_covars <- pheno %>%
  dplyr::filter(dplyr::if_any(dplyr::all_of(model_covars), is.na)) %>%
  dplyr::distinct(DEID) %>%
  dplyr::pull(DEID)

no_baseline <- pheno %>%
  dplyr::group_by(DEID) %>%
  dplyr::summarise(has_bl = any(FU == 0), .groups = "drop") %>%
  dplyr::filter(!has_bl) %>%
  dplyr::pull(DEID)

no_followup <- pheno %>%
  dplyr::count(DEID, name = "n_timepoints") %>%
  dplyr::filter(n_timepoints < 2) %>%
  dplyr::pull(DEID)

excluded_deids <- Reduce(union, list(incomplete_covars, no_baseline, no_followup))

message("Excluding ", length(excluded_deids), " participants: ",
        paste(sort(excluded_deids), collapse = ", "))

pheno <- pheno %>% dplyr::filter(!DEID %in% excluded_deids)

stopifnot(all(pheno$SAMPLE_ID %in% colnames(omics)))
omics <- omics[, pheno$SAMPLE_ID, drop = FALSE]

message("Participants after exclusion: ", dplyr::n_distinct(pheno$DEID))
message("Samples after exclusion: ", nrow(pheno))

attrition <- tibble::tibble(
  stage = c("Randomized (CALERIE-2)", "With metabolomics",
            "Missing genetic PCs", "No baseline sample",
            "Single timepoint only", "Analyzed"),
  n = c(220, 208,
        -length(setdiff(incomplete_covars, no_baseline)),
        -length(no_baseline),
        -length(setdiff(no_followup, union(incomplete_covars, no_baseline))),
        dplyr::n_distinct(pheno$DEID))
)
print(attrition)

# --------------------------------
# sanity check
# --------------------------------

# sanity check
identical(rownames(omics), metanno$metabolon_chemical_name)  # Should return TRUE
identical(colnames(omics), pheno$SAMPLE_ID) # Should return TRUE
stopifnot(is.numeric(pheno$pc1))
stopifnot(is.numeric(pheno$pc2))
stopifnot(is.numeric(pheno$pc3))

# Save data matrices
saveRDS(omics, "../Output/Data/00_CALERIE_QC/CALERIE_metabolome.rds")
saveRDS(pheno, "../Output/Data/00_CALERIE_QC/CALERIE_sampleanno.rds")
saveRDS(metanno, "../Output/Data/00_CALERIE_QC/CALERIE_metanno.rds")


#################################
# Know your data - basic stats 
#################################

# --------------------------------
# QC plots (data_matrix → log2)
# --------------------------------

# Helper to reshape and label each matrix
longify_matrix <- function(mat, label) {
  as.data.frame(mat) %>%
    rownames_to_column("Metabolite") %>%
    pivot_longer(-Metabolite, names_to = "Sample", values_to = "Abundance") %>%
    mutate(Step = label)
}

# Long versions
df_raw <- longify_matrix(myDataOri.mat.filtered, "Raw")
df_log <- longify_matrix(myDataOri.mat.filtered.log, "Log2")

# Combine
df_all <- bind_rows(df_raw, df_log)

# Density plot
p <- ggplot(df_all, aes(x = Abundance, fill = Step)) +
  geom_density(alpha = 0.4) +
  theme_classic() +
  labs(title = "Raw vs Log2 Distribution", x = "Abundance", y = "Density") +
  facet_wrap(~ Step, scales = "free")
safe_ggsave("../Output/Figures/00_CALERIE_QC/01_RawVsLog2dist.png", p, width = 5, height = 3, dpi = 300)


# --------------------------------
# Variance per metabolite
# --------------------------------

# compute variance
var_per_met <- rowVars(myDataOri.mat.filtered.log)
var_summary <- summary(var_per_met)
summary_text <- paste0(
  "Min: ", round(var_summary["Min."], 2), "\n",
  "Q1: ", round(var_summary["1st Qu."], 2), "\n",
  "Median: ", round(var_summary["Median"], 2), "\n",
  "Mean: ", round(var_summary["Mean"], 2), "\n",
  "Q3: ", round(var_summary["3rd Qu."], 2), "\n",
  "Max: ", round(var_summary["Max."], 2)
)

# histogram
p <- ggplot(data.frame(variance = var_per_met),
            aes(x = variance)) +
  geom_histogram(bins = 80, fill = "darkorange", alpha = 0.7) +
  annotate("text",
           x = max(var_per_met) * 0.65,
           y = Inf,
           label = summary_text,
           hjust = 0,
           vjust = 1.1,
           size = 3) +
  theme_classic() +
  labs(title = "Variance per Metabolite (on Log2 matrix)",
       x = "Variance",
       y = "Count")
safe_ggsave("../Output/Figures/00_CALERIE_QC/02_Variance_Distribution.png", p, width = 4, height = 3, dpi = 300)


# --------------------------------
# Feature type counts
# --------------------------------

feature_counts <- table(metanno$feature_type)
feature_df <- as.data.frame(feature_counts)
colnames(feature_df) <- c("Feature_Type", "Count")
feature_df$Feature_Type <- factor(
  feature_df$Feature_Type,
  levels = c("refmet_mapped",
             "refmet_unknown",
             "metabolon_unknown")
)
feature_df$Percent <- round(100 * feature_df$Count / sum(feature_df$Count), 1)
p <- ggplot(feature_df, aes(x = Feature_Type, y = Count, fill = Feature_Type)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = paste0(Count, " (", Percent, "%)")),
            vjust = -0.1,
            size = 3) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Feature Type Distribution",
       x = "",
       y = "Number of Metabolites")
safe_ggsave("../Output/Figures/00_CALERIE_QC/03_Feature_Type_Counts.png", p, width = 5, height = 4, dpi = 300)


# --------------------------------
# Variance by Feature type
# --------------------------------

var_per_met <- rowVars(myDataOri.mat.filtered.log)
metanno$variance <- var_per_met
variance_feature_table <- metanno %>%
  group_by(feature_type) %>%
  summarise(
    n = n(),
    Min = min(variance),
    Q1 = quantile(variance, 0.25),
    Median = median(variance),
    Mean = mean(variance),
    Q3 = quantile(variance, 0.75),
    Max = max(variance)
  )
p <- ggplot(metanno, aes(x = feature_type, y = variance, fill = feature_type)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Variance by Feature Type",
       x = "",
       y = "Variance (log2)")
safe_ggsave("../Output/Figures/00_CALERIE_QC/04_Variance_by_FeatureType.png", p, width = 5, height = 4, dpi = 300)

# --------------------------------
# Variance by metabolon_super_pathway
# --------------------------------

variance_superpath_table <- metanno %>%
  group_by(metabolon_super_pathway) %>%
  summarise(
    n = n(),
    Min = min(variance),
    Q1 = quantile(variance, 0.25),
    Median = median(variance),
    Mean = mean(variance),
    Q3 = quantile(variance, 0.75),
    Max = max(variance)
  ) %>%
  arrange(desc(Median))

p <- metanno %>%
  mutate(metabolon_super_pathway =
           reorder(metabolon_super_pathway, variance, median)) %>%
  ggplot(aes(x = metabolon_super_pathway,
             y = variance,
             fill = metabolon_super_pathway)) +
  geom_boxplot(outlier.size = 0.4) +
  coord_flip() +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Variance by Metabolon Super Pathway",
       x = "",
       y = "Variance (log2)")
safe_ggsave("../Output/Figures/00_CALERIE_QC/05_Variance_by_Metabolon_SuperPathway.png", p, width = 6, height = 5, dpi = 300)

# --------------------------------
# Variance by metabolon_sub_pathway
# --------------------------------

variance_subpath_table <- metanno %>%
  group_by(metabolon_sub_pathway) %>%
  summarise(
    n = n(),
    Median = median(variance),
    Mean = mean(variance)
  ) %>%
  arrange(desc(Median))

top_subpaths <- variance_subpath_table %>%
  slice_max(order_by = Median, n = 30) %>%
  pull(metabolon_sub_pathway)

p <- metanno %>%
  filter(metabolon_sub_pathway %in% top_subpaths) %>%
  mutate(metabolon_sub_pathway =
           reorder(metabolon_sub_pathway, variance, median)) %>%
  ggplot(aes(x = metabolon_sub_pathway,
             y = variance,
             fill = metabolon_sub_pathway)) +
  geom_boxplot(outlier.size = 0.4) +
  coord_flip() +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Variance by Metabolon Sub Pathway (Top 30)",
       x = "",
       y = "Variance (log2)")

safe_ggsave("../Output/Figures/00_CALERIE_QC/06_Variance_by_Metabolon_SubPathway_Top30.png", p, width = 6.5, height = 6, dpi = 300)


# --------------------------------
# Variance by refmet_super_class
# --------------------------------

refmet_data <- metanno %>%
  filter(feature_type == "refmet_mapped")

variance_refmet_super <- refmet_data %>%
  group_by(refmet_super_class) %>%
  summarise(
    n = n(),
    Median = median(variance),
    Mean = mean(variance)
  ) %>%
  arrange(desc(Median))

p <- refmet_data %>%
  mutate(refmet_super_class =
           reorder(refmet_super_class, variance, median)) %>%
  ggplot(aes(x = refmet_super_class,
             y = variance,
             fill = refmet_super_class)) +
  geom_boxplot(outlier.size = 0.4) +
  coord_flip() +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Variance by RefMet Super Class",
       x = "",
       y = "Variance (log2)")

safe_ggsave("../Output/Figures/00_CALERIE_QC/07_Variance_by_RefMet_SuperClass.png", p, width = 6, height = 5, dpi = 300)

# --------------------------------
# Variance by refmet_main_class
# --------------------------------

refmet_data <- metanno %>%
  filter(feature_type == "refmet_mapped")

variance_refmet_main <- refmet_data %>%
  group_by(refmet_main_class) %>%
  summarise(
    n = n(),
    Median = median(variance),
    Mean = mean(variance)
  ) %>%
  arrange(desc(Median))

p <- refmet_data %>%
  mutate(refmet_main_class =
           reorder(refmet_main_class, variance, median)) %>%
  ggplot(aes(x = refmet_main_class,
             y = variance,
             fill = refmet_main_class)) +
  geom_boxplot(outlier.size = 0.4) +
  coord_flip() +
  theme_classic() +
  theme(legend.position = "none") +
  labs(title = "Variance by RefMet Main Class",
       x = "",
       y = "Variance (log2)")

safe_ggsave("../Output/Figures/00_CALERIE_QC/08_Variance_by_RefMet_MainClass.png", p, width = 6, height = 9, dpi = 300)

# --------------------------------
# Count of Metabolon and Refmet classes
# --------------------------------

coverage_df <- tibble(
  Source = c(
    "Metabolon", "Metabolon",
    "RefMet", "RefMet", "RefMet"
  ),
  Level = c(
    "Super Pathway",
    "Sub Pathway",
    "Super Class",
    "Main Class",
    "Sub Class"
  ),
  Count = c(
    n_distinct(metanno$metabolon_super_pathway, na.rm = TRUE),
    n_distinct(metanno$metabolon_sub_pathway, na.rm = TRUE),
    n_distinct(metanno$refmet_super_class, na.rm = TRUE),
    n_distinct(metanno$refmet_main_class, na.rm = TRUE),
    n_distinct(metanno$refmet_sub_class, na.rm = TRUE)
  )
)

coverage_df$Level <- factor(
  coverage_df$Level,
  levels = c(
    "Super Pathway",
    "Sub Pathway",
    "Super Class",
    "Main Class",
    "Sub Class"
  )
)

coverage_df$Source <- factor(
  coverage_df$Source,
  levels = c("Metabolon", "RefMet")
)

p <- ggplot(coverage_df,
            aes(x = Level, y = Count)) +
  geom_col(fill = "steelblue", width = 0.6) +
  geom_text(aes(label = Count),
            vjust = -0.3,
            size = 4) +
  facet_wrap(~ Source, scales = "free_x") +
  theme_bw() +
  theme(
    strip.text = element_text(size = 13, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  labs(title = "Biochemical Annotation Coverage",
       x = "",
       y = "Number of Unique Categories")
safe_ggsave("../Output/Figures/00_CALERIE_QC/09_Annotation_Coverage.png", p, width = 4, height = 5, dpi = 300)

# --------------------------------
# Age distribution by visit
# --------------------------------

p <- ggplot(pheno, aes(x = age, fill = FU_label)) +
  geom_density(alpha = 0.4) +
  theme_classic() +
  labs(title = "Age Density by Visit",
       x = "Age",
       y = "Density")

safe_ggsave("../Output/Figures/00_CALERIE_QC/10_Age_Density_by_Visit.png",
       p, width = 6, height = 4, dpi = 300)

# --------------------------------
# bmi distribution
# --------------------------------

p <- ggplot(pheno, aes(x = bmi, fill = FU_label)) +
  geom_density(alpha = 0.4) +
  theme_classic() +
  labs(title = "BMI Density by Visit",
       x = "BMI",
       y = "Density")

safe_ggsave("../Output/Figures/00_CALERIE_QC/11_BMI_Density_by_Visit.png",
       p, width = 6, height = 4, dpi = 300)

# --------------------------------
# BMI trajectories by CR
# --------------------------------

p <- ggplot(pheno, aes(x = FU_label, y = bmi, group = SUBJECT_ID, color = TREATMENT_GROUP)) +
  geom_line(alpha = 0.15) +
  stat_summary(aes(group = TREATMENT_GROUP), fun = mean, geom = "line", linewidth = 1.5) +
  stat_summary(aes(group = TREATMENT_GROUP), fun = mean, geom = "point", size = 3) +
  theme_classic() +
  labs(title = "BMI Trajectories by CR Arm", x = "Visit", y = "BMI")

safe_ggsave("../Output/Figures/00_CALERIE_QC/12a_BMI_Trajectories_by_CR.png",
       p, width = 7, height = 5, dpi = 300)


bmi_summary <- pheno %>%
  group_by(TREATMENT_GROUP, FU_label) %>%
  summarise(
    mean_BMI = mean(bmi, na.rm = TRUE),
    sd_BMI   = sd(bmi, na.rm = TRUE),
    n        = n(),
    se       = sd_BMI / sqrt(n),
    lower_CI = mean_BMI - 1.96 * se,
    upper_CI = mean_BMI + 1.96 * se,
    .groups  = "drop"
  )

p <- ggplot(bmi_summary,
            aes(x = FU_label,
                y = mean_BMI,
                color = TREATMENT_GROUP,
                fill = TREATMENT_GROUP,
                group = TREATMENT_GROUP)) +

  geom_ribbon(aes(ymin = lower_CI,
                  ymax = upper_CI),
              alpha = 0.2,
              color = NA) +

  geom_line(linewidth = 1.5) +
  geom_point(size = 3) +

  theme_classic() +
  labs(title = "BMI Trajectory (Mean ± 95% CI)",
       x = "Visit",
       y = "BMI")

safe_ggsave("../Output/Figures/00_CALERIE_QC/12b_BMI_Trajectory_MeanCI_by_CR.png",
       p, width = 7, height = 5, dpi = 300)


#################################
# Instrumental Variable (IV) analysis
#################################

# --------------------------------
# get predicted_pctcr (stage-1)
# --------------------------------

# Use only non-missing pctcr
df_iv <- pheno %>% filter(!is.na(pctcr))

# First-stage model
fit_stage1 <- lm(
  pctcr ~ TREATMENT_GROUP + age + bmi + FEMALE + factor(FU),
  data = df_iv
)

# Predicted %CR (causal component)
df_iv$predicted_pctcr <- predict(fit_stage1)

# Keep only subjects WITH baseline
baseline_map <- pheno %>%
  filter(FU == 0) %>%
  select(SUBJECT_ID, BASELINE_SAMPLE = SAMPLE_ID)
df_iv <- df_iv %>% left_join(baseline_map, by = "SUBJECT_ID")
df_iv <- df_iv %>% filter(!is.na(BASELINE_SAMPLE))
df_iv <- df_iv %>% filter(FU != 0)
stopifnot(sum(is.na(df_iv$BASELINE_SAMPLE)) == 0)

# Save as RDS
saveRDS(df_iv, "../Output/Data/00_CALERIE_QC/CALERIE_sampleanno_df_iv.rds")

# Inspect instrument strength
summary(fit_stage1)
summary(fit_stage1)$coefficients["TREATMENT_GROUP1", ]

# --------------------------------
# Compare predicted_pctcr before and after sample filtering
# --------------------------------

# Build summary before filtering 
df_before <- data.frame(
  FU = as.numeric(as.character(unlist(pheno$FU))),
  TREATMENT_GROUP = as.numeric(as.character(unlist(pheno$TREATMENT_GROUP))),
  Stage = "Before filtering"
)
df_before <- df_before %>%
  group_by(FU, TREATMENT_GROUP, Stage) %>%
  summarise(n = n(), .groups = "drop")

# Build summary after filtering 
df_after <- data.frame(
  FU = as.numeric(as.character(unlist(df_iv$FU))),
  TREATMENT_GROUP = as.numeric(as.character(unlist(df_iv$TREATMENT_GROUP))),
  Stage = "After filtering"
)
df_after <- df_after %>%
  group_by(FU, TREATMENT_GROUP, Stage) %>%
  summarise(n = n(), .groups = "drop")

# compare dfs before and after filtering 
df_compare <- bind_rows(df_before, df_after) %>%
  mutate(
    FU_label = factor(FU,
                      levels = c(0,1,2,3),
                      labels = c("Baseline", "6M", "12M", "24M")),
    
    GROUP = factor(TREATMENT_GROUP,
                   levels = c(0,1),
                   labels = c("Control", "CR")),
    
    Stage = factor(Stage,
                   levels = c("Before filtering", "After filtering"))
  )

# Plot
p_flow <- ggplot(df_compare, aes(x = Stage, y = n, fill = GROUP)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.2) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.5) +
  facet_wrap(~ FU_label, nrow = 1) +
  scale_fill_manual(values = c("Control" = "#E57373", "CR" = "#4DB6AC")) +
  labs(
    title = "Sample composition before and after %CR filtering",
    x = "",
    y = "Number of samples",
    fill = "Group"
  ) +
  theme_bw() +
  theme(
    plot.title      = element_text(size = 14, face = "bold", hjust = 0.5),
    strip.text      = element_text(face = "bold"),
    axis.text.x     = element_text(size = 10, angle = 20, hjust = 1),
    axis.text.y     = element_text(size = 10),
    axis.line       = element_line(color = "black", linewidth = 0.4),
    axis.ticks      = element_line(color = "black", linewidth = 0.4),
    legend.position = "bottom",
    panel.grid      = element_blank()
  )
safe_ggsave("../Output/Figures/00_CALERIE_QC/13a_pctcr_sample_filtering.png", p_flow, width = 8, height = 4, dpi = 300)


# --------------------------------
# Compare Actual vs Predicted caloric restriction across time AND group
# --------------------------------

df_plot <- df_iv %>%
  mutate(
    FU_label = factor(FU,
                      levels = c(1,2,3),
                      labels = c("6M", "12M", "24M")),
    
    GROUP = factor(TREATMENT_GROUP,
                   levels = c(0,1),
                   labels = c("Control", "CR"))
  ) %>%
  select(SAMPLE_ID, FU_label, GROUP, pctcr, predicted_pctcr) %>%
  pivot_longer(
    cols = c(pctcr, predicted_pctcr),
    names_to = "Type",
    values_to = "CR_value"
  ) %>%
  mutate(
    Type = dplyr::recode(Type,
                  "pctcr" = "Actual %CR",
                  "predicted_pctcr" = "Predicted %CR (IV)")
  )

# Plot
p <- ggplot(df_plot,
            aes(x = CR_value,
                fill = Type)) +
  
  geom_histogram(
    bins = 25,
    alpha = 0.6,
    position = "identity",
    color = "black",
    linewidth = 0.2
  ) +
  
  facet_grid(GROUP ~ FU_label) +
  
  scale_fill_manual(
    values = c(
      "Actual %CR" = "#E69F00",
      "Predicted %CR (IV)" = "#0072B2"
    )
  ) +
  
  labs(
    title = "Actual vs Predicted caloric restriction across time and group",
    x = "% caloric restriction",
    y = "Number of samples",
    fill = ""
  ) +
  
  theme_bw() +
  theme(
    plot.title      = element_text(size = 14, face = "bold", hjust = 0.5),
    strip.text      = element_text(face = "bold"),
    axis.title.x    = element_text(size = 12),
    axis.title.y    = element_text(size = 12),
    axis.text       = element_text(size = 10),
    axis.line       = element_line(color = "black", linewidth = 0.4),
    axis.ticks      = element_line(color = "black", linewidth = 0.4),
    legend.position = "bottom",
    panel.grid      = element_blank()
  )
safe_ggsave("../Output/Figures/00_CALERIE_QC/13b_pctcr_actual_vs_predicted_CR.png", p, width = 7, height = 5, dpi = 300)



#################################
# Spaghetti lines per subject
#################################

# -----------------------------
# Prepare data
# -----------------------------
omics_df <- omics
pheno_df <- pheno

# ensure matching
stopifnot(all(pheno_df$SAMPLE_ID == colnames(omics_df)))

# FIX 1: make TREATMENT_GROUP categorical
pheno_df <- pheno_df %>%
  mutate(
    TREATMENT_GROUP = factor(
      TREATMENT_GROUP,
      levels = c(0, 1),
      labels = c("Control", "CR")
    ),
    FU_label = factor(
      FU,
      levels = c(0, 1, 2, 3),
      labels = c("Baseline", "6M", "12M", "24M")
    )
  )

# transpose + join
df_long <- as.data.frame(t(omics_df))
df_long$SAMPLE_ID <- rownames(df_long)
df_long <- df_long %>%
  left_join(pheno_df, by = "SAMPLE_ID") %>%
  pivot_longer(
    cols = all_of(rownames(omics_df)),
    names_to = "metabolite",
    values_to = "value"
  )

# # REMOVE 3M (FU == 1)
# df_long <- df_long %>%
#   filter(FU != 1) %>%
#   droplevels()

# -----------------------------
# Output file
# -----------------------------
out_file <- "../Output/Figures/00_CALERIE_QC/14_spaghetti_all_mets.pdf"
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)

safe_pdf(out_file, width = 8, height = 6)

# -----------------------------
# Loop over metabolites
# -----------------------------
met_list <- unique(df_long$metabolite)
for (met in met_list) {
  df_plot <- df_long %>% filter(metabolite == met)
  
  # optional: skip flat metabolites
  if (sd(df_plot$value, na.rm = TRUE) < 1e-8) next
  
  p <- ggplot(df_plot, aes(x = FU_label, y = value, group = SUBJECT_ID, color = TREATMENT_GROUP)) +
    
    # individual trajectories
    geom_line(alpha = 0.3) + geom_point(size = 1) +
    
    # group mean trend
    stat_summary(aes(group = TREATMENT_GROUP), fun = mean, geom = "line", size = 1.2) +
    
    # nicer colors
    scale_color_manual(values = c("Control" = "grey60", "CR" = "red")) +
    labs(title = met, x = "Visit", y = "Log2 metabolite", color = "Group") +
    theme_bw() +
    theme(
      plot.title = element_text(size = 10),
      legend.position = "bottom"
    )
  print(p)
}

safe_dev_off()


################################################
# PCA of CALERIE metabolome
################################################

# --------------------------------
# Prepare matrix: transpose so rows = samples
# --------------------------------

pca_input <- t(omics)   # samples × metabolites
stopifnot(all(rownames(pca_input) == pheno$SAMPLE_ID))

# --------------------------------
# Run PCA (omics already log2, center + scale)
# --------------------------------

pca_res      <- prcomp(pca_input, center = TRUE, scale. = TRUE)
var_explained <- summary(pca_res)$importance[2, ] * 100   # % variance per PC

# --------------------------------
# Extract PC scores + join pheno
# --------------------------------

pca_scores <- as.data.frame(pca_res$x[, 1:5]) %>%
  tibble::rownames_to_column("SAMPLE_ID") %>%
  dplyr::left_join(
    pheno %>% dplyr::select(
      SAMPLE_ID, SUBJECT_ID, TREATMENT_GROUP, FU, FU_label,
      age, bmi, FEMALE, pc1, pc2, pc3
    ),
    by = "SAMPLE_ID"
  ) %>%
  dplyr::mutate(
    arm = dplyr::case_when(
      TREATMENT_GROUP == 1 ~ "CR",
      TREATMENT_GROUP == 0 ~ "Control",
      TRUE ~ NA_character_
    ),
    arm = factor(arm, levels = c("Control", "CR"))
  )

saveRDS(pca_scores, "../Output/Data/00_CALERIE_QC/CALERIE_metabolome_pca_scores.rds")

# --------------------------------
# Plot 1: PC1 vs PC2 — colored by arm, shaped by timepoint
# --------------------------------

p_pca_scatter <- ggplot2::ggplot(
  pca_scores,
  ggplot2::aes(
    x     = PC1,
    y     = PC2,
    color = arm,
    shape = FU_label
  )
) +
  ggplot2::geom_point(size = 2.0, alpha = 0.75) +
  ggplot2::stat_ellipse(
    ggplot2::aes(group = interaction(arm, FU_label)),
    linewidth = 0.4,
    alpha     = 0.6,
    level     = 0.90
  ) +
  ggplot2::scale_color_manual(
    values = c("CR" = "#2166AC", "Control" = "#B2182B"),
    name   = "Arm"
  ) +
  ggplot2::scale_shape_manual(
    values = c("Baseline" = 16, "6M" = 17, "12M" = 15, "24M" = 18),
    name   = "Timepoint"
  ) +
  ggplot2::labs(
    x     = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y     = paste0("PC2 (", round(var_explained[2], 1), "%)"),
    title = "PCA of CALERIE plasma metabolome"
  ) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    plot.title      = ggplot2::element_text(face = "bold"),
    legend.position = "right"
  )

safe_ggsave(
  "../Output/Figures/00_CALERIE_QC/15a_PCA_scatter_arm_timepoint.png",
  p_pca_scatter, width = 7, height = 5, dpi = 300
)

# --------------------------------
# Plot 2: PC1 trajectory over time by arm
# mean ± SE per arm per timepoint
# --------------------------------

pca_trajectory_df <- pca_scores %>%
  dplyr::filter(FU_label != "Baseline") %>%
  dplyr::mutate(FU_label = factor(FU_label, levels = c("6M", "12M", "24M")))

p_pca_traj <- ggplot2::ggplot(
  pca_trajectory_df,
  ggplot2::aes(
    x     = FU_label,
    y     = PC1,
    color = arm,
    group = arm
  )
) +
  ggplot2::stat_summary(
    fun      = mean,
    geom     = "line",
    linewidth = 1.2
  ) +
  ggplot2::stat_summary(
    fun      = mean,
    geom     = "point",
    size     = 3
  ) +
  ggplot2::stat_summary(
    fun.data = mean_se,
    geom     = "errorbar",
    width    = 0.1,
    linewidth = 0.6
  ) +
  ggplot2::scale_color_manual(
    values = c("CR" = "#2166AC", "Control" = "#B2182B"),
    name   = "Arm"
  ) +
  ggplot2::labs(
    x     = "Follow-up",
    y     = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    title = "Metabolome PC1 trajectory by CR arm"
  ) +
  ggplot2::theme_classic(base_size = 13) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(face = "bold")
  )

safe_ggsave(
  "../Output/Figures/00_CALERIE_QC/15b_PCA_PC1_trajectory_by_arm.png",
  p_pca_traj, width = 5, height = 4, dpi = 300
)

# --------------------------------
# Plot 3: Scree plot — variance explained per PC
# --------------------------------

scree_df <- tibble::tibble(
  PC      = paste0("PC", 1:20),
  VarExp  = var_explained[1:20]
) %>%
  dplyr::mutate(PC = factor(PC, levels = PC))

p_scree <- ggplot2::ggplot(
  scree_df,
  ggplot2::aes(x = PC, y = VarExp)
) +
  ggplot2::geom_col(fill = "steelblue", width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(label = round(VarExp, 1)),
    vjust = -0.4, size = 3
  ) +
  ggplot2::labs(
    x     = NULL,
    y     = "Variance explained (%)",
    title = "PCA scree plot — CALERIE metabolome"
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    plot.title  = ggplot2::element_text(face = "bold")
  )

safe_ggsave(
  "../Output/Figures/00_CALERIE_QC/15c_PCA_scree.png",
  p_scree, width = 7, height = 4, dpi = 300
)

message("PCA done. Scores saved + 3 QC plots written.")


################################################
# Make Delta-metabolome (follow-up minus baseline)
################################################

# --------------------------------
# Setup: follow-up samples only, complete cases
# --------------------------------

pheno_fu <- pheno %>%
  dplyr::filter(FU != 0) %>%
  dplyr::filter(
    !is.na(baseline_age_c38),
    !is.na(baseline_bmi),
    !is.na(FEMALE),
    !is.na(deidsite),
    !is.na(pc1), !is.na(pc2), !is.na(pc3)
  )

omics_fu <- omics[, pheno_fu$SAMPLE_ID]
stopifnot(all(colnames(omics_fu) == pheno_fu$SAMPLE_ID))

# --------------------------------
# Compute delta = follow-up minus baseline
# --------------------------------

omics_t <- as.data.frame(t(omics))
omics_t$SAMPLE_ID <- rownames(omics_t)

omics_long <- omics_t %>%
  dplyr::left_join(
    pheno %>% dplyr::select(SAMPLE_ID, SUBJECT_ID, FU),
    by = "SAMPLE_ID"
  )

baseline_vals <- omics_long %>%
  dplyr::filter(FU == 0) %>%
  dplyr::select(-SAMPLE_ID, -FU) %>%
  dplyr::rename_with(
    ~ paste0(.x, "_baseline"),
    .cols = -SUBJECT_ID
  )

delta_mat <- omics_long %>%
  dplyr::filter(FU != 0) %>%
  dplyr::left_join(baseline_vals, by = "SUBJECT_ID") %>%
  dplyr::mutate(
    dplyr::across(
      all_of(rownames(omics)),
      ~ .x - get(paste0(dplyr::cur_column(), "_baseline"))
    )
  ) %>%
  dplyr::select(SAMPLE_ID, SUBJECT_ID, FU, all_of(rownames(omics)))

delta_pheno <- pheno %>%
  dplyr::filter(FU != 0) %>%
  dplyr::filter(SAMPLE_ID %in% delta_mat$SAMPLE_ID) %>%
  dplyr::filter(
    !is.na(baseline_age_c38),
    !is.na(baseline_bmi),
    !is.na(FEMALE),
    !is.na(deidsite),
    !is.na(pc1), !is.na(pc2), !is.na(pc3)
  )

delta_only <- delta_mat %>%
  dplyr::filter(SAMPLE_ID %in% delta_pheno$SAMPLE_ID) %>%
  tibble::column_to_rownames("SAMPLE_ID") %>%
  dplyr::select(all_of(rownames(omics))) %>%
  as.matrix()

stopifnot(all(rownames(delta_only) == delta_pheno$SAMPLE_ID))

# Save data matrices
saveRDS(delta_mat,   "../Output/Data/00_CALERIE_QC/CALERIE_delta_mat.rds")
saveRDS(delta_pheno, "../Output/Data/00_CALERIE_QC/CALERIE_delta_pheno.rds")
saveRDS(delta_only,  "../Output/Data/00_CALERIE_QC/CALERIE_delta_only.rds")




#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
