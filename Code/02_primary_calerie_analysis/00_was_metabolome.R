####################################
# 00_was_metabolome.R
#
# Metabolome-wide association study (MWAS) of CR in CALERIE.
# Mixed-effects models of change from baseline, CR vs AL, per metabolite.
#
#   891 metabolites x 788 samples (204 participants)
#   Metabolon HD4 untargeted UPLC-MS/MS, batch-normalized
#   with minimum-value imputation, log2-transformed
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

# Load CALERIE Metabolome
omics <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_metabolome.rds")
pheno <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_sampleanno.rds")
metanno <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_metanno.rds")
df_iv <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_sampleanno_df_iv.rds")

# Load CALERIE delta-metabolome
# delta_pheno and delta_only are not used here; the scripts that need them
# read them from the same directory.
delta_mat   <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_delta_mat.rds")


#################################
# Run FAST_omics_WAS
#################################

# prepare data
omics_will <- cbind(
  ANALYTE_NAME = metanno$metabolon_chemical_name,
  omics
)
pheno_will <- pheno

# run FAST_omics_WAS
results_will <- FAST_omics_WAS(
  pheno = pheno_will,
  omics = omics_will,
  omics_type = "Metabolomics",
  additional_covariates = c("baseline_age_c38", "baseline_bmi", "bmistrat", "deidsite",
                            "pc1", "pc2", "pc3"),
  n_cores = 4
)

# Extract results — new return structure
res_will <- results_will$analysis_change$all$treatment_effects

# Extract sex-stratified results
res_will_female <- results_will$analysis_change$female$treatment_effects
res_will_male   <- results_will$analysis_change$male$treatment_effects

# Define thresholds
# lfc_thresh is not used here but is relied on by Fig_02_MWAS_volcano.R,
# SF_xx_MWAS_trajectory.R and xx_plot_lipidome.R.
fdr_thresh <- 0.05
lfc_thresh <- 0


#################################
# Run vanilla limma model
#################################

# Prepare pheno for limma
pheno_limma <- pheno %>%
  dplyr::filter(
    !is.na(baseline_age_c38),
    !is.na(baseline_bmi),
    !is.na(bmistrat),
    !is.na(deidsite),
    !is.na(FU),
    !is.na(TREATMENT_GROUP),
    !is.na(FEMALE),
    !is.na(pc1), !is.na(pc2), !is.na(pc3)   # <-- added
  ) %>%
  dplyr::mutate(
    Time = factor(FU, levels = c(0, 1, 2, 3)),
    CR = factor(TREATMENT_GROUP, levels = c(0, 1)),
    FEMALE = factor(FEMALE, levels = c(0, 1)),
    deidsite = factor(deidsite)
  )

# data matrix
data.mat <- omics[, pheno_limma$SAMPLE_ID]
stopifnot(all(colnames(data.mat) == pheno_limma$SAMPLE_ID))

# design matrix
design <- model.matrix(~ CR * Time + baseline_age_c38 + baseline_bmi + bmistrat + FEMALE + deidsite + pc1 + pc2 + pc3, data = pheno_limma)
colnames(design) <- make.names(colnames(design))

# Check dimensions
stopifnot(ncol(data.mat) == nrow(design))
stopifnot(nrow(design) == length(pheno_limma$SUBJECT_ID))

# contrast matrix <- CR vs Control at each FU
contrast.matrix <- makeContrasts(
  CR_6M  = CR1 + CR1.Time1,
  CR_12M = CR1 + CR1.Time2,
  CR_24M = CR1 + CR1.Time3,
  levels = design
)

# Repeated-measures correlation
corfit <- duplicateCorrelation(data.mat, design, block = pheno_limma$SUBJECT_ID)

# Fit limma model
fit <- lmFit(data.mat, design, block = pheno_limma$SUBJECT_ID, correlation = corfit$consensus)
fit <- eBayes(fit)

# Apply contrasts
fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# extract results
res_6M <- topTable(fit2, coef = "CR_6M", number = Inf) %>% tibble::rownames_to_column("ANALYTE_NAME") %>% mutate(FU = 1)
res_12M <- topTable(fit2, coef = "CR_12M", number = Inf) %>% tibble::rownames_to_column("ANALYTE_NAME") %>% mutate(FU = 2)
res_24M <- topTable(fit2, coef = "CR_24M", number = Inf) %>% tibble::rownames_to_column("ANALYTE_NAME") %>% mutate(FU = 3)
res_limma <- bind_rows(res_6M, res_12M, res_24M)

# Clean to match a simpler schema if you want
res_limma_simple <- res_limma %>%
  transmute(
    ANALYTE_NAME,
    FU,
    EFFECT_SIZE = logFC,
    SE = NA_real_,          # limma topTable does not directly return SE here
    P_VALUE = P.Value,
    BH_P_VALUE = adj.P.Val,
    t,
    B
  )


#################################
# Correlate FAST_omics_WAS vs Vanilla_LIMMA
#################################

# -----------------------------
# Prepare test statistics
# -----------------------------
res_will2 <- res_will %>%
  mutate(t_will = EFFECT_SIZE / SE)

res_limma2 <- res_limma %>%
  rename(t_limma = t)

res_compare <- res_limma2 %>%
  select(ANALYTE_NAME, FU, t_limma) %>%
  inner_join(
    res_will2 %>% select(ANALYTE_NAME, FU, t_will),
    by = c("ANALYTE_NAME", "FU")
  )

res_compare <- res_compare %>%
  mutate(
    FU_label = factor(FU,
                      levels = c(1,2,3),
                      labels = c("6M", "12M", "24M"))
  )

# -----------------------------
# Compute correlation per FU
# -----------------------------
cor_df <- res_compare %>%
  group_by(FU, FU_label) %>%
  summarise(
    r = cor(t_limma, t_will, use = "complete.obs", method = "spearman"),
    p = cor.test(t_limma, t_will, method = "spearman")$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0(
      "rho = ", round(r, 2),
      "\n",
      "p = ", signif(p, 2)
    )
  )


#################################
# Percent CR analyses — IV using ivreg
# Time-specific causal effects only
#################################

df_ivreg <- df_iv %>%
  dplyr::filter(FU %in% c(2, 3))  # 12M and 24M only — 6M excluded (missing pctcr in controls)

df_ivreg <- df_ivreg %>%
  dplyr::mutate(
    pctcr_scaled = pctcr / 20   # effect size now = change per 20% CR
  )

# --------------------------------
# Quick sanity check on one metabolite before full loop
# --------------------------------
met_test    <- rownames(omics)[1]
df_test     <- df_ivreg
df_test$delta_met <- as.numeric(omics[met_test, df_ivreg$SAMPLE_ID]) -
  as.numeric(omics[met_test, df_ivreg$BASELINE_SAMPLE])
# INSTRUMENTS
#
# Following Waziry/Ryan 2023, the first stage instruments on randomized
# assignment and on its interactions with the pretreatment
# characteristics that predict how much restriction participants
# actually achieved - not on assignment alone.
#
# Which characteristics those are was established empirically rather
# than copied. Fitting achieved %CR among CR participants on a saturated
# model of age x sex x baseline BMI x site returns sex, baseline BMI and
# their interaction at both follow-ups, with no aliased coefficients:
# higher baseline BMI predicts more restriction in women and less in
# men. That is the same answer their trial gave. See
# 05_export_results/SF_xx_MWAS_ivreg.R for the selection and its figure.
#
# Covariates are ours, unchanged, and enter both sides of the "|".
IV_INSTRUMENTS <- paste(
  "TREATMENT_GROUP * factor(FU)",
  "TREATMENT_GROUP:FEMALE",
  "TREATMENT_GROUP:baseline_bmi",
  "TREATMENT_GROUP:FEMALE:baseline_bmi",
  sep = " + ")

# FEMALE:baseline_bmi is exogenous and belongs on BOTH sides of the "|".
# Without it, R spans the three-way interaction across both treatment
# levels and TREATMENT_GROUP0:FEMALE1:baseline_bmi lands in the excluded
# set - the sex-by-BMI interaction among CONTROL participants, which is
# not randomized and cannot be an instrument. Adding the main
# interaction as a covariate absorbs it and leaves the five treatment
# interactions that were intended.
IV_COVARS <- paste("baseline_age_c38", "baseline_bmi * FEMALE", "bmistrat",
                   "deidsite", "pc1", "pc2", "pc3", sep = " + ")

iv_formula <- stats::as.formula(paste0(
  "delta_met ~ pctcr_scaled * factor(FU) + ", IV_COVARS,
  " | ", IV_INSTRUMENTS, " + ", IV_COVARS))

fit_test <- AER::ivreg(iv_formula, data = df_test)

message("Coefficient names: ", paste(rownames(summary(fit_test)$coefficients), collapse = ", "))
# confirm pctcr_scaled and pctcr_scaled:factor(FU)3 appear before running full loop

# The excluded instruments, named rather than counted by hand - the
# number goes into the Methods and must match the model that ran.
fs_full <- stats::lm(stats::as.formula(paste0(
  "pctcr ~ ", IV_INSTRUMENTS, " + ", IV_COVARS)), data = df_ivreg)
fs_null <- stats::lm(stats::as.formula(paste0(
  "pctcr ~ factor(FU) + ", IV_COVARS)), data = df_ivreg)
# Compare terms, not strings - R names an interaction by the order its
# variables appear in the formula, so the same term can carry two names.
norm_term <- function(x) vapply(strsplit(x, ":"),
                                function(p) paste(sort(p), collapse = ":"),
                                character(1))
excluded_terms <- names(stats::coef(fs_full))[
  !norm_term(names(stats::coef(fs_full))) %in%
    norm_term(names(stats::coef(fs_null)))]
fs_test <- stats::anova(fs_null, fs_full)

message("\nExcluded instruments (", length(excluded_terms), "):")
for (tm in excluded_terms) message("  ", tm)
message("First-stage F = ", round(fs_test$F[2], 1),
        " on ", fs_test$Df[2], " and ", fs_test$Res.Df[2], " df")

# --------------------------------
# Full loop
# --------------------------------
met_names       <- rownames(omics)
results_ivreg   <- list()

for (i in seq_along(met_names)) {
  tryCatch({

    met <- met_names[i]

    fu_vals       <- as.numeric(omics[met, df_ivreg$SAMPLE_ID])
    baseline_vals <- as.numeric(omics[met, df_ivreg$BASELINE_SAMPLE])
    delta_met     <- fu_vals - baseline_vals

    if (sd(delta_met, na.rm = TRUE) < 1e-8) next

    df <- df_ivreg
    df$delta_met <- delta_met
    df <- df %>% dplyr::filter(!is.na(delta_met), !is.na(pctcr_scaled))

    if (nrow(df) < 30) next

    fit_iv <- AER::ivreg(iv_formula, data = df)

    coefs <- summary(fit_iv)$coefficients

    if (!"pctcr_scaled" %in% rownames(coefs)) next

    # --- 12M ---
    est_12M <- coefs["pctcr_scaled", "Estimate"]
    se_12M  <- coefs["pctcr_scaled", "Std. Error"]
    p_12M   <- coefs["pctcr_scaled", "Pr(>|t|)"]

    # --- 24M ---
    if (!"pctcr_scaled:factor(FU)3" %in% rownames(coefs)) next

    est_24M <- est_12M + coefs["pctcr_scaled:factor(FU)3", "Estimate"]

    vcov_mat <- vcov(fit_iv)
    if (!all(c("pctcr_scaled", "pctcr_scaled:factor(FU)3") %in% rownames(vcov_mat))) next

    se_24M <- sqrt(
      vcov_mat["pctcr_scaled", "pctcr_scaled"] +
        vcov_mat["pctcr_scaled:factor(FU)3", "pctcr_scaled:factor(FU)3"] +
        2 * vcov_mat["pctcr_scaled", "pctcr_scaled:factor(FU)3"]
    )

    t_24M  <- est_24M / se_24M
    df_res <- fit_iv$df.residual
    p_24M  <- 2 * pt(abs(t_24M), df = df_res, lower.tail = FALSE)

    results_ivreg[[met]] <- data.frame(
      ANALYTE_NAME = met,
      FU_label     = c("12M", "24M"),
      estimate     = c(est_12M, est_24M),
      SE           = c(se_12M, se_24M),
      P_VALUE      = c(p_12M, p_24M),
      stringsAsFactors = FALSE
    )

  }, error = function(e) {
    message("Skipping: ", met, " | ", e$message)
  })
}

res_ivreg <- dplyr::bind_rows(results_ivreg)

# sanity check before proceeding
message("Rows returned: ", nrow(res_ivreg))
message("FU_label values: ", paste(unique(res_ivreg$FU_label), collapse = ", "))

# --------------------------------
# BH correction within each timepoint
# --------------------------------
res_ivreg <- res_ivreg %>%
  dplyr::group_by(FU_label) %>%
  dplyr::mutate(
    BH_P_VALUE  = p.adjust(P_VALUE, method = "BH"),
    neglog10FDR = -log10(BH_P_VALUE),
    Direction   = dplyr::case_when(
      BH_P_VALUE < fdr_thresh & estimate > 0 ~ "Increase with %CR",
      BH_P_VALUE < fdr_thresh & estimate < 0 ~ "Decrease with %CR",
      TRUE ~ "NS"
    ),
    Direction = factor(
      Direction,
      levels = c("Increase with %CR", "Decrease with %CR", "NS")
    )
  ) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    FU_label = factor(FU_label, levels = c("12M", "24M"))
  )

# compare ivreg vs FAST_omics_WAS t-statistics at 12M and 24M
# SF_07_MWAS_ivreg.R reports the counts, the first stage and the
# IV-vs-ITT comparison from this object.
ivreg_vs_itt <- res_ivreg %>%
  dplyr::mutate(
    ivreg_t = estimate / SE,
    FU_num  = dplyr::if_else(FU_label == "12M", 2L, 3L)
  ) %>%
  dplyr::inner_join(
    res_will %>%
      dplyr::mutate(itt_t = EFFECT_SIZE / SE) %>%
      dplyr::select(ANALYTE_NAME, FU, itt_t,
                    itt_effect = EFFECT_SIZE,
                    itt_fdr = BH_P_VALUE),
    by = c("ANALYTE_NAME", "FU_num" = "FU")
  )


################################################
# Build trajectory classification
################################################

# all timepoints — wide format
res_6m  <- res_will %>%
  dplyr::filter(FU == 1) %>%
  dplyr::select(ANALYTE_NAME,
                effect_6m = EFFECT_SIZE,
                fdr_6m    = BH_P_VALUE)

res_12m <- res_will %>%
  dplyr::filter(FU == 2) %>%
  dplyr::select(ANALYTE_NAME,
                effect_12m = EFFECT_SIZE,
                fdr_12m    = BH_P_VALUE)

res_24m <- res_will %>%
  dplyr::filter(FU == 3) %>%
  dplyr::select(ANALYTE_NAME,
                effect_24m = EFFECT_SIZE,
                fdr_24m    = BH_P_VALUE)

trajectory_df <- res_6m %>%
  dplyr::left_join(res_12m, by = "ANALYTE_NAME") %>%
  dplyr::left_join(res_24m, by = "ANALYTE_NAME") %>%
  dplyr::mutate(
    sig_6m  = fdr_6m  < 0.05,
    sig_12m = fdr_12m < 0.05,
    sig_24m = fdr_24m < 0.05,
    trajectory = dplyr::case_when(
      # Persistent: significant at 6M AND still significant at 24M, same direction
      sig_6m & sig_24m &
        sign(effect_6m) == sign(effect_24m)                            ~ "Persistent",
      # Emergent: NOT significant at 6M, significant at BOTH 12M and 24M
      !sig_6m & (sig_12m | sig_24m)                                     ~ "Emergent",
      # Attenuated: significant at 6M, not significant at 24M
      sig_6m & !sig_24m                                                ~ "Attenuated",
      TRUE                                                             ~ NA_character_
    )
  ) %>%
  dplyr::filter(!is.na(trajectory)) %>%
  dplyr::mutate(
    trajectory = factor(
      trajectory,
      levels = c("Persistent", "Emergent", "Attenuated")
    )
  ) %>%
  dplyr::arrange(trajectory, dplyr::desc(effect_6m))

message("Persistent: ", sum(trajectory_df$trajectory == "Persistent"))
message("Emergent:   ", sum(trajectory_df$trajectory == "Emergent"))
message("Attenuated: ", sum(trajectory_df$trajectory == "Attenuated"))


################################################
# CR and AL mean change per metabolite per timepoint
################################################

# --------------------------------
# Build delta_long — long format
# --------------------------------

delta_long <- delta_mat %>%
  dplyr::select(-SUBJECT_ID) %>%
  tidyr::pivot_longer(
    cols      = -c(SAMPLE_ID, FU),
    names_to  = "ANALYTE_NAME",
    values_to = "delta"
  ) %>%
  dplyr::left_join(
    pheno %>%
      dplyr::select(SAMPLE_ID, TREATMENT_GROUP, FU_label),
    by = "SAMPLE_ID"
  ) %>%
  dplyr::mutate(
    group    = dplyr::if_else(TREATMENT_GROUP == 1, "CR", "AL"),
    FU_label = factor(FU_label, levels = c("6M", "12M", "24M"))
  ) %>%
  dplyr::filter(!is.na(FU_label))

# --------------------------------
# Compute mean delta per group per metabolite per timepoint
# --------------------------------

cr_deltas <- delta_long %>%
  dplyr::filter(group == "CR") %>%
  dplyr::group_by(ANALYTE_NAME, FU_label) %>%
  dplyr::summarise(
    cr_mean_delta = mean(delta, na.rm = TRUE),
    .groups = "drop"
  )

al_deltas <- delta_long %>%
  dplyr::filter(group == "AL") %>%
  dplyr::group_by(ANALYTE_NAME, FU_label) %>%
  dplyr::summarise(
    al_mean_delta = mean(delta, na.rm = TRUE),
    .groups = "drop"
  )

group_deltas <- cr_deltas %>%
  dplyr::left_join(al_deltas, by = c("ANALYTE_NAME", "FU_label")) %>%
  dplyr::mutate(
    FU = dplyr::case_when(
      FU_label == "6M"  ~ 1L,
      FU_label == "12M" ~ 2L,
      FU_label == "24M" ~ 3L
    ),
    cr_direction = dplyr::case_when(
      cr_mean_delta > 0 ~ "increases in CR",
      cr_mean_delta < 0 ~ "decreases in CR",
      TRUE              ~ "no change in CR"
    ),
    effect_driver = dplyr::case_when(
      cr_mean_delta > 0 & al_mean_delta < 0  ~ "CR up, AL down",
      cr_mean_delta > 0 & al_mean_delta >= 0 ~ "CR up more than AL",
      cr_mean_delta < 0 & al_mean_delta > 0  ~ "CR down, AL up",
      cr_mean_delta < 0 & al_mean_delta <= 0 ~ "CR down more than AL",
      TRUE                                    ~ "other"
    )
  )

# --------------------------------
# Annotate res_will with CR/AL direction info
# --------------------------------

res_will_annotated <- res_will %>%
  dplyr::mutate(
    FU_label = dplyr::case_when(
      FU == 1 ~ "6M",
      FU == 2 ~ "12M",
      FU == 3 ~ "24M"
    )
  ) %>%
  dplyr::left_join(
    group_deltas %>%
      dplyr::select(
        ANALYTE_NAME, FU_label,
        cr_mean_delta, al_mean_delta,
        cr_direction, effect_driver
      ),
    by = c("ANALYTE_NAME", "FU_label")
  )


################################################
# Export objects for ST2 generation
################################################

metanno_calerie <- metanno

st2_export <- list(
  res_will           = res_will,
  res_will_female    = res_will_female,
  res_will_male      = res_will_male,
  res_limma_simple   = res_limma_simple,
  res_compare        = res_compare,
  cor_df             = cor_df,
  metanno_calerie    = metanno_calerie,
  res_ivreg          = res_ivreg,
  ivreg_vs_itt       = ivreg_vs_itt,
  trajectory_df      = trajectory_df,
  res_will_annotated = res_will_annotated
)
saveRDS(st2_export, "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds")



#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
