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
# Load objects
################################################

# Load CALERIE Metabolome
omics <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_metabolome.rds")
pheno <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_sampleanno.rds")

# Load ST2_export
st2_export <- readRDS(
  "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds"
)
list2env(st2_export, envir = .GlobalEnv)

# Load CALERIE delta-metabolome
delta_mat   <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_delta_mat.rds")
delta_pheno <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_delta_pheno.rds")
delta_only  <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_delta_only.rds")


################################################
# PERMANOVA variance decomposition
################################################

# --------------------------------
# PERMANOVA 3: delta values — timepoint-specific
# --------------------------------

run_perm_timepoint <- function(fu_num, fu_label, seed = 42) {
  set.seed(seed)
  pheno_t <- delta_pheno %>% dplyr::filter(FU == fu_num)
  omics_t <- delta_only[pheno_t$SAMPLE_ID, ]
  stopifnot(all(rownames(omics_t) == pheno_t$SAMPLE_ID))
  message("Running PERMANOVA for ", fu_label, " — n = ", nrow(pheno_t))
  res <- vegan::adonis2(
    omics_t ~ TREATMENT_GROUP +
      baseline_age_c38 + baseline_bmi + bmistrat + FEMALE +
      deidsite + pc1 + pc2 + pc3,
    data         = pheno_t,
    method       = "euclidean",
    permutations = 999,
    by           = "term"
  )
  # print(res)
  # res
}

perm_delta_6m  <- run_perm_timepoint(1, "6M")
perm_delta_12m <- run_perm_timepoint(2, "12M")
perm_delta_24m <- run_perm_timepoint(3, "24M")

# --------------------------------
# PERMANOVA 4: Exclusion test
# Tests whether CR signal is concentrated (6M)
# or collectively distributed (12M, 24M)
# --------------------------------

# helper
run_perm <- function(delta_mat, pheno_df, seed = 42) {
  set.seed(seed)
  vegan::adonis2(
    delta_mat ~ TREATMENT_GROUP +
      baseline_age_c38 + baseline_bmi + bmistrat + FEMALE +
      deidsite + pc1 + pc2 + pc3,
    data         = pheno_df,
    method       = "euclidean",
    permutations = 999,
    by           = "term"
  )
}

# timepoint subsets
pheno_6m  <- delta_pheno %>% dplyr::filter(FU == 1)
pheno_12m <- delta_pheno %>% dplyr::filter(FU == 2)
pheno_24m <- delta_pheno %>% dplyr::filter(FU == 3)

delta_6m  <- delta_only[pheno_6m$SAMPLE_ID, ]
delta_12m <- delta_only[pheno_12m$SAMPLE_ID, ]
delta_24m <- delta_only[pheno_24m$SAMPLE_ID, ]

# ---- Original exclusion: remove all sig metabolites ----
sig_6m  <- res_will %>%
  dplyr::filter(FU == 1, BH_P_VALUE < 0.05) %>%
  dplyr::pull(ANALYTE_NAME)
sig_12m <- res_will %>%
  dplyr::filter(FU == 2, BH_P_VALUE < 0.05) %>%
  dplyr::pull(ANALYTE_NAME)
sig_24m <- res_will %>%
  dplyr::filter(FU == 3, BH_P_VALUE < 0.05) %>%
  dplyr::pull(ANALYTE_NAME)

message("Sig metabolites — 6M: ", length(sig_6m),
        " | 12M: ", length(sig_12m),
        " | 24M: ", length(sig_24m))

perm_6m_full  <- run_perm(delta_6m,  pheno_6m)
perm_12m_full <- run_perm(delta_12m, pheno_12m)
perm_24m_full <- run_perm(delta_24m, pheno_24m)

perm_6m_excl  <- run_perm(
  delta_6m[,  !colnames(delta_6m)  %in% sig_6m],  pheno_6m)
perm_12m_excl <- run_perm(
  delta_12m[, !colnames(delta_12m) %in% sig_12m], pheno_12m)
perm_24m_excl <- run_perm(
  delta_24m[, !colnames(delta_24m) %in% sig_24m], pheno_24m)

# ---- Matched exclusion: remove top 24 per timepoint ----
top24_6m  <- res_will %>%
  dplyr::filter(FU == 1) %>%
  dplyr::arrange(BH_P_VALUE) %>%
  dplyr::slice_head(n = 24) %>%
  dplyr::pull(ANALYTE_NAME)
top24_12m <- res_will %>%
  dplyr::filter(FU == 2) %>%
  dplyr::arrange(BH_P_VALUE) %>%
  dplyr::slice_head(n = 24) %>%
  dplyr::pull(ANALYTE_NAME)
top24_24m <- res_will %>%
  dplyr::filter(FU == 3) %>%
  dplyr::arrange(BH_P_VALUE) %>%
  dplyr::slice_head(n = 24) %>%
  dplyr::pull(ANALYTE_NAME)

perm_6m_matched  <- run_perm(
  delta_6m[,  !colnames(delta_6m)  %in% top24_6m],  pheno_6m)
perm_12m_matched <- run_perm(
  delta_12m[, !colnames(delta_12m) %in% top24_12m], pheno_12m)
perm_24m_matched <- run_perm(
  delta_24m[, !colnames(delta_24m) %in% top24_24m], pheno_24m)

# ---- Build summary table ----
extract_cr <- function(perm_res) {
  c(
    r2 = perm_res["TREATMENT_GROUP", "R2"] * 100,
    p  = perm_res["TREATMENT_GROUP", "Pr(>F)"]
  )
}

exclusion_results <- tibble::tibble(
  timepoint   = rep(c("6M", "12M", "24M"), each = 3),
  condition   = rep(
    c("Full", "Original exclusion", "Matched exclusion (top 24)"), 3
  ),
  n_removed   = c(
    0, length(sig_6m),  24,
    0, length(sig_12m), 24,
    0, length(sig_24m), 24
  ),
  n_remaining = c(
    ncol(delta_6m),  ncol(delta_6m)  - length(sig_6m),  ncol(delta_6m)  - 24,
    ncol(delta_12m), ncol(delta_12m) - length(sig_12m), ncol(delta_12m) - 24,
    ncol(delta_24m), ncol(delta_24m) - length(sig_24m), ncol(delta_24m) - 24
  ),
  r2_pct = c(
    extract_cr(perm_6m_full)["r2"],
    extract_cr(perm_6m_excl)["r2"],
    extract_cr(perm_6m_matched)["r2"],
    extract_cr(perm_12m_full)["r2"],
    extract_cr(perm_12m_excl)["r2"],
    extract_cr(perm_12m_matched)["r2"],
    extract_cr(perm_24m_full)["r2"],
    extract_cr(perm_24m_excl)["r2"],
    extract_cr(perm_24m_matched)["r2"]
  ),
  p_val = c(
    extract_cr(perm_6m_full)["p"],
    extract_cr(perm_6m_excl)["p"],
    extract_cr(perm_6m_matched)["p"],
    extract_cr(perm_12m_full)["p"],
    extract_cr(perm_12m_excl)["p"],
    extract_cr(perm_12m_matched)["p"],
    extract_cr(perm_24m_full)["p"],
    extract_cr(perm_24m_excl)["p"],
    extract_cr(perm_24m_matched)["p"]
  )
) %>%
  dplyr::mutate(
    pct_retained = dplyr::case_when(
      condition == "Original exclusion" ~
        r2_pct / dplyr::lag(r2_pct, 1) * 100,
      condition == "Matched exclusion (top 24)" ~
        r2_pct / r2_pct[condition == "Full" &
                          timepoint == timepoint] * 100,
      TRUE ~ NA_real_
    ),
    sig_label = dplyr::case_when(
      p_val < 0.001 ~ "***",
      p_val < 0.01  ~ "**",
      p_val < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )


################################################
# Export all PERMANOVA results
################################################

permanova_export <- list(
  # perm_raw             = perm_raw,
  # perm_delta           = perm_delta,
  perm_delta_6m        = perm_delta_6m,
  perm_delta_12m       = perm_delta_12m,
  perm_delta_24m       = perm_delta_24m,
  # perm_compare_table   = perm_compare_table,
  # perm_timepoint_table = perm_timepoint_table,
  # perm_6m_full         = perm_6m_full,
  # perm_6m_excl         = perm_6m_excl,
  # perm_6m_matched      = perm_6m_matched,
  # perm_12m_full        = perm_12m_full,
  # perm_12m_excl        = perm_12m_excl,
  # perm_12m_matched     = perm_12m_matched,
  # perm_24m_full        = perm_24m_full,
  # perm_24m_excl        = perm_24m_excl,
  # perm_24m_matched     = perm_24m_matched,
  exclusion_results    = exclusion_results
)

saveRDS(
  permanova_export,
  "../Output/Data/00_CALERIE_QC/CALERIE_permanova_results.rds"
)

################################################
# PERMANOVA by Timepoint
################################################

# --------------------------------
# Build combined timepoint df
# --------------------------------

tidy_perm_simple <- function(perm_res, fu_label) {
  as.data.frame(perm_res) %>%
    tibble::rownames_to_column("term") %>%
    dplyr::filter(!term %in% c("Residual", "Total")) %>%
    dplyr::mutate(
      fu_label   = fu_label,
      term_label = dplyr::case_when(
        term == "TREATMENT_GROUP"  ~ "CR arm",
        term == "baseline_age_c38" ~ "Baseline age",
        term == "baseline_bmi"     ~ "Baseline BMI",
        term == "bmistrat"         ~ "Baseline BMI stratum",
        term == "FEMALE"           ~ "Sex",
        term == "deidsite"         ~ "Study site",
        term == "pc1"              ~ "Ancestry PC1",
        term == "pc2"              ~ "Ancestry PC2",
        term == "pc3"              ~ "Ancestry PC3",
        TRUE ~ term
      ),
      r2_pct    = R2 * 100,
      sig_label = dplyr::case_when(
        `Pr(>F)` < 0.001 ~ "***",
        `Pr(>F)` < 0.01  ~ "**",
        `Pr(>F)` < 0.05  ~ "*",
        TRUE             ~ "ns"
      ),
      term_type = dplyr::case_when(
        term == "TREATMENT_GROUP" ~ "CR arm",
        TRUE                      ~ "Covariate"
      )
    )
}

perm_timepoint_df <- dplyr::bind_rows(
  tidy_perm_simple(permanova_export$perm_delta_6m,  "6M"),
  tidy_perm_simple(permanova_export$perm_delta_12m, "12M"),
  tidy_perm_simple(permanova_export$perm_delta_24m, "24M")
) %>%
  dplyr::filter(term != "deidsite") %>%   # <-- add this line
  dplyr::mutate(
    fu_label = factor(fu_label, levels = c("6M", "12M", "24M"))
  )

# fix term_label order — use 6M ordering
term_order <- perm_timepoint_df %>%
  dplyr::filter(fu_label == "6M") %>%
  dplyr::arrange(r2_pct) %>%
  dplyr::pull(term_label)

perm_timepoint_df <- perm_timepoint_df %>%
  dplyr::mutate(
    term_label = factor(term_label, levels = term_order)
  )

# --------------------------------
# Plot
# --------------------------------

type_cols <- c(
  "CR arm"    = "#2166AC",
  "Covariate" = "grey55"
)

p_perm_timepoint <- ggplot2::ggplot(
  perm_timepoint_df,
  ggplot2::aes(x = r2_pct, y = term_label, fill = term_type)
) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = paste0(round(r2_pct, 2), "% ", sig_label)
    ),
    hjust = -0.1, size = 3.0, color = "grey20"
  ) +
  ggplot2::facet_wrap(~ fu_label, nrow = 1) +
  ggplot2::scale_fill_manual(values = type_cols, name = NULL) +
  ggplot2::scale_x_continuous(
    expand = ggplot2::expansion(mult = c(0, 0.35))
  ) +
  ggplot2::labs(
    x = "Variance explained (R², %)",
    y = NULL
  ) +
  ggplot2::theme_bw(base_size = 11) +
  ggplot2::theme(
    strip.text         = ggplot2::element_text(size = 10, face = "bold"),
    strip.background   = ggplot2::element_rect(fill = "grey95", color = NA),
    axis.text.y        = ggplot2::element_text(size = 9),
    axis.text.x        = ggplot2::element_text(size = 8),
    axis.title.x       = ggplot2::element_text(size = 9, face = "bold"),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.major.y = ggplot2::element_blank(),
    panel.grid.minor   = ggplot2::element_blank(),
    legend.position    = "bottom",
    legend.text        = ggplot2::element_text(size = 9),
    panel.spacing.x    = ggplot2::unit(0.8, "lines")
  )

# --------------------------------
# Save
# --------------------------------

# # PDF
# ggplot2::ggsave(
#   "../Output/Manuscript/03_supplementary/SF_2_PERMANOVA_timepoint.pdf",
#   p_perm_timepoint,
#   width  = 8,
#   height = 4,
#   dpi    = 300
# )

# PNG
ggplot2::ggsave(
  "../Output/Manuscript/03_supplementary/SF_2_permanova.png",
  p_perm_timepoint,
  width  = 8,
  height = 4,
  dpi    = 300
)

################################################
# PERMANOVA by Exclusion (Only CR)
################################################

# --------------------------------
# Build unified plot df — three bars per timepoint
# --------------------------------

plot_df <- permanova_export$exclusion_results %>%
  dplyr::mutate(
    timepoint = factor(timepoint, levels = c("6M", "12M", "24M")),
    condition = dplyr::case_when(
      condition == "Full" ~ "Full metabolome",
      condition == "Original exclusion" ~ "Rm. all\nsig. hits",
      condition == "Matched exclusion (top 24)" ~ "Rm. top 24\nhits"
    ),
    condition = factor(condition, levels = c(
      "Full metabolome",
      "Rm. all\nsig. hits",
      "Rm. top 24\nhits"
    )),
    # compute pct_retained relative to full
    full_r2 = dplyr::case_when(
      timepoint == "6M"  ~ permanova_export$exclusion_results %>%
        dplyr::filter(timepoint == "6M",  condition == "Full") %>%
        dplyr::pull(r2_pct),
      timepoint == "12M" ~ permanova_export$exclusion_results %>%
        dplyr::filter(timepoint == "12M", condition == "Full") %>%
        dplyr::pull(r2_pct),
      timepoint == "24M" ~ permanova_export$exclusion_results %>%
        dplyr::filter(timepoint == "24M", condition == "Full") %>%
        dplyr::pull(r2_pct)
    ),
    pct_retained = dplyr::if_else(
      condition == "Full metabolome",
      NA_real_,
      round(r2_pct / full_r2 * 100, 0)
    ),
    bar_label = dplyr::case_when(
      condition == "Full metabolome" ~ paste0(
        round(r2_pct, 2), "%\n", sig_label
      ),
      TRUE ~ paste0(
        round(r2_pct, 2), "%\n", sig_label, "\n",
        "(", pct_retained, "% retained)"
      )
    )
  )

# --------------------------------
# Plot
# --------------------------------

p_excl <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x    = condition,
    y    = r2_pct,
    fill = condition
  )
) +
  ggplot2::geom_col(width = 0.65) +
  ggplot2::geom_text(
    ggplot2::aes(label = bar_label),
    vjust      = -0.2,
    size       = 3.5,
    color      = "grey20",
    lineheight = 0.85
  ) +
  ggplot2::facet_wrap(
    ~ timepoint,
    nrow = 1
  ) +
  ggplot2::scale_fill_manual(
    values = c(
      "Full metabolome"          = "#2166AC",
      "Rm. all\nsig. hits"  = "#6BAED6",
      "Rm. top 24\nhits"    = "#C6DBEF"
    ),
    name = NULL
  ) +
  ggplot2::scale_x_discrete(
    labels = c(
      "Full metabolome"            = "Full\nmetabolome",
      "Rm. all\nsig. hits"    = "Rm. all\nsig. hits",
      "Rm. top 24\nhits"      = "Rm. top 24\nhits"
    )
  ) +
  ggplot2::scale_y_continuous(
    limits = c(0, 1.6),
    breaks = seq(0, 1.4, by = 0.2),
    labels = function(x) paste0(x, "%"),
    expand = ggplot2::expansion(mult = c(0, 0.05))
  ) +
  ggplot2::labs(
    x     = NULL,
    y     = "CR-explained variance (R², %)",
    title = NULL
  ) +
  ggplot2::theme_bw(base_size = 13) +
  ggplot2::theme(
    plot.title         = ggplot2::element_text(size = 10, face = "bold"),
    strip.text         = ggplot2::element_text(size = 12, face = "bold"),
    strip.background   = ggplot2::element_rect(fill = "grey95", color = NA),
    axis.text.x        = ggplot2::element_text(size = 10),
    axis.text.y        = ggplot2::element_text(size = 9),
    axis.title.y       = ggplot2::element_text(size = 12, face = "bold"),
    panel.grid.major.x = ggplot2::element_blank(),
    panel.grid.minor   = ggplot2::element_blank(),
    legend.position    = "none"
  )

# #PDF
# ggplot2::ggsave(
#   "../Output/Manuscript/03_supplementary/SF_PERMANOVA_exhaust.pdf",
#   p_excl,
#   width  = 10,
#   height = 4,
#   dpi    = 300
# )
# 
# #PNG
# ggplot2::ggsave(
#   "../Output/Manuscript/03_supplementary/SF_PERMANOVA_exhaust.png",
#   p_excl,
#   width  = 10,
#   height = 4,
#   dpi    = 300
# )

# Source Data Extended Data Fig 1 — all timepoints
perm_all <- dplyr::bind_rows(
  as.data.frame(permanova_export$perm_delta_6m)  %>% tibble::rownames_to_column("term") %>% dplyr::mutate(timepoint = "6M"),
  as.data.frame(permanova_export$perm_delta_12m) %>% tibble::rownames_to_column("term") %>% dplyr::mutate(timepoint = "12M"),
  as.data.frame(permanova_export$perm_delta_24m) %>% tibble::rownames_to_column("term") %>% dplyr::mutate(timepoint = "24M")
)
write.csv(perm_all, "../Output/Manuscript/03_supplementary/SourceData_SF_2_permanova.csv", row.names = FALSE)

# Source Data Extended Data Fig 2
# write.csv(permanova_export$exclusion_results, "../Output/Manuscript/03_supplementary/SourceData_ED_Fig3_PERMANOVA_exclusion.csv", row.names = FALSE)


####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)