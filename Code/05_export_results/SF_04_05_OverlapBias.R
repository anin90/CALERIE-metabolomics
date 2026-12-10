####################################
# SF_04_05_OverlapBias.R
#
# Does the set of metabolites shared between CALERIE and each external
# association profile differ from the metabolites that are NOT shared?
#
# Each MCA facet is computed on a different overlap, so three things need
# checking before the facets can be compared with each other:
#
#   TEST 1 - Is the overlap a biased slice of the CALERIE metabolome?
#            Wilcoxon rank-sum of CALERIE t (and |t|) inside vs outside
#            the overlap, per profile x timepoint.
#
#   TEST 2 - Is the overlap compositionally different?
#            Fisher test on super-pathway membership, overlap vs non-overlap.
#
#   TEST 3 - Does the MCA result survive a fixed metabolite set?
#            Re-run every Spearman correlation on the metabolites shared by
#            ALL included profiles, so every facet uses identical metabolites.
#
#   TEST 4 - Is rho related to overlap size?
#
#   TEST 5 - Are the small external panels pre-filtered for significance in
#            their own study? If so, their correlations are stronger for an
#            honest reason rather than a biased one.
#
# SECTION 0 verifies that the overlap and orientation reconstructed here
# reproduce the published rho values. If they do not, the script stops.
#
# OUTPUTS
#
# Manuscript (../Output/Manuscript/03_supplementary/):
#   SF_4_met_overlap.png            Supplementary Fig. 5
#   SF_5_abs_tstat_diff.png         Supplementary Fig. 5, panels a and b
#   SourceData_SF_4_met_overlap.csv
#   SourceData_SF_5_abs_tstat_diff.csv
#
# Review copy (../Output/Manuscript/03_supplementary/00_tbd/):
#   SF_5_overlap_bias.pdf           every page, including the signed t,
#                                   the common core and the sweep over k
#   SourceData_SF_5_*.csv           one file per test
#
# Only the two cited figures become PNGs. The core-set and k material stays
# in the PDF - it is sensitivity work, not manuscript content.
#
# Supplementary Fig. 5 is two panels but two tests, not one three-group
# test: panel a compares CALERIE CR t-statistics, panel b compares each
# external profile's own t-statistics. "Shared" is a different set of
# numbers in each, so the families are BH-adjusted separately (45 and 15).
#
# Colour vocabulary, used in every figure here:
#   teal        = measured on both sides
#   gold brown  = measured only in CALERIE
#   dark brown  = measured only in the external profile
####################################

start_time <- proc.time()


# ============================================================
# SETUP
# ============================================================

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

ext_dir  <- "../Output/Data/02_external_signatures"
# manuscript figures and their source data
supp_dir <- "../Output/Manuscript/03_supplementary"
# the full review PDF and the per-test source data
out_fig  <- "../Output/Manuscript/03_supplementary/00_tbd"
out_src  <- "../Output/Manuscript/03_supplementary/00_tbd"
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_fig,  recursive = TRUE, showWarnings = FALSE)


# ============================================================
# SECTION 1 - LOAD
# ============================================================

# ---- 1.1 CALERIE side --------------------------------------
cal <- readRDS("../Output/Data/01_CALERIE_primary/CALERIE_FASTomicsWAS_refmet_tstats.rds") %>%
  tibble::as_tibble() %>%
  dplyr::filter(!is.na(refmet_standardized_name), !is.na(calerie_t)) %>%
  dplyr::select(
    refmet_standardized_name,
    calerie_fu_label,
    calerie_t,
    metabolon_super_pathway
  )

message("CALERIE: ", dplyr::n_distinct(cal$refmet_standardized_name),
        " metabolites x ", dplyr::n_distinct(cal$calerie_fu_label), " timepoints")

# ---- 1.2 External side -------------------------------------
# Each profile is one file, except Li 2026 Trait which holds several
# contrasts in one file and is split by external_contrast.

profile_files <- c(
  "Age (Darst)"                   = "Darst2019_age_signature_refmet_1per.rds",
  "Age (Bunning)"                 = "Bunning2019_adult_age_signature_refmet_1per.rds",
  "Age (Sebastiani)"              = "Sebastiani2024_LLFS_age_signature_refmet_1per.rds",
  "Survival (Wang)"               = "Wang2023_longevity_signature_refmet_1per.rds",
  "BMI (Tessier)"                 = "Tessier2024_bmi_signature_refmet_1per.rds",
  "T2D (Li)"                      = "Li2026_T2D_signature_refmet_1per.rds",
  "T2D (Morze)"                   = "Morze2022_T2D_signature_refmet_1per.rds",
  "GFR (Ghosh)"                   = "Ghosh2024_gfr_kidney_signature_refmet_1per.rds",
  "GFR (Sekula)"                  = "Sekula2015_GFR_signature_refmet_1per.rds",
  "Sedentary lifestyle (Tessier)" = "Tessier2024_activity_signature_refmet_1per.rds",
  "Smoking (Tessier)"             = "Tessier2024_smoking_signature_refmet_1per.rds"
)

# Li 2026 Trait file: one file, several traits, split on li_trait.
li_trait_raw <- readRDS(file.path(ext_dir, "Li2026_Trait_signature_refmet_1per.rds")) %>%
  tibble::as_tibble()

li_trait_map <- c(
  "Age (Li)"                 = "age",
  "BMI (Li)"                 = "bmi",
  "Sedentary lifestyle (Li)" = "sedentary_lifestyle",
  "Smoking (Li)"             = "current_smoking"
)

missing_traits <- setdiff(li_trait_map, unique(li_trait_raw$li_trait))
if (length(missing_traits) > 0) {
  cat("\n--- li_trait values present ---\n")
  print(dplyr::count(li_trait_raw, li_trait))
  stop("li_trait values not found: ", paste(missing_traits, collapse = ", "))
}

# ---- 1.3 Assemble one long external table ------------------
# Mirrors the filtering in 04_external_compare/01_CalerieMWAS_vs_ExternalMWAS.R:
# a plain inner join on refmet_standardized_name, with Bunning additionally
# dropping blank names and missing statistics.
read_profile <- function(label, file) {
  readRDS(file.path(ext_dir, file)) %>%
    tibble::as_tibble() %>%
    dplyr::filter(
      !is.na(refmet_standardized_name),
      refmet_standardized_name != "-",
      refmet_standardized_name != "",
      !is.na(external_t)
    ) %>%
    dplyr::mutate(
      external_fdr05 = if ("external_fdr05" %in% names(.)) external_fdr05 else NA
    ) %>%
    dplyr::transmute(
      study_label = label,
      refmet_standardized_name,
      external_t,
      external_fdr05
    )
}

ext_single <- purrr::imap_dfr(profile_files, ~ read_profile(.y, .x))

ext_li <- purrr::imap_dfr(li_trait_map, function(trait, label) {
  li_trait_raw %>%
    dplyr::filter(li_trait == trait) %>%
    dplyr::mutate(
      external_fdr05 = if ("external_fdr05" %in% names(.)) external_fdr05 else NA
    ) %>%
    dplyr::transmute(study_label = label, refmet_standardized_name,
                     external_t, external_fdr05)
})

ext_all <- dplyr::bind_rows(ext_single, ext_li) %>%
  dplyr::filter(!is.na(refmet_standardized_name), !is.na(external_t)) %>%
  dplyr::distinct(study_label, refmet_standardized_name, .keep_all = TRUE)

included_profiles <- c(
  "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)", "Age (Li)",
  "Survival (Wang)",
  "BMI (Li)", "BMI (Tessier)",
  "T2D (Li)", "T2D (Morze)",
  "GFR (Ghosh)", "GFR (Sekula)",
  "Sedentary lifestyle (Li)", "Sedentary lifestyle (Tessier)",
  "Smoking (Li)", "Smoking (Tessier)"
)

missing <- setdiff(included_profiles, unique(ext_all$study_label))
if (length(missing) > 0) {
  stop("No data assembled for: ", paste(missing, collapse = ", "))
}

ext_all <- ext_all %>% dplyr::filter(study_label %in% included_profiles)

message("External: ", dplyr::n_distinct(ext_all$study_label), " profiles, ",
        nrow(ext_all), " profile x metabolite rows")


# ============================================================
# SECTION 2 - OVERLAP FLAGS
# ============================================================

overlap_sets <- split(ext_all$refmet_standardized_name, ext_all$study_label)

cal_flagged <- purrr::imap_dfr(overlap_sets, function(mets, label) {
  cal %>%
    dplyr::mutate(
      study_label = label,
      in_overlap  = refmet_standardized_name %in% mets
    )
}) %>%
  dplyr::mutate(
    study_label      = factor(study_label, levels = included_profiles),
    calerie_fu_label = factor(calerie_fu_label, levels = c("6M", "12M", "24M"))
  )

overlap_counts <- cal_flagged %>%
  dplyr::filter(calerie_fu_label == "6M") %>%
  dplyr::count(study_label, in_overlap) %>%
  tidyr::pivot_wider(names_from = in_overlap, values_from = n,
                     names_prefix = "n_", values_fill = 0) %>%
  dplyr::rename(n_overlap_rebuilt = n_TRUE, n_outside = n_FALSE)

print(overlap_counts)


# ============================================================
# SECTION 0 (run here) - VERIFY AGAINST PUBLISHED RHO
# ============================================================
# Recompute every Spearman correlation from these files. If the overlap
# and the sign orientation are correct, these reproduce the values in
# spearman_summary_df to within rounding.

fig3_export <- readRDS(file.path(ext_dir, "Fig3_export_objects.rds"))

study_label_map <- c(
  "Survival (Monti)"     = "Mortality (Monti)",
  "CVD mortality (Wang)" = "Mortality-CVD (Wang)",
  "Longevity (Wang)"     = "Survival (Wang)"
)

published <- fig3_export$spearman_summary_df %>%
  dplyr::mutate(
    study_label = as.character(dplyr::recode(study_label, !!!study_label_map))
  ) %>%
  dplyr::filter(study_label %in% included_profiles) %>%
  dplyr::select(study_label, fu_plot, n_overlap, spearman_rho_t)

paired <- cal %>%
  dplyr::inner_join(ext_all, by = "refmet_standardized_name",
                    relationship = "many-to-many") %>%
  dplyr::filter(study_label %in% included_profiles)

recomputed <- paired %>%
  dplyr::group_by(study_label, fu_plot = calerie_fu_label) %>%
  dplyr::summarise(
    n_overlap_chk = dplyr::n(),
    rho_chk = stats::cor(calerie_t, external_t, method = "spearman"),
    .groups = "drop"
  )

check <- published %>%
  dplyr::mutate(fu_plot = as.character(fu_plot)) %>%
  dplyr::left_join(
    recomputed %>% dplyr::mutate(fu_plot = as.character(fu_plot)),
    by = c("study_label", "fu_plot")
  ) %>%
  dplyr::mutate(
    d_n   = n_overlap_chk - n_overlap,
    d_rho = round(rho_chk - spearman_rho_t, 4)
  )

cat("\n--- reconstruction check (d_n and d_rho should be 0) ---\n")
print(as.data.frame(check), row.names = FALSE)

if (any(is.na(check$rho_chk)) ||
    max(abs(check$d_n), na.rm = TRUE) > 0 ||
    max(abs(check$d_rho), na.rm = TRUE) > 0.01) {
  stop("Reconstructed overlap or rho does not match the published values. ",
       "Fix the join or the sign orientation before interpreting anything below.")
}
message("Reconstruction check passed.")


# ============================================================
# TEST 1 - IS THE OVERLAP A BIASED SLICE OF THE METABOLOME?
# ============================================================
# Wilcoxon rank-sum, CALERIE t inside the overlap vs outside it.
# Signed t asks about direction; |t| asks whether the overlap is enriched
# for metabolites CR moved strongly, regardless of direction.

run_overlap_bias_test <- function(df) {
  purrr::map_dfr(levels(df$study_label), function(s) {
    purrr::map_dfr(levels(df$calerie_fu_label), function(fu) {
      d  <- df[df$study_label == s & df$calerie_fu_label == fu, ]
      ti <- d$calerie_t[d$in_overlap]
      to <- d$calerie_t[!d$in_overlap]
      if (length(ti) < 5 || length(to) < 5) return(NULL)
      tibble::tibble(
        study_label   = s,
        fu_plot       = fu,
        n_in          = length(ti),
        n_out         = length(to),
        median_t_in   = round(median(ti), 3),
        median_t_out  = round(median(to), 3),
        shift_t       = round(median(ti) - median(to), 3),
        median_at_in  = round(median(abs(ti)), 3),
        median_at_out = round(median(abs(to)), 3),
        shift_abs_t   = round(median(abs(ti)) - median(abs(to)), 3),
        p_signed      = stats::wilcox.test(ti, to)$p.value,
        p_abs         = stats::wilcox.test(abs(ti), abs(to))$p.value
      )
    })
  }) %>%
    dplyr::mutate(
      q_signed = stats::p.adjust(p_signed, "BH"),
      q_abs    = stats::p.adjust(p_abs,    "BH"),
      fu_plot  = factor(fu_plot, levels = c("6M", "12M", "24M"))
    )
}

bias_res <- run_overlap_bias_test(cal_flagged)

cat("\n--- TEST 1: overlap vs non-overlap, CALERIE t ---\n")
print(as.data.frame(bias_res), row.names = FALSE, digits = 3)

cat("\nSigned t differs (q < 0.05): ", sum(bias_res$q_signed < 0.05),
    " of ", nrow(bias_res), "\n", sep = "")
cat("|t| differs    (q < 0.05): ", sum(bias_res$q_abs    < 0.05),
    " of ", nrow(bias_res), "\n", sep = "")


# ============================================================
# TEST 1b - MIRROR: IS THE SHARED SET A BIASED SLICE OF THE
#                   EXTERNAL PROFILE?
# ============================================================
# Same question, other direction. If the metabolites a study reports that
# CALERIE also measures are its weaker associations, our rho is computed
# on the quiet end of their signal.

cal_mets <- unique(cal$refmet_standardized_name)

mirror_res <- ext_all %>%
  dplyr::mutate(in_calerie = refmet_standardized_name %in% cal_mets) %>%
  dplyr::group_by(study_label) %>%
  dplyr::group_modify(~ {
    ti <- .x$external_t[.x$in_calerie]
    to <- .x$external_t[!.x$in_calerie]
    if (length(ti) < 5 || length(to) < 5) return(tibble::tibble())
    tibble::tibble(
      n_in           = length(ti),
      n_out          = length(to),
      median_t_in    = round(median(ti), 3),
      median_t_out   = round(median(to), 3),
      median_at_in   = round(median(abs(ti)), 3),
      median_at_out  = round(median(abs(to)), 3),
      shift_abs_t    = round(median(abs(ti)) - median(abs(to)), 3),
      p_signed       = stats::wilcox.test(ti, to)$p.value,
      p_abs          = stats::wilcox.test(abs(ti), abs(to))$p.value
    )
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    q_signed = stats::p.adjust(p_signed, "BH"),
    q_abs    = stats::p.adjust(p_abs,    "BH")
  )

cat("\n--- TEST 1b: shared vs unique, external t ---\n")
print(as.data.frame(mirror_res), row.names = FALSE, digits = 3)
cat("\n|external t| differs (q < 0.05): ", sum(mirror_res$q_abs < 0.05),
    " of ", nrow(mirror_res), "\n", sep = "")


# ============================================================
# TEST 2 - IS THE OVERLAP COMPOSITIONALLY DIFFERENT?
# ============================================================
# Super-pathway membership, overlap vs non-overlap. Overlap does not depend
# on timepoint, so this is one test per profile.

comp_res <- purrr::map_dfr(included_profiles, function(s) {
  d <- cal_flagged %>%
    dplyr::filter(study_label == s, calerie_fu_label == "6M",
                  !is.na(metabolon_super_pathway))
  tab <- table(d$metabolon_super_pathway, d$in_overlap)
  if (ncol(tab) < 2) return(NULL)
  ft <- stats::fisher.test(tab, simulate.p.value = TRUE, B = 1e4)
  prop_in  <- prop.table(tab[, "TRUE"])
  prop_out <- prop.table(tab[, "FALSE"])
  biggest  <- names(which.max(abs(prop_in - prop_out)))
  tibble::tibble(
    study_label     = s,
    p_composition   = ft$p.value,
    largest_gap     = biggest,
    pct_in_overlap  = round(100 * prop_in[biggest],  1),
    pct_outside     = round(100 * prop_out[biggest], 1)
  )
}) %>%
  dplyr::mutate(q_composition = stats::p.adjust(p_composition, "BH"))

cat("\n--- TEST 2: super-pathway composition ---\n")
print(as.data.frame(comp_res), row.names = FALSE, digits = 3)


# ============================================================
# TEST 3 - COMMON-CORE SENSITIVITY ANALYSIS
# ============================================================
# Restrict every profile to metabolites present in ALL included profiles,
# so every facet uses identical metabolites, and re-run the correlations.

# The strict 15-way intersection is likely to be small, because a few
# profiles report far fewer metabolites than the rest. So: report how many
# metabolites are shared by at least k profiles for every k, and use the
# strictest k that still leaves a usable set.

CORE_MIN_N <- 100   # smallest core worth correlating

cat("\n--- TEST 3: common core ---\n")

cat("\nProfile sizes (metabolites overlapping CALERIE):\n")
print(as.data.frame(
  overlap_counts %>% dplyr::arrange(n_overlap_rebuilt) %>%
    dplyr::select(study_label, n_overlap_rebuilt)
), row.names = FALSE)

met_profile_count <- ext_all %>%
  dplyr::distinct(study_label, refmet_standardized_name) %>%
  dplyr::count(refmet_standardized_name, name = "n_profiles") %>%
  dplyr::filter(refmet_standardized_name %in% unique(cal$refmet_standardized_name))

n_prof <- length(included_profiles)

core_curve <- tibble::tibble(k = n_prof:1) %>%
  dplyr::mutate(
    core_n = purrr::map_int(k, ~ sum(met_profile_count$n_profiles >= .x))
  )

cat("\nMetabolites shared by at least k profiles:\n")
print(as.data.frame(core_curve), row.names = FALSE)

usable <- core_curve %>% dplyr::filter(core_n >= CORE_MIN_N)

if (nrow(usable) == 0) {
  k_used  <- core_curve$k[which.max(core_curve$core_n)]
  core_tag <- paste0(">= ", k_used, " profiles (below target of ",
                     CORE_MIN_N, "; interpret with care)")
  warning("No k yields a core of at least ", CORE_MIN_N,
          " metabolites. Using the largest available core.")
} else {
  k_used   <- max(usable$k)
  core_tag <- paste0(">= ", k_used, " of ", n_prof, " profiles")
}

core_set <- met_profile_count %>%
  dplyr::filter(n_profiles >= k_used) %>%
  dplyr::pull(refmet_standardized_name)

cat("\nUsing core set: ", core_tag, " (", length(core_set),
    " metabolites)\n", sep = "")

# Which profiles are the binding constraint, i.e. how much of the core each
# profile actually covers. A profile well below 100% is what forces k down.
core_coverage <- ext_all %>%
  dplyr::filter(refmet_standardized_name %in% core_set) %>%
  dplyr::distinct(study_label, refmet_standardized_name) %>%
  dplyr::count(study_label, name = "n_core_covered") %>%
  dplyr::mutate(pct_of_core = round(100 * n_core_covered / length(core_set), 1)) %>%
  dplyr::arrange(pct_of_core)

cat("\nCoverage of the core set by profile:\n")
print(as.data.frame(core_coverage), row.names = FALSE)

core_res <- paired %>%
  dplyr::filter(refmet_standardized_name %in% core_set) %>%
  dplyr::group_by(study_label, fu_plot = calerie_fu_label) %>%
  dplyr::summarise(
    n_core   = dplyr::n(),
    rho_core = stats::cor(calerie_t, external_t, method = "spearman"),
    p_core   = stats::cor.test(calerie_t, external_t, method = "spearman",
                               exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  dplyr::mutate(q_core = stats::p.adjust(p_core, "BH"))

core_compare <- published %>%
  dplyr::mutate(fu_plot = as.character(fu_plot)) %>%
  dplyr::left_join(core_res %>% dplyr::mutate(fu_plot = as.character(fu_plot)),
                   by = c("study_label", "fu_plot")) %>%
  dplyr::mutate(
    fu_plot   = factor(fu_plot, levels = c("6M", "12M", "24M")),
    rho_full  = round(spearman_rho_t, 3),
    rho_core  = round(rho_core, 3),
    d_rho     = round(rho_core - spearman_rho_t, 3),
    same_sign = sign(rho_core) == sign(spearman_rho_t)
  ) %>%
  dplyr::select(study_label, fu_plot, n_overlap, n_core,
                rho_full, rho_core, d_rho, same_sign, q_core)

cat("\n--- full overlap vs common core ---\n")
print(as.data.frame(core_compare), row.names = FALSE, digits = 3)

cat("\nSign preserved in ", sum(core_compare$same_sign, na.rm = TRUE),
    " of ", sum(!is.na(core_compare$same_sign)), " comparisons\n", sep = "")
cat("Spearman correlation between full and core rho: ",
    round(stats::cor(core_compare$rho_full, core_compare$rho_core,
                     method = "spearman", use = "complete.obs"), 3), "\n", sep = "")


# ============================================================
# TEST 4 - IS RHO RELATED TO OVERLAP SIZE?
# ============================================================

n_vs_rho <- published %>%
  dplyr::mutate(abs_rho = abs(spearman_rho_t))

ct <- stats::cor.test(n_vs_rho$n_overlap, n_vs_rho$abs_rho, method = "spearman",
                      exact = FALSE)

cat("\n--- TEST 4: |rho| vs overlap size ---\n")
cat("Spearman rho = ", round(ct$estimate, 3),
    ", P = ", signif(ct$p.value, 3), "\n", sep = "")



# ============================================================
# TEST 5 - ARE THE EXTERNAL PANELS PRE-FILTERED?
# ============================================================
# Tests 1-4 ask whether the overlap is biased with respect to CALERIE.
# They cannot see a bias on the external side. If a study reports only its
# own significant hits, its panel is small AND enriched for real signal,
# which raises rho for an honest reason. Measure it directly: what fraction
# of each panel is significant in its own study?

prefilter_res <- ext_all %>%
  dplyr::filter(study_label %in% included_profiles) %>%
  dplyr::group_by(study_label) %>%
  dplyr::summarise(
    n_reported  = dplyr::n(),
    n_fdr05     = sum(external_fdr05 %in% TRUE),
    n_known     = sum(!is.na(external_fdr05)),
    pct_fdr05   = ifelse(n_known > 0, round(100 * n_fdr05 / n_known, 1), NA_real_),
    .groups = "drop"
  ) %>%
  dplyr::left_join(
    overlap_counts %>%
      dplyr::mutate(study_label = as.character(study_label)) %>%
      dplyr::select(study_label, n_overlap_rebuilt),
    by = "study_label"
  ) %>%
  dplyr::arrange(n_overlap_rebuilt)

cat("\n--- TEST 5: external significance fraction ---\n")
print(as.data.frame(prefilter_res), row.names = FALSE)

prefilter_ok <- sum(!is.na(prefilter_res$pct_fdr05)) >= 3
if (prefilter_ok) {
  ct5 <- stats::cor.test(prefilter_res$n_overlap_rebuilt,
                         prefilter_res$pct_fdr05,
                         method = "spearman", exact = FALSE)
  cat("Panel size vs % significant: rho = ", round(ct5$estimate, 3),
      ", P = ", signif(ct5$p.value, 3), "\n", sep = "")
} else {
  ct5 <- NULL
  cat("Not enough profiles carry external_fdr05 to test this.\n")
}

# ============================================================
# TEST 6 - DOES THE RESULT DEPEND ON THE CHOICE OF k?
# ============================================================
# Recompute all 45 correlations for every possible core definition,
# not just k = 8.

k_grid <- 4:n_prof

core_sensitivity <- purrr::map_dfr(k_grid, function(kk) {
  set_k <- met_profile_count$refmet_standardized_name[
    met_profile_count$n_profiles >= kk]
  paired %>%
    dplyr::filter(refmet_standardized_name %in% set_k) %>%
    dplyr::group_by(study_label, fu_plot = calerie_fu_label) %>%
    dplyr::filter(dplyr::n() >= 10) %>%
    dplyr::summarise(
      k   = kk,
      n   = dplyr::n(),
      rho = stats::cor(calerie_t, external_t, method = "spearman"),
      .groups = "drop"
    )
})

sens_vs_full <- core_sensitivity %>%
  dplyr::left_join(
    published %>% dplyr::mutate(fu_plot = as.character(fu_plot)),
    by = c("study_label", "fu_plot" = "fu_plot")
  ) %>%
  dplyr::group_by(k) %>%
  dplyr::summarise(
    n_comparisons = dplyr::n(),
    rho_vs_full   = stats::cor(rho, spearman_rho_t, method = "spearman"),
    sign_kept     = sum(sign(rho) == sign(spearman_rho_t)),
    .groups = "drop"
  )

cat("\n--- TEST 6: sensitivity to k ---\n")
print(as.data.frame(sens_vs_full), row.names = FALSE, digits = 3)


# ============================================================
# FIGURE - multipage PDF, raw data only
# ============================================================
# Page order follows the argument:
#   1  how many metabolites each profile shares with CALERIE
#   2  CALERIE t, shared vs not shared                     (TEST 1)
#   3  |CALERIE t|, shared vs not shared                   (TEST 1)
#   -  pathway composition                                 (TEST 2, not printed)
#   4  how the core set is defined                         (TEST 3, setup)
#   5  worked example of the core for one profile          (TEST 3, setup)
#   6  the correlations themselves, core highlighted       (TEST 3)
#   7  rho on the full overlap vs rho on the core          (TEST 3)
#   8  |rho| vs overlap size                               (TEST 4)
#   9  panel size vs significance in the source study      (TEST 5)

# Profile used for the worked example on page 5.
EXAMPLE_PROFILE <- "BMI (Li)"

# Panel order, matching the main MCA figure.
panel_order <- c(
  "BMI (Li)", "BMI (Tessier)",
  "GFR (Ghosh)", "GFR (Sekula)",
  "T2D (Li)", "T2D (Morze)",
  "Sedentary lifestyle (Li)", "Sedentary lifestyle (Tessier)",
  "Smoking (Li)", "Smoking (Tessier)",
  "Age (Darst)", "Age (Bunning)", "Age (Sebastiani)", "Age (Li)",
  "Survival (Wang)"
)

stopifnot(setequal(panel_order, included_profiles))
stopifnot(EXAMPLE_PROFILE %in% included_profiles)

ord <- function(x) factor(as.character(x), levels = panel_order)

plain_theme <- ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    panel.grid.major = ggplot2::element_blank(),
    panel.grid.minor = ggplot2::element_blank(),
    strip.background = ggplot2::element_rect(fill = "grey95", colour = NA),
    strip.text       = ggplot2::element_text(size = 5.5, face = "bold"),
    axis.text        = ggplot2::element_text(size = 7),
    axis.title       = ggplot2::element_text(size = 9),
    legend.position  = "bottom",
    legend.title     = ggplot2::element_blank(),
    legend.text      = ggplot2::element_text(size = 8),
    legend.key.size  = ggplot2::unit(0.35, "cm")
  )

# Teal = measured by both. Brown = measured by one side only.
# Deliberately not the MWAS up/down red and blue, which mean something else.
grp_cols <- c("Shared with external" = "#01665E",
              "Unique to CALERIE"    = "#BF812D")

mirror_cols <- c("Shared with CALERIE" = "#01665E",
                 "Unique to external"  = "#8C510A")

# Supplementary Fig. 5 needs all three categories in one legend. Same
# vocabulary: teal shared, gold brown ours only, dark brown theirs only.
three_cols <- c("Unique to CALERIE"  = "#BF812D",
                "Shared"             = "#01665E",
                "Unique to external" = "#8C510A")

set_cols <- c("In core"      = "#542788",
              "Outside core" = "grey75")

bar_cols <- c("Full overlap" = "grey55",
              "Core"         = "#542788")

fu_cols <- c("6M" = "#2D6A4F", "12M" = "#7FBF9B", "24M" = "#542788")

domain_lookup <- c(
  "BMI (Li)"                      = "Obesity risk",
  "BMI (Tessier)"                 = "Obesity risk",
  "GFR (Ghosh)"                   = "Cardiometabolic risk",
  "GFR (Sekula)"                  = "Cardiometabolic risk",
  "T2D (Li)"                      = "Cardiometabolic risk",
  "T2D (Morze)"                   = "Cardiometabolic risk",
  "Sedentary lifestyle (Li)"      = "Lifestyle",
  "Sedentary lifestyle (Tessier)" = "Lifestyle",
  "Smoking (Li)"                  = "Lifestyle",
  "Smoking (Tessier)"             = "Lifestyle",
  "Age (Darst)"                   = "Chronological age",
  "Age (Bunning)"                 = "Chronological age",
  "Age (Sebastiani)"              = "Chronological age",
  "Age (Li)"                      = "Chronological age",
  "Survival (Wang)"               = "Survival"
)

domain_cols <- c(
  "Obesity risk"         = "#2B2B2B",
  "Cardiometabolic risk" = "#A50026",
  "Lifestyle"            = "#B8860B",
  "Chronological age"    = "#2D6A4F",
  "Survival"             = "#1A6B8A"
)

stopifnot(setequal(names(domain_lookup), included_profiles))

box_df <- cal_flagged %>%
  dplyr::mutate(
    group = ifelse(in_overlap, "Shared with external", "Unique to CALERIE"),
    group = factor(group, levels = c("Shared with external", "Unique to CALERIE")),
    study_label = ord(study_label)
  )


# ---- PAGE 1: overlap size, raw counts ------------------------
page_counts <- overlap_counts %>%
  tidyr::pivot_longer(c(n_overlap_rebuilt, n_outside),
                      names_to = "group", values_to = "n") %>%
  dplyr::mutate(
    group = ifelse(group == "n_overlap_rebuilt",
                   "Shared with external", "Unique to CALERIE"),
    group = factor(group, levels = c("Shared with external", "Unique to CALERIE")),
    study_label = factor(as.character(study_label), levels = rev(panel_order))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = n, y = study_label, fill = group)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(ggplot2::aes(label = n),
                     position = ggplot2::position_stack(vjust = 0.5),
                     size = 2.6, colour = "white") +
  ggplot2::scale_fill_manual(values = grp_cols) +
  ggplot2::labs(x = "CALERIE metabolites", y = NULL) +
  plain_theme


# ---- PAGE 2: CALERIE t, shared vs not shared -----------------
t_lim <- max(abs(box_df$calerie_t), na.rm = TRUE)

q_lab_signed <- bias_res %>%
  dplyr::mutate(
    study_label = ord(study_label),
    fu_plot     = factor(fu_plot, levels = c("6M", "12M", "24M")),
    label       = paste0("q=", signif(q_signed, 2)),
    y           = t_lim * 1.08
  )

page_t <- ggplot2::ggplot(box_df,
                          ggplot2::aes(x = calerie_fu_label, y = calerie_t,
                                       fill = group)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  ggplot2::geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.4,
                        linewidth = 0.3, width = 0.7) +
  ggplot2::geom_text(data = q_lab_signed, inherit.aes = FALSE,
                     ggplot2::aes(x = fu_plot, y = y, label = label),
                     size = 2.1, colour = "grey25") +
  ggplot2::facet_wrap(~ study_label, nrow = 3) +
  ggplot2::scale_fill_manual(values = grp_cols) +
  ggplot2::coord_cartesian(ylim = c(-t_lim, t_lim * 1.18)) +
  ggplot2::labs(x = NULL, y = "CALERIE CR t-statistic") +
  plain_theme


# ---- PAGE 3: |t|, shared vs not shared -----------------------
at_lim <- max(abs(box_df$calerie_t), na.rm = TRUE)

q_lab_abs <- bias_res %>%
  dplyr::mutate(
    study_label = ord(study_label),
    fu_plot     = factor(fu_plot, levels = c("6M", "12M", "24M")),
    label       = paste0("q=", signif(q_abs, 2)),
    y           = at_lim * 1.08
  )

page_abst <- box_df %>%
  dplyr::mutate(abs_t = abs(calerie_t)) %>%
  ggplot2::ggplot(ggplot2::aes(x = calerie_fu_label, y = abs_t, fill = group)) +
  ggplot2::geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.4,
                        linewidth = 0.3, width = 0.7) +
  ggplot2::geom_text(data = q_lab_abs, inherit.aes = FALSE,
                     ggplot2::aes(x = fu_plot, y = y, label = label),
                     size = 2.1, colour = "grey25") +
  ggplot2::facet_wrap(~ study_label, nrow = 3) +
  ggplot2::scale_fill_manual(values = grp_cols) +
  ggplot2::coord_cartesian(ylim = c(0, at_lim * 1.18)) +
  ggplot2::labs(x = NULL, y = "abs(CALERIE CR t-statistic)") +
  plain_theme

# ---- PAGE 4: |external t|, shared vs unique to the profile ---
page_mirror <- ext_all %>%
  dplyr::mutate(
    study_label = ord(study_label),
    group = ifelse(refmet_standardized_name %in% cal_mets,
                   "Shared with CALERIE", "Unique to external"),
    group = factor(group, levels = c("Shared with CALERIE", "Unique to external"))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = group, y = abs(external_t), fill = group)) +
  ggplot2::geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.4,
                        linewidth = 0.3, width = 0.6) +
  ggplot2::geom_text(
    data = mirror_res %>% dplyr::mutate(
      study_label = ord(study_label),
      label = paste0("q=", signif(q_abs, 2))),
    inherit.aes = FALSE,
    ggplot2::aes(x = 1.5, y = Inf, label = label),
    vjust = 1.6, size = 2.1, colour = "grey25"
  ) +
  ggplot2::facet_wrap(~ study_label, nrow = 3, scales = "free_y") +
  ggplot2::scale_fill_manual(values = mirror_cols) +
  ggplot2::labs(x = NULL, y = "abs(external profile t-statistic)") +
  plain_theme +
  ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                 axis.ticks.x = ggplot2::element_blank())

# ---- SUPPLEMENTARY FIG. 4: metabolite overlap ----------------
#
# Two shared counts exist in principle: how many CALERIE metabolites a
# profile also reports, and how many of theirs we also measure. They can
# differ if either naming scheme collapses several source entries onto one
# RefMet name. They are identical for all 15 profiles here, which is why a
# single three-segment bar is well defined. The check stops the script
# rather than drawing a bar that double-counts the shared segment.

counts_df <- overlap_counts %>%
  dplyr::transmute(
    study_label = as.character(study_label),
    shared_cal  = n_overlap_rebuilt,
    unique_cal  = n_outside
  ) %>%
  dplyr::left_join(
    mirror_res %>%
      dplyr::transmute(
        study_label = as.character(study_label),
        shared_ext  = n_in,
        unique_ext  = n_out
      ),
    by = "study_label"
  )

bad_counts <- counts_df %>%
  dplyr::filter(is.na(shared_ext) | shared_cal != shared_ext)
if (nrow(bad_counts) > 0) {
  print(as.data.frame(bad_counts), row.names = FALSE)
  stop("The two shared counts disagree for the profiles above, so one ",
       "stacked bar would double-count the shared segment. Draw the two ",
       "panels separately, or resolve the RefMet collapsing first.")
}

counts_df <- counts_df %>%
  dplyr::transmute(study_label, unique_cal, shared = shared_cal, unique_ext,
                   union_total = unique_cal + shared_cal + unique_ext)

cat("\n--- metabolite overlap, both sides ---\n")
print(as.data.frame(counts_df), row.names = FALSE)

page_overlap <- counts_df %>%
  tidyr::pivot_longer(c(unique_cal, shared, unique_ext),
                      names_to = "group", values_to = "n") %>%
  dplyr::mutate(
    group = dplyr::case_when(
      group == "unique_cal" ~ "Unique to CALERIE",
      group == "shared"     ~ "Shared",
      TRUE                  ~ "Unique to external"
    ),
    # geom_col draws the first level last, so the levels are reversed here
    # to put the segments on the page in the order the legend lists them:
    # unique to CALERIE, shared, unique to external.
    group       = factor(group, levels = rev(names(three_cols))),
    study_label = factor(as.character(study_label), levels = rev(panel_order))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = n, y = study_label, fill = group)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::geom_text(ggplot2::aes(label = n),
                     position = ggplot2::position_stack(vjust = 0.5),
                     size = 2.5, colour = "white") +
  ggplot2::scale_fill_manual(values = three_cols,
                             breaks = names(three_cols)) +
  ggplot2::labs(x = "Metabolites", y = NULL) +
  plain_theme


# ---- external signed t, shared vs unique ---------------------
# The mirror page above plots |external t|. Direction is the other half of
# the same question, so the signed version is built here. PDF only.

page_mirror_signed <- ext_all %>%
  dplyr::mutate(
    study_label = ord(study_label),
    group = ifelse(refmet_standardized_name %in% cal_mets,
                   "Shared with CALERIE", "Unique to external"),
    group = factor(group, levels = c("Shared with CALERIE",
                                     "Unique to external"))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = group, y = external_t, fill = group)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  ggplot2::geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.4,
                        linewidth = 0.3, width = 0.6) +
  ggplot2::geom_text(
    data = mirror_res %>% dplyr::mutate(
      study_label = ord(study_label),
      label = paste0("q=", signif(q_signed, 2))),
    inherit.aes = FALSE,
    ggplot2::aes(x = 1.5, y = Inf, label = label),
    vjust = 1.6, size = 2.1, colour = "grey25"
  ) +
  ggplot2::facet_wrap(~ study_label, nrow = 3, scales = "free_y") +
  ggplot2::scale_fill_manual(values = mirror_cols) +
  ggplot2::labs(x = NULL, y = "External profile t-statistic") +
  plain_theme +
  ggplot2::theme(axis.text.x  = ggplot2::element_blank(),
                 axis.ticks.x = ggplot2::element_blank())


# ---- SUPPLEMENTARY FIG. 5: the two |t| panels stacked --------
#
# PNG only. Each panel keeps its own facet grid and its own free y: CALERIE
# t runs to about +-4 and the external profiles past +-16, so a shared y
# axis would flatten the CALERIE boxes. The PDF prints the two panels as
# separate pages instead, which is why this object is not in the PDF list.

fig5 <- patchwork::wrap_plots(page_abst, page_mirror, ncol = 1) +
  patchwork::plot_annotation(tag_levels = "a") &
  ggplot2::theme(plot.tag = ggplot2::element_text(size = 11, face = "bold"))


# ---- NOT PRINTED: pathway composition ------------------------
comp_long <- box_df %>%
  dplyr::filter(calerie_fu_label == "6M", !is.na(metabolon_super_pathway)) %>%
  dplyr::count(study_label, group, metabolon_super_pathway) %>%
  dplyr::group_by(study_label, group) %>%
  dplyr::mutate(pct = 100 * n / sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(study_label = ord(study_label))

q_lab_comp <- comp_res %>%
  dplyr::mutate(
    study_label = ord(study_label),
    label       = paste0("q=", signif(q_composition, 2))
  )

page_comp <- ggplot2::ggplot(comp_long,
                             ggplot2::aes(x = group, y = pct,
                                          fill = metabolon_super_pathway)) +
  ggplot2::geom_col(width = 0.75) +
  ggplot2::geom_text(data = q_lab_comp, inherit.aes = FALSE,
                     ggplot2::aes(x = 1.5, y = 107, label = label),
                     size = 2.1, colour = "grey25") +
  ggplot2::facet_wrap(~ study_label, nrow = 3) +
  ggplot2::scale_fill_brewer(palette = "Set3") +
  ggplot2::coord_cartesian(ylim = c(0, 112)) +
  ggplot2::labs(x = NULL, y = "% of metabolites") +
  plain_theme +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(size = 6, angle = 45, hjust = 1)
  )


# ---- PAGE 5: how the core set is defined ---------------------
page_curve <- core_curve %>%
  ggplot2::ggplot(ggplot2::aes(x = k, y = core_n)) +
  ggplot2::geom_col(ggplot2::aes(fill = k == k_used), width = 0.7) +
  ggplot2::geom_text(ggplot2::aes(label = core_n), vjust = -0.4, size = 2.6) +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey60"),
                             guide = "none") +
  ggplot2::scale_x_reverse(breaks = 1:15) +
  ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1))) +
  ggplot2::labs(x = "CALERIE metabolite present in at least k of 15 profiles",
                y = "Number of CALERIE metabolites") +
  plain_theme


# ---- PAGE 6: worked example for one profile ------------------
# Left  : the 2 x 2 split of the CALERIE metabolome for this profile.
# Right : CALERIE t vs external t for its shared metabolites, core in red,
#         with both rho values per timepoint.

ex <- EXAMPLE_PROFILE

ex_tab <- cal %>%
  dplyr::filter(calerie_fu_label == "6M") %>%
  dplyr::distinct(refmet_standardized_name) %>%
  dplyr::mutate(
    shared = refmet_standardized_name %in% overlap_sets[[ex]],
    core   = refmet_standardized_name %in% core_set
  ) %>%
  dplyr::count(shared, core) %>%
  dplyr::mutate(
    x    = factor(ifelse(shared, paste0("Shared with\n", ex), "Not shared"),
                  levels = c(paste0("Shared with\n", ex), "Not shared")),
    y    = factor(ifelse(core,
                         paste0("In core\n(", length(core_set), " metabolites)"),
                         "Outside core"),
                  levels = c("Outside core",
                             paste0("In core\n(", length(core_set), " metabolites)"))),
    both = shared & core
  )

p_ex_tab <- ggplot2::ggplot(ex_tab, ggplot2::aes(x = x, y = y, fill = both)) +
  ggplot2::geom_tile(colour = "white", linewidth = 1.5) +
  ggplot2::geom_text(ggplot2::aes(label = n, colour = both),
                     size = 6, fontface = "bold") +
  ggplot2::scale_fill_manual(values = c(`TRUE` = "#542788", `FALSE` = "grey92"),
                             guide = "none") +
  ggplot2::scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey25"),
                               guide = "none") +
  ggplot2::labs(x = NULL, y = NULL) +
  plain_theme +
  ggplot2::theme(
    axis.text  = ggplot2::element_text(size = 8),
    axis.ticks = ggplot2::element_blank(),
    panel.border = ggplot2::element_blank()
  )

ex_scatter <- paired %>%
  dplyr::filter(study_label == ex) %>%
  dplyr::mutate(
    fu_plot = factor(calerie_fu_label, levels = c("6M", "12M", "24M")),
    set     = ifelse(refmet_standardized_name %in% core_set,
                     "In core", "Outside core"),
    set     = factor(set, levels = c("In core", "Outside core"))
  )

ex_rho <- core_compare %>%
  dplyr::filter(study_label == ex) %>%
  dplyr::mutate(
    fu_plot = factor(fu_plot, levels = c("6M", "12M", "24M")),
    label   = paste0("full overlap, n=", n_overlap, ": rho ",
                     sprintf("%.2f", rho_full),
                     "\ncore, n=", n_core, ": rho ", sprintf("%.2f", rho_core))
  )

p_ex_scatter <- ggplot2::ggplot(ex_scatter,
                                ggplot2::aes(x = calerie_t, y = external_t,
                                             colour = set)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_point(size = 1.4, alpha = 0.85) +
  ggplot2::geom_text(data = ex_rho, inherit.aes = FALSE,
                     ggplot2::aes(x = -Inf, y = Inf, label = label),
                     hjust = -0.08, vjust = 1.2, size = 2.4, colour = "grey25") +
  ggplot2::facet_wrap(~ fu_plot, nrow = 1) +
  ggplot2::scale_colour_manual(values = set_cols) +
  ggplot2::labs(x = "CALERIE CR t-statistic",
                y = paste0(ex, " t-statistic")) +
  plain_theme

page_example <- (p_ex_tab | p_ex_scatter) +
  patchwork::plot_layout(widths = c(1, 2.2))


# ---- PAGE 7: all 15 correlations, core highlighted -----------
scatter_df <- paired %>%
  dplyr::mutate(
    study_label = ord(study_label),
    fu_plot     = factor(calerie_fu_label, levels = c("6M", "12M", "24M")),
    set         = ifelse(refmet_standardized_name %in% core_set,
                         "In core", "Outside core"),
    set         = factor(set, levels = c("In core", "Outside core"))
  ) %>%
  dplyr::filter(fu_plot == "24M")

rho_lab <- core_compare %>%
  dplyr::filter(fu_plot == "24M") %>%
  dplyr::mutate(
    study_label = ord(study_label),
    label = paste0("full: ", sprintf("%.2f", rho_full),
                   "   core: ", sprintf("%.2f", rho_core))
  )

page_scatter <- ggplot2::ggplot(scatter_df,
                                ggplot2::aes(x = calerie_t, y = external_t,
                                             colour = set)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_point(size = 0.7, alpha = 0.7) +
  ggplot2::geom_text(data = rho_lab, inherit.aes = FALSE,
                     ggplot2::aes(x = Inf, y = Inf, label = label),
                     hjust = 1.05, vjust = 1.4, size = 2.1, colour = "grey25") +
  ggplot2::facet_wrap(~ study_label, nrow = 3, scales = "free_y") +
  ggplot2::scale_colour_manual(values = set_cols) +
  ggplot2::labs(x = "CALERIE CR t-statistic (24M)",
                y = "External profile t-statistic") +
  plain_theme


# ---- PAGE 8: rho on full overlap vs rho on the core ----------
rho_by_set <- dplyr::bind_rows(
  paired %>% dplyr::mutate(set = "Full overlap"),
  paired %>%
    dplyr::filter(refmet_standardized_name %in% core_set) %>%
    dplyr::mutate(set = "Core")
) %>%
  dplyr::group_by(study_label, fu_plot = calerie_fu_label, set) %>%
  dplyr::summarise(
    n   = dplyr::n(),
    rho = stats::cor(calerie_t, external_t, method = "spearman"),
    p   = stats::cor.test(calerie_t, external_t, method = "spearman",
                          exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    q   = stats::p.adjust(p, "BH"),
    sig = dplyr::case_when(q < 0.001 ~ "***",
                           q < 0.01  ~ "**",
                           q < 0.05  ~ "*",
                           TRUE      ~ ""),
    study_label = ord(study_label),
    fu_plot     = factor(fu_plot, levels = c("6M", "12M", "24M")),
    set         = factor(set, levels = c("Full overlap", "Core"))
  )

page_bars <- ggplot2::ggplot(rho_by_set,
                             ggplot2::aes(x = fu_plot, y = rho, fill = set)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8),
                    width = 0.75) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.3) +
  ggplot2::geom_text(
    ggplot2::aes(
      label = sig,
      y     = dplyr::if_else(rho >= 0, rho + 0.03, rho - 0.03),
      vjust = dplyr::if_else(rho >= 0, 0, 1)
    ),
    position = ggplot2::position_dodge(width = 0.8),
    size = 3.5, colour = "black", show.legend = FALSE
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = n, y = -0.86),
    position = ggplot2::position_dodge(width = 0.8),
    size = 1.9, colour = "grey25", show.legend = FALSE
  ) +
  ggplot2::facet_wrap(~ study_label, nrow = 3) +
  ggplot2::scale_fill_manual(values = bar_cols) +
  ggplot2::scale_y_continuous(limits = c(-0.90, 0.45),
                              breaks = seq(-0.6, 0.4, by = 0.2),
                              labels = function(x) sprintf("%.1f", x)) +
  ggplot2::labs(x = NULL, y = "Spearman rho") +
  plain_theme


# ---- PAGE 9: rho full vs core, one frame ----------
page_rho_scatter <- core_compare %>%
  dplyr::mutate(
    domain  = factor(unname(domain_lookup[as.character(study_label)]),
                     levels = names(domain_cols)),
    fu_plot = factor(fu_plot, levels = c("6M", "12M", "24M"))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = rho_full, y = rho_core,
                               colour = domain, alpha = fu_plot)) +
  ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dotted",
                       colour = "grey60") +
  ggplot2::geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_point(size = 2.4) +
  ggplot2::scale_colour_manual(values = domain_cols,
                               name = "External metabolomic profile") +
  ggplot2::scale_alpha_manual(values = c("6M" = 1.0, "12M" = 0.65, "24M" = 0.35),
                              name = "CALERIE follow-up",
                              guide = ggplot2::guide_legend(
                                override.aes = list(colour = "grey40"))) +
  ggplot2::coord_equal() +
  ggplot2::labs(
    x = "Spearman rho, full overlap",
    y = "Spearman rho, restricted to the core"
  ) +
  plain_theme +
  ggplot2::theme(
    legend.title = ggplot2::element_text(size = 8, face = "bold"),
    legend.box   = "vertical"
  )

# ---- PAGE 10: rho across every core definition ---------------
page_k_sweep <- core_sensitivity %>%
  dplyr::mutate(
    study_label = ord(study_label),
    fu_plot     = factor(fu_plot, levels = c("6M", "12M", "24M"))
  ) %>%
  ggplot2::ggplot(ggplot2::aes(x = k, y = rho, colour = fu_plot)) +
  ggplot2::geom_hline(yintercept = 0, colour = "grey88", linewidth = 0.3) +
  ggplot2::geom_vline(xintercept = k_used, linetype = "dotted",
                      colour = "grey50") +
  ggplot2::geom_line(linewidth = 0.5) +
  ggplot2::geom_point(size = 0.9) +
  ggplot2::facet_wrap(~ study_label, nrow = 3) +
  ggplot2::scale_colour_manual(values = fu_cols, name = "CALERIE follow-up") +
  ggplot2::scale_x_reverse(breaks = seq(4, 15, by = 2)) +
  ggplot2::labs(x = "Core defined as present in at least k of 15 profiles",
                y = "Spearman rho") +
  plain_theme


# ---- write the PDF -------------------------------------------
pdf_path <- file.path(out_fig, "SF_5_overlap_bias.pdf")
grDevices::pdf(pdf_path, width = 8, height = 5, onefile = TRUE)
print(page_overlap)        #  1  Supp Fig. 4 as submitted
print(page_abst)           #  2  Supp Fig. 5a as submitted
print(page_mirror)         #  3  Supp Fig. 5b as submitted
print(page_counts)         #  4  overlap size, CALERIE side only
print(page_t)              #  5  CALERIE t, signed
print(page_mirror_signed)  #  6  external t, signed
# print(page_comp)         #     pathway composition - not shown
print(page_curve)          #  7  how the core is defined
print(page_example)        #  8  worked example
print(page_scatter)        #  9  all 15 correlations
print(page_bars)           # 10  rho full vs core
print(page_rho_scatter)    # 11  same, one frame
print(page_k_sweep)        # 12  sweep over k
# print(page_size)      #    |rho| vs overlap size - not shown
# if (!is.null(page_prefilter)) print(page_prefilter)   # not shown
grDevices::dev.off()
message("Wrote ", pdf_path)


# ============================================================
# MANUSCRIPT FIGURES
#
# Only the two cited figures become PNGs. Fig. 5 is taller than the PDF
# page because it carries both panels.
# ============================================================

ggplot2::ggsave(
  file.path(supp_dir, "SF_4_met_overlap.png"),
  page_overlap, width = 5, height = 4, dpi = 300
)

ggplot2::ggsave(
  file.path(supp_dir, "SF_5_abs_tstat_diff.png"),
  fig5, width = 7, height = 7, dpi = 300
)

message("Wrote SF 4 and SF 5 to ", supp_dir)


# ============================================================
# MANUSCRIPT SOURCE DATA
#
# One file per cited figure. Fig. 5 carries both panels, flagged by the
# panel and side columns; the absolute-t columns come first because those
# are what the figure plots, with the signed-t columns kept alongside.
# ============================================================

write.csv(counts_df,
          file.path(supp_dir, "SourceData_SF_4_met_overlap.csv"),
          row.names = FALSE)

write.csv(
  dplyr::bind_rows(
    bias_res %>%
      dplyr::transmute(panel = "a", side = "CALERIE CR", study_label,
                       fu_plot = as.character(fu_plot),
                       n_in, n_out, median_at_in, median_at_out,
                       shift_abs_t, p_abs, q_abs,
                       median_t_in, median_t_out, shift_t,
                       p_signed, q_signed),
    mirror_res %>%
      dplyr::transmute(panel = "b", side = "External profile", study_label,
                       fu_plot = NA_character_,
                       n_in, n_out, median_at_in, median_at_out,
                       shift_abs_t, p_abs, q_abs,
                       median_t_in, median_t_out,
                       shift_t = median_t_in - median_t_out,
                       p_signed, q_signed)
  ),
  file.path(supp_dir, "SourceData_SF_5_abs_tstat_diff.csv"),
  row.names = FALSE)


# ============================================================
# SOURCE DATA, PER TEST (review copy)
# ============================================================

write.csv(bias_res,
          file.path(out_src, "SourceData_SF_5_overlap_bias.csv"),
          row.names = FALSE)
write.csv(core_compare,
          file.path(out_src, "SourceData_SF_5_common_core.csv"),
          row.names = FALSE)
write.csv(rho_by_set,
          file.path(out_src, "SourceData_SF_5_core_vs_full.csv"),
          row.names = FALSE)
write.csv(comp_res,
          file.path(out_src, "SourceData_SF_5_composition.csv"),
          row.names = FALSE)
write.csv(prefilter_res,
          file.path(out_src, "SourceData_SF_5_prefilter.csv"),
          row.names = FALSE)
write.csv(core_sensitivity,
          file.path(out_src, "SourceData_SF_5_k_sweep.csv"),
          row.names = FALSE)
write.csv(mirror_res,
          file.path(out_src, "SourceData_SF_5_mirror.csv"),
          row.names = FALSE)


# ============================================================
# SUMMARY
# ============================================================

cat("\n--- overlap bias summary ---\n")
cat("Profiles tested:                 ", length(included_profiles), "\n")
cat("Comparisons:                     ", nrow(bias_res), "\n")
cat("Signed t biased (q < 0.05):      ", sum(bias_res$q_signed < 0.05), "\n")
cat("|t| biased (q < 0.05):           ", sum(bias_res$q_abs < 0.05), "\n")
cat("Composition differs (q < 0.05):  ", sum(comp_res$q_composition < 0.05), "\n")
cat("Common core size:                ", length(core_set), " (", core_tag, ")\n", sep = "")
cat("Sign preserved on core:          ", sum(core_compare$same_sign, na.rm = TRUE),
    "/", sum(!is.na(core_compare$same_sign)), "\n", sep = "")
cat("abs(rho) vs n_overlap:           rho = ", round(ct$estimate, 3),
    ", P = ", signif(ct$p.value, 3), "\n", sep = "")
if (prefilter_ok) {
  cat("Panel size vs % significant:     rho = ", round(ct5$estimate, 3),
      ", P = ", signif(ct5$p.value, 3), "\n", sep = "")
}
cat("\nPDF: ", pdf_path, "\n\n", sep = "")

end_time   <- proc.time()
print(end_time - start_time)
