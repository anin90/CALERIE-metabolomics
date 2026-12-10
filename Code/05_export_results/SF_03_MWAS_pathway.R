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
source(file.path(code_dir, "functions", "metabolon_pathway_short_map.R"))
source(file.path(code_dir, "functions", "add_metabolon_pathway_short.R"))
source(file.path(code_dir, "functions", "plot_pathway_weighted_scores.R"))
source(file.path(code_dir, "functions", "run_fgsea_pathways.R"))


################################################
# Load objects
################################################

# load fastomicswas restults
# calerie_fast_sig <- readRDS("../Output/Data/01_CALERIE_primary/CALERIE_FASTomicsWAS_refmet_tstats.rds")
# calerie_fast_sig <- add_metabolon_pathway_short(calerie_fast_sig)

st2_export <- readRDS(
  "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds"
)
list2env(st2_export, envir = .GlobalEnv)

# --------------------------------
# Ensure all 891 metabolites in res_will has pathway annotations
# --------------------------------

calerie_fast_sig <- res_will %>%
  dplyr::left_join(
    metanno_calerie %>%
      dplyr::select(
        ANALYTE_NAME            = metabolon_chemical_name,
        metabolon_comp_id,
        metabolon_super_pathway,
        metabolon_sub_pathway
      ),
    by = "ANALYTE_NAME"
  ) %>%
  dplyr::mutate(
    # fill missing pathway annotations before add_metabolon_pathway_short
    metabolon_super_pathway = dplyr::case_when(
      is.na(metabolon_super_pathway) | metabolon_super_pathway == "" ~ "Unknown",
      TRUE ~ metabolon_super_pathway
    ),
    metabolon_sub_pathway = dplyr::case_when(
      is.na(metabolon_sub_pathway) | metabolon_sub_pathway == "" ~ "Unknown",
      TRUE ~ metabolon_sub_pathway
    ),
    calerie_fu_label = factor(
      dplyr::case_when(
        FU == 1 ~ "6M",
        FU == 2 ~ "12M",
        FU == 3 ~ "24M",
        TRUE    ~ as.character(FU)
      ),
      levels = c("6M", "12M", "24M")
    ),
    calerie_effect = EFFECT_SIZE,
    calerie_se     = SE,
    calerie_t      = EFFECT_SIZE / SE,
    calerie_fdr05  = BH_P_VALUE < 0.05
  ) %>%
  add_metabolon_pathway_short() %>%
  # catch anything that slipped through as "." after the short map
  dplyr::mutate(
    metabolon_super_pathway_short = dplyr::case_when(
      is.na(metabolon_super_pathway_short) |
        metabolon_super_pathway_short == "" |
        metabolon_super_pathway_short == "." ~ "Unknown",
      TRUE ~ metabolon_super_pathway_short
    ),
    metabolon_sub_pathway_short = dplyr::case_when(
      is.na(metabolon_sub_pathway_short) |
        metabolon_sub_pathway_short == "" |
        metabolon_sub_pathway_short == "." ~ "Unknown",
      TRUE ~ metabolon_sub_pathway_short
    )
  )

# verify
message("Super pathways: ", 
        paste(unique(calerie_fast_sig$metabolon_super_pathway_short), 
              collapse = ", "))


# ################################################
# # Fig_MWAS_WPS — IVW pathway scores
# ################################################
# 
# # --------------------------------
# # Shared super-pathway colour map (used by 3a and 3b)
# # --------------------------------
# 
# sp_levels <- sort(unique(calerie_fast_sig$metabolon_super_pathway_short))
# wps_cols  <- stats::setNames(
#   colorspace::qualitative_hcl(length(sp_levels), palette = "Dark 3"),
#   sp_levels
# )
# 
# # result_ivw <- plot_pathway_weighted_scores_annotated_v2(
# #   df               = calerie_fast_sig,
# #   pathway_col      = "metabolon_sub_pathway_short",
# #   color_col        = "metabolon_super_pathway_short",
# #   color_map        = wps_cols,
# #   min_n            = 5,
# #   fu_levels        = c("6M", "12M", "24M"),
# #   beta_col         = "calerie_effect",
# #   se_col           = "calerie_se",
# #   fdr_col          = "calerie_fdr05",
# #   fu_col           = "calerie_fu_label",
# #   title            = NULL,
# #   show_subtitle    = FALSE,
# #   x_limit_override = NULL,
# #   save_path        = "../Output/Manuscript/03_supplementary/SF_3_MWAS_WPS.pdf",
# #   width            = 12,
# #   height           = 9
# # )
# 
# result_ivw <- plot_pathway_weighted_scores_annotated_v2(
#   df               = calerie_fast_sig,
#   pathway_col      = "metabolon_sub_pathway_short",
#   color_col        = "metabolon_super_pathway_short",
#   color_map        = wps_cols,
#   min_n            = 5,
#   fu_levels        = c("6M", "12M", "24M"),
#   beta_col         = "calerie_effect",
#   se_col           = "calerie_se",
#   fdr_col          = "calerie_fdr05",
#   fu_col           = "calerie_fu_label",
#   title            = NULL,
#   show_subtitle    = FALSE,
#   x_limit_override = NULL,
#   # save_path        = "../Output/Manuscript/03_supplementary/SF_3_pathway_ivw.png",
#   width            = 12,
#   height           = 9
# )
# 
# # --------------------------------
# # Numbers for Methods / Results / caption
# # --------------------------------
# 
# message("Sub-pathways passing min_n: ",
#         dplyr::n_distinct(result_ivw$scores$.pathway))
# message("Super-pathways: ",
#         dplyr::n_distinct(result_ivw$scores$.color))
# message("Max |score|: ",
#         round(max(abs(result_ivw$scores$weighted_score), na.rm = TRUE), 4))
# 
# # any bars clipped by x_limit_override = 0.25?
# result_ivw$scores %>%
#   dplyr::arrange(dplyr::desc(abs(weighted_score))) %>%
#   dplyr::select(.color, .pathway, .fu, n_metabolites, n_sig, weighted_score) %>%
#   head(10) %>%
#   print()
# 
# # direction summary per super-pathway per timepoint (for the Results text)
# result_ivw$scores %>%
#   dplyr::group_by(.fu, .color) %>%
#   dplyr::summarise(n_up   = sum(weighted_score > 0),
#                    n_down = sum(weighted_score < 0),
#                    .groups = "drop") %>%
#   tidyr::pivot_wider(names_from = .fu,
#                      values_from = c(n_up, n_down)) %>%
#   print(n = Inf)

################################################
# Pathway-level tests at both levels
################################################

# --------------------------------
# Helper 1 — competitive rank test
# Wilcoxon rank-sum: are the t-statistics of metabolites in a pathway
# shifted relative to all other metabolites at that timepoint?
# --------------------------------

run_rank_test <- function(df, pathway_col, min_n = 5,
                          t_col = "calerie_t", fu_col = "calerie_fu_label") {
  purrr::map_dfr(levels(df[[fu_col]]), function(fu) {
    d <- df[df[[fu_col]] == fu & !is.na(df[[t_col]]), ]
    tested <- d %>%
      dplyr::count(.data[[pathway_col]]) %>%
      dplyr::filter(n >= min_n) %>%          # drop the != "Unknown" clause
      dplyr::pull(.data[[pathway_col]])
    
    purrr::map_dfr(tested, function(p) {
      inside  <- d[[t_col]][d[[pathway_col]] == p]
      outside <- d[[t_col]][d[[pathway_col]] != p]
      w <- stats::wilcox.test(inside, outside)
      tibble::tibble(fu_label = fu, pathway = p, n = length(inside),
                     median_t_in  = round(median(inside), 3),
                     median_t_out = round(median(outside), 3),
                     shift        = round(median(inside) - median(outside), 3),
                     p            = w$p.value)
    }) %>%
      dplyr::mutate(q = p.adjust(p, "BH"))
  }) %>%
    dplyr::mutate(fu_label = factor(fu_label, levels = c("6M", "12M", "24M")))
}

# --------------------------------
# Helper 2 — shared volcano, coloured by direction only
# --------------------------------

dir_cols <- c("Increased with CR" = "#C0392B",
              "Decreased with CR" = "#2C6FA6")

plot_pathway_volcano <- function(dat, x_col, q_col, label_col,
                                 x_lab, save_path = NULL,
                                 width = 10.5, height = 5) {
  d <- dat %>%
    dplyr::mutate(
      .x         = .data[[x_col]],
      .q         = .data[[q_col]],
      .label     = .data[[label_col]],
      neglog10q  = -log10(.q),
      sig        = .q < 0.05,
      direction  = ifelse(.x > 0, "Increased with CR", "Decreased with CR")
    )
  
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .x, y = neglog10q)) +
    # ggplot2::geom_hline(yintercept = -log10(0.05),
    #                     linetype = "dashed", colour = "grey40") +
    # ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
    ggplot2::geom_point(data = dplyr::filter(d, !sig),
                        colour = "grey80", size = 2.5, alpha = 0.8) +
    ggplot2::geom_point(data = dplyr::filter(d, sig),
                        ggplot2::aes(fill = direction),
                        shape = 21, colour = "grey20", size = 3.5, stroke = 0.4) +
    ggrepel::geom_text_repel(
      data = dplyr::filter(d, sig),
      ggplot2::aes(label = .label),
      size = 3.2, box.padding = 0.4, min.segment.length = 0,
      segment.size = 0.25, segment.alpha = 0.6, seed = 42,
      max.overlaps = Inf
    ) +
    ggplot2::facet_wrap(~ fu_label, nrow = 1) +
    ggplot2::scale_fill_manual(values = dir_cols, name = NULL,
                               drop = FALSE) +
    ggplot2::labs(x = x_lab, y = expression(-log[10]~q)) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      strip.text       = ggplot2::element_text(face = "bold", size = 13),
      strip.background = ggplot2::element_rect(fill = "grey95", color = NA),
      axis.title.x     = ggplot2::element_text(size = 12),
      axis.title.y     = ggplot2::element_text(size = 12),
      axis.text.x      = ggplot2::element_text(size = 10),
      axis.text.y      = ggplot2::element_text(size = 10),
      axis.line        = ggplot2::element_line(colour = "black", linewidth = 0.4),
      axis.ticks.x     = ggplot2::element_line(colour = "black", linewidth = 0.4),
      axis.ticks.y     = ggplot2::element_line(colour = "black", linewidth = 0.4),
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      legend.title     = ggplot2::element_text(size = 12),
      legend.text      = ggplot2::element_text(size = 12),
      legend.key.size  = ggplot2::unit(0.5, "cm"),
      legend.position  = "bottom",
      panel.spacing    = ggplot2::unit(1, "lines")
    )
  
  if (!is.null(save_path)) {
    ggplot2::ggsave(save_path, p, width = width, height = height, dpi = 300)
  }
  invisible(p)
}

# --------------------------------
# Run all four
# --------------------------------

supp_dir <- "../Output/Manuscript/03_supplementary"

rank_super <- run_rank_test(calerie_fast_sig,
                            "metabolon_super_pathway_short", min_n = 10)
rank_sub   <- run_rank_test(calerie_fast_sig,
                            "metabolon_sub_pathway_short",   min_n = 5)

fgsea_super <- run_fgsea_pathways(calerie_fast_sig,
                                  pathway_col = "metabolon_super_pathway_short",
                                  min_size    = 10) %>%
  dplyr::mutate(fu_label = factor(fu_label, levels = c("6M", "12M", "24M")))

fgsea_sub   <- run_fgsea_pathways(calerie_fast_sig) %>%
  dplyr::mutate(fu_label = factor(fu_label, levels = c("6M", "12M", "24M")))

p_rank_super <- plot_pathway_volcano(
  rank_super, "shift", "q", "pathway",
  "Shift in median t-statistic (super-pathway vs. all others)")

p_rank_sub <- plot_pathway_volcano(
  rank_sub, "shift", "q", "pathway",
  "Shift in median t-statistic (sub-pathway vs. all others)")

p_nes_super <- plot_pathway_volcano(
  fgsea_super, "NES", "padj", "pathway",
  "Normalized enrichment score (super-pathway)")

p_nes_sub <- plot_pathway_volcano(
  fgsea_sub, "NES", "padj", "pathway",
  "Normalized enrichment score (sub-pathway)")

# --------------------------------
# Supp Fig. 3 — rank test (a: super, b: sub)
# Supp Fig. 4 — fgsea      (a: super, b: sub)
# --------------------------------

sf3 <- (p_rank_super / p_rank_sub / p_nes_super / p_nes_sub) +
  patchwork::plot_layout(guides = "collect") +
  patchwork::plot_annotation(tag_levels = "a") &
  ggplot2::theme(legend.position = "bottom")

ggplot2::ggsave(file.path(supp_dir, "SF_3_pathway.png"),
                sf3, width = 10, height = 9, dpi = 300)

# --------------------------------
# What came out
# --------------------------------

dplyr::bind_rows(
  rank_super  %>% dplyr::transmute(analysis = "rank_super",  fu_label, pathway, stat = shift, q),
  rank_sub    %>% dplyr::transmute(analysis = "rank_sub",    fu_label, pathway, stat = shift, q),
  fgsea_super %>% dplyr::transmute(analysis = "nes_super",   fu_label, pathway, stat = NES,   q = padj),
  fgsea_sub   %>% dplyr::transmute(analysis = "nes_sub",     fu_label, pathway, stat = NES,   q = padj)
) %>%
  dplyr::filter(q < 0.05) %>%
  dplyr::arrange(analysis, fu_label, q) %>%
  print(n = Inf)

# --------------------------------
# Source Data — all four, long format
# --------------------------------

write.csv(
  dplyr::bind_rows(
    rank_super  %>% dplyr::mutate(analysis = "rank_super",  level = "super") %>%
      dplyr::select(analysis, level, fu_label, pathway, n, median_t_in, median_t_out, shift, p, q),
    rank_sub    %>% dplyr::mutate(analysis = "rank_sub",    level = "sub") %>%
      dplyr::select(analysis, level, fu_label, pathway, n, median_t_in, median_t_out, shift, p, q),
    fgsea_super %>% dplyr::mutate(analysis = "nes_super",   level = "super",
                                  n = size, p = pval, q = padj, shift = NES) %>%
      dplyr::select(analysis, level, fu_label, pathway, n, shift, p, q),
    fgsea_sub   %>% dplyr::mutate(analysis = "nes_sub",     level = "sub",
                                  n = size, p = pval, q = padj, shift = NES) %>%
      dplyr::select(analysis, level, fu_label, pathway, n, shift, p, q)
  ),
  file.path(supp_dir, "SourceData_SF_3_pathway.csv"),
  row.names = FALSE
)


####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)