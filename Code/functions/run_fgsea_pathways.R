################################################
# run_fgsea_pathways()
# Competitive enrichment of Metabolon sub-pathways
# on the ranked MWAS t-statistic, per follow-up.
################################################

run_fgsea_pathways <- function(df,
                               pathway_col = "metabolon_sub_pathway_short",
                               t_col       = "calerie_t",
                               id_col      = "ANALYTE_NAME",
                               fu_col      = "calerie_fu_label",
                               min_size    = 5,
                               nperm       = 10000,
                               seed        = 42) {
  set.seed(seed)
  purrr::map_dfr(levels(df[[fu_col]]), function(fu) {
    d <- df[df[[fu_col]] == fu, ]
    sets <- split(d[[id_col]], d[[pathway_col]])
    # sets <- sets[names(sets) != "Unknown"]          # <- add
    sets <- sets[lengths(sets) >= min_size]
    stats <- stats::setNames(d[[t_col]], d[[id_col]])
    stats <- stats[!is.na(stats)]
    fgsea::fgsea(pathways = sets, stats = stats,
                 minSize = min_size, nPermSimple = nperm) %>%
      tibble::as_tibble() %>%
      dplyr::mutate(fu_label = fu) %>%
      dplyr::select(fu_label, pathway, size, NES, pval, padj, leadingEdge)
  })
}