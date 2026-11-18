################################################
# add_metabolon_pathway_short()
# Appends short label columns to any dataframe
# that has metabolon_super_pathway and/or
# metabolon_sub_pathway columns
#
# Usage:
#   df <- add_metabolon_pathway_short(df)
#
# Requires metabolon_pathway_short_map.R sourced first
# OR pass map_path argument
################################################

add_metabolon_pathway_short <- function(
    df,
    map_path  = NULL,
    overwrite = FALSE
) {
  
  # --------------------------------
  # Input checks
  # --------------------------------
  
  stopifnot(is.data.frame(df))
  
  has_super <- "metabolon_super_pathway" %in% colnames(df)
  has_sub   <- "metabolon_sub_pathway"   %in% colnames(df)
  
  if (!has_super && !has_sub) {
    stop("df must contain at least one of: ",
         "'metabolon_super_pathway', 'metabolon_sub_pathway'")
  }
  
  # --------------------------------
  # Load maps if needed
  # --------------------------------
  
  if (!is.null(map_path)) {
    source(map_path, local = TRUE)
  }
  
  if (!exists("metabolon_super_pathway_short_map") ||
      !exists("metabolon_sub_pathway_short_map")) {
    stop("metabolon_super_pathway_short_map and/or metabolon_sub_pathway_short_map not found.",
         " Source metabolon_pathway_short_map.R first,",
         " or pass map_path = 'path/to/metabolon_pathway_short_map.R'")
  }
  
  df_out <- df
  
  # --------------------------------
  # Add super pathway short
  # --------------------------------
  
  if (has_super) {
    if ("metabolon_super_pathway_short" %in% colnames(df_out) && !overwrite) {
      message("Column 'metabolon_super_pathway_short' already exists — skipping.",
              " Set overwrite = TRUE to re-apply.")
    } else {
      df_out <- df_out %>%
        dplyr::mutate(
          metabolon_super_pathway_short = dplyr::recode(
            metabolon_super_pathway,
            !!!metabolon_super_pathway_short_map
          )
        )
      n_orig  <- dplyr::n_distinct(df_out$metabolon_super_pathway,       na.rm = TRUE)
      n_short <- dplyr::n_distinct(df_out$metabolon_super_pathway_short, na.rm = TRUE)
      if (n_orig != n_short) {
        warning("Super pathway: n_distinct mismatch (",
                n_orig, " original vs ", n_short, " short) — possible collision.")
      } else {
        message("Added 'metabolon_super_pathway_short' — ", n_short, " unique labels.")
      }
    }
  }
  
  # --------------------------------
  # Add sub pathway short
  # --------------------------------
  
  if (has_sub) {
    if ("metabolon_sub_pathway_short" %in% colnames(df_out) && !overwrite) {
      message("Column 'metabolon_sub_pathway_short' already exists — skipping.",
              " Set overwrite = TRUE to re-apply.")
    } else {
      df_out <- df_out %>%
        dplyr::mutate(
          metabolon_sub_pathway_short = dplyr::recode(
            metabolon_sub_pathway,
            !!!metabolon_sub_pathway_short_map
          )
        )
      n_orig  <- dplyr::n_distinct(df_out$metabolon_sub_pathway,       na.rm = TRUE)
      n_short <- dplyr::n_distinct(df_out$metabolon_sub_pathway_short, na.rm = TRUE)
      if (n_orig != n_short) {
        warning("Sub pathway: n_distinct mismatch (",
                n_orig, " original vs ", n_short, " short) — possible collision.")
      } else {
        message("Added 'metabolon_sub_pathway_short' — ", n_short, " unique labels.")
      }
    }
  }
  
  df_out
  
}