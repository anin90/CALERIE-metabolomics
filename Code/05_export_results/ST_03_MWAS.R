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
# Load objects
################################################

st2_export <- readRDS(
  "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds"
)
list2env(st2_export, envir = .GlobalEnv)

################################################
# Prepare three sheets
################################################

# --------------------------------
# Sheet 1: FAST_omics_WAS results
# --------------------------------

sheet_fast <- res_will %>%
  dplyr::mutate(
    fu_label = factor(
      dplyr::case_when(
        FU == 1 ~ "6M",
        FU == 2 ~ "12M",
        FU == 3 ~ "24M",
        TRUE    ~ as.character(FU)
      ),
      levels = c("6M", "12M", "24M")
    ),
    fast_effect    = EFFECT_SIZE,
    fast_se        = SE,
    fast_t         = EFFECT_SIZE / SE,
    fast_p         = P_VALUE,
    fast_fdr       = BH_P_VALUE,
    fast_fdr05     = BH_P_VALUE < 0.05,
    fast_direction = dplyr::case_when(
      EFFECT_SIZE > 0 ~ "UP_in_CR",
      EFFECT_SIZE < 0 ~ "DOWN_in_CR",
      TRUE            ~ "NO_CHANGE"
    )
  ) %>%
  dplyr::left_join(
    metanno_calerie %>%
      dplyr::select(
        ANALYTE_NAME            = metabolon_chemical_name,
        refmet_standardized_name,
        metabolon_super_pathway,
        metabolon_sub_pathway,
        refmet_super_class,
        refmet_main_class,
        refmet_sub_class
      ),
    by = "ANALYTE_NAME"
  ) %>%
  dplyr::arrange(fu_label, fast_fdr, dplyr::desc(abs(fast_t))) %>%
  # Reader-facing headers. The "fast_" prefix is this pipeline's internal
  # naming and means nothing to anyone opening the file; the names below
  # match Supplementary Table 3 so the two tables read alike.
  dplyr::select(
    `RefMet standardized name` = refmet_standardized_name,
    `Metabolon chemical name`  = ANALYTE_NAME,
    `CALERIE follow-up`        = fu_label,
    `Effect size (log2)`       = fast_effect,
    `Standard error`           = fast_se,
    `t-statistic`              = fast_t,
    `P`                        = fast_p,
    `BH-adjusted P (q)`        = fast_fdr,
    `Significant (q<0.05)`     = fast_fdr05,
    `Direction`                = fast_direction,
    `Metabolon super-pathway`  = metabolon_super_pathway,
    `Metabolon sub-pathway`    = metabolon_sub_pathway,
    `RefMet super-class`       = refmet_super_class,
    `RefMet main-class`        = refmet_main_class,
    `RefMet sub-class`         = refmet_sub_class
  )

# --------------------------------
# Sheet 2: Vanilla LIMMA results
# --------------------------------

sheet_limma <- res_limma_simple %>%
  dplyr::mutate(
    fu_label = factor(
      dplyr::case_when(
        FU == 1 ~ "6M",
        FU == 2 ~ "12M",
        FU == 3 ~ "24M",
        TRUE    ~ as.character(FU)
      ),
      levels = c("6M", "12M", "24M")
    ),
    limma_effect    = EFFECT_SIZE,
    limma_t         = t,
    limma_p         = P_VALUE,
    limma_fdr       = BH_P_VALUE,
    limma_fdr05     = BH_P_VALUE < 0.05,
    limma_direction = dplyr::case_when(
      EFFECT_SIZE > 0 ~ "UP_in_CR",
      EFFECT_SIZE < 0 ~ "DOWN_in_CR",
      TRUE            ~ "NO_CHANGE"
    )
  ) %>%
  dplyr::left_join(
    metanno_calerie %>%
      dplyr::select(
        ANALYTE_NAME            = metabolon_chemical_name,
        refmet_standardized_name,
        metabolon_super_pathway,
        metabolon_sub_pathway,
        refmet_super_class,
        refmet_main_class,
        refmet_sub_class
      ),
    by = "ANALYTE_NAME"
  ) %>%
  dplyr::select(
    refmet_standardized_name,
    metabolite_name = ANALYTE_NAME,
    fu_label,
    limma_effect,
    limma_t,
    limma_p,
    limma_fdr,
    limma_fdr05,
    limma_direction,
    metabolon_super_pathway,
    metabolon_sub_pathway,
    refmet_super_class,
    refmet_main_class,
    refmet_sub_class
  ) %>%
  dplyr::arrange(fu_label, limma_fdr, dplyr::desc(abs(limma_t)))

# --------------------------------
# Sheet 3: FAST vs LIMMA Spearman correlation summary
# --------------------------------

sheet_compare <- cor_df %>%
  dplyr::select(
    followup         = FU_label,
    spearman_rho     = r,
    spearman_p       = p,
    label
  ) %>%
  dplyr::arrange(followup)

# --------------------------------
# Sheet 4: ivreg %CR dose-response results
# --------------------------------

sheet_ivreg <- res_ivreg %>%
  dplyr::left_join(
    metanno_calerie %>%
      dplyr::select(
        ANALYTE_NAME         = metabolon_chemical_name,
        refmet_standardized_name,
        metabolon_super_pathway,
        metabolon_sub_pathway
      ),
    by = "ANALYTE_NAME"
  ) %>%
  dplyr::mutate(
    ivreg_fdr05 = BH_P_VALUE < 0.05    # <-- compute in mutate first
  ) %>%
  dplyr::select(
    refmet_standardized_name,
    metabolite_name      = ANALYTE_NAME,
    fu_label             = FU_label,
    ivreg_effect         = estimate,
    ivreg_se             = SE,
    ivreg_p              = P_VALUE,
    ivreg_fdr            = BH_P_VALUE,
    ivreg_fdr05,                        # <-- now just reference it
    ivreg_direction      = Direction,
    metabolon_super_pathway,
    metabolon_sub_pathway
  ) %>%
  dplyr::arrange(fu_label, ivreg_fdr, dplyr::desc(abs(ivreg_effect)))

# --------------------------------
# Sheet 5: ivreg vs ITT Spearman concordance summary
# --------------------------------

sheet_ivreg_vs_itt_summary <- ivreg_vs_itt %>%
  dplyr::group_by(FU_label) %>%
  dplyr::summarise(
    n_metabolites    = dplyr::n(),
    spearman_rho     = cor(ivreg_t, itt_t, method = "spearman", use = "complete.obs"),
    spearman_p       = cor.test(ivreg_t, itt_t, method = "spearman")$p.value,
    .groups          = "drop"
  ) %>%
  dplyr::mutate(
    label = paste0("rho = ", round(spearman_rho, 2), "; p = ", signif(spearman_p, 2))
  ) %>%
  dplyr::rename(followup = FU_label)

# Only the MWAS sheet is written. The LIMMA, concordance and ivreg objects
# are still built above so a referee request can be answered by uncommenting
# the write_formatted_sheet() calls further down.
message("Supplementary Table 2 (MWAS): ", nrow(sheet_fast), " rows")
message("  built but not written: LIMMA ", nrow(sheet_limma),
        ", compare ", nrow(sheet_compare),
        ", ivreg ", nrow(sheet_ivreg),
        ", ivreg-vs-ITT ", nrow(sheet_ivreg_vs_itt_summary))


################################################
# Formatting styles
################################################

style_title <- openxlsx::createStyle(
  fontSize = 11, fontName = "Arial",
  fontColour = "#FFFFFF", fgFill = "#2C3E50",
  halign = "LEFT", valign = "center",
  textDecoration = "bold", wrapText = TRUE
)

style_header <- openxlsx::createStyle(
  fontSize = 10, fontName = "Arial",
  fontColour = "#FFFFFF", fgFill = "#4A6FA5",
  halign = "CENTER", valign = "center",
  textDecoration = "bold", wrapText = TRUE,
  border = "TopBottomLeftRight",
  borderColour = "#FFFFFF", borderStyle = "thin"
)

style_odd <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  fgFill = "#FFFFFF", halign = "LEFT", valign = "top",
  wrapText = TRUE,
  border = "TopBottomLeftRight",
  borderColour = "#D5D8DC", borderStyle = "thin"
)

style_even <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  fgFill = "#EBF5FB", halign = "LEFT", valign = "top",
  wrapText = TRUE,
  border = "TopBottomLeftRight",
  borderColour = "#D5D8DC", borderStyle = "thin"
)

# P and q span 1e-13 to 1. At "0.0000" forty-four P-values and eleven
# q-values -- eleven of the 177 significant rows -- all display as 0.0000,
# so the q-values the Results text cites could not be found in this table.
style_sci <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  halign = "CENTER", valign = "top",
  numFmt = "0.00E+00", wrapText = FALSE
)

style_numeric <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  halign = "CENTER", valign = "top",
  numFmt = "0.0000", wrapText = FALSE
)

style_highlight <- openxlsx::createStyle(
  fontSize = 9, fontName = "Arial",
  fontColour = "#1A5276", textDecoration = "bold",
  fgFill = "#D6EAF8", halign = "LEFT", valign = "top",
  wrapText = TRUE
)

################################################
# Write formatted sheet function
################################################

write_formatted_sheet <- function(wb, sheet_name, df,
                                  title_text    = NULL,
                                  freeze_row    = 3,
                                  highlight_col = NULL) {

  openxlsx::addWorksheet(
    wb, sheet_name,
    tabColour = "#4A6FA5",
    gridLines = FALSE
  )

  if (!is.null(title_text)) {
    openxlsx::writeData(wb, sheet_name, title_text, startRow = 1, startCol = 1)
    openxlsx::addStyle(wb, sheet_name, style_title,
                       rows = 1, cols = 1:ncol(df), gridExpand = TRUE)
    openxlsx::mergeCells(wb, sheet_name, cols = 1:ncol(df), rows = 1)
    openxlsx::setRowHeights(wb, sheet_name, rows = 1, heights = 28)
    openxlsx::setRowHeights(wb, sheet_name, rows = 2, heights = 4)
    data_start_row <- 3
  } else {
    data_start_row <- 2
  }

  openxlsx::writeData(
    wb, sheet_name, df,
    startRow    = data_start_row,
    startCol    = 1,
    headerStyle = style_header,
    borders     = "all",
    borderStyle = "thin",
    borderColour = "#D5D8DC"
  )

  n_rows <- nrow(df)
  for (i in seq_len(n_rows)) {
    sty <- if (i %% 2 == 0) style_even else style_odd
    openxlsx::addStyle(
      wb, sheet_name, sty,
      rows = data_start_row + i, cols = 1:ncol(df),
      gridExpand = TRUE, stack = FALSE
    )
  }

  if (!is.null(highlight_col)) {
    col_idx <- which(colnames(df) == highlight_col)
    if (length(col_idx) > 0) {
      openxlsx::addStyle(
        wb, sheet_name, style_highlight,
        rows = (data_start_row + 1):(data_start_row + n_rows),
        cols = col_idx, gridExpand = TRUE, stack = TRUE
      )
    }
  }

  decimal_cols <- which(colnames(df) %in% c(
    "Effect size (log2)", "Standard error", "t-statistic",
    "limma_effect", "limma_t", "ivreg_effect", "ivreg_se", "ivreg_t",
    "itt_effect", "itt_t", "spearman_rho"
  ))

  if (length(decimal_cols) > 0) {
    openxlsx::addStyle(
      wb, sheet_name, style_numeric,
      rows = (data_start_row + 1):(data_start_row + n_rows),
      cols = decimal_cols, gridExpand = TRUE, stack = TRUE
    )
  }

  sci_cols <- which(colnames(df) %in% c(
    "P", "BH-adjusted P (q)",
    "limma_p", "limma_fdr", "ivreg_p", "ivreg_fdr", "itt_fdr", "spearman_p"
  ))

  if (length(sci_cols) > 0) {
    openxlsx::addStyle(
      wb, sheet_name, style_sci,
      rows = (data_start_row + 1):(data_start_row + n_rows),
      cols = sci_cols, gridExpand = TRUE, stack = TRUE
    )
  }

  openxlsx::freezePane(wb, sheet_name, firstActiveRow = freeze_row + 1)

  col_widths <- sapply(seq_len(ncol(df)), function(i) {
    col_data <- df[[i]]
    col_name_width <- nchar(colnames(df)[i])
    if (is.numeric(col_data)) {
      max(col_name_width, 10)
    } else if (is.logical(col_data)) {
      max(col_name_width, 8)
    } else {
      content_width <- max(nchar(as.character(col_data), allowNA = TRUE), na.rm = TRUE)
      min(max(col_name_width, content_width, 10), 40)
    }
  })
  openxlsx::setColWidths(wb, sheet_name, cols = 1:ncol(df), widths = col_widths)
}

################################################
# Build workbook
################################################

# Manuscript numbering. Supplementary Tables 1 and 2 were merged into
# Table 1, so everything after it moved up by one. Set here rather than
# written into the title and the file name separately, which is how the
# two came to disagree.
ST_NUMBER <- 2

wb <- openxlsx::createWorkbook()
openxlsx::modifyBaseFont(wb, fontSize = 10, fontName = "Arial")

write_formatted_sheet(
  wb,
  sheet_name    = "MWAS",
  df            = sheet_fast,
  title_text    = sprintf(
    "Supplementary Table %d. Metabolome-wide association study (MWAS) results.",
    ST_NUMBER),
  highlight_col = "RefMet standardized name"
)

# The instrumental-variable analysis was removed from the manuscript and
# supplement. The results object is still built above, so uncomment this
# block to restore the sheet if a referee asks for the dose-response.
# write_formatted_sheet(
#   wb,
#   sheet_name    = "3b_ivreg",
#   df            = sheet_ivreg,
#   title_text    = "Supplementary Table 3b. Instrumental variable regression results: CR effects expressed per 20% caloric restriction at 12M and 24M, with treatment assignment as the instrument.",
#   highlight_col = "refmet_standardized_name"
# )

# write_formatted_sheet(
#   wb,
#   sheet_name    = "2_Vanilla_LIMMA",
#   df            = sheet_limma,
#   title_text    = "Supplementary Table 1b. CALERIE vanilla LIMMA results: CR-induced metabolite changes at 6M, 12M, and 24M follow-up (all 891 measured metabolites).",
#   highlight_col = "refmet_standardized_name"
# )
#
# write_formatted_sheet(
#   wb,
#   sheet_name    = "3_FAST_vs_LIMMA_concordance",
#   df            = sheet_compare,
#   title_text    = "Supplementary Table 1c. Spearman correlation between FAST_omics_WAS and vanilla LIMMA t-statistics at each follow-up timepoint.",
#   highlight_col = "followup"
# )

#
# write_formatted_sheet(
#   wb,
#   sheet_name    = "5_ivreg_vs_ITT_concordance",
#   df            = sheet_ivreg_vs_itt_summary,
#   title_text    = "Supplementary Table 1e. Spearman concordance between IV regression and intent-to-treat FAST_omics_WAS metabolite rankings at 12M and 24M.",
#   highlight_col = "followup"
# )


################################################
# Save
################################################

dir.create(
  "../Output/Manuscript/03_supplementary/",
  recursive = TRUE, showWarnings = FALSE
)

openxlsx::saveWorkbook(
  wb,
  file      = sprintf(
    "../Output/Manuscript/03_supplementary/Supplementary_Table_ST%d.xlsx",
    ST_NUMBER),
  overwrite = TRUE
)

####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)




