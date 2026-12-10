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

st2_export <- readRDS(
  "../Output/Data/01_CALERIE_primary/ST2_export_objects.rds"
)
list2env(st2_export, envir = .GlobalEnv)


################################################
# Forest plot — key MWAS metabolites, with nested category/subgroup facets
# Fig_MWAS_Forest.pdf
################################################
# --------------------------------
# Define metabolites + subgroups
# --------------------------------
forest_metabolites <- list(

  list(
    category = "Negative energy balance",
    analytes = c(
      "lactate",
      "pyruvate",
      "laurylcarnitine (C12)",
      "myristoylcarnitine (C14)",
      "cis-4-decenoylcarnitine (C10:1)",
      "1-carboxyethylvaline",
      "1-carboxyethylleucine",
      "pro-hydroxy-pro",
      "metabolonic lactone sulfate"
    )
  ),

  list(
    category = "Gut \nmicrobiome",
    analytes = c(
      "2-acetamidophenol sulfate",
      "2-aminophenol sulfate",
      "3-hydroxypyridine sulfate",
      "deoxycholate"
    )
  ),

  list(
    category = "Biology of aging",
    analytes = c(
      # One-carbon
      "serine",
      "glycine",
      "betaine",
      "N-acetylglycine",
      # Lipokine
      "9,10-DiHOME",
      "12,13-DiHOME",
      # Trigonelline
      "trigonelline (N'-methylnicotinate)",
      # Sphingoid base
      "sphingadienine",
      "sphingosine"
    )
  )
)

# --------------------------------
# Subgroup mapping
# --------------------------------
subgroup_map <- c(
  # Negative energy balance
  "lactate"                            = "Glycolytic",
  "pyruvate"                           = "Glycolytic",
  "laurylcarnitine (C12)"              = "Fatty acid oxidation",
  "myristoylcarnitine (C14)"           = "Fatty acid oxidation",
  "cis-4-decenoylcarnitine (C10:1)"    = "Fatty acid oxidation",
  "1-carboxyethylvaline"               = "Carboxyethyl AA",
  "1-carboxyethylleucine"              = "Carboxyethyl AA",
  "pro-hydroxy-pro"                    = "Adipose\nremodeling",
  "metabolonic lactone sulfate"        = "Adipose\nremodeling",

  # Gut microbiome
  "2-acetamidophenol sulfate"          = "Microbial\nmetabolite",
  "2-aminophenol sulfate"              = "Microbial\nmetabolite",
  "3-hydroxypyridine sulfate"          = "Microbial\nmetabolite",
  "deoxycholate"                       = "Microbial\nmetabolite",

  # Biology of aging
  "serine"                             = "One-carbon",
  "glycine"                            = "One-carbon",
  "betaine"                            = "One-carbon",
  "N-acetylglycine"                    = "One-carbon",
  "sphingadienine"                     = "Sphingoid base",
  "sphingosine"                        = "Sphingoid base",
  "trigonelline (N'-methylnicotinate)" = "Trigonelline",
  "9,10-DiHOME"                        = "Lipokine",
  "12,13-DiHOME"                       = "Lipokine"
)

# --------------------------------
# Wrap subgroup labels
# --------------------------------
subgroup_map <- purrr::map_chr(subgroup_map, ~ stringr::str_wrap(.x, width = 6))

# --------------------------------
# Build plot dataframe
# --------------------------------
all_analytes <- c(
  forest_metabolites[[1]]$analytes,
  forest_metabolites[[2]]$analytes,
  forest_metabolites[[3]]$analytes
)

meta_df <- tibble::tibble(
  ANALYTE_NAME = all_analytes,
  category = dplyr::case_when(
    ANALYTE_NAME %in% forest_metabolites[[1]]$analytes ~ "Negative energy balance",
    ANALYTE_NAME %in% forest_metabolites[[2]]$analytes ~ "Gut\nmicrobiome",
    ANALYTE_NAME %in% forest_metabolites[[3]]$analytes ~ "Biology of aging"
  ),
  subgroup = subgroup_map[ANALYTE_NAME]
) %>%
  dplyr::mutate(
    category = factor(category, levels = c(
      "Negative energy balance",
      "Gut\nmicrobiome",
      "Biology of aging"
    )),
    subgroup = factor(subgroup, levels = unique(subgroup))
  ) %>%
  dplyr::arrange(category, subgroup) %>%
  dplyr::mutate(ANALYTE_NAME = factor(ANALYTE_NAME, levels = rev(unique(ANALYTE_NAME))))

row_order <- levels(meta_df$ANALYTE_NAME)

forest_df <- res_will %>%
  dplyr::filter(ANALYTE_NAME %in% all_analytes) %>%
  dplyr::mutate(
    FU_label = dplyr::case_when(
      FU == 1 ~ "6M",
      FU == 2 ~ "12M",
      FU == 3 ~ "24M"
    ),
    FU_label = factor(FU_label, levels = c("6M", "12M", "24M"))
  ) %>%
  dplyr::left_join(
    meta_df %>% dplyr::mutate(ANALYTE_NAME = as.character(ANALYTE_NAME)),
    by = "ANALYTE_NAME"
  ) %>%
  dplyr::mutate(
    ANALYTE_NAME = factor(ANALYTE_NAME, levels = row_order),
    is_sig = BH_P_VALUE < 0.05,
    point_group = dplyr::case_when(
      is_sig & EFFECT_SIZE > 0 ~ "Increasing",
      is_sig & EFFECT_SIZE < 0 ~ "Decreasing",
      TRUE                     ~ "NS"
    ),
    point_group = factor(point_group, levels = c("Increasing", "Decreasing", "NS")),
    ci_lo  = EFFECT_SIZE - 1.96 * SE,
    ci_hi  = EFFECT_SIZE + 1.96 * SE
  )

# --------------------------------
# Colors
# --------------------------------
point_cols <- c(
  "Increasing" = "#C0392B",
  "Decreasing" = "#2C6FA6",
  "NS"         = "grey80"
)

cat_bg_cols <- c(
  "Negative energy balance" = "#DCEEF7",  # light blue
  "Gut\nmicrobiome"          = "#E8F5E9",  # light green
  "Biology of aging"           = "#F8E0DE"   # light red
)

# --------------------------------
# Plot
# --------------------------------
p_forest <- ggplot2::ggplot(
  forest_df,
  ggplot2::aes(x = EFFECT_SIZE, y = ANALYTE_NAME, color = point_group)
) +
  ggplot2::geom_vline(xintercept = 0, linewidth = 0.4, color = "grey40") +
  ggplot2::geom_errorbar(
    ggplot2::aes(xmin = ci_lo, xmax = ci_hi),
    orientation = "y", width = 0, linewidth = 0.55
  ) +
  ggplot2::geom_point(size = 1.9, shape = 21, fill = "white", stroke = 0.8) +
  ggplot2::scale_color_manual(
    values = point_cols,
    labels = c("Increasing" = "Increased with CR",
               "Decreasing" = "Decreased with CR",
               "NS"         = "Not significant"),
    name   = NULL
  ) +
  ggplot2::guides(
    color = ggplot2::guide_legend(
      override.aes = list(shape = 21, fill = "white", size = 2.2,
                          stroke = 0.9, linewidth = 0.55)
    )
  ) +
  ggh4x::facet_nested(
    category + subgroup ~ FU_label,
    scales    = "free_y",
    space     = "free_y",
    nest_line = ggplot2::element_line(linewidth = 0.3, color = "grey50"),
    strip = ggh4x::strip_nested(
      text_y = list(
        ggplot2::element_text(size = 8, face = "bold", angle = -90,
                              margin = ggplot2::margin(l = 1, r = 1)),
        ggplot2::element_text(size = 6.5, face = "bold", angle = 0,
                              lineheight = 1.2,
                              margin = ggplot2::margin(l = 1, r = 1, t = 0.5, b = 0.5))
      ),
      background_y = list(
        ggplot2::element_rect(fill = cat_bg_cols["Negative energy balance"]),
        ggplot2::element_rect(fill = cat_bg_cols["Gut\nmicrobiome"]),
        ggplot2::element_rect(fill = cat_bg_cols["Biology of aging"]),
        ggplot2::element_rect(fill = "grey95")
      ),
      by_layer_y = TRUE
    )
  ) +
  ggplot2::scale_x_continuous(
    limits = c(-1, 2),
    breaks = seq(-1, 2, by = 0.5),
    labels = function(x) sprintf("%.1f", x)
  ) +
  ggplot2::labs(x = "Effect size (CR − AL)", y = NULL) +
  ggplot2::theme_bw(base_size = 10) +
  ggplot2::theme(
    strip.text.x         = ggplot2::element_text(size = 10, face = "bold"),
    axis.text.y          = ggplot2::element_text(size = 7, color = "grey20"),
    axis.text.x          = ggplot2::element_text(size = 8, angle = 60, hjust = 1, vjust = 1),
    panel.grid.major.y   = ggplot2::element_blank(),
    panel.grid.major     = ggplot2::element_blank(),
    panel.grid.minor     = ggplot2::element_blank(),
    legend.position      = "bottom",
    legend.text          = ggplot2::element_text(size = 11),
    legend.title         = ggplot2::element_text(size = 12, face = "bold"),
    legend.key.size      = ggplot2::unit(0.6, "cm"),
    panel.spacing.y      = ggplot2::unit(0.15, "lines"),
    panel.spacing.x      = ggplot2::unit(0.5, "lines")
  )

# # PDF
# ggplot2::ggsave(
#   "../Output/Manuscript/01_figs/Fig_MWAS_Forest.pdf",
#   p_forest,
#   width  = 5.5,
#   height = 5.5,
#   dpi    = 300
# )

# PNG
ggplot2::ggsave(
  "../Output/Manuscript/01_figs/Fig_3_MWAS_select22.png",
  p_forest,
  width  = 5.5,
  height = 5.5,
  dpi    = 300
)


# Source Data Fig 3
res_will_forest <- forest_df %>%
  dplyr::mutate(
    ANALYTE_NAME = as.character(ANALYTE_NAME),
    category     = stringr::str_replace_all(as.character(category), "\n", " "),
    subgroup     = stringr::str_replace_all(unname(as.character(subgroup)), "\n", " ")
  ) %>%
  dplyr::select(
    ANALYTE_NAME, category, subgroup,
    FU, FU_label,
    EFFECT_SIZE, SE, ci_lo, ci_hi,
    P_VALUE, BH_P_VALUE,
    is_sig, point_group
  ) %>%
  dplyr::arrange(category, subgroup, ANALYTE_NAME, FU)

write.csv(
  res_will_forest,
  "../Output/Manuscript/03_supplementary/SourceData_Fig_3_MWAS_select22.csv",
  row.names = FALSE
)




####################################
# Record the end time
####################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)
