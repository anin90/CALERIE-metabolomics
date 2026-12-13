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

library(ComplexHeatmap)
library(circlize)
library(grid)


################################################
# Load standardized objects for comparison
################################################

calerie_fast_sig <- readRDS("../Output/Data/01_CALERIE_primary/CALERIE_FASTomicsWAS_refmet_tstats.rds")
abou_CR_sig <- readRDS("../Output/Data/02_external_signatures/AbouElhassan2025_Fig4A_CR_signature_refmet_1per.rds")
darst_age_sig <- readRDS("../Output/Data/02_external_signatures/Darst2019_age_signature_refmet_1per.rds")
bunning_age_res <- readRDS("../Output/Data/02_external_signatures/Bunning2019_adult_age_signature_refmet_1per.rds")
jankowski_age_sig <- readRDS("../Output/Data/02_external_signatures/Jankowski2025_mouse_serum_age_signature_refmet_1per.rds")
ghosh_gfr_sig <- readRDS("../Output/Data/02_external_signatures/Ghosh2024_gfr_kidney_signature_refmet_1per.rds")
seb_age_sig <- readRDS("../Output/Data/02_external_signatures/Sebastiani2024_LLFS_age_signature_refmet_1per.rds")


################################################
# Vanilla ComplexHeatmap UpSet with CALERIE-colored intersections
################################################

# --------------------------------
# Build list of metabolite sets
# --------------------------------

metabolite_sets_vec <- list(
  `CALERIE human CR` = unique(calerie_fast_sig$refmet_standardized_name),
  `Abou rhesus CR` = unique(abou_CR_sig$refmet_standardized_name),
  `Darst human age` = unique(darst_age_sig$refmet_standardized_name),
  `Bunning human age` = unique(bunning_age_res$refmet_standardized_name),
  `Jankowski mouse age` = unique(jankowski_age_sig$refmet_standardized_name),
  `Ghosh human GFR` = unique(ghosh_gfr_sig$refmet_standardized_name),
  `Sebastiani human age` = unique(seb_age_sig$refmet_standardized_name)
)

# remove NA / empty
metabolite_sets_vec <- lapply(
  metabolite_sets_vec,
  function(x) unique(x[!is.na(x) & x != ""])
)

# --------------------------------
# Make combination matrix
# --------------------------------

m <- ComplexHeatmap::make_comb_mat(
  metabolite_sets_vec,
  mode = "distinct"
)

# --------------------------------
# Order intersections by descending size
# --------------------------------

# m <- m[order(ComplexHeatmap::comb_size(m), decreasing = TRUE)]
# 
# # optional: keep only top N intersections
# top_n_intersections <- 30
# m <- m[
#   seq_len(min(top_n_intersections, length(ComplexHeatmap::comb_size(m))))
# ]

# --------------------------------
# Make combination matrix
# --------------------------------

m <- ComplexHeatmap::make_comb_mat(
  metabolite_sets_vec,
  mode = "distinct"
)

# --------------------------------
# Explicitly define descending intersection order
# --------------------------------

top_n_intersections <- 30

comb_order <- order(
  ComplexHeatmap::comb_size(m),
  decreasing = TRUE
)

comb_order <- comb_order[
  seq_len(
    min(top_n_intersections, length(comb_order))
  )
]

# keep only top N combinations
m <- m[comb_order]

# after subsetting, force display order again
comb_order_plot <- order(
  ComplexHeatmap::comb_size(m),
  decreasing = TRUE
)

# --------------------------------
# Identify intersections containing CALERIE
# --------------------------------

set_names <- ComplexHeatmap::set_name(m)

calerie_index <- which(set_names == "CALERIE human CR")
stopifnot(length(calerie_index) == 1)

comb_names <- ComplexHeatmap::comb_name(m)

includes_calerie <- substr(
  comb_names,
  calerie_index,
  calerie_index
) == "1"

# colors
col_with_calerie <- "#D55E00"
col_without_calerie <- "#BDBDBD"
dot_with_calerie <- "#D55E00"
dot_without_calerie <- "#5C5C5C"
bg_dot_col <- "#D9D9D9"

top_bar_cols <- ifelse(includes_calerie, col_with_calerie, col_without_calerie)
active_dot_cols <- ifelse(includes_calerie, dot_with_calerie, dot_without_calerie)


# --------------------------------
# Draw UpSet
# --------------------------------

png(
  "../Output/Figures/02_external_signatures/00_QC/CALERIE_vs_External_RefMet_metabolite_overlap.png",
  width = 12,
  height = 7,
  units = "in",
  res = 300
)

ht <- ComplexHeatmap::UpSet(
  m,
  pt_size = unit(3.8, "mm"),
  lwd = 2,
  comb_col = active_dot_cols,   # active dots + connecting lines
  comb_order = comb_order_plot,
  bg_col = bg_dot_col,          # inactive dots
  set_order = c(
    "Ghosh human GFR",
    "Darst human age",
    "CALERIE human CR",
    "Sebastiani human age",
    "Bunning human age",
    "Jankowski mouse age",
    "Abou rhesus CR"
  ),
  top_annotation = HeatmapAnnotation(
    `Intersection size` = anno_barplot(
      ComplexHeatmap::comb_size(m),
      gp = gpar(fill = top_bar_cols, col = NA),
      border = FALSE,
      add_numbers = TRUE,
      numbers_rot = 45,
      numbers_gp = gpar(fontsize = 9),
      height = grid::unit(8.5, "cm")
    ),
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 12, fontface = "plain")
  ),
  right_annotation = rowAnnotation(
    `Set size` = anno_barplot(
      ComplexHeatmap::set_size(m),
      gp = gpar(fill = "#636363", col = NA),
      border = FALSE,
      width = unit(2.2, "cm")
    ),
    annotation_name_gp = gpar(fontsize = 12)
  ),
  column_title = "RefMet metabolite overlap across CALERIE and external signatures",
  column_title_gp = gpar(fontsize = 16, fontface = "bold"),
  row_names_gp = gpar(fontsize = 11),
  row_names_side = "left"
)

draw(
  ht,
  padding = unit(c(5, 5, 5, 5), "mm"),
  heatmap_legend_side = "bottom",
  annotation_legend_side = "bottom"
)

# manual legend
grid::grid.text(
  "Orange = intersections that include CALERIE; grey = intersections that do not",
  x = unit(0.5, "npc"),
  y = unit(0.02, "npc"),
  gp = gpar(fontsize = 10)
)

safe_dev_off()






#################################
# Record the end time
#################################
end_time <- proc.time()
time_taken <- end_time - start_time
print(time_taken)