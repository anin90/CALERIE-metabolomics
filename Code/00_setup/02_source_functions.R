################################################
# Source project functions
################################################

# load functions
source(file.path(code_dir, "functions", "safe_write.R"))
source(file.path(code_dir, "functions", "fetch_refmet_api.R"))
source(file.path(code_dir, "functions", "make_external_calerie_tstat_plot.R"))
# source(file.path(code_dir, "functions", "add_metabolon_pathway_short.R"))

# TRACK analysis framework
track_dir <- file.path(code_dir, "functions", "track-1.1.1-single-analyte-May0826")
source(file.path(track_dir, "analysis_helpers.R"))
source(file.path(track_dir, "validation_helpers.R"))
source(file.path(track_dir, "reporting_helpers.R"))
source(file.path(track_dir, "plotting_helpers.R"))

# main.R sources helpers with relative paths internally,
# so we temporarily switch wd to track_dir before sourcing it
old_wd <- getwd()  # captures Project1/Code/ before switching to track_dir
setwd(track_dir)
source("main.R")
setwd(old_wd)      # restores to Project1/Code/
rm(old_wd)
