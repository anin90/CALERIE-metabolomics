################################################
# Project paths — absolute
################################################

# project_root <- "/Users/as8146/Library/CloudStorage/OneDrive-ColumbiaUniversityIrvingMedicalCenter(2)/GCC - Anirudh_Sridharan/Projects/CALERIE/Project1"
project_root <- "/Users/as8146/Library/CloudStorage/OneDrive2-ColumbiaUniversityIrvingMedicalCenter/GCC - Anirudh_Sridharan/Projects/CALERIE/Project1"

code_dir   <- file.path(project_root, "Code")
data_dir   <- file.path(project_root, "Data")
output_dir <- file.path(project_root, "Output")

fig_dir                <- file.path(output_dir, "Figures")
rds_dir                <- file.path(output_dir, "Data")
external_sig_dir       <- file.path(rds_dir, "02_external_signatures")
external_sig_cache_dir <- file.path(external_sig_dir, "cache")
calerie_cache_dir      <- file.path(rds_dir, "01_CALERIE_primary", "cache")