################################################
# Run all CALERIE Project1 analyses
#
# Scripts for platforms and analyses not reported in this manuscript
# (lipidome, NMR, exploratory xx_ scripts, and external profiles that
# did not enter the concordance analysis) are commented out here and
# excluded from this repository by .gitignore.
################################################

start_time <- proc.time()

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

# ----------------------------------------------
# Switches: set TRUE/FALSE depending on what you want
# ----------------------------------------------

RUN_ALL <- TRUE   # signals child scripts not to clear the environment

# run CALERIE MWAS
run_prepare_calerie      <- TRUE
run_primary_calerie      <- TRUE

# Lipidome and NMR. Off by default: this manuscript is the metabolome, and
# these scripts are a separate strand that nothing downstream of them
# depends on. Leaving them in the default run means every metabolomics
# rebuild also pays for them, and a failure there stops the run before the
# figures and tables are written.
run_lipidome_nmr         <- FALSE

# run CALERIE vs External
run_prepare_external     <- TRUE
run_compare_external     <- TRUE

# export results
run_export_results     <- TRUE

# ----------------------------------------------
# Prepare CALERIE data
# ----------------------------------------------

if (run_prepare_calerie) {
  message("\n==============================")
  message("Preparing CALERIE data")
  message("==============================\n")

  source(file.path(code_dir, "01_prepare_calerie", "00_prep_metabolome.R"))

  if (run_lipidome_nmr) {
    # source(file.path(code_dir, "01_prepare_calerie", "01_prep_lipidome.R"))
    # source(file.path(code_dir, "01_prepare_calerie", "02_prep_nmr.R"))
  }
}

# ----------------------------------------------
# Primary CALERIE analyses
# ----------------------------------------------

if (run_primary_calerie) {
  message("\n==============================")
  message("Running primary CALERIE analyses")
  message("==============================\n")

  source(file.path(code_dir, "02_primary_calerie_analysis", "00_was_metabolome.R"))

  if (run_lipidome_nmr) {
    # source(file.path(code_dir, "02_primary_calerie_analysis", "01_was_lipidome.R"))
    # source(file.path(code_dir, "02_primary_calerie_analysis", "02_was_nmr.R"))
    # source(file.path(code_dir, "02_primary_calerie_analysis", "xx_plot_lipidome.R"))
  }
}

# ----------------------------------------------
# Prepare external signatures
# ----------------------------------------------

if (run_prepare_external) {
  message("\n==============================")
  message("Preparing external signatures")
  message("==============================\n")

  # non-human data
  # source(file.path(code_dir, "03_external_prepare", "01_prepare_AbouElhassan2025.R"))
  # source(file.path(code_dir, "03_external_prepare", "04_prepare_Jankowski2025.R"))

  # human data (but not used in paper)
  # source(file.path(code_dir, "03_external_prepare", "10_prepare_Monti2026.R")) #NECS
  # source(file.path(code_dir, "03_external_prepare", "13_prepare_Olsen2026.R")) #Exercise
  # source(file.path(code_dir, "03_external_prepare", "14_prepare_Cao2026.R"))   # Frailty, LE8
  # source(file.path(code_dir, "03_external_prepare", "15_prepare_Cala2018.R"))  # Cachexia
  # source(file.path(code_dir, "03_external_prepare", "16_prepare_More2024.R"))  # Cachexia

  # human data (but goes into paper)
  source(file.path(code_dir, "03_external_prepare", "00_prepare_CALERIE2026.R"))
  source(file.path(code_dir, "03_external_prepare", "02_prepare_Darst2019.R"))
  source(file.path(code_dir, "03_external_prepare", "03_prepare_Bunning2019.R"))
  source(file.path(code_dir, "03_external_prepare", "05_prepare_Ghosh2024.R"))
  source(file.path(code_dir, "03_external_prepare", "06_prepare_Sebastiani2024.R"))
  source(file.path(code_dir, "03_external_prepare", "07_prepare_Li2026.R"))
  source(file.path(code_dir, "03_external_prepare", "08_prepare_Morze2022.R"))
  source(file.path(code_dir, "03_external_prepare", "09_prepare_Sekula2015.R"))
  source(file.path(code_dir, "03_external_prepare", "11_prepare_Wang2023.R"))
  source(file.path(code_dir, "03_external_prepare", "12_prepare_Tessier2024.R"))


  # Add later:
  # source(file.path(code_dir, "03_external_prepare", "11_prepare_Kojouri2022_exercise.R"))
}

# ----------------------------------------------
# Compare external signatures with CALERIE
# ----------------------------------------------

if (run_compare_external) {
  message("\n==============================")
  message("Comparing external signatures with CALERIE")
  message("==============================\n")

  source(file.path(code_dir, "04_external_compare", "01_CalerieMWAS_vs_ExternalMWAS.R"))
  source(file.path(code_dir, "04_external_compare", "02_InterSignCorr.R"))
  source(file.path(code_dir, "04_external_compare", "03_PartialCorr.R"))

}

# ----------------------------------------------
# Export results for manuscript
# ----------------------------------------------

if (run_export_results) {
  message("\n==============================")
  message("Exporting results for manuscript")
  message("==============================\n")

  # main figures
  source(file.path(code_dir, "05_export_results", "Fig_01_consort.R"))        # Fig. 1
  source(file.path(code_dir, "05_export_results", "Fig_02_MWAS_volcano.R"))   # Fig. 2
  source(file.path(code_dir, "05_export_results", "Fig_03_MWAS_forest.R"))    # Fig. 3
  source(file.path(code_dir, "05_export_results", "Fig_04_MCA.R"))            # Fig. 4

  # supplementary figures
  source(file.path(code_dir, "05_export_results", "SF_02_PERMANOVA.R"))       # Supp Fig. 2
  source(file.path(code_dir, "05_export_results", "SF_03_MWAS_pathway.R"))    # Supp Figs. 3
  source(file.path(code_dir, "05_export_results", "SF_04_05_OverlapBias.R"))  # Supp Figs. 4 and 5
  source(file.path(code_dir, "05_export_results", "SF_06_MCA_InterSig.R"))    # Supp Fig. 6
  # the IV results are reported in Supplementary Table 3b, not as a figure
  # source(file.path(code_dir, "05_export_results", "SF_xx_MWAS_ivreg.R"))
  # source(file.path(code_dir, "05_export_results", "SF_xx_MCA_corrPlots.R"))
  # source(file.path(code_dir, "05_export_results", "SF_xx_MWAS_trajectory.R"))
  # source(file.path(code_dir, "05_export_results", "SF_xx_MWAS_vs_LIMMA.R"))
  # source(file.path(code_dir, "05_export_results", "SF_xx_MCA_signHeatmap.R"))
  # source(file.path(code_dir, "05_export_results", "SF_xx_Story.R"))

  # supplementary tables
  source(file.path(code_dir, "05_export_results", "ST_03_MWAS.R"))           # Supp Table 2
  source(file.path(code_dir, "05_export_results", "ST_04_MCA.R"))            # Supp Table 3

}

# ----------------------------------------------
# Done
# ----------------------------------------------

message("\n==============================")
message("Finished 99_run_all.R")
message("==============================\n")

print(proc.time() - start_time)
