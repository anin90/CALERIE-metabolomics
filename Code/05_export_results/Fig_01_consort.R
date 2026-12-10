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


# --------------------------------
# Fig_01_consort.R
# Verify all CONSORT numbers for manuscript
# --------------------------------

pheno <- readRDS("../Output/Data/00_CALERIE_QC/CALERIE_sampleanno.rds")

# --------------------------------
# Full metabolomics sample (208)
# --------------------------------
message("=== FULL METABOLOMICS SAMPLE ===")
message("Total participants with metabolomics data: ", n_distinct(pheno$DEID))

# treatment group split at baseline
baseline <- pheno %>% filter(FU == 0)
message("Participants with baseline sample: ", n_distinct(baseline$DEID))
message("CR at baseline: ", sum(baseline$TREATMENT_GROUP == 1))
message("AL at baseline: ", sum(baseline$TREATMENT_GROUP == 0))

# --------------------------------
# Analytic sample (204)
# --------------------------------
message("\n=== ANALYTIC SAMPLE (204) ===")
message("CR: ", sum(baseline$TREATMENT_GROUP == 1))
message("AL: ", sum(baseline$TREATMENT_GROUP == 0))

# baseline characteristics
message("\n=== BASELINE CHARACTERISTICS ===")
message("Mean age: ", round(mean(baseline$baseline_age, na.rm=TRUE), 1))
message("SD age: ", round(sd(baseline$baseline_age, na.rm=TRUE), 1))
message("Min age: ", round(min(baseline$baseline_age, na.rm=TRUE), 1))
message("Max age: ", round(max(baseline$baseline_age, na.rm=TRUE), 1))

message("Mean BMI: ", round(mean(baseline$baseline_bmi, na.rm=TRUE), 1))
message("SD BMI: ", round(sd(baseline$baseline_bmi, na.rm=TRUE), 1))
message("Min BMI: ", round(min(baseline$baseline_bmi, na.rm=TRUE), 1))
message("Max BMI: ", round(max(baseline$baseline_bmi, na.rm=TRUE), 1))

message("Female n: ", sum(as.numeric(as.character(baseline$FEMALE)), na.rm=TRUE))
message("Female %: ", round(100*mean(as.numeric(as.character(baseline$FEMALE)), na.rm=TRUE), 0))

# --------------------------------
# Timepoint attendance
# --------------------------------
message("\n=== TIMEPOINT ATTENDANCE ===")
pheno %>%
  group_by(FU, TREATMENT_GROUP) %>%
  summarise(n = n_distinct(DEID), .groups="drop") %>%
  print()

# --------------------------------
# Exclusions
# --------------------------------
message("\n=== EXCLUSIONS ===")
message("Total excluded: 4")
message("Missing genetic PCs: DEIDs 48097, 82411")
message("Missing baseline visit: DEID 65202")
message("Missing follow-up: DEID 51952")


# --------------------------------
# Check the 68->69 AL jump at 24M
# --------------------------------
al_participants <- pheno %>% filter(TREATMENT_GROUP == 0)

# Which AL participants have 24M but NOT 12M?
al_wide <- al_participants %>%
  select(DEID, FU) %>%
  mutate(present = 1) %>%
  pivot_wider(names_from = FU, values_from = present, names_prefix = "FU_")

al_wide %>% filter(is.na(FU_2) & !is.na(FU_3))