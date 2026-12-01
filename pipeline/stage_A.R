## Stage A: NHANES cohort, associations, incremental value, machine learning (original specification),
## sensitivity analyses, and the CHARLS variable dictionary.  ~1-3 h
source("pipeline/_common.R", encoding = "UTF-8")
for (s in c("R/01_nhanes_download_extra.R", "R/02_nhanes_build.R", "R/03_charls_inspect.R",
            "R/05_descriptive_association.R", "R/06_incremental_prevent.R", "R/07_ml_models.R", "R/09_sensitivity.R"))
  run_step(s)
