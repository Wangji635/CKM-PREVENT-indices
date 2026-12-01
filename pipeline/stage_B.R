## Stage B: ablation and within-stage heterogeneity (original specification), CHARLS cohort, external validation.  ~30-60 min
source("pipeline/_common.R", encoding = "UTF-8")
for (s in c("R/10_ablation_within_stage.R", "R/04_charls_build.R", "R/08_external_validation_charls.R"))
  run_step(s)
