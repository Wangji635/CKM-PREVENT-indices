## Stage E: final analysis specification (routine variables include height), run as independent variants:
##   E1 cvd0314  NHANES 2003-2014, CVD death (primary CVD analysis)
##   E2 heartonly  heart-disease death in all cycles (sensitivity)
##   E3 full     NHANES 2003-2018, all-cause death, CHARLS external validation (primary all-cause analysis)
##   E4 charls_early / charls_late  CHARLS death dates at the start / end of the interval
##   E5 tg150    stage-2 triglyceride threshold of 150 mg/dL
## Requires stages A and B.  ~2-3 h
source("pipeline/_common.R", encoding = "UTF-8")
STAGE_E_VARIANTS <- c("E1", "E2", "E3", "E4", "E5")
run_step("R/13_stageE_revisions.R")
st <- file.path(Sys.getenv("CKM_ROOT"), "CKM_stageE_qc", "stageE_status.txt")
if (file.exists(st) && any(grepl("FAILED", readLines(st)))) stop("A stage E variant failed; see ", st)
