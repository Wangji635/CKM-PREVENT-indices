## Stage G: supplementary analyses on top of stage E:
##   G1  CHARLS ablation (locked NHANES model without indices applied to CHARLS)
##   G2  Tables S3a/S4b re-run on NHANES 2003-2014
##   G3a/G3b  exclusion of baseline self-reported cancer (Table S5)
## Requires stage E.  ~2.5-4 h
source("pipeline/_common.R", encoding = "UTF-8")
STAGE_G_PARTS <- c("G1", "G2", "G3a", "G3b")
run_step("R/14_stageG_revisions.R")
st <- file.path(Sys.getenv("CKM_ROOT"), "CKM_stageG_qc", "stageG_status.txt")
if (file.exists(st) && any(grepl("FAILED|running", readLines(st)))) stop("A stage G part failed; see ", st)
