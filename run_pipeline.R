## =============================================================
## run_pipeline.R -- reproduce all analyses in the order in which they were run for the manuscript.
##
## From the repository root:
##   Rscript run_pipeline.R                 (all stages)
##   Rscript run_pipeline.R E F G           (selected stages)
## Set the data root first, e.g. in a terminal:  export CKM_ROOT=/path/to/CKM_root
##   (Windows PowerShell:  $env:CKM_ROOT = "D:/CKM_root")
## or in R:  Sys.setenv(CKM_ROOT = "D:/CKM_root"); source("run_pipeline.R")
##
## Each stage runs in a fresh R process. Stages C and D produced outputs that were later
## superseded (by F and G3); they are included so that the full run history can be reproduced.
## Total run time is roughly 8-12 hours on a recent laptop.
## =============================================================
args <- commandArgs(trailingOnly = TRUE)
STAGES <- if (length(args)) toupper(args) else c("A", "B", "C", "D", "E", "F", "G")
stopifnot(all(STAGES %in% LETTERS[1:7]))
if (!file.exists("R/00_config.R")) stop("Run from the repository root (the folder that contains R/).")
if (!nzchar(Sys.getenv("CKM_ROOT"))) stop("Set the environment variable CKM_ROOT to the data root (see README).")

rscript <- file.path(R.home("bin"), "Rscript")
log_dir <- file.path(Sys.getenv("CKM_ROOT"), "pipeline_logs")
dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
for (s in STAGES) {
  f <- file.path("pipeline", paste0("stage_", s, ".R"))
  log <- file.path(log_dir, paste0("stage_", s, ".log"))
  cat(format(Sys.time()), "| stage", s, "| log:", log, "\n")
  rc <- system2(rscript, c("--no-save", "--no-restore", shQuote(f)), stdout = log, stderr = log)
  if (!identical(rc, 0L)) stop("Stage ", s, " failed (exit code ", rc, "). See ", log)
}
writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo_pipeline.txt"))
cat("All requested stages finished. Collect the figure inputs with figures/collect_figure_inputs.py (see README).\n")
