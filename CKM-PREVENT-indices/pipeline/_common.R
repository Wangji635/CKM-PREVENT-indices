## Shared helper for the stage scripts. Each stage is run from the repository root
## (the folder that contains R/), exactly as the original analysis was run.
if (!file.exists("R/00_config.R")) stop("Run from the repository root (the folder that contains R/).")
if (!nzchar(Sys.getenv("CKM_ROOT"))) stop("Set the environment variable CKM_ROOT to the data root (see README).")

run_step <- function(script, label = script) {
  cat("\n==============================\n>>> Running", label, "\n==============================\n")
  t0 <- Sys.time()
  ok <- tryCatch({ source(script, echo = FALSE, encoding = "UTF-8"); TRUE },
                 error = function(e) { cat("\n!!! ERROR in", label, ":\n", conditionMessage(e), "\n"); FALSE })
  cat(">>>", label, if (ok) "finished" else "FAILED", "in", round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
  if (!ok) stop("Stopped at ", label)
  invisible(ok)
}
