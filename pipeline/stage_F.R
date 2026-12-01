## Stage F: curve data for Figure 5 and Figures S1/S6 from the stage E variants cvd0314 and full.  ~5-10 min
source("pipeline/_common.R", encoding = "UTF-8")
main_wd <- normalizePath(getwd(), winslash = "/")
root <- Sys.getenv("CKM_ROOT")
for (v in c("cvd0314", "full")) {
  wd <- file.path(root, paste0("CKM_stageE_", v, "_wd"))
  if (!file.exists(file.path(wd, "R", "11_export_figdata.R"))) stop("Stage E working copy not found: ", wd)
  setwd(wd)
  ok <- tryCatch({ run_step("R/11_export_figdata.R", paste0("11_export_figdata.R [", v, "]")); TRUE },
                 finally = setwd(main_wd))
}
