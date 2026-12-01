## =============================================================
## 12_sens_exclude_cancer.R —— 阶段 D 敏感性分析：排除基线自报恶性肿瘤者
## Sensitivity analysis: exclude NHANES participants with self-reported cancer/malignancy
## at baseline (MCQ220 = 1), then re-run the NHANES analyses (05, 06, 07, 10) and the
## CHARLS external validation (08) with models re-trained on the cancer-free NHANES sample.
##
## 不改动任何分析设定；不覆盖主分析结果。所有输出写到独立文件夹：
##   <ROOT>/CKM_sens_nocancer_wd        （脚本工作副本）
##   <ROOT>/CKM_project_sens_nocancer   （数据与结果）
## CHARLS 样本保持不变（CHARLS 构建脚本没有肿瘤变量）。
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")

.SD <- new.env()
.SD$main_wd   <- normalizePath(getwd(), winslash = "/")
.SD$main_data <- DIR_DATA
.SD$sens_wd   <- file.path(ROOT, "CKM_sens_nocancer_wd")
.SD$sens_proj <- file.path(ROOT, "CKM_project_sens_nocancer")
.SD$sens_data <- file.path(.SD$sens_proj, "data")
.SD$sens_tab  <- file.path(.SD$sens_proj, "results", "tables")
.SD$sens_res  <- file.path(.SD$sens_proj, "results")

.SD$need <- file.path(.SD$main_data, c("nhanes_analytic.rds", "charls_analytic.rds", "charls_analytic_allfasting.rds"))
if (!file.exists(.SD$need[1])) stop("找不到主分析的 nhanes_analytic.rds：", .SD$need[1], "\n请确认在阶段 A/B 跑通的工作副本里运行。")
if (!all(file.exists(.SD$need[2:3]))) warning("CHARLS 数据缺失，08 外部验证将跳过：", paste(.SD$need[2:3][!file.exists(.SD$need[2:3])], collapse = ", "))

## ---------- 1. 读取 NHANES 原始 MCQ 文件中的 MCQ220（Ever told you had cancer or malignancy） ----------
.SD$folders <- c("2003-2004","2005-2006","2007-2008","2009-2010","2011-2012","2013-2014","2015-2016","2017-2018")
.SD$sfx     <- c("C","D","E","F","G","H","I","J")
.SD$mcq <- dplyr::bind_rows(lapply(seq_along(.SD$folders), function(i) {
  fl  <- list.files(file.path(NHANES_RAW, .SD$folders[i]), pattern = "\\.xpt$", ignore.case = TRUE, full.names = TRUE)
  hit <- fl[toupper(tools::file_path_sans_ext(basename(fl))) == paste0("MCQ_", .SD$sfx[i])]
  if (!length(hit)) stop("缺少 MCQ 文件：", .SD$folders[i], " (MCQ_", .SD$sfx[i], ".xpt)")
  d <- haven::zap_labels(haven::read_xpt(hit[1]))
  if (!"MCQ220" %in% names(d)) stop("MCQ220 不在 ", basename(hit[1]), " 中")
  data.frame(id = as.numeric(d$SEQN), mcq220 = as.numeric(d$MCQ220), cycle_mcq = .SD$folders[i])
}))
stopifnot(!anyDuplicated(.SD$mcq$id))

nh_main <- readRDS(.SD$need[1])
nh_main <- dplyr::left_join(nh_main, .SD$mcq[, c("id", "mcq220")], by = "id")
nh_main$cancer_hx <- as.integer(nh_main$mcq220 %in% 1)

cnt <- function(d) c(n = nrow(d), cvd_deaths = sum(d$status_cvd == 1), other_deaths = sum(d$status_cvd == 2),
                     all_deaths = sum(d$status_acm == 1))
.SD$flow <- rbind(
  data.frame(step = "Main analytic sample", t(cnt(nh_main))),
  data.frame(step = "Self-reported cancer/malignancy at baseline (MCQ220 = 1): excluded", t(cnt(nh_main[nh_main$cancer_hx == 1, ]))),
  data.frame(step = "MCQ220 missing / refused / don't know (kept)", t(cnt(nh_main[!nh_main$mcq220 %in% c(1, 2), ]))),
  data.frame(step = "Sensitivity sample: no baseline cancer", t(cnt(nh_main[nh_main$cancer_hx == 0, ]))))
## cancer deaths (UCOD_LEADING = 2) for context
.SD$flow$cancer_deaths <- c(sum(nh_main$ucod %in% 2), sum(nh_main$ucod[nh_main$cancer_hx == 1] %in% 2),
                            sum(nh_main$ucod[!nh_main$mcq220 %in% c(1, 2)] %in% 2), sum(nh_main$ucod[nh_main$cancer_hx == 0] %in% 2))
print(.SD$flow, row.names = FALSE)
.SD$stage_tab <- as.data.frame(table(ckm_stage = nh_main$ckm_stage, cancer_hx = nh_main$cancer_hx))

nh_sens <- nh_main[nh_main$cancer_hx == 0, ]
nh_sens$mcq220 <- NULL; nh_sens$cancer_hx <- NULL
rm(nh_main)

## ---------- 2. 建立独立的工作副本与输出文件夹 ----------
dir.create(file.path(.SD$sens_wd, "R"), recursive = TRUE, showWarnings = FALSE)
dir.create(.SD$sens_data, recursive = TRUE, showWarnings = FALSE)
dir.create(.SD$sens_tab, recursive = TRUE, showWarnings = FALSE)
stopifnot(all(file.copy(list.files("R", full.names = TRUE), file.path(.SD$sens_wd, "R"), overwrite = TRUE)))
.SD$cfg <- readLines("R/00_config.R", encoding = "UTF-8")
.SD$i <- grep("^PROJ\\s*<-", .SD$cfg)
if (length(.SD$i) != 1) stop("00_config.R 中找不到唯一的 PROJ <- ... 行")
.SD$cfg[.SD$i] <- 'PROJ   <- file.path(ROOT, "CKM_project_sens_nocancer")   # stage D: sensitivity copy'
.SD$con <- file(file.path(.SD$sens_wd, "R", "00_config.R"), open = "w", encoding = "UTF-8")
writeLines(.SD$cfg, .SD$con); close(.SD$con)

saveRDS(nh_sens, file.path(.SD$sens_data, "nhanes_analytic.rds"))
for (f in .SD$need[2:3]) if (file.exists(f)) file.copy(f, .SD$sens_data, overwrite = TRUE)
readr::write_csv(.SD$flow, file.path(.SD$sens_tab, "sensD_flow_exclude_cancer.csv"))
readr::write_csv(.SD$stage_tab, file.path(.SD$sens_tab, "sensD_cancer_by_ckm_stage.csv"))
rm(nh_sens)

## ---------- 3. 在工作副本中按原顺序重跑 05 -> 06 -> 07 -> 10 -> 08 ----------
.SD$steps <- c("R/05_descriptive_association.R", "R/06_incremental_prevent.R", "R/07_ml_models.R",
               "R/10_ablation_within_stage.R", "R/08_external_validation_charls.R")
if (!all(file.exists(file.path(.SD$sens_data, c("charls_analytic.rds", "charls_analytic_allfasting.rds")))))
  .SD$steps <- setdiff(.SD$steps, "R/08_external_validation_charls.R")
.SD$status <- c()
setwd(.SD$sens_wd)
for (.sensD_step in .SD$steps) {
  cat("\n==============================\n>>> [Stage D, no-cancer sample] Running", .sensD_step, "\n==============================\n")
  .sensD_t0 <- Sys.time()
  .sensD_ok <- tryCatch({ source(.sensD_step, echo = FALSE, encoding = "UTF-8"); TRUE },
                        error = function(e) { cat("\n!!! ERROR in", .sensD_step, ":\n", conditionMessage(e), "\n"); FALSE })
  .SD$status[.sensD_step] <- if (.sensD_ok) "finished" else "FAILED"
  cat(">>>", .sensD_step, .SD$status[.sensD_step], "in", round(difftime(Sys.time(), .sensD_t0, units = "mins"), 1), "min\n")
  if (!.sensD_ok && .sensD_step %in% c("R/05_descriptive_association.R", "R/06_incremental_prevent.R", "R/07_ml_models.R")) break
}
setwd(.SD$main_wd)
writeLines(paste(names(.SD$status), .SD$status), file.path(.SD$sens_res, "stageD_status.txt"))
writeLines(capture.output(sessionInfo()), file.path(.SD$sens_res, "sessionInfo_stageD.txt"))
