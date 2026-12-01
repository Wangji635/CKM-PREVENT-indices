## =============================================================
## 13_stageE_revisions.R —— 阶段 E：投稿前审阅意见的修订分析
## 不改动主分析结果；每个变体在独立文件夹中运行（<ROOT>/CKM_stageE_<变体>_wd 与 CKM_project_stageE_<变体>）。
##
## 所有变体统一采用新的“主规格”：常规变量集合加入身高（height），使“有/无复合指数”的消融对比公平
## （TyG-WHtR、TyG-BRI、TyG-ABSI 需要身高）。
##
##  E1 cvd0314   : NHANES 2003–2014（心脏病+脑血管病死亡在这些周期有单独编码）→ 心血管死亡新主分析   05 06 07 10
##  E2 heartonly : NHANES 全部周期，心血管死亡仅定义为心脏病死亡（UCOD_LEADING=001）→ 敏感性         05 06 07 10
##  E3 full      : NHANES 全部周期（全因死亡新主分析）+ CHARLS 外部验证                              06 07 10 08
##  E4 early/late: CHARLS 区间删失死亡时间取区间最早端 / 最晚端（基于 E3 模型）                      04 08
##  E5 tg150     : 基于 E1，CKM 2 期甘油三酯阈值改为 ≥150 mg/dL（2026 AHA/ACC/ADA/ASN 指南）          05 10
## 另输出：各周期 UCOD_LEADING 分布、两种中位随访时间、TG 135 vs 150 分期一致性。
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")

.E <- new.env()
.E$main_wd   <- normalizePath(getwd(), winslash = "/")
.E$main_data <- DIR_DATA
.E$root      <- ROOT
.E$qc_dir    <- file.path(ROOT, "CKM_stageE_qc")
dir.create(.E$qc_dir, recursive = TRUE, showWarnings = FALSE)
if (!exists("STAGE_E_VARIANTS")) STAGE_E_VARIANTS <- c("E1", "E2", "E3", "E4", "E5")
.E$variants <- STAGE_E_VARIANTS
.E$status <- c()

.E$need <- file.path(.E$main_data, c("nhanes_analytic.rds", "charls_analytic.rds", "charls_analytic_allfasting.rds"))
if (!all(file.exists(.E$need))) stop("缺少主分析数据：", paste(.E$need[!file.exists(.E$need)], collapse = ", "))
.E$nh <- readRDS(.E$need[1])
.E$cyc0314 <- c("2003-2004","2005-2006","2007-2008","2009-2010","2011-2012","2013-2014")
stopifnot(all(c("cycle", "mortstat", "ucod", "status_cvd", "status_acm", "time") %in% names(.E$nh)))

## ---------- 0. 质控：死因编码、中位随访、TG 阈值分期一致性 ----------
.E$d <- .E$nh[.E$nh$mortstat %in% 1, ]
.E$ucod_tab <- as.data.frame.matrix(table(cycle = .E$d$cycle, ucod = ifelse(is.na(.E$d$ucod), "NA", sprintf("%03d", .E$d$ucod))))
readr::write_csv(cbind(cycle = rownames(.E$ucod_tab), .E$ucod_tab), file.path(.E$qc_dir, "qc_ucod_by_cycle_deaths.csv"))

.E$medfu <- function(d, lab) {
  rk <- survival::survfit(survival::Surv(d$time, d$mortstat %in% 0) ~ 1)
  data.frame(sample = lab, n = nrow(d), person_years = sum(d$time),
             median_fu_simple = median(d$time),
             median_fu_reverse_km = unname(summary(rk)$table["median"]),
             cvd_deaths_heart_cerebro = sum(d$status_cvd == 1), cvd_deaths_heart_only = sum(d$mortstat %in% 1 & d$ucod %in% 1),
             all_deaths = sum(d$status_acm == 1))
}
readr::write_csv(rbind(.E$medfu(.E$nh, "All cycles 2003-2018"),
                       .E$medfu(.E$nh[.E$nh$cycle %in% .E$cyc0314, ], "Cycles 2003-2014"),
                       .E$medfu(.E$nh[!.E$nh$cycle %in% .E$cyc0314, ], "Cycles 2015-2018")),
                 file.path(.E$qc_dir, "qc_followup_and_events.csv"))

.E$f150 <- deparse(ckm_stage)
.E$f150b <- sub("d$tg >= 135", "d$tg >= 150", .E$f150, fixed = TRUE)
if (identical(.E$f150, .E$f150b)) stop("functions.R 中没有找到 'd$tg >= 135'")
ckm_stage150 <- eval(parse(text = .E$f150b))
.E$st150 <- ckm_stage150(.E$nh, asian = FALSE)
.E$agree <- as.data.frame.matrix(table(TG135 = .E$nh$ckm_stage, TG150 = .E$st150))
readr::write_csv(cbind(TG135_stage = rownames(.E$agree), .E$agree, agreement = sum(.E$nh$ckm_stage == .E$st150) / nrow(.E$nh)),
                 file.path(.E$qc_dir, "qc_ckm_stage_tg135_vs_tg150_all_cycles.csv"))

## ---------- 工具函数 ----------
.E$setup <- function(name, nh_data = NULL, copy_from = NULL, patch_04_w = NULL) {
  wd <- file.path(.E$root, paste0("CKM_stageE_", name, "_wd")); proj <- file.path(.E$root, paste0("CKM_project_stageE_", name))
  for (d in c(file.path(wd, "R"), file.path(proj, "data"), file.path(proj, "results", "tables"), file.path(proj, "results", "models")))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  stopifnot(all(file.copy(list.files(file.path(.E$main_wd, "R"), full.names = TRUE), file.path(wd, "R"), overwrite = TRUE)))
  ## config: PROJ -> independent output folder
  cfg <- readLines(file.path(wd, "R", "00_config.R"), encoding = "UTF-8"); i <- grep("^PROJ\\s*<-", cfg)
  if (length(i) != 1) stop("00_config.R 中找不到唯一的 PROJ 行")
  cfg[i] <- paste0('PROJ   <- file.path(ROOT, "CKM_project_stageE_', name, '")   # stage E variant')
  con <- file(file.path(wd, "R", "00_config.R"), open = "w", encoding = "UTF-8"); writeLines(cfg, con); close(con)
  ## 07: add height to the routine feature set (applies to all stage E variants)
  s7 <- readLines(file.path(wd, "R", "07_ml_models.R"), encoding = "UTF-8"); j <- grep("^FEAT_CLIN <- c\\(", s7)
  if (length(j) != 1 || !grepl('"hdl","egfr")', s7[j], fixed = TRUE)) stop("07_ml_models.R 中 FEAT_CLIN 行与预期不符")
  s7[j] <- sub('"hdl","egfr")', '"hdl","egfr","height")', s7[j], fixed = TRUE)
  con <- file(file.path(wd, "R", "07_ml_models.R"), open = "w", encoding = "UTF-8"); writeLines(s7, con); close(con)
  ## 04: CHARLS interval-censored death time weight (0 = last contact, 1 = first wave reporting death; main = 0.5)
  if (!is.null(patch_04_w)) {
    s4 <- readLines(file.path(wd, "R", "04_charls_build.R"), encoding = "UTF-8")
    k <- grep("^dt_mid <- \\(last_alive \\+ first_dead_wave\\) / 2", s4)
    if (length(k) != 1) stop("04_charls_build.R 中 dt_mid 行与预期不符")
    s4[k] <- paste0("dt_mid <- last_alive + ", patch_04_w, " * (first_dead_wave - last_alive)   # stage E sensitivity")
    con <- file(file.path(wd, "R", "04_charls_build.R"), open = "w", encoding = "UTF-8"); writeLines(s4, con); close(con)
  }
  if (!is.null(copy_from)) {
    src <- file.path(.E$root, paste0("CKM_project_stageE_", copy_from))
    for (sd_ in c("data", file.path("results", "models"))) {
      fl <- list.files(file.path(src, sd_), full.names = TRUE)
      if (length(fl)) file.copy(fl, file.path(proj, sd_), overwrite = TRUE)
    }
  } else {
    file.copy(.E$need[2:3], file.path(proj, "data"), overwrite = TRUE)
  }
  if (!is.null(nh_data)) saveRDS(nh_data, file.path(proj, "data", "nhanes_analytic.rds"))
  list(name = name, wd = wd, proj = proj)
}
.E$run <- function(v, steps) {
  setwd(v$wd); on.exit(setwd(.E$main_wd), add = TRUE)
  for (.stE_step in steps) {
    key <- paste(v$name, .stE_step)
    cat("\n==============================\n>>> [Stage E:", v$name, "] Running", .stE_step, "\n==============================\n")
    .stE_t0 <- Sys.time()
    .stE_ok <- tryCatch({ source(.stE_step, echo = FALSE, encoding = "UTF-8"); TRUE },
                        error = function(e) { cat("\n!!! ERROR in", key, ":\n", conditionMessage(e), "\n"); FALSE })
    .E$status[key] <- if (.stE_ok) "finished" else "FAILED"
    cat(">>>", key, .E$status[key], "in", round(difftime(Sys.time(), .stE_t0, units = "mins"), 1), "min\n")
    writeLines(paste(names(.E$status), .E$status), file.path(.E$qc_dir, "stageE_status.txt"))
    if (!.stE_ok) break
  }
}

## ---------- E1：2003–2014 ----------
if ("E1" %in% .E$variants) {
  x <- .E$nh[.E$nh$cycle %in% .E$cyc0314, ]
  x$wt_fast <- x$wt_fast * 8 / 6                    # survey weights: 6 cycles instead of 8
  v1 <- .E$setup("cvd0314", nh_data = x)
  .E$run(v1, c("R/05_descriptive_association.R", "R/06_incremental_prevent.R", "R/07_ml_models.R", "R/10_ablation_within_stage.R"))
}
## ---------- E2：心脏病死亡（全部周期） ----------
if ("E2" %in% .E$variants) {
  x <- .E$nh
  x$status_cvd <- ifelse(x$mortstat %in% 0, 0L, ifelse(x$ucod %in% 1, 1L, 2L))
  v2 <- .E$setup("heartonly", nh_data = x)
  .E$run(v2, c("R/05_descriptive_association.R", "R/06_incremental_prevent.R", "R/07_ml_models.R", "R/10_ablation_within_stage.R"))
}
## ---------- E3：全部周期（全因死亡）+ CHARLS ----------
if ("E3" %in% .E$variants) {
  v3 <- .E$setup("full", nh_data = .E$nh)
  .E$run(v3, c("R/06_incremental_prevent.R", "R/07_ml_models.R", "R/10_ablation_within_stage.R", "R/08_external_validation_charls.R"))
}
## ---------- E4：CHARLS 死亡时间敏感性（需先完成 E3） ----------
if ("E4" %in% .E$variants) {
  if (!file.exists(file.path(.E$root, "CKM_project_stageE_full", "results", "models", "final_models_acm.rds")))
    stop("E4 需要 E3 的 final_models_acm.rds，请先运行 E3")
  v4a <- .E$setup("charls_early", copy_from = "full", patch_04_w = 0)
  .E$run(v4a, c("R/04_charls_build.R", "R/08_external_validation_charls.R"))
  v4b <- .E$setup("charls_late", copy_from = "full", patch_04_w = 1)
  .E$run(v4b, c("R/04_charls_build.R", "R/08_external_validation_charls.R"))
}
## ---------- E5：TG ≥150 分期（基于 E1） ----------
if ("E5" %in% .E$variants) {
  if (!file.exists(file.path(.E$root, "CKM_project_stageE_cvd0314", "data", "oof_ml_cvd.rds")))
    stop("E5 需要 E1 的 OOF 预测，请先运行 E1")
  x <- readRDS(file.path(.E$root, "CKM_project_stageE_cvd0314", "data", "nhanes_analytic.rds"))
  x$ckm_stage <- ckm_stage150(x, asian = FALSE)
  x$ckm_stage_noacr <- ckm_stage150(transform(x, kdigo = kdigo_noacr), asian = FALSE)
  v5 <- .E$setup("tg150", copy_from = "cvd0314")
  saveRDS(x, file.path(v5$proj, "data", "nhanes_analytic.rds"))
  .E$run(v5, c("R/05_descriptive_association.R", "R/10_ablation_within_stage.R"))
}
setwd(.E$main_wd)
writeLines(paste(names(.E$status), .E$status), file.path(.E$qc_dir, "stageE_status.txt"))
writeLines(capture.output(sessionInfo()), file.path(.E$qc_dir, "sessionInfo_stageE.txt"))
