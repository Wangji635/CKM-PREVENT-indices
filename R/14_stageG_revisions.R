## =============================================================
## 14_stageG_revisions.R —— 阶段 G：复核意见的补充分析（在阶段 E 的结果之上运行）
## 不改动主分析和阶段 E 的任何结果；所有输出写到新的独立文件夹：
##   <ROOT>/CKM_project_stageG_charls_ablation   G1
##   <ROOT>/CKM_project_stageG_sens0314          G2
##   <ROOT>/CKM_project_stageG_nocancer0314      G3a
##   <ROOT>/CKM_project_stageG_nocancer_full     G3b
##   <ROOT>/CKM_stageG_qc                         状态与运行信息
##
##  G1  CHARLS 消融：把 E3（全部周期、含身高）的“不含指数的 CKM-ISS”锁定后原样应用于 CHARLS，
##      与完整 CKM-ISS、再校准 PREVENT 做配对比较（5 年和 8 年）；主样本 + 死亡日期取区间起点/终点 + 不限空腹样本。
##  G2  补充表 S3a、S4b 的新设定版本：在 E1 数据（NHANES 2003–2014）上重跑 09_sensitivity.R。
##  G3  补充表 S5 的新设定版本：排除基线自报恶性肿瘤者后
##      G3a 2003–2014 + 心血管死亡（05 06 07[cvd] 10[cvd]）
##      G3b 全部周期 + 全因死亡 + CHARLS（05 07[acm] 10[acm] 08；折分配与 06 完全相同）
##  所有机器学习均使用新的主规格：常规变量加入 height（与阶段 E 相同）。
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")

.G <- new.env()
.G$main_wd   <- normalizePath(getwd(), winslash = "/")
.G$main_data <- DIR_DATA
.G$root      <- ROOT
.G$qc_dir    <- file.path(ROOT, "CKM_stageG_qc")
dir.create(.G$qc_dir, recursive = TRUE, showWarnings = FALSE)
if (!exists("STAGE_G_PARTS")) STAGE_G_PARTS <- c("G1", "G2", "G3a", "G3b")
.G$parts  <- STAGE_G_PARTS
.G$status <- c()
.G$write_status <- function() writeLines(paste(names(.G$status), .G$status), file.path(.G$qc_dir, "stageG_status.txt"))
if (file.exists(file.path(.G$qc_dir, "stageG_status.txt"))) {           # 保留之前运行的状态（只重跑失败部分时）
  old <- readLines(file.path(.G$qc_dir, "stageG_status.txt")); old <- old[nzchar(old)]
  .G$status <- setNames(sub("^.* ", "", old), sub(" [^ ]+$", "", old))
}

.G$E1 <- file.path(ROOT, "CKM_project_stageE_cvd0314")
.G$E3 <- file.path(ROOT, "CKM_project_stageE_full")
.G$E3wd <- file.path(ROOT, "CKM_stageE_full_wd")
.G$need <- c(file.path(.G$E1, "data", "nhanes_analytic.rds"),
             file.path(.G$E3, "data", c("nhanes_analytic.rds", "folds_nhanes.rds", "oof_ml_acm.rds", "oof_ablation_acm.rds",
                                        "charls_analytic.rds", "charls_analytic_allfasting.rds", "charls_external_preds_acm.rds")),
             file.path(.G$E3, "results", "models", c("feature_spec.rds", "final_models_acm.rds")),
             file.path(.G$E3wd, "R", "07_ml_models.R"),
             file.path(.G$main_data, c("nhanes_analytic.rds", "charls_analytic.rds", "charls_analytic_allfasting.rds")))
if (!all(file.exists(.G$need))) stop("阶段 G 需要阶段 E（E1、E3）的结果，缺少：\n", paste(.G$need[!file.exists(.G$need)], collapse = "\n"))

## ---------- 工具：建立独立工作副本（与阶段 E 相同的做法） ----------
.G$writeL <- function(x, f) { con <- file(f, open = "w", encoding = "UTF-8"); writeLines(x, con); close(con) }
.G$setup <- function(name, nh_data, charls_from = NULL, tasks = c("cvd", "acm")) {
  wd <- file.path(.G$root, paste0("CKM_stageG_", name, "_wd")); proj <- file.path(.G$root, paste0("CKM_project_stageG_", name))
  for (d in c(file.path(wd, "R"), file.path(proj, "data"), file.path(proj, "results", "tables"), file.path(proj, "results", "models")))
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  src <- list.files(file.path(.G$main_wd, "R"), pattern = "^(0[0-9]|1[0-2])_.*\\.R$|^functions\\.R$", full.names = TRUE)
  stopifnot(all(file.copy(src, file.path(wd, "R"), overwrite = TRUE)))
  ## 00: PROJ -> 独立输出文件夹
  cfg <- readLines(file.path(wd, "R", "00_config.R"), encoding = "UTF-8"); i <- grep("^PROJ\\s*<-", cfg)
  if (length(i) != 1) stop("00_config.R 中找不到唯一的 PROJ 行")
  cfg[i] <- paste0('PROJ   <- file.path(ROOT, "CKM_project_stageG_', name, '")   # stage G'); .G$writeL(cfg, file.path(wd, "R", "00_config.R"))
  ## 07: 常规变量加入 height（与阶段 E 相同）；只运行需要的任务
  s7 <- readLines(file.path(wd, "R", "07_ml_models.R"), encoding = "UTF-8"); j <- grep("^FEAT_CLIN <- c\\(", s7)
  if (length(j) != 1 || !grepl('"hdl","egfr")', s7[j], fixed = TRUE)) stop("07_ml_models.R 中 FEAT_CLIN 行与预期不符")
  s7[j] <- sub('"hdl","egfr")', '"hdl","egfr","height")', s7[j], fixed = TRUE)
  for (tk in setdiff(c("cvd", "acm"), tasks)) {
    k <- grep(paste0('^set\\.seed\\(SEED\\); run_task\\("', tk, '"\\)'), s7)
    if (length(k) != 1) stop("07_ml_models.R 中找不到 run_task(\"", tk, "\") 行")
    s7[k] <- paste0("# ", s7[k], "   # stage G: task not needed")
  }
  .G$writeL(s7, file.path(wd, "R", "07_ml_models.R"))
  ## 10: 只运行需要的任务
  s10 <- readLines(file.path(wd, "R", "10_ablation_within_stage.R"), encoding = "UTF-8")
  k <- grep('for (task in c("cvd", "acm"))', s10, fixed = TRUE)
  if (length(k) != 2) stop("10_ablation_within_stage.R 中任务循环与预期不符")
  s10[k] <- sub('c("cvd", "acm")', paste0('c(', paste0('"', tasks, '"', collapse = ", "), ')'), s10[k], fixed = TRUE)
  .G$writeL(s10, file.path(wd, "R", "10_ablation_within_stage.R"))
  if (!is.null(charls_from)) file.copy(file.path(charls_from, c("charls_analytic.rds", "charls_analytic_allfasting.rds")),
                                       file.path(proj, "data"), overwrite = TRUE)
  saveRDS(nh_data, file.path(proj, "data", "nhanes_analytic.rds"))
  list(name = name, wd = wd, proj = proj)
}
.G$run <- function(v, steps) {
  setwd(v$wd); on.exit(setwd(.G$main_wd), add = TRUE)
  for (.stG_step in steps) {
    key <- paste(v$name, .stG_step)
    cat("\n==============================\n>>> [Stage G:", v$name, "] Running", .stG_step, "\n==============================\n")
    .stG_t0 <- Sys.time()
    .stG_ok <- tryCatch({ source(.stG_step, echo = FALSE, encoding = "UTF-8"); TRUE },
                        error = function(e) { cat("\n!!! ERROR in", key, ":\n", conditionMessage(e), "\n"); FALSE })
    .G$status[key] <- if (.stG_ok) "finished" else "FAILED"
    cat(">>>", key, .G$status[key], "in", round(difftime(Sys.time(), .stG_t0, units = "mins"), 1), "min\n")
    .G$write_status()
    if (!.stG_ok) break
  }
}

## =============================================================
## G1：CHARLS 消融（不含指数的 CKM-ISS 锁定后外部验证）
## =============================================================
if ("G1" %in% .G$parts) {
  .G$status["G1 charls_ablation"] <- "running"; .G$write_status()
  .G$g1_ok <- tryCatch({
    PROJ <- file.path(ROOT, "CKM_project_stageG_charls_ablation")
    DIR_DATA <- file.path(PROJ, "data"); DIR_RES <- file.path(PROJ, "results"); DIR_FIG <- file.path(DIR_RES, "figures")
    DIR_TAB <- file.path(DIR_RES, "tables"); DIR_MOD <- file.path(DIR_RES, "models")
    for (d in c(DIR_DATA, DIR_FIG, DIR_TAB, DIR_MOD)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

    nh <- readRDS(file.path(.G$E3, "data", "nhanes_analytic.rds"))
    nh$fold <- readRDS(file.path(.G$E3, "data", "folds_nhanes.rds"))
    nh$lp0 <- qlogis(pmin(pmax(nh$prevent10, 1e-4), 1 - 1e-4))
    spec <- readRDS(file.path(.G$E3, "results", "models", "feature_spec.rds"))
    if (!"height" %in% spec$FEAT_CLIN) stop("E3 的 feature_spec 中没有 height，请确认阶段 E 已按新规格运行")
    FEAT_CLIN <- spec$FEAT_CLIN
    FEAT_NOIDX <- unique(c("lp0", FEAT_CLIN)); FEAT_IDX <- spec$FEAT_ALL
    fm <- readRDS(file.path(.G$E3, "results", "models", "final_models_acm.rds"))
    oof_all <- readRDS(file.path(.G$E3, "data", "oof_ml_acm.rds"))
    abl <- readRDS(file.path(.G$E3, "data", "oof_ablation_acm.rds"))
    src7 <- readLines(file.path(.G$E3wd, "R", "07_ml_models.R"), encoding = "UTF-8")      # E3 的学习器定义（含身高）
    eval(parse(text = src7[grep("^cal_model", src7):(grep("^LEARNERS", src7) - 1)]))
    ML <- c("coxnet", "rsf", "xgb")
    stack_w <- function(P, time, status, t) {                                              # 与 07 相同
      w <- ipcw_weights(time, status, t); y <- as.numeric(time <= t & status == 1)
      f <- function(a) { ww <- exp(a) / sum(exp(a)); sum(w * (y - P %*% ww)^2) }
      best <- NULL
      for (s in 1:5) { o <- optim(rnorm(ncol(P), 0, .5), f, method = "BFGS"); if (is.null(best) || o$value < best$value) best <- o }
      setNames(exp(best$par) / sum(exp(best$par)), colnames(P))
    }

    ## (1) 不含指数的最终模型：在全部 NHANES 上拟合，最终权重由全部折外预测估计（与 07 的做法相同）
    log_msg("G1 fitting final models without indices on full NHANES (all-cause)")
    FEAT_ALL <- FEAT_NOIDX
    set.seed(SEED)
    fm_no <- lapply(ML, function(ln) { log_msg("G1 final ", ln, " without indices"); fit_learner(ln, nh, "status_acm") }); names(fm_no) <- ML
    W_no <- list(); set.seed(SEED)
    for (h in HORIZONS_CH) {
      j <- which(HORIZONS_NH == h)
      P <- cbind(prevent = oof_all$prevent[, j], clin_cox = oof_all$clin_cox[, j],
                 coxnet = abl$oof_clin$coxnet[, j], rsf = abl$oof_clin$rsf[, j], xgb = abl$oof_clin$xgb[, j])
      W_no[[paste0("t", h)]] <- stack_w(P, nh$time, nh$status_acm, h)
    }
    saveRDS(list(models = fm_no, weights = W_no, features = FEAT_NOIDX), file.path(DIR_MOD, "final_models_acm_without_indices.rds"))
    save_tab(do.call(rbind, lapply(names(W_no), function(t) data.frame(horizon = t, learner = names(W_no[[t]]), weight = W_no[[t]]))),
             "stack_weights_acm_without_indices")
    save_tab(do.call(rbind, lapply(names(fm$weights), function(t) data.frame(horizon = t, learner = names(fm$weights[[t]]), weight = fm$weights[[t]]))),
             "stack_weights_acm_with_indices_E3")

    ## (2) 预测函数：FEAT_ALL 必须与模型训练时一致（学习器在预测时读取全局 FEAT_ALL）
    pred_set <- function(models, weights, nd, feat) {
      assign("FEAT_ALL", feat, envir = globalenv())
      P <- lapply(names(models), function(ln) predict_learner(models[[ln]], nd, HORIZONS_CH)); names(P) <- names(models)
      P$stack <- sapply(seq_along(HORIZONS_CH), function(j) {
        w <- weights[[paste0("t", HORIZONS_CH[j])]]; sapply(names(w), function(ln) P[[ln]][, j]) %*% w })
      P
    }
    eval_charls <- function(ch, label, P_with = NULL) {
      ch$lp0 <- qlogis(pmin(pmax(ch$prevent10, 1e-4), 1 - 1e-4))
      stopifnot(all(FEAT_IDX %in% names(ch)))
      if (is.null(P_with)) P_with <- pred_set(fm$models, fm$weights, ch, FEAT_IDX)
      P_no <- pred_set(c(fm$models[c("prevent", "clin_cox")], fm_no), W_no, ch, FEAT_NOIDX)
      assign("FEAT_ALL", FEAT_IDX, envir = globalenv())
      stopifnot(isTRUE(all.equal(as.numeric(P_no$prevent), as.numeric(P_with$prevent))))
      lab <- c(coxnet = "CoxNet", rsf = "RSF", xgb = "XGBoost-Cox")
      perf <- list(); con <- list(); cal <- list()
      for (j in seq_along(HORIZONS_CH)) {
        t <- HORIZONS_CH[j]
        pl <- list(`PREVENT (recalibrated)` = P_with$prevent[, j], `Extended clinical Cox` = P_with$clin_cox[, j])
        for (ln in ML) { pl[[paste(lab[ln], "- without indices")]] <- P_no[[ln]][, j]; pl[[paste(lab[ln], "- with indices")]] <- P_with[[ln]][, j] }
        pl[["CKM-ISS - without indices"]] <- as.numeric(P_no$stack[, j]); pl[["CKM-ISS - with indices"]] <- as.numeric(P_with$stack[, j])
        sc <- riskRegression::Score(pl, formula = Hist(time, status_acm) ~ 1, data = ch, times = t, metrics = c("auc", "brier"),
                                    summary = "ipa", null.model = TRUE, contrasts = TRUE, conf.int = TRUE)
        perf[[j]] <- as.data.frame(sc$AUC$score) %>% select(model, times, AUC, lower, upper) %>%
          left_join(as.data.frame(sc$Brier$score) %>% select(model, times, Brier, IPA), by = c("model", "times")) %>%
          mutate(sample = label, n = nrow(ch), deaths = sum(ch$status_acm == 1))
        cc <- as.data.frame(sc$AUC$contrasts)
        pairs <- list(c("CKM-ISS - with indices", "CKM-ISS - without indices"),
                      c("CKM-ISS - without indices", "PREVENT (recalibrated)"),
                      c("CKM-ISS - with indices", "PREVENT (recalibrated)"),
                      c("CoxNet - with indices", "CoxNet - without indices"),
                      c("RSF - with indices", "RSF - without indices"),
                      c("XGBoost-Cox - with indices", "XGBoost-Cox - without indices"))
        con[[j]] <- bind_rows(lapply(pairs, function(pp)
          cc %>% filter((model == pp[1] & reference == pp[2]) | (model == pp[2] & reference == pp[1])) %>%
            mutate(sign = ifelse(model == pp[1], 1, -1), comparison = paste(pp[1], "vs", pp[2]),
                   dAUC = sign * delta.AUC, lo = ifelse(sign == 1, lower, -upper), hi = ifelse(sign == 1, upper, -lower)) %>%
            select(comparison, times, dAUC, lo, hi, p))) %>% mutate(sample = label)
        for (nm in c("CKM-ISS - without indices", "CKM-ISS - with indices", "PREVENT (recalibrated)")) {
          ct <- calib_table(pl[[nm]], ch$time, ch$status_acm, t)
          cal[[paste(nm, t)]] <- data.frame(sample = label, model = nm, horizon = t, OE = ct$OE,
                                            slope = calib_slope(pl[[nm]], ch$time, ch$status_acm))
        }
      }
      list(perf = bind_rows(perf), con = bind_rows(con), cal = bind_rows(cal))
    }
    out <- list()
    log_msg("G1 CHARLS main sample")
    out$main <- eval_charls(readRDS(file.path(.G$E3, "data", "charls_analytic.rds")), "Main (interval midpoint)",
                            readRDS(file.path(.G$E3, "data", "charls_external_preds_acm.rds")))
    for (v in c("early", "late")) {
      f <- file.path(ROOT, paste0("CKM_project_stageE_charls_", v), "data", c("charls_analytic.rds", "charls_external_preds_acm.rds"))
      if (all(file.exists(f))) { log_msg("G1 CHARLS deaths at interval ", v)
        out[[v]] <- eval_charls(readRDS(f[1]), paste0("Deaths at interval ", ifelse(v == "early", "start", "end")), readRDS(f[2]))
      } else cat("提示：找不到阶段 E4 的", v, "数据，跳过该敏感性\n")
    }
    log_msg("G1 CHARLS all blood samples (fasting not required)")
    out$allfast <- eval_charls(readRDS(file.path(.G$E3, "data", "charls_analytic_allfasting.rds")), "All blood samples")
    save_tab(bind_rows(lapply(out, `[[`, "perf")), "G1_charls_ablation_performance")
    save_tab(bind_rows(lapply(out, `[[`, "con")), "G1_charls_ablation_contrasts")
    save_tab(bind_rows(lapply(out, `[[`, "cal")), "G1_charls_ablation_calibration")
    log_msg("G1 done.")
    TRUE
  }, error = function(e) { cat("\n!!! ERROR in G1:\n", conditionMessage(e), "\n"); FALSE })
  .G$status["G1 charls_ablation"] <- if (.G$g1_ok) "finished" else "FAILED"; .G$write_status()
  source("R/00_config.R", encoding = "UTF-8")                                              # 恢复主分析路径
}

## =============================================================
## G2：S3a、S4b 新设定（NHANES 2003–2014，E1 数据）
## =============================================================
if ("G2" %in% .G$parts) {
  v2 <- .G$setup("sens0314", nh_data = readRDS(file.path(.G$E1, "data", "nhanes_analytic.rds")))
  .G$run(v2, "R/09_sensitivity.R")
}

## =============================================================
## G3：S5 新设定（排除基线自报恶性肿瘤，MCQ220 = 1）
## =============================================================
if (any(c("G3a", "G3b") %in% .G$parts)) {
  .G$folders <- c("2003-2004","2005-2006","2007-2008","2009-2010","2011-2012","2013-2014","2015-2016","2017-2018")
  .G$sfx     <- c("C","D","E","F","G","H","I","J")
  .G$mcq <- dplyr::bind_rows(lapply(seq_along(.G$folders), function(i) {
    fl  <- list.files(file.path(NHANES_RAW, .G$folders[i]), pattern = "\\.xpt$", ignore.case = TRUE, full.names = TRUE)
    hit <- fl[toupper(tools::file_path_sans_ext(basename(fl))) == paste0("MCQ_", .G$sfx[i])]
    if (!length(hit)) stop("缺少 MCQ 文件：", .G$folders[i], " (MCQ_", .G$sfx[i], ".xpt)")
    d <- haven::zap_labels(haven::read_xpt(hit[1]))
    data.frame(id = as.numeric(d$SEQN), mcq220 = as.numeric(d$MCQ220))
  }))
  stopifnot(!anyDuplicated(.G$mcq$id))
  .G$drop_cancer <- function(x, lab) {
    x <- dplyr::left_join(x, .G$mcq, by = "id"); cancer <- x$mcq220 %in% 1
    fl <- data.frame(sample = lab, n_before = nrow(x), excluded_cancer = sum(cancer), mcq220_missing_kept = sum(!x$mcq220 %in% c(1, 2)),
                     n_after = sum(!cancer), cvd_deaths_after = sum(x$status_cvd[!cancer] == 1),
                     all_deaths_after = sum(x$status_acm[!cancer] == 1), cvd_deaths_excluded = sum(x$status_cvd[cancer] == 1),
                     all_deaths_excluded = sum(x$status_acm[cancer] == 1))
    x <- x[!cancer, ]; x$mcq220 <- NULL
    list(data = x, flow = fl)
  }
  .G$flow <- list()
}
if ("G3a" %in% .G$parts) {
  r <- .G$drop_cancer(readRDS(file.path(.G$E1, "data", "nhanes_analytic.rds")), "NHANES 2003-2014 (E1 data)")
  .G$flow$a <- r$flow
  v3a <- .G$setup("nocancer0314", nh_data = r$data, tasks = "cvd")
  .G$run(v3a, c("R/05_descriptive_association.R", "R/06_incremental_prevent.R", "R/07_ml_models.R", "R/10_ablation_within_stage.R"))
}
if ("G3b" %in% .G$parts) {
  r <- .G$drop_cancer(readRDS(file.path(.G$main_data, "nhanes_analytic.rds")), "NHANES 2003-2018 (all cycles)")
  .G$flow$b <- r$flow
  x <- r$data
  ## 折分配：与 06_incremental_prevent.R 完全相同的代码（06 本身只做心血管死亡，这里不需要其结果）
  set.seed(SEED); x$fold <- NA_integer_
  for (s in 0:2) { i <- which(x$status_cvd == s); x$fold[i] <- sample(rep(1:N_FOLDS, length.out = length(i))) }
  v3b <- .G$setup("nocancer_full", nh_data = { y <- x; y$fold <- NULL; y }, charls_from = .G$main_data, tasks = "acm")
  saveRDS(x$fold, file.path(v3b$proj, "data", "folds_nhanes.rds"))
  .G$run(v3b, c("R/05_descriptive_association.R", "R/07_ml_models.R", "R/10_ablation_within_stage.R", "R/08_external_validation_charls.R"))
}
if (length(.G$flow)) readr::write_csv(dplyr::bind_rows(.G$flow), file.path(.G$qc_dir, "G3_flow_exclude_cancer.csv"))

setwd(.G$main_wd)
.G$write_status()
writeLines(capture.output(sessionInfo()), file.path(.G$qc_dir, "sessionInfo_stageG.txt"))
