## =============================================================
## 10_ablation_within_stage.R  （NHANES 补充分析，不需要新数据）
## (1) 消融实验：同一套机器学习，去掉 12 个复合指标（只用 PREVENT 线性预测值 + 临床变量），
##     看 CKM-ISS 的增益是不是来自复合指标本身 —— 这是论文核心结论的关键证据。
##     与 07 完全相同的折、种子、学习器和超参数；“含指标”那一臂直接读 07 保存的 OOF 预测。
## (2) 分期内风险异质性图：按每个 CKM 分期组内部的三分位重新分组（修正 07 中 3 期低/中组只有 1/7 人的问题）。
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds"))
nh$fold <- readRDS(file.path(DIR_DATA, "folds_nhanes.rds"))
nh$lp0 <- qlogis(pmin(pmax(nh$prevent10, 1e-4), 1 - 1e-4))
spec <- readRDS(file.path(DIR_MOD, "feature_spec.rds"))
FEAT_CLIN <- spec$FEAT_CLIN
src <- readLines("R/07_ml_models.R", encoding = "UTF-8")             # 复用 07 中（已修复的）学习器定义
eval(parse(text = src[grep("^cal_model", src):(grep("^LEARNERS", src) - 1)]))
FEAT_SETS <- list(with_indices = spec$FEAT_ALL, without_indices = unique(c("lp0", FEAT_CLIN)))
ML <- c("coxnet", "rsf", "xgb")
jm <- which(HORIZONS_NH == HORIZON_MAIN)

stack_w <- function(P, time, status, t) {
  w <- ipcw_weights(time, status, t); y <- as.numeric(time <= t & status == 1)
  f <- function(a) { ww <- exp(a) / sum(exp(a)); sum(w * (y - P %*% ww)^2) }
  best <- NULL
  for (s in 1:5) { o <- optim(rnorm(ncol(P), 0, .5), f, method = "BFGS"); if (is.null(best) || o$value < best$value) best <- o }
  exp(best$par) / sum(exp(best$par))
}
cross_fit_stack <- function(oofl, d, st) {
  out <- matrix(NA_real_, nrow(d), length(HORIZONS_NH))
  for (j in seq_along(HORIZONS_NH)) {
    P <- sapply(oofl, function(m) m[, j])
    for (k in 1:N_FOLDS) { i <- d$fold != k; out[d$fold == k, j] <- P[d$fold == k, ] %*% stack_w(P[i, ], d$time[i], d[[st]][i], HORIZONS_NH[j]) }
  }
  out
}

abl <- list(); abl_perf <- list()
for (task in c("cvd", "acm")) {
  st <- if (task == "cvd") "status_cvd" else "status_acm"; d <- nh
  oof_all <- readRDS(file.path(DIR_DATA, paste0("oof_ml_", task, ".rds")))
  set.seed(SEED)
  FEAT_ALL <- FEAT_SETS$without_indices                               # learner closures read FEAT_ALL at call time
  oof_clin <- lapply(ML, function(x) matrix(NA_real_, nrow(d), length(HORIZONS_NH))); names(oof_clin) <- ML
  for (k in 1:N_FOLDS) for (ln in ML) {
    log_msg("10 ablation [", task, "] fold ", k, " ", ln, " without indices")
    m <- fit_learner(ln, d[d$fold != k, ], st)
    oof_clin[[ln]][d$fold == k, ] <- predict_learner(m, d[d$fold == k, ], HORIZONS_NH)
  }
  FEAT_ALL <- FEAT_SETS$with_indices
  iss_clin <- cross_fit_stack(c(list(prevent = oof_all$prevent, clin_cox = oof_all$clin_cox), oof_clin), d, st)
  saveRDS(list(oof_clin = oof_clin, iss_clin = iss_clin), file.path(DIR_DATA, paste0("oof_ablation_", task, ".rds")))

  lab <- c(coxnet = "CoxNet", rsf = "RSF", xgb = "XGBoost-Cox")
  for (j in seq_along(HORIZONS_NH)) {
    pl <- list(`PREVENT (recalibrated)` = oof_all$prevent[, j], `Extended clinical Cox` = oof_all$clin_cox[, j])
    for (ln in ML) { pl[[paste(lab[ln], "- without indices")]] <- oof_clin[[ln]][, j]; pl[[paste(lab[ln], "- with indices")]] <- oof_all[[ln]][, j] }
    pl[["CKM-ISS - without indices"]] <- iss_clin[, j]; pl[["CKM-ISS - with indices"]] <- oof_all$stack[, j]
    sc <- riskRegression::Score(pl, formula = as.formula(paste0("Hist(time, ", st, ") ~ 1")), data = d, times = HORIZONS_NH[j],
                                cause = 1, metrics = c("auc", "brier"), summary = "ipa", null.model = TRUE, contrasts = TRUE, conf.int = TRUE)
    abl_perf[[paste(task, j)]] <- as.data.frame(sc$AUC$score) %>% select(model, times, AUC, lower, upper) %>%
      left_join(as.data.frame(sc$Brier$score) %>% select(model, times, Brier, IPA), by = c("model", "times")) %>% mutate(task = task)
    cc <- as.data.frame(sc$AUC$contrasts)
    pairs <- c(paste(lab, "- with indices"), "CKM-ISS - with indices")
    refs  <- c(paste(lab, "- without indices"), "CKM-ISS - without indices")
    abl[[paste(task, j)]] <- bind_rows(lapply(seq_along(pairs), function(i)
      cc %>% filter((model == pairs[i] & reference == refs[i]) | (model == refs[i] & reference == pairs[i])) %>%
        mutate(sign = ifelse(model == pairs[i], 1, -1), comparison = paste(pairs[i], "vs", refs[i]),
               dAUC = sign * delta.AUC, lo = ifelse(sign == 1, lower, -upper), hi = ifelse(sign == 1, upper, -lower)) %>%
        select(comparison, times, dAUC, lo, hi, p))) %>% mutate(task = task)
  }
}
save_tab(bind_rows(abl_perf), "ablation_performance")
abl <- bind_rows(abl); save_tab(abl, "ablation_with_vs_without_indices")
pa <- ggplot(abl %>% filter(times == HORIZON_MAIN) %>% mutate(task = ifelse(task == "cvd", "CVD death", "All-cause death")),
             aes(dAUC, comparison)) + geom_vline(xintercept = 0, lty = 2) + geom_pointrange(aes(xmin = lo, xmax = hi)) +
  facet_wrap(~task) + labs(x = "Delta AUC(10y): adding 12 composite indices to the same ML model", y = NULL) + theme_bw(10)
save_fig(pa, "fig11_ablation_indices", 9, 3.8)

## ---------- (2) 分期内异质性：每个分期组内部重新取三分位 ----------
het <- list(); curves <- list()
for (task in c("cvd", "acm")) {
  st <- if (task == "cvd") "status_cvd" else "status_acm"
  oof_all <- readRDS(file.path(DIR_DATA, paste0("oof_ml_", task, ".rds")))
  d <- nh; d$iss <- 100 * oof_all$stack[, jm]
  d$sg <- factor(ifelse(d$ckm_stage <= 1, "Stage 0-1", paste("Stage", d$ckm_stage)), c("Stage 0-1", "Stage 2", "Stage 3"))
  d$tert <- NA_character_
  for (g in levels(d$sg)) { i <- d$sg == g; q <- quantile(d$iss[i], c(1/3, 2/3))
    d$tert[i] <- as.character(cut(d$iss[i], c(-Inf, q, Inf), labels = c("Low", "Middle", "High"))) }
  d$tert <- factor(d$tert, c("Low", "Middle", "High"))
  for (g in levels(d$sg)) for (tt in levels(d$tert)) {
    i <- d$sg == g & d$tert == tt
    het[[paste(task, g, tt)]] <- data.frame(task = task, stage = g, tertile = tt, n = sum(i), events = sum(d[[st]][i] == 1),
      iss_range = sprintf("%.2f-%.2f", min(d$iss[i]), max(d$iss[i])), cif10 = aj_cif(d$time[i], d[[st]][i], HORIZON_MAIN))
  }
  for (g in levels(d$sg)) {     # 组内 High vs Low 的病因别 HR
    dd <- d[d$sg == g & d$tert %in% c("Low", "High"), ]; dd$high <- as.integer(dd$tert == "High"); dd$ev <- as.integer(dd[[st]] == 1)
    if (sum(dd$ev) >= 10) { f <- coxph(Surv(time, ev) ~ high, data = dd); s <- summary(f)$conf.int
      het[[paste(task, g, "HR")]] <- data.frame(task = task, stage = g, tertile = "HR High vs Low", n = nrow(dd), events = sum(dd[[st]] == 1),
                                                iss_range = sprintf("HR %.2f (%.2f-%.2f)", s[1, 1], s[1, 3], s[1, 4]), cif10 = NA) } }
  fs <- if (task == "cvd") factor(d$status_cvd, 0:2, c("cens", "ev", "other")) else factor(d$status_acm, 0:1, c("cens", "ev"))
  sf <- survfit(Surv(d$time, fs) ~ d$sg + d$tert); ss <- summary(sf, times = seq(0, 16, .25), extend = TRUE)
  lv <- sub("d\\$sg=", "", sub(", d\\$tert=", " / ", ss$strata))
  curves[[task]] <- data.frame(task = ifelse(task == "cvd", "CVD death", "All-cause death"), time = ss$time,
                               grp = lv, cif = as.matrix(ss$pstate)[, match("ev", sf$states)]) %>%
    tidyr::separate(grp, c("stage", "tertile"), sep = " / ") %>%
    mutate(stage = trimws(stage), tertile = trimws(tertile))
}
save_tab(bind_rows(het), "within_stage_iss_tertiles")
cv <- bind_rows(curves) %>% mutate(tertile = factor(tertile, c("Low", "Middle", "High")))
pw <- ggplot(cv, aes(time, cif, colour = tertile)) + geom_step() + facet_grid(task ~ stage, scales = "free_y") +
  coord_cartesian(xlim = c(0, 15)) + labs(x = "Years", y = "Cumulative incidence", colour = "Stage-specific\nCKM-ISS tertile") + theme_bw(10)
save_fig(pw, "fig7b_within_stage_tertiles", 10, 6)
log_msg("10 done.")
