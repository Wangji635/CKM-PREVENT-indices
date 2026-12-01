## =============================================================
## 11_export_figdata.R  （阶段 C：只导出作图数据，不改任何分析）
## 目的：把阶段 A/B 里只存成图片的曲线数据导出成 CSV，供论文统一重绘：
##   (1) figdata_within_stage_cif.csv   分期内 CKM-ISS 三分位的累积发生率曲线（正文 Figure 5）
##   (2) figdata_cif_by_stage.csv       各 CKM 分期的 CVD 死亡 / 非 CVD 死亡累积发生率（补充图）
##   (3) figdata_rcs_curves.csv         12 个复合指标与 CVD 死亡的 RCS 曲线（Model 3，补充图）
##   (4) figdata_iss_distribution.csv   CKM-ISS（10 年）按分期的分布分位数（补充图）
## 只读取阶段 A 已生成的 nhanes_analytic.rds、oof_ml_cvd.rds、oof_ml_acm.rds；不重新训练模型。
## 预计运行 2–5 分钟。
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds"))
IDX <- unlist(INDEX_LIST)
jm <- which(HORIZONS_NH == HORIZON_MAIN)
TGRID <- seq(0, 16, 0.25)

## ---------- (1) 分期内三分位 CIF 曲线（与 10 中的分组规则完全一致） ----------
curves <- list()
for (task in c("cvd", "acm")) {
  st <- if (task == "cvd") "status_cvd" else "status_acm"
  oof_all <- readRDS(file.path(DIR_DATA, paste0("oof_ml_", task, ".rds")))
  d <- nh; d$iss <- 100 * oof_all$stack[, jm]
  d$sg <- factor(ifelse(d$ckm_stage <= 1, "Stage 0-1", paste("Stage", d$ckm_stage)), c("Stage 0-1", "Stage 2", "Stage 3"))
  d$tert <- NA_character_
  for (g in levels(d$sg)) { i <- d$sg == g; q <- quantile(d$iss[i], c(1/3, 2/3))
    d$tert[i] <- as.character(cut(d$iss[i], c(-Inf, q, Inf), labels = c("Low", "Middle", "High"))) }
  for (g in levels(d$sg)) for (tt in c("Low", "Middle", "High")) {
    i <- which(d$sg == g & d$tert == tt)
    fs <- if (task == "cvd") factor(d$status_cvd[i], 0:2, c("cens", "ev", "other")) else factor(d$status_acm[i], 0:1, c("cens", "ev"))
    sf <- survfit(Surv(d$time[i], fs) ~ 1)
    ss <- summary(sf, times = TGRID, extend = TRUE)
    k <- match("ev", sf$states)
    pst <- as.matrix(ss$pstate); lo <- as.matrix(ss$lower); up <- as.matrix(ss$upper)
    curves[[paste(task, g, tt)]] <- data.frame(task = task, stage = g, tertile = tt, n = length(i),
      time = ss$time, cif = pst[, k], lower = lo[, k], upper = up[, k], n_risk = as.matrix(ss$n.risk)[, 1])
  }
}
save_tab(bind_rows(curves), "figdata_within_stage_cif")
log_msg("11 (1) within-stage CIF exported")

## ---------- (2) 各 CKM 分期的累积发生率（CVD 死亡与非 CVD 死亡，竞争风险） ----------
cs <- list()
for (s in 0:3) {
  i <- which(nh$ckm_stage == s)
  fs <- factor(nh$status_cvd[i], 0:2, c("cens", "cvd", "other"))
  sf <- survfit(Surv(nh$time[i], fs) ~ 1); ss <- summary(sf, times = TGRID, extend = TRUE)
  pst <- as.matrix(ss$pstate); lo <- as.matrix(ss$lower); up <- as.matrix(ss$upper)
  for (ev in c("cvd", "other")) { k <- match(ev, sf$states)
    cs[[paste(s, ev)]] <- data.frame(stage = paste("Stage", s), event = ev, n = length(i), time = ss$time,
                                     cif = pst[, k], lower = lo[, k], upper = up[, k], n_risk = as.matrix(ss$n.risk)[, 1]) }
}
save_tab(bind_rows(cs), "figdata_cif_by_stage")
log_msg("11 (2) CIF by stage exported")

## ---------- (3) RCS 曲线（与 05 完全相同的模型设定：病因别 Cox，Model 3，4 节点，1%/99% 缩尾，参照=中位数） ----------
covM3 <- "age + female + race + edu + pir + smoke_cur + drink_ever + htn + dm + lipid_med + egfr"
nh$cvd1 <- as.integer(nh$status_cvd == 1)
rc <- list()
for (x in IDX) {
  cv <- covM3; if (x == "egfr") cv <- sub(" \\+ egfr", "", cv)
  nh$xx <- winsor(nh[[x]], c(.01, .99)); dd <- rms::datadist(nh); options(datadist = "dd")
  f <- rms::cph(as.formula(paste("Surv(time, cvd1) ~ rcs(xx, 4) +", cv)), data = nh, x = TRUE, y = TRUE)
  pr <- as.data.frame(rms::Predict(f, xx = seq(quantile(nh$xx, .01), quantile(nh$xx, .99), length.out = 100), ref.zero = TRUE, fun = exp))
  an <- anova(f)
  rc[[x]] <- data.frame(index = x, label = INDEX_LABEL[x], x = pr$xx, hr = pr$yhat, lower = pr$lower, upper = pr$upper,
                        ref = median(nh$xx), p_overall = an["xx", "P"], p_nonlinear = an[grep("Nonlinear", rownames(an))[1], "P"])
}
save_tab(bind_rows(rc), "figdata_rcs_curves")
log_msg("11 (3) RCS curves exported")

## ---------- (4) CKM-ISS 按分期的分布（只导出分位数，不导出个体值） ----------
di <- list()
for (task in c("cvd", "acm")) {
  oof_all <- readRDS(file.path(DIR_DATA, paste0("oof_ml_", task, ".rds")))
  iss <- 100 * oof_all$stack[, jm]; pv <- 100 * oof_all$prevent[, jm]
  for (s in 0:3) { i <- nh$ckm_stage == s
    qs <- c(.05, .10, .25, .50, .75, .90, .95)
    di[[paste(task, s)]] <- data.frame(task = task, stage = paste("Stage", s), n = sum(i), quantile = qs,
                                       iss = quantile(iss[i], qs), prevent_recal = quantile(pv[i], qs)) }
}
save_tab(bind_rows(di), "figdata_iss_distribution")
log_msg("11 done.")
