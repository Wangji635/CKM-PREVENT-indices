## =============================================================
## 08_external_validation_charls.R —— CHARLS 外部验证（跨人群可迁移性）
## External validation in CHARLS (China). CHARLS has no reliable cause-of-death coding, so the
## transportable endpoint is ALL-CAUSE death (task "acm"); PREVENT is also checked against incident CVD.
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")
ch <- readRDS(file.path(DIR_DATA, "charls_analytic.rds"))
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds"))
spec <- readRDS(file.path(DIR_MOD, "feature_spec.rds")); FEAT_ALL <- spec$FEAT_ALL
fm <- readRDS(file.path(DIR_MOD, "final_models_acm.rds"))
source_lines <- readLines("R/07_ml_models.R", encoding = "UTF-8")                     # re-use learner definitions
eval(parse(text = source_lines[grep("^cal_model", source_lines):(grep("^LEARNERS", source_lines) - 1)]))
IDX <- unlist(INDEX_LIST)
for (d in c("ch", "nh")) { x <- get(d); x$lp0 <- qlogis(pmin(pmax(x$prevent10, 1e-4), 1 - 1e-4)); assign(d, x) }
stopifnot(all(FEAT_ALL %in% names(ch)))

## ---------- Table: NHANES vs CHARLS baseline ----------
both <- bind_rows(nh %>% mutate(cohort = "NHANES (US)"), ch %>% mutate(cohort = "CHARLS (China)"))
vv <- c("age","female","bmi","wc","sbp","fpg","hba1c","tg","tc","hdl","egfr","dm","htn","smoke_cur","prevent10","ckm_stage", IDX)
t2 <- tableone::CreateTableOne(vars = vv, strata = "cohort", data = both, factorVars = c("female","dm","htn","smoke_cur","ckm_stage"), test = FALSE)
o <- print(t2, nonnormal = c("tg","prevent10","fpg"), smd = TRUE, printToggle = FALSE, noSpaces = TRUE)
save_tab(cbind(Variable = rownames(o), o), "table_nhanes_vs_charls")

## ---------- apply locked NHANES models ----------
LBL <- c(prevent = "PREVENT (recalibrated)", clin_cox = "Extended clinical Cox", coxnet = "CoxNet (elastic net)",
         rsf = "Random survival forest (CR)", xgb = "XGBoost-Cox", stack = "CKM-ISS (stacked ensemble)")
P <- lapply(names(fm$models), function(ln) predict_learner(fm$models[[ln]], ch, HORIZONS_CH)); names(P) <- names(fm$models)
P$stack <- sapply(seq_along(HORIZONS_CH), function(j) {
  w <- fm$weights[[paste0("t", HORIZONS_CH[j])]]
  sapply(names(w), function(ln) P[[ln]][, j]) %*% w })
saveRDS(P, file.path(DIR_DATA, "charls_external_preds_acm.rds"))

recal <- function(p, time, status, t) {     # recalibration-in-the-large on the cloglog scale
  obs <- aj_cif(time, status, t)
  a <- uniroot(function(a) mean(1 - (1 - p)^exp(a)) - obs, c(-5, 5))$root
  1 - (1 - p)^exp(a)
}
res <- list(); cal <- list(); dca <- list()
for (j in seq_along(HORIZONS_CH)) {
  t <- HORIZONS_CH[j]
  pl <- setNames(lapply(names(LBL), function(x) P[[x]][, j]), LBL)
  sc <- riskRegression::Score(pl, formula = Hist(time, status_acm) ~ 1, data = ch, times = t, metrics = c("auc", "brier"),
                              summary = "ipa", null.model = TRUE, contrasts = TRUE, conf.int = TRUE)
  res[[j]] <- as.data.frame(sc$AUC$score) %>% select(model, times, AUC, AUC_lo = lower, AUC_hi = upper) %>%
    left_join(as.data.frame(sc$Brier$score) %>% select(model, times, Brier, IPA), by = c("model","times")) %>%
    left_join(as.data.frame(sc$AUC$contrasts) %>% filter(reference == LBL["prevent"]) %>%
                select(model, times, dAUC_vs_PREVENT = delta.AUC, d_lo = lower, d_hi = upper, p_d = p), by = c("model","times"))
  for (x in names(LBL)) {
    ct <- calib_table(P[[x]][, j], ch$time, ch$status_acm, t)
    pr <- recal(P[[x]][, j], ch$time, ch$status_acm, t); ct2 <- calib_table(pr, ch$time, ch$status_acm, t)
    cal[[paste(x, t)]] <- rbind(transform(ct$table, model = LBL[x], horizon = t, version = "Original", OE = ct$OE,
                                          slope = calib_slope(P[[x]][, j], ch$time, ch$status_acm)),
                                transform(ct2$table, model = LBL[x], horizon = t, version = "Recalibrated", OE = ct2$OE,
                                          slope = calib_slope(pr, ch$time, ch$status_acm)))
    if (t == max(HORIZONS_CH)) dca[[x]] <- transform(net_benefit(pr, ch$time, ch$status_acm, t, seq(.01, .40, .01)), model = LBL[x])
  }
}
save_tab(bind_rows(res), "external_charls_performance_acm")
cal <- bind_rows(cal); save_tab(cal, "external_charls_calibration_acm")
pc <- ggplot(cal %>% filter(horizon == max(HORIZONS_CH)), aes(pred, obs, colour = version)) + geom_abline(lty = 2) +
  geom_point() + geom_line() + facet_wrap(~model, ncol = 3) +
  labs(x = sprintf("Predicted %d-y all-cause mortality", max(HORIZONS_CH)), y = "Observed", colour = NULL) + theme_bw(10)
save_fig(pc, "fig9_external_calibration_charls", 10, 7)
dca <- bind_rows(dca); save_tab(dca, "external_charls_dca_acm")

## ---------- replicate 'index over PREVENT' for all-cause death in BOTH cohorts (same CV recipe) ----------
inc_acm <- function(d, t, cohort) {
  set.seed(SEED); d$f <- sample(rep(1:N_FOLDS, length.out = nrow(d)))
  for (x in IDX) d[[paste0("z_", x)]] <- zscore(winsor(d[[x]]))
  oofp <- function(v) { out <- numeric(nrow(d)); for (k in 1:N_FOLDS) {
    m <- coxph(as.formula(paste("Surv(time, status_acm) ~", paste(v, collapse = "+"))), data = d[d$f != k, ], x = TRUE)
    out[d$f == k] <- riskRegression::predictRisk(m, newdata = d[d$f == k, ], times = t) }; out }
  pl <- c(list(PREVENT = oofp("lp0")), setNames(lapply(IDX, function(x) oofp(c("lp0", paste0("z_", x)))), paste("PREVENT +", INDEX_LABEL[IDX])))
  sc <- riskRegression::Score(pl, formula = Hist(time, status_acm) ~ 1, data = d, times = t, metrics = "auc", contrasts = TRUE)
  hr <- bind_rows(lapply(IDX, function(x) { f <- coxph(as.formula(paste0("Surv(time, status_acm) ~ lp0 + z_", x)), data = d)
    s <- summary(f)$conf.int[2, ]; data.frame(model = paste("PREVENT +", INDEX_LABEL[x]), HR_per_SD_adj_PREVENT = s[1], HR_lo = s[3], HR_hi = s[4]) }))
  as.data.frame(sc$AUC$contrasts) %>% filter(reference == "PREVENT") %>%
    select(model, dAUC = delta.AUC, lo = lower, hi = upper, p) %>% left_join(hr, by = "model") %>% mutate(cohort = cohort, horizon = t)
}
rep <- bind_rows(inc_acm(nh, 5, "NHANES"), inc_acm(nh, 8, "NHANES"), inc_acm(ch, 5, "CHARLS"), inc_acm(ch, 8, "CHARLS"))
save_tab(rep, "replication_index_over_prevent_acm_both_cohorts")
pr <- ggplot(rep %>% filter(horizon == 8), aes(dAUC, model, colour = cohort)) + geom_vline(xintercept = 0, lty = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(.5)) +
  labs(x = "Delta AUC(8y) vs PREVENT, all-cause death (out-of-fold)", y = NULL, colour = NULL) + theme_bw(10)
save_fig(pr, "fig10_replication_us_china", 7.5, 6)

## ---------- 敏感性：不限空腹的 CHARLS 样本 ----------
ca <- readRDS(file.path(DIR_DATA, "charls_analytic_allfasting.rds"))
ca$lp0 <- qlogis(pmin(pmax(ca$prevent10, 1e-4), 1 - 1e-4))
Pa <- lapply(names(fm$models), function(ln) predict_learner(fm$models[[ln]], ca, HORIZONS_CH)); names(Pa) <- names(fm$models)
Pa$stack <- sapply(seq_along(HORIZONS_CH), function(j) { w <- fm$weights[[paste0("t", HORIZONS_CH[j])]]
  sapply(names(w), function(ln) Pa[[ln]][, j]) %*% w })
sens <- bind_rows(lapply(seq_along(HORIZONS_CH), function(j) {
  sc <- riskRegression::Score(setNames(lapply(names(LBL), function(x) Pa[[x]][, j]), LBL), formula = Hist(time, status_acm) ~ 1,
                              data = ca, times = HORIZONS_CH[j], metrics = "auc", contrasts = TRUE)
  as.data.frame(sc$AUC$score) %>% select(model, times, AUC, lower, upper) %>% mutate(n = nrow(ca), deaths = sum(ca$status_acm)) }))
save_tab(sens, "external_charls_performance_acm_allfasting")

## ---------- PREVENT transportability to Chinese adults: incident CVD (secondary) ----------
if (sum(ch$cvd_inc) > 20) {
  t <- 6                                            # 新发 CVD 只随访到 2018（约 7 年）
  sc <- riskRegression::Score(list(`PREVENT raw 10-y` = ch$prevent10), formula = Hist(time_cvd, status_cvdinc) ~ 1,
                              data = ch, times = t, cause = 1, metrics = "auc")
  save_tab(data.frame(as.data.frame(sc$AUC$score), observed_cif = aj_cif(ch$time_cvd, ch$status_cvdinc, t),
                      mean_pred_10y = mean(ch$prevent10)), "charls_prevent_incident_cvd")
}
log_msg("08 done.")
