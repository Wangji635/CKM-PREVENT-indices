## =============================================================
## 06_incremental_prevent.R —— 核心分析 1：复合指标相对 PREVENT 的增量预测价值（竞争风险框架）
## Core analysis 1: incremental value of each composite index over the AHA PREVENT equation,
## cause-specific competing-risk models, 5-fold cross-validated (out-of-fold) predictions.
## =============================================================
source("R/00_config.R"); source("R/00_packages.R"); source("R/functions.R")
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds"))
IDX <- unlist(INDEX_LIST)
TIMES <- HORIZONS_NH

nh$lp0 <- qlogis(pmin(pmax(nh$prevent10, 1e-4), 1 - 1e-4))
for (x in IDX) nh[[paste0("z_", x)]] <- zscore(winsor(nh[[x]]))
set.seed(SEED)
nh$fold <- NA_integer_
for (s in 0:2) { i <- which(nh$status_cvd == s); nh$fold[i] <- sample(rep(1:N_FOLDS, length.out = length(i))) }
saveRDS(nh$fold, file.path(DIR_DATA, "folds_nhanes.rds"))

## ---------- generic out-of-fold predictor ----------
cv_oof <- function(fit_fun, data = nh, times = TIMES) {
  out <- matrix(NA_real_, nrow(data), length(times), dimnames = list(NULL, paste0("t", times)))
  for (k in 1:N_FOLDS) {
    tr <- data[data$fold != k, ]; te <- data[data$fold == k, ]
    fit <- fit_fun(tr)
    out[data$fold == k, ] <- riskRegression::predictRisk(fit, newdata = te, times = times, cause = 1)
  }
  out
}
csc_fit <- function(vars) function(tr) riskRegression::CSC(as.formula(paste("Hist(time, status_cvd) ~", paste(vars, collapse = " + "))), data = tr)

## ---------- models ----------
log_msg("06: PREVENT base model")
preds <- list("PREVENT (recalibrated)" = cv_oof(csc_fit("lp0")))
for (x in IDX) { log_msg("06: PREVENT + ", x); preds[[paste0("PREVENT + ", INDEX_LABEL[x])]] <- cv_oof(csc_fit(c("lp0", paste0("z_", x)))) }

## multi-axis model: LASSO (lp0 unpenalised) selects among all indices INSIDE each training fold
lasso_fit <- function(tr) {
  X <- as.matrix(tr[, c("lp0", paste0("z_", IDX))]); y <- survival::Surv(tr$time, as.integer(tr$status_cvd == 1))
  cv <- glmnet::cv.glmnet(X, y, family = "cox", alpha = 1, penalty.factor = c(0, rep(1, length(IDX))), nfolds = 10)
  b <- as.matrix(coef(cv, s = "lambda.1se")); sel <- rownames(b)[b[, 1] != 0]
  sel <- unique(c("lp0", sel)); attr_sel <<- c(attr_sel, list(sel))
  csc_fit(sel)(tr)
}
attr_sel <- list()
preds[["PREVENT + multi-axis (LASSO)"]] <- cv_oof(lasso_fit)
sel_freq <- sort(table(unlist(lapply(attr_sel, setdiff, "lp0"))) / N_FOLDS, decreasing = TRUE)
save_tab(data.frame(index = sub("z_", "", names(sel_freq)), selected_in_folds = as.numeric(sel_freq)), "lasso_selection_frequency")
saveRDS(preds, file.path(DIR_DATA, "oof_preds_incremental.rds"))

## ---------- performance: time-dependent AUC, Brier, IPA (+ contrasts vs PREVENT) ----------
perf <- list(); contr <- list()
for (j in seq_along(TIMES)) {
  t <- TIMES[j]
  pl <- lapply(preds, function(m) m[, j])
  if (t == 10) pl[["PREVENT (raw 10-y CVD risk, uncalibrated)"]] <- nh$prevent10
  sc <- riskRegression::Score(pl, formula = Hist(time, status_cvd) ~ 1, data = nh, times = t, cause = 1,
                              metrics = c("auc", "brier"), summary = "ipa", null.model = TRUE, contrasts = TRUE,
                              conf.int = TRUE)
  a <- as.data.frame(sc$AUC$score); b <- as.data.frame(sc$Brier$score)
  perf[[j]] <- a %>% select(model, times, AUC, AUC_lo = lower, AUC_hi = upper) %>%
    left_join(b %>% select(model, times, Brier, Brier_lo = lower, Brier_hi = upper, IPA), by = c("model", "times"))
  ca <- as.data.frame(sc$AUC$contrasts) %>% filter(reference == "PREVENT (recalibrated)") %>%
    select(model, times, dAUC = delta.AUC, dAUC_lo = lower, dAUC_hi = upper, p_dAUC = p)
  cb <- as.data.frame(sc$Brier$contrasts) %>% filter(reference == "PREVENT (recalibrated)") %>%
    select(model, times, dBrier = delta.Brier, p_dBrier = p)
  contr[[j]] <- left_join(ca, cb, by = c("model", "times"))
}
perf <- bind_rows(perf); contr <- bind_rows(contr) %>% group_by(times) %>% mutate(q_dAUC_fdr = p.adjust(p_dAUC, "BH")) %>% ungroup()
save_tab(perf, "incremental_performance_auc_brier_ipa")
save_tab(contr, "incremental_contrasts_vs_PREVENT")

## ---------- NRI / IDI at main horizon ----------
j <- which(TIMES == HORIZON_MAIN); y <- y_at_t(nh$time, nh$status_cvd, HORIZON_MAIN)
ni <- bind_rows(lapply(names(preds)[-1], function(m) {
  r <- nri_idi(preds[[1]][, j], preds[[m]][, j], y, B = N_BOOT); r$model <- m; r }))
ni <- ni %>% group_by(metric) %>% mutate(q_fdr = p.adjust(p, "BH")) %>% ungroup()
save_tab(ni, "incremental_nri_idi_10y")

## ---------- figures: delta AUC forest + DCA ----------
fc <- contr %>% filter(times == HORIZON_MAIN, !grepl("raw", model))
p1 <- ggplot(fc, aes(dAUC, reorder(model, dAUC))) + geom_vline(xintercept = 0, lty = 2) +
  geom_pointrange(aes(xmin = dAUC_lo, xmax = dAUC_hi)) +
  labs(x = sprintf("Delta AUC(%dy) vs PREVENT (recalibrated), out-of-fold", HORIZON_MAIN), y = NULL) + theme_bw(11)
save_fig(p1, "fig4_delta_auc_vs_prevent", 7.5, 6)

best <- as.character(fc$model[which.max(fc$dAUC)])
dca <- bind_rows(lapply(c("PREVENT (recalibrated)", best, "PREVENT + multi-axis (LASSO)"), function(m)
  transform(net_benefit(preds[[m]][, j], nh$time, nh$status_cvd, HORIZON_MAIN, seq(.005, .15, .005)), model = m)))
save_tab(dca, "dca_incremental_10y")
dl <- bind_rows(dca %>% transmute(threshold, nb = nb_model, model),
                dca %>% distinct(threshold, .keep_all = TRUE) %>% transmute(threshold, nb = nb_all, model = "Treat all"),
                dca %>% distinct(threshold) %>% transmute(threshold, nb = 0, model = "Treat none"))
p2 <- ggplot(dl, aes(threshold, nb, colour = model)) + geom_line() +
  coord_cartesian(ylim = c(-0.005, max(dl$nb) * 1.1)) + labs(x = "Threshold probability", y = "Net benefit", colour = NULL) +
  theme_bw(11) + theme(legend.position = "bottom", legend.direction = "vertical")
save_fig(p2, "figS_dca_incremental", 6.5, 5.5)

## ---------- heterogeneity: incremental value within CKM stage strata ----------
strat <- bind_rows(lapply(list("Stage 0-1" = 0:1, "Stage 2" = 2, "Stage 3" = 3), function(s) {
  i <- nh$ckm_stage %in% s
  if (sum(nh$status_cvd[i] == 1) < 15) return(NULL)
  sc <- riskRegression::Score(list(PREVENT = preds[[1]][i, j], Best = preds[[best]][i, j],
                                   MultiAxis = preds[["PREVENT + multi-axis (LASSO)"]][i, j]),
                              formula = Hist(time, status_cvd) ~ 1, data = nh[i, ], times = HORIZON_MAIN, cause = 1,
                              metrics = "auc", contrasts = TRUE)
  cbind(as.data.frame(sc$AUC$score)[, c("model", "AUC", "lower", "upper")], n = sum(i), events = sum(nh$status_cvd[i] == 1))
}), .id = "ckm_stratum")
save_tab(strat, "incremental_by_ckm_stage")
log_msg("06 done. Best single index over PREVENT: ", best)
