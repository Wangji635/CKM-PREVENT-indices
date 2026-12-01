## =============================================================
## 07_ml_models.R —— 核心分析 2：竞争风险机器学习 + stacking 生成连续风险评分 CKM-ISS
## Core analysis 2: competing-risk survival ML (CoxNet, RSF-CR, XGBoost-Cox) + cross-fitted stacking
## => CKM-ISS (continuous 0-100 risk score). Internal validation = 5-fold out-of-fold predictions.
## Two tasks: "cvd" (CVD death, non-CVD death competing; PRIMARY) and "acm" (all-cause death; used for CHARLS)
## =============================================================
source("R/00_config.R"); source("R/00_packages.R"); source("R/functions.R")
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds"))
nh$fold <- readRDS(file.path(DIR_DATA, "folds_nhanes.rds"))
nh$lp0 <- qlogis(pmin(pmax(nh$prevent10, 1e-4), 1 - 1e-4))
IDX <- unlist(INDEX_LIST)

FEAT_CLIN <- c("age","female","smoke_cur","sbp","dbp","bp_med","dm","lipid_med","bmi","wc","fpg","hba1c","tg","tc","hdl","egfr")
FEAT_ALL  <- unique(c("lp0", FEAT_CLIN, IDX))          # 所有特征在 CHARLS 中均可获得 (shared feature space)
AXIS <- c(setNames(rep("PREVENT", 1), "lp0"), setNames(rep("Clinical", length(FEAT_CLIN)), FEAT_CLIN),
          setNames(rep("IR axis", length(INDEX_LIST$IR)), INDEX_LIST$IR),
          setNames(rep("Lipid axis", length(INDEX_LIST$Lipid)), INDEX_LIST$Lipid))
AXIS["egfr"] <- "Kidney axis"; AXIS[c("fpg","hba1c")] <- "IR axis"; AXIS[c("tg","tc","hdl")] <- "Lipid axis"
AXIS[c("bmi","wc")] <- "Adiposity"
saveRDS(list(FEAT_CLIN = FEAT_CLIN, FEAT_ALL = FEAT_ALL, AXIS = AXIS), file.path(DIR_MOD, "feature_spec.rds"))

## ======================= learners =======================
## each learner: fit(tr, st) -> object ; lp(obj, newdata) -> linear predictor (higher = riskier)
cal_model <- function(time, status, lp) {        # maps lp -> absolute risk, competing-risk aware
  d <- data.frame(time = time, status = status, lp = lp)
  if (any(status == 2)) riskRegression::CSC(Hist(time, status) ~ lp, data = d) else
    survival::coxph(Surv(time, status) ~ lp, data = d, x = TRUE)
}
L_coxnet <- list(
  fit = function(tr, st) {
    X <- as.matrix(tr[, FEAT_ALL]); y <- Surv(tr$time, as.integer(tr[[st]] == 1))
    glmnet::cv.glmnet(X, y, family = "cox", alpha = 0.5, nfolds = 10) },
  lp = function(o, nd) as.numeric(predict(o, as.matrix(nd[, FEAT_ALL]), s = "lambda.min", type = "link")))
L_xgb <- list(
  fit = function(tr, st) {
    X <- as.matrix(tr[, FEAT_ALL]); ev <- tr[[st]] == 1
    dm <- xgboost::xgb.DMatrix(X, label = ifelse(ev, tr$time, -tr$time))
    par <- list(objective = "survival:cox", eval_metric = "cox-nloglik", eta = 0.02, max_depth = 3,
                min_child_weight = 10, subsample = 0.8, colsample_bytree = 0.7, lambda = 2, nthread = N_CORES)
    cv <- xgboost::xgb.cv(params = par, data = dm, nrounds = 3000, nfold = 5, early_stopping_rounds = 100, verbose = 0)
    nb <- cv$best_iteration %||% cv$early_stop$best_iteration %||% which.min(cv$evaluation_log[[4]])
    xgboost::xgb.train(params = par, data = dm, nrounds = max(nb, 20), verbose = 0) },
  lp = function(o, nd) as.numeric(predict(o, xgboost::xgb.DMatrix(as.matrix(nd[, FEAT_ALL])), outputmargin = TRUE)))

## calibrated wrapper: inner 5-fold OOF lp -> calibration model (avoids optimistic in-sample lp)
fit_calibrated <- function(L, tr, st) {
  inner <- sample(rep(1:5, length.out = nrow(tr))); lp_oof <- numeric(nrow(tr))
  for (k in 1:5) { o <- L$fit(tr[inner != k, ], st); lp_oof[inner == k] <- L$lp(o, tr[inner == k, ]) }
  list(L = L, obj = L$fit(tr, st), cal = cal_model(tr$time, tr[[st]], lp_oof))
}
pr_risk <- function(m, nd, times) {
  if (inherits(m, "coxph")) riskRegression::predictRisk(m, newdata = nd, times = times)
  else riskRegression::predictRisk(m, newdata = nd, times = times, cause = 1)
}
pred_calibrated <- function(m, nd, times) pr_risk(m$cal, data.frame(lp = m$L$lp(m$obj, nd)), times)

fit_learner <- function(name, tr, st) {
  fml <- function(v) as.formula(paste0(if (any(tr[[st]] == 2)) "Hist(time, " else "Surv(time, ", st, ") ~ ", paste(v, collapse = " + ")))
  cr <- any(tr[[st]] == 2)
  switch(name,
    prevent  = if (cr) riskRegression::CSC(fml("lp0"), data = tr) else coxph(fml("lp0"), data = tr, x = TRUE),
    clin_cox = if (cr) riskRegression::CSC(fml(FEAT_CLIN), data = tr) else coxph(fml(FEAT_CLIN), data = tr, x = TRUE),
    coxnet   = fit_calibrated(L_coxnet, tr, st),
    xgb      = fit_calibrated(L_xgb, tr, st),
    rsf      = {
      args <- list(formula = as.formula(paste0("Surv(time, ", st, ") ~ .")), data = tr[, c("time", st, FEAT_ALL)],
                   ntree = 500, nodesize = 20, nsplit = 10, splitrule = if (cr) "logrankCR" else "logrank",
                   importance = "none")
      if (cr) args$cause <- 1
      do.call(randomForestSRC::rfsrc, args) })
}
predict_learner <- function(m, nd, times) {
  if (is.list(m) && !is.null(m[["cal", exact = TRUE]])) return(pred_calibrated(m, nd, times))
  pr_risk(m, nd, times)
}
LEARNERS <- c(prevent = "PREVENT (recalibrated)", clin_cox = "Cox, PREVENT variables refit",
              coxnet = "CoxNet (elastic net)", rsf = "Random survival forest (CR)", xgb = "XGBoost-Cox")

## ======================= stacking (cross-fitted simplex weights minimising IPCW-Brier) =======================
stack_weights <- function(P, time, status, t) {   # P: n x K risk matrix at horizon t
  w <- ipcw_weights(time, status, t); y <- as.numeric(time <= t & status == 1)
  f <- function(a) { ww <- exp(a) / sum(exp(a)); sum(w * (y - P %*% ww)^2) }
  best <- NULL
  for (s in 1:5) { o <- optim(rnorm(ncol(P), 0, .5), f, method = "BFGS"); if (is.null(best) || o$value < best$value) best <- o }
  setNames(exp(best$par) / sum(exp(best$par)), colnames(P))
}

## ======================= run one task =======================
run_task <- function(task) {
  st <- if (task == "cvd") "status_cvd" else "status_acm"
  d <- nh; d$status <- d[[st]]
  log_msg("07 [", task, "] events = ", sum(d[[st]] == 1))
  ## ---------- outer 5-fold OOF ----------
  oof <- lapply(names(LEARNERS), function(x) matrix(NA_real_, nrow(d), length(HORIZONS_NH)))
  names(oof) <- names(LEARNERS)
  for (k in 1:N_FOLDS) {
    tr <- d[d$fold != k, ]; te <- d[d$fold == k, ]
    for (ln in names(LEARNERS)) {
      log_msg("07 [", task, "] fold ", k, " learner ", ln)
      m <- fit_learner(ln, tr, st)
      oof[[ln]][d$fold == k, ] <- predict_learner(m, te, HORIZONS_NH)
    }
  }
  ## ---------- cross-fitted stack ----------
  oof$stack <- matrix(NA_real_, nrow(d), length(HORIZONS_NH))
  W <- list()
  for (j in seq_along(HORIZONS_NH)) {
    P <- sapply(names(LEARNERS), function(ln) oof[[ln]][, j])
    for (k in 1:N_FOLDS) {
      i <- d$fold != k
      wk <- stack_weights(P[i, ], d$time[i], d[[st]][i], HORIZONS_NH[j])
      oof$stack[d$fold == k, j] <- P[d$fold == k, ] %*% wk
    }
    W[[paste0("t", HORIZONS_NH[j])]] <- stack_weights(P, d$time, d[[st]], HORIZONS_NH[j])   # final weights (for CHARLS)
  }
  save_tab(do.call(rbind, lapply(names(W), function(t) data.frame(horizon = t, learner = names(W[[t]]), weight = W[[t]]))),
           paste0("stack_weights_", task))
  saveRDS(oof, file.path(DIR_DATA, paste0("oof_ml_", task, ".rds")))
  labs <- c(LEARNERS, stack = "CKM-ISS (stacked ensemble)")

  ## ---------- discrimination / overall accuracy ----------
  perf <- list(); contr <- list()
  for (j in seq_along(HORIZONS_NH)) {
    pl <- setNames(lapply(names(labs), function(x) oof[[x]][, j]), labs)
    sc <- riskRegression::Score(pl, formula = as.formula(paste0("Hist(time, ", st, ") ~ 1")), data = d,
                                times = HORIZONS_NH[j], cause = 1, metrics = c("auc", "brier"), summary = "ipa",
                                null.model = TRUE, contrasts = TRUE, conf.int = TRUE)
    perf[[j]] <- as.data.frame(sc$AUC$score) %>% select(model, times, AUC, AUC_lo = lower, AUC_hi = upper) %>%
      left_join(as.data.frame(sc$Brier$score) %>% select(model, times, Brier, Brier_lo = lower, Brier_hi = upper, IPA), by = c("model","times"))
    contr[[j]] <- as.data.frame(sc$AUC$contrasts) %>% filter(reference %in% labs[c("prevent","clin_cox")]) %>%
      select(model, reference, times, dAUC = delta.AUC, lo = lower, hi = upper, p)
  }
  save_tab(bind_rows(perf), paste0("ml_performance_", task))
  save_tab(bind_rows(contr), paste0("ml_contrasts_", task))
  jm <- which(HORIZONS_NH == HORIZON_MAIN)

  ## Harrell-type comparison requested in protocol: DeLong on binary 10-y status (sensitivity only)
  yb <- y_at_t(d$time, d[[st]], HORIZON_MAIN); ok <- !is.na(yb)
  r_st <- pROC::roc(yb[ok], oof$stack[ok, jm], quiet = TRUE)
  dl <- bind_rows(lapply(setdiff(names(LEARNERS), "stack"), function(x) {
    r <- pROC::roc(yb[ok], oof[[x]][ok, jm], quiet = TRUE); tt <- pROC::roc.test(r_st, r, method = "delong")
    data.frame(comparison = paste("CKM-ISS vs", labs[x]), auc_iss = as.numeric(pROC::auc(r_st)), auc_other = as.numeric(pROC::auc(r)), p = tt$p.value) }))
  save_tab(dl, paste0("delong_binary10y_", task))

  ## ---------- calibration ----------
  cal <- bind_rows(lapply(names(labs), function(x) { ct <- calib_table(oof[[x]][, jm], d$time, d[[st]], HORIZON_MAIN)
    transform(ct$table, model = labs[x], OE = ct$OE, slope = calib_slope(oof[[x]][, jm], d$time, d[[st]])) }))
  save_tab(cal, paste0("calibration_deciles_", task))
  pc <- ggplot(cal, aes(pred, obs)) + geom_abline(lty = 2) + geom_point() + geom_line() +
    facet_wrap(~model, ncol = 3) + coord_equal() +
    geom_text(data = distinct(cal, model, OE, slope), aes(x = 0, y = max(cal$obs, na.rm = TRUE),
              label = sprintf("O/E %.2f\nslope %.2f", OE, slope)), hjust = 0, vjust = 1, size = 3) +
    labs(x = sprintf("Predicted %d-y risk", HORIZON_MAIN), y = "Observed (Aalen-Johansen)") + theme_bw(10)
  save_fig(pc, paste0("fig5_calibration_", task), 10, 7)

  ## ---------- DCA ----------
  dca <- bind_rows(lapply(names(labs), function(x) transform(net_benefit(oof[[x]][, jm], d$time, d[[st]], HORIZON_MAIN,
                    seq(.005, if (task == "cvd") .15 else .40, .005)), model = labs[x])))
  save_tab(dca, paste0("dca_ml_", task))
  dd <- bind_rows(dca %>% transmute(threshold, nb = nb_model, model),
                  dca %>% distinct(threshold, .keep_all = TRUE) %>% transmute(threshold, nb = nb_all, model = "Treat all"),
                  dca %>% distinct(threshold) %>% transmute(threshold, nb = 0, model = "Treat none"))
  pd <- ggplot(dd, aes(threshold, nb, colour = model)) + geom_line() + coord_cartesian(ylim = c(-.005, max(dd$nb) * 1.1)) +
    labs(x = "Threshold probability", y = "Net benefit", colour = NULL) + theme_bw(10) +
    theme(legend.position = "bottom", legend.direction = "vertical")
  save_fig(pd, paste0("fig6_dca_", task), 6.5, 6)

  ## ---------- NRI / IDI: CKM-ISS vs PREVENT ----------
  save_tab(nri_idi(oof$prevent[, jm], oof$stack[, jm], yb, B = N_BOOT), paste0("nri_idi_iss_vs_prevent_", task))

  ## ---------- subgroup discrimination ----------
  sg <- list(`Age <65` = d$age < 65, `Age >=65` = d$age >= 65, Men = d$female == 0, Women = d$female == 1,
             Diabetes = d$dm == 1, `No diabetes` = d$dm == 0, `CKM 0-1` = d$ckm_stage <= 1, `CKM 2` = d$ckm_stage == 2,
             `CKM 3` = d$ckm_stage == 3, `NH White` = d$race == "NH White", `NH Black` = d$race == "NH Black",
             Hispanic = d$race %in% c("Mexican American","Other Hispanic"))
  sgr <- bind_rows(lapply(names(sg), function(g) { i <- sg[[g]]; if (sum(d[[st]][i] == 1) < 15) return(NULL)
    sc <- riskRegression::Score(list(PREVENT = oof$prevent[i, jm], `CKM-ISS` = oof$stack[i, jm]),
                                formula = as.formula(paste0("Hist(time, ", st, ") ~ 1")), data = d[i, ],
                                times = HORIZON_MAIN, cause = 1, metrics = "auc", contrasts = TRUE)
    s <- as.data.frame(sc$AUC$score); c <- as.data.frame(sc$AUC$contrasts)
    data.frame(subgroup = g, n = sum(i), events = sum(d[[st]][i] == 1), AUC_PREVENT = s$AUC[1], AUC_ISS = s$AUC[2],
               dAUC = c$delta.AUC[1], lo = c$lower[1], hi = c$upper[1], p = c$p[1]) }))
  save_tab(sgr, paste0("subgroup_auc_", task))

  ## ---------- CKM-ISS score & within-stage heterogeneity ----------
  d$iss <- 100 * oof$stack[, jm]
  cuts <- quantile(d$iss, c(1/3, 2/3)); d$iss_grp <- cut(d$iss, c(-Inf, cuts, Inf), labels = c("Low", "Intermediate", "High"))
  save_tab(data.frame(cut = c("T1/T2", "T2/T3"), iss_value = cuts), paste0("iss_tertile_cutoffs_", task))
  xt <- d %>% group_by(ckm_stage, iss_grp) %>% summarise(n = n(), events = sum(.data[[st]] == 1),
                                                         cif10 = aj_cif(time, .data[[st]], HORIZON_MAIN), .groups = "drop")
  save_tab(xt, paste0("ckm_stage_by_iss_group_", task))
  d$sgrp <- interaction(paste("Stage", d$ckm_stage), d$iss_grp, sep = " / ")
  fs <- if (task == "cvd") factor(d$status_cvd, 0:2, c("cens","ev","other")) else factor(d$status_acm, 0:1, c("cens","ev"))
  sf <- survfit(Surv(d$time, fs) ~ d$sgrp); ss <- summary(sf, times = seq(0, 16, .25), extend = TRUE)
  cdf <- data.frame(time = ss$time, grp = sub("d\\$sgrp=", "", ss$strata), cif = as.matrix(ss$pstate)[, match("ev", sf$states)])
  cdf <- tidyr::separate(cdf, grp, c("stage", "iss"), sep = " / ")
  pw <- ggplot(cdf, aes(time, cif, colour = iss)) + geom_step() + facet_wrap(~stage, nrow = 1) +
    labs(x = "Years", y = paste("Cumulative incidence,", ifelse(task == "cvd", "CVD death", "all-cause death")), colour = "CKM-ISS") + theme_bw(10)
  save_fig(pw, paste0("fig7_within_stage_heterogeneity_", task), 11, 3.8)

  ## ---------- final models on full NHANES (for SHAP & CHARLS) ----------
  log_msg("07 [", task, "] fitting final models on full data")
  final <- lapply(names(LEARNERS), function(ln) fit_learner(ln, d, st)); names(final) <- names(LEARNERS)
  saveRDS(list(models = final, weights = W, task = task, st = st), file.path(DIR_MOD, paste0("final_models_", task, ".rds")))

  ## ---------- SHAP (XGBoost) + axis-level attribution ----------
  X <- as.matrix(d[, FEAT_ALL])
  sv <- shapviz::shapviz(final$xgb$obj, X_pred = X, X = as.data.frame(X))
  save_fig(shapviz::sv_importance(sv, kind = "beeswarm", max_display = 20) + theme_bw(10), paste0("fig8a_shap_beeswarm_", task), 7.5, 7)
  imp <- data.frame(feature = colnames(X), mean_abs_shap = colMeans(abs(sv$S)), axis = AXIS[colnames(X)]) %>% arrange(desc(mean_abs_shap))
  save_tab(imp, paste0("shap_importance_", task))
  ax <- imp %>% group_by(axis) %>% summarise(mean_abs_shap = sum(mean_abs_shap)) %>% mutate(share = mean_abs_shap / sum(mean_abs_shap))
  save_tab(ax, paste0("shap_axis_share_", task))
  pa <- ggplot(ax, aes(reorder(axis, share), share)) + geom_col() + coord_flip() + scale_y_continuous(labels = scales::percent) +
    labs(x = NULL, y = "Share of total |SHAP|") + theme_bw(11)
  save_fig(pa, paste0("fig8b_shap_axis_share_", task), 5.5, 3.5)
  top <- head(setdiff(imp$feature, c("lp0", "age")), 4)
  save_fig(patchwork::wrap_plots(lapply(top, function(f) shapviz::sv_dependence(sv, v = f) + theme_bw(9)), ncol = 2),
           paste0("fig8c_shap_dependence_", task), 8, 6.5)
  invisible(NULL)
}

set.seed(SEED); run_task("cvd")
set.seed(SEED); run_task("acm")
log_msg("07 done.")
