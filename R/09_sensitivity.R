## =============================================================
## 09_sensitivity.R —— 敏感性分析
## (1) CKM 分期不用 uACR（与 CHARLS 一致）的一致性；(2) 排除前 2 年内死亡；
## (3) 仅 HbA1c/uACR 非插补者；(4) 不同 CV 随机种子下 CKM-ISS 性能稳定性
## =============================================================
source("R/00_config.R"); source("R/00_packages.R"); source("R/functions.R")
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds")); IDX <- unlist(INDEX_LIST)
nh$cvd1 <- as.integer(nh$status_cvd == 1)
cov <- "age + female + race + edu + pir + smoke_cur + drink_ever + htn + dm + lipid_med + egfr"

## (1) staging with vs without uACR
tab <- table(with_uACR = nh$ckm_stage, without_uACR = nh$ckm_stage_noacr)
k <- sum(diag(tab)) / sum(tab)
save_tab(cbind(with_uACR = rownames(tab), as.data.frame.matrix(tab), agreement = k), "sens_ckm_stage_uacr_vs_no_uacr")

## per-SD cause-specific HR in alternative samples
hr_fun <- function(d, lab) bind_rows(lapply(IDX, function(x) {
  d$z <- zscore(d[[x]]); cv <- if (x == "egfr") sub(" \\+ egfr", "", cov) else cov
  f <- coxph(as.formula(paste("Surv(time, cvd1) ~ z +", cv)), data = d); s <- summary(f)$conf.int["z", ]
  data.frame(sample = lab, index = INDEX_LABEL[x], HR = s[1], lo = s[3], hi = s[4], n = nrow(d), events = sum(d$cvd1)) }))
sens <- bind_rows(
  hr_fun(nh, "Main"),
  hr_fun(nh %>% filter(!(time < 2 & status_cvd != 0)), "Excluding deaths within 2 years"),
  hr_fun(nh %>% filter(hba1c_missing == 0, uacr_missing == 0), "Measured HbA1c & uACR only (no imputation)"),
  hr_fun(nh %>% filter(lipid_med == 0), "Not on lipid-lowering therapy"),
  hr_fun(nh %>% filter(ckm_stage_noacr == ckm_stage), "Stage unchanged without uACR"))
save_tab(sens, "sens_hr_per_sd_cvd")

## (4) stability of OOF performance across 3 different fold seeds (PREVENT vs PREVENT+multi-axis via CSC)
stab <- bind_rows(lapply(c(1, 2, 3), function(s) {
  set.seed(SEED + s); f <- integer(nrow(nh)); for (g in 0:2) { i <- which(nh$status_cvd == g); f[i] <- sample(rep(1:N_FOLDS, length.out = length(i))) }
  nh$lp0 <- qlogis(pmin(pmax(nh$prevent10, 1e-4), 1 - 1e-4)); for (x in IDX) nh[[paste0("z_", x)]] <- zscore(winsor(nh[[x]]))
  oo <- function(v) { o <- numeric(nrow(nh)); for (k in 1:N_FOLDS) {
    m <- riskRegression::CSC(as.formula(paste("Hist(time, status_cvd) ~", paste(v, collapse = "+"))), data = nh[f != k, ])
    o[f == k] <- riskRegression::predictRisk(m, newdata = nh[f == k, ], times = HORIZON_MAIN, cause = 1) }; o }
  sc <- riskRegression::Score(list(PREVENT = oo("lp0"), `PREVENT + all indices` = oo(c("lp0", paste0("z_", IDX)))),
                              formula = Hist(time, status_cvd) ~ 1, data = nh, times = HORIZON_MAIN, cause = 1, metrics = "auc", contrasts = TRUE)
  cbind(seed = SEED + s, as.data.frame(sc$AUC$contrasts)[, c("model", "reference", "delta.AUC", "lower", "upper", "p")]) }))
save_tab(stab, "sens_cv_seed_stability")
log_msg("09 done.")
