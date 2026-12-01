## =============================================================
## 05_descriptive_association.R —— 基线表、各复合指标与 CVD 死亡的关联（竞争风险）、RCS、CIF
## Table 1; per-index cause-specific HR & Fine-Gray sHR; RCS; cumulative incidence; correlation
## =============================================================
source("R/00_config.R"); source("R/00_packages.R"); source("R/functions.R")
nh <- readRDS(file.path(DIR_DATA, "nhanes_analytic.rds"))
IDX <- unlist(INDEX_LIST)

## ------------------------------ Table 1 ------------------------------
nh$outcome_grp <- factor(nh$status_cvd, 0:2, c("Alive", "CVD death", "Non-CVD death"))
nh$ckm_f <- factor(nh$ckm_stage, 0:3, paste("Stage", 0:3))
t1vars <- c("age","female","race","edu","pir","smoke_cur","drink_ever","bmi","wc","sbp","dbp","htn","dm","bp_med","lipid_med",
            "fpg","hba1c","tg","tc","hdl","ldl_s","egfr","uacr","prevent10","ckm_f", IDX)
t1fac <- c("female","race","edu","smoke_cur","drink_ever","htn","dm","bp_med","lipid_med","ckm_f")
nonnorm <- c("tg","uacr","pir","prevent10","fpg","rc","cmi","aip","nonhdl_hdl")
mk <- function(strata, data, name) {
  t <- tableone::CreateTableOne(vars = setdiff(t1vars, if (strata == "ckm_f") "ckm_f"), strata = strata,
                                data = data, factorVars = intersect(t1fac, t1vars), addOverall = TRUE)
  out <- print(t, nonnormal = nonnorm, showAllLevels = TRUE, printToggle = FALSE, noSpaces = TRUE)
  save_tab(cbind(Variable = rownames(out), out), name)
}
mk("outcome_grp", nh, "table1_by_outcome")
mk("ckm_f", nh, "table1_by_ckm_stage")
## survey-weighted (fasting subsample weights, 8 cycles combined)
des <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~wt_fast, nest = TRUE, data = nh[nh$wt_fast > 0, ])
tw <- tableone::svyCreateTableOne(vars = setdiff(t1vars, "ckm_f"), strata = "ckm_f", data = des,
                                  factorVars = setdiff(intersect(t1fac, t1vars), "ckm_f"), addOverall = TRUE)
outw <- print(tw, nonnormal = nonnorm, showAllLevels = TRUE, printToggle = FALSE, noSpaces = TRUE)
save_tab(cbind(Variable = rownames(outw), outw), "table1_weighted_by_ckm_stage")

## event counts / incidence
ev <- nh %>% group_by(ckm_f) %>% summarise(n = n(), py = sum(time), cvd = sum(status_cvd == 1), acm = sum(status_acm == 1),
                                           cvd_rate_1000py = 1000 * cvd / py, acm_rate_1000py = 1000 * acm / py)
save_tab(ev, "event_rates_by_ckm_stage")

## ------------------------------ per-index associations ------------------------------
covM1 <- "age + female + race"
covM2 <- paste(covM1, "+ edu + pir + smoke_cur + drink_ever")
covM3 <- paste(covM2, "+ htn + dm + lipid_med + egfr")
nh$cvd1 <- as.integer(nh$status_cvd == 1)
fg_data <- function(d, x, cov) {   # Fine-Gray expanded data
  d$st <- factor(d$status_cvd, 0:2, c("cens", "cvd", "other"))
  f <- as.formula(paste("Surv(time, st) ~", x, "+", cov))
  survival::finegray(f, data = d, etype = "cvd")
}
one_index <- function(x) {
  d <- nh; d$z <- zscore(d[[x]]); d$q <- dplyr::ntile(d[[x]], 4)
  d$qmed <- ave(d[[x]], d$q, FUN = median); d$qf <- factor(d$q)
  res <- list()
  for (m in c("M1", "M2", "M3")) {
    cv <- get(paste0("cov", m)); if (x == "egfr") cv <- sub(" \\+ egfr", "", cv)
    cs <- coxph(as.formula(paste("Surv(time, cvd1) ~ z +", cv)), data = d)
    ac <- coxph(as.formula(paste("Surv(time, status_acm) ~ z +", cv)), data = d)
    fgd <- fg_data(d, "z", cv)
    fg <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~ z +", cv)), data = fgd, weights = fgwt)
    g <- function(f, lab) { s <- summary(f)$conf.int["z", ]; p <- summary(f)$coefficients["z", ncol(summary(f)$coefficients)]
      data.frame(index = x, model = m, outcome = lab, HR = s[1], lo = s[3], hi = s[4], p = p) }
    res[[m]] <- rbind(g(cs, "CVD death (cause-specific HR per SD)"), g(fg, "CVD death (Fine-Gray sHR per SD)"),
                      g(ac, "All-cause death (HR per SD)"))
  }
  ## quartiles, Model 3, cause-specific
  cv <- covM3; if (x == "egfr") cv <- sub(" \\+ egfr", "", cv)
  cq <- coxph(as.formula(paste("Surv(time, cvd1) ~ qf +", cv)), data = d)
  ct <- coxph(as.formula(paste("Surv(time, cvd1) ~ qmed +", cv)), data = d)
  sq <- summary(cq)$conf.int[paste0("qf", 2:4), , drop = FALSE]
  quart <- data.frame(index = x, quartile = paste0("Q", 1:4), events = as.vector(tapply(d$cvd1, d$q, sum)),
                      n = as.vector(table(d$q)), HR = c(1, sq[, 1]), lo = c(1, sq[, 3]), hi = c(1, sq[, 4]),
                      p_trend = summary(ct)$coefficients["qmed", 5])
  list(per_sd = bind_rows(res), quart = quart)
}
assoc <- lapply(IDX, function(x) { log_msg("association: ", x); one_index(x) })
per_sd <- bind_rows(lapply(assoc, `[[`, "per_sd")) %>% group_by(model, outcome) %>%
  mutate(q_fdr = p.adjust(p, "BH")) %>% ungroup() %>% mutate(label = INDEX_LABEL[index])
save_tab(per_sd, "assoc_per_sd_all_models")
save_tab(bind_rows(lapply(assoc, `[[`, "quart")), "assoc_quartiles_M3_cvd")

## survey-weighted sensitivity (Model 3, per SD, CVD death cause-specific)
sw <- bind_rows(lapply(IDX, function(x) {
  nh$z <- zscore(nh[[x]]); cv <- covM3; if (x == "egfr") cv <- sub(" \\+ egfr", "", cv)
  dd <- survey::svydesign(ids = ~psu, strata = ~strata, weights = ~wt_fast, nest = TRUE, data = nh[nh$wt_fast > 0, ])
  f <- survey::svycoxph(as.formula(paste("Surv(time, cvd1) ~ z +", cv)), design = dd)
  ci <- exp(confint(f)["z", ]); data.frame(index = x, HR = exp(coef(f)["z"]), lo = ci[1], hi = ci[2])
}))
save_tab(sw, "assoc_survey_weighted_M3_cvd")

## forest plot (Model 3)
fp <- per_sd %>% filter(model == "M3") %>%
  mutate(axis = case_when(index %in% INDEX_LIST$IR ~ "IR axis", index %in% INDEX_LIST$Lipid ~ "Lipid axis", TRUE ~ "Kidney axis"))
p <- ggplot(fp, aes(HR, reorder(label, HR), colour = axis)) + geom_vline(xintercept = 1, lty = 2) +
  geom_pointrange(aes(xmin = lo, xmax = hi)) + facet_wrap(~outcome, ncol = 3) + scale_x_log10() +
  labs(x = "Hazard ratio per 1-SD (log scale)", y = NULL, colour = NULL) + theme_bw(11) + theme(legend.position = "bottom")
save_fig(p, "fig2_forest_per_sd_M3", 12, 5.5)

## ------------------------------ RCS (cause-specific, Model 3) ------------------------------
dd <- rms::datadist(nh); options(datadist = "dd")
rcs_plots <- list(); rcs_p <- list()
for (x in IDX) {
  cv <- covM3; if (x == "egfr") cv <- sub(" \\+ egfr", "", cv)
  nh$xx <- winsor(nh[[x]], c(.01, .99)); dd <- rms::datadist(nh); options(datadist = "dd")
  f <- rms::cph(as.formula(paste("Surv(time, cvd1) ~ rcs(xx, 4) +", cv)), data = nh, x = TRUE, y = TRUE)
  an <- anova(f); pnl <- an[grep("Nonlinear", rownames(an))[1], "P"]; pov <- an["xx", "P"]
  ref <- median(nh$xx); pr <- rms::Predict(f, xx, ref.zero = TRUE, fun = exp)
  rcs_p[[x]] <- data.frame(index = x, p_overall = pov, p_nonlinear = pnl)
  rcs_plots[[x]] <- ggplot(as.data.frame(pr), aes(xx, yhat)) + geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2) +
    geom_line() + geom_hline(yintercept = 1, lty = 2) +
    labs(x = INDEX_LABEL[x], y = "HR (CVD death)", subtitle = sprintf("P-overall %s; P-nonlinear %s",
         base::format.pval(pov, digits = 2, eps = .001), base::format.pval(pnl, digits = 2, eps = .001))) + theme_bw(9)
}
save_tab(bind_rows(rcs_p), "rcs_pvalues")
save_fig(patchwork::wrap_plots(rcs_plots, ncol = 4), "fig3_rcs_all_indices", 14, 10)

## ------------------------------ CIF by CKM stage & by quartile ------------------------------
cif_curve <- function(d, grp) {
  d$st <- factor(d$status_cvd, 0:2, c("cens", "cvd", "other"))
  s <- survfit(as.formula(paste("Surv(time, st) ~", grp)), data = d)
  ss <- summary(s, times = seq(0, 16, .25), extend = TRUE)
  data.frame(time = ss$time, group = ss$strata, cif = ss$pstate[, match("cvd", s$states)])
}
p <- ggplot(cif_curve(nh, "ckm_f"), aes(time, cif, colour = group)) + geom_step() +
  labs(x = "Years", y = "Cumulative incidence of CVD death", colour = NULL) + theme_bw()
save_fig(p, "figS_cif_by_ckm_stage", 6, 4.5)
gray <- cmprsk::cuminc(nh$time, nh$status_cvd, nh$ckm_stage)
save_tab(data.frame(test = "Gray test CVD death by CKM stage", stat = gray$Tests[1, "stat"], p = gray$Tests[1, "pv"]), "gray_test_ckm")

## ------------------------------ correlation among indices ------------------------------
cm <- cor(nh[IDX], method = "spearman")
save_tab(cbind(index = rownames(cm), round(cm, 3)), "index_spearman_correlation")
cmd <- as.data.frame(as.table(cm)); names(cmd) <- c("a", "b", "r")
p <- ggplot(cmd, aes(INDEX_LABEL[as.character(a)], INDEX_LABEL[as.character(b)], fill = r)) + geom_tile() +
  geom_text(aes(label = sprintf("%.2f", r)), size = 2.6) + scale_fill_gradient2(limits = c(-1, 1)) +
  labs(x = NULL, y = NULL) + theme_minimal(9) + theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p, "figS_index_correlation", 7.5, 6.5)
log_msg("05 done.")
