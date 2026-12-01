## =============================================================
## functions.R —— 指标计算、eGFR、KDIGO、CKM 分期、PREVENT、评价工具
## Shared helpers used by BOTH NHANES and CHARLS (guarantees identical definitions)
## =============================================================

`%||%` <- function(a, b) if (is.null(a)) b else a
first_present <- function(df, cands) { x <- intersect(cands, names(df)); if (length(x)) x[1] else NA_character_ }
num <- function(x) suppressWarnings(as.numeric(as.character(x)))
zscore <- function(x, m = mean(x, na.rm = TRUE), s = sd(x, na.rm = TRUE)) (x - m) / s
winsor <- function(x, p = c(.005, .995)) { q <- quantile(x, p, na.rm = TRUE); pmin(pmax(x, q[1]), q[2]) }

## ---------- eGFR: CKD-EPI 2021 race-free creatinine equation ----------
egfr_ckdepi2021 <- function(scr_mgdl, age, female) {
  k <- ifelse(female == 1, 0.7, 0.9); a <- ifelse(female == 1, -0.241, -0.302)
  142 * pmin(scr_mgdl / k, 1)^a * pmax(scr_mgdl / k, 1)^(-1.200) * 0.9938^age * ifelse(female == 1, 1.012, 1)
}

## ---------- LDL-C: Sampson/NIH equation (same formula in both cohorts) ----------
## NHANES LBDLDL is Friedewald -> RC = TG/5 exactly (no new information). Sampson avoids this.
ldl_sampson <- function(tc, hdl, tg) {
  nonhdl <- tc - hdl
  tc / 0.948 - hdl / 0.971 - (tg / 8.56 + tg * nonhdl / 2140 - tg^2 / 16100) - 9.44
}

## ---------- Composite cardiometabolic indices (inputs in mg/dL, cm, kg, %) ----------
calc_indices <- function(d) {
  tg_mmol  <- d$tg / 88.57; hdl_mmol <- d$hdl / 38.67
  whtr     <- d$wc / d$height
  bri      <- 364.2 - 365.5 * sqrt(pmax(1 - (d$wc / (2 * pi))^2 / (0.5 * d$height)^2, 0))
  absi     <- (d$wc / 100) / (d$bmi^(2/3) * (d$height / 100)^(1/2))
  d %>% mutate(
    whtr     = whtr,
    bri      = bri,
    absi     = absi,
    ## IR axis
    tyg      = log(tg * fpg / 2),
    tyg_bmi  = tyg * bmi,
    tyg_wc   = tyg * wc,
    tyg_whtr = tyg * whtr,
    tyg_bri  = tyg * bri,
    tyg_absi = tyg * absi,
    egdr     = 21.158 - 0.09 * wc - 3.407 * htn - 0.551 * hba1c,      # 低值 = 更强胰岛素抵抗
    ## Atherogenic lipid axis
    aip      = log10(tg_mmol / hdl_mmol),
    ldl_s    = ldl_sampson(tc, hdl, tg),
    rc       = tc - hdl - ldl_s,
    cmi      = (tg_mmol / hdl_mmol) * whtr,
    nonhdl_hdl = (tc - hdl) / hdl,
    ## Kidney axis: egfr already in data
    log_uacr = if ("uacr" %in% names(d)) log(pmax(uacr, 0.5)) else NA_real_
  )
}

INDEX_LIST <- list(
  IR     = c("tyg", "tyg_bmi", "tyg_wc", "tyg_whtr", "tyg_bri", "tyg_absi", "egdr"),
  Lipid  = c("aip", "rc", "cmi", "nonhdl_hdl"),
  Kidney = c("egfr")                     # NHANES-only sensitivity adds log_uacr
)
INDEX_LABEL <- c(tyg = "TyG", tyg_bmi = "TyG-BMI", tyg_wc = "TyG-WC", tyg_whtr = "TyG-WHtR",
                 tyg_bri = "TyG-BRI", tyg_absi = "TyG-ABSI", egdr = "eGDR", aip = "AIP",
                 rc = "Remnant cholesterol", cmi = "CMI", nonhdl_hdl = "Non-HDL/HDL",
                 egfr = "eGFR", log_uacr = "log uACR")

## ---------- KDIGO risk category (eGFR x albuminuria) ----------
## returns "low","moderate","high","very_high"; uACR NA -> assumed A1 (flagged)
kdigo_risk <- function(egfr, uacr) {
  A <- ifelse(is.na(uacr), 1, ifelse(uacr < 30, 1, ifelse(uacr <= 300, 2, 3)))
  G <- cut(egfr, c(-Inf, 15, 30, 45, 60, 90, Inf), right = FALSE,
           labels = c("G5", "G4", "G3b", "G3a", "G2", "G1"))
  G <- as.character(G)
  out <- rep(NA_character_, length(egfr))
  out[G %in% c("G1", "G2") & A == 1] <- "low"
  out[(G %in% c("G1", "G2") & A == 2) | (G == "G3a" & A == 1)] <- "moderate"
  out[(G %in% c("G1", "G2") & A == 3) | (G == "G3a" & A == 2) | (G == "G3b" & A == 1)] <- "high"
  out[(G == "G3a" & A == 3) | (G == "G3b" & A %in% 2:3) | (G %in% c("G4", "G5"))] <- "very_high"
  out
}

## ---------- PREVENT 10-y total CVD risk (base model) via preventr ----------
## Inputs are clamped to the equation's valid ranges (documented in Methods).
prevent_10y <- function(d) {
  clamp <- function(x, lo, hi) pmin(pmax(x, lo), hi)
  inp <- data.frame(
    age = clamp(d$age, 30, 79), sex = ifelse(d$female == 1, "female", "male"),
    sbp = clamp(d$sbp, 90, 180), bp_tx = d$bp_med == 1,
    total_c = clamp(d$tc, 130, 320), hdl_c = clamp(d$hdl, 20, 100),
    statin = d$lipid_med == 1, dm = d$dm == 1, smoking = d$smoke_cur == 1,
    egfr = clamp(d$egfr, 15, 140), bmi = clamp(d$bmi, 18.5, 39.9)
  )
  one <- function(i, mdl = "base") {
    r <- tryCatch(preventr::estimate_risk(
      age = inp$age[i], sex = inp$sex[i], sbp = inp$sbp[i], bp_tx = inp$bp_tx[i],
      total_c = inp$total_c[i], hdl_c = inp$hdl_c[i], statin = inp$statin[i],
      dm = inp$dm[i], smoking = inp$smoking[i], egfr = inp$egfr[i], bmi = inp$bmi[i],
      model = mdl, time = "10yr", chol_unit = "mg/dL", quiet = TRUE),
      error = function(e) NULL)
    if (is.null(r) && !is.null(mdl)) return(one(i, NULL))     # some preventr versions: model = NULL == base
    if (is.null(r)) return(NA_real_)
    if (!is.data.frame(r)) r <- r[[1]]
    as.numeric(r$total_cvd[1])
  }
  ok <- stats::complete.cases(inp)
  out <- rep(NA_real_, nrow(inp))
  idx <- which(ok)
  pb <- txtProgressBar(min = 0, max = length(idx), style = 3)
  for (j in seq_along(idx)) { out[idx[j]] <- one(idx[j]); if (j %% 200 == 0) setTxtProgressBar(pb, j) }
  close(pb)
  if (median(out, na.rm = TRUE) > 1) out <- out / 100        # percent -> proportion
  out
}

## ---------- AHA CKM stage 0-3 (stage 4 = clinical CVD, excluded upstream) ----------
ckm_stage <- function(d, asian = FALSE) {
  bmi_cut <- if (asian) 23 else 25
  wc_cut  <- ifelse(d$female == 1, if (asian) 80 else 88, if (asian) 90 else 102)
  prediab <- (!is.na(d$fpg) & d$fpg >= 100 & d$fpg < 126) | (!is.na(d$hba1c) & d$hba1c >= 5.7 & d$hba1c < 6.5)
  ## Metabolic syndrome (NCEP-ATP III; Asian WC cut-offs in CHARLS)
  mets_n <- (d$wc >= wc_cut) + (d$tg >= 150) + (d$hdl < ifelse(d$female == 1, 50, 40)) +
            (d$sbp >= 130 | d$dbp >= 85 | d$bp_med == 1) + (d$fpg >= 100 | d$dm == 1)
  mets <- !is.na(mets_n) & mets_n >= 3
  kd <- d$kdigo
  s1 <- (d$bmi >= bmi_cut) | (d$wc >= wc_cut) | prediab
  s2 <- (d$tg >= 135) | (d$htn == 1) | (d$dm == 1) | mets | kd %in% c("moderate", "high")
  s3 <- kd %in% "very_high" | (!is.na(d$prevent10) & d$prevent10 >= 0.20)
  st <- ifelse(s3 %in% TRUE, 3, ifelse(s2 %in% TRUE, 2, ifelse(s1 %in% TRUE, 1, 0)))
  st
}

## ---------- Competing-risk helpers ----------
## Inverse probability of censoring weights at horizon t
ipcw_weights <- function(time, status, t) {
  G <- survival::survfit(survival::Surv(time, status == 0) ~ 1)
  Gfun <- stepfun(G$time, c(1, G$surv))
  Gm <- Gfun(pmax(time - 1e-8, 0)); Gt <- Gfun(t)
  w <- ifelse(time <= t & status != 0, 1 / Gm, ifelse(time > t, 1 / Gt, 0))
  w
}
## IPCW Brier score at t for cause 1 (works for status 0/1 or 0/1/2)
brier_cr <- function(p, time, status, t, w = NULL) {
  if (is.null(w)) w <- ipcw_weights(time, status, t)
  y <- as.numeric(time <= t & status == 1)
  sum(w * (y - p)^2) / length(p)
}
## Aalen-Johansen cumulative incidence of cause 1 at t
aj_cif <- function(time, status, t) {
  if (length(time) == 0) return(NA_real_)
  if (all(status %in% c(0, 1))) {
    s <- survival::survfit(survival::Surv(time, status) ~ 1)
    return(1 - summary(s, times = t, extend = TRUE)$surv)
  }
  fs <- factor(status, levels = c(0, 1, 2), labels = c("cens", "ev1", "ev2"))
  s <- survival::survfit(survival::Surv(time, fs) ~ 1)
  ss <- summary(s, times = t, extend = TRUE)
  pst <- as.matrix(ss$pstate)
  as.numeric(pst[, match("ev1", s$states)])
}
## Decision curve: net benefit with competing risks (Aalen-Johansen)
net_benefit <- function(p, time, status, t, thresholds = seq(0.01, 0.30, by = 0.01)) {
  n <- length(p); cif_all <- aj_cif(time, status, t)
  do.call(rbind, lapply(thresholds, function(pt) {
    pos <- p >= pt; np <- sum(pos)
    cif_pos <- if (np > 0) aj_cif(time[pos], status[pos], t) else 0
    data.frame(threshold = pt,
               nb_model = cif_pos * np / n - (1 - cif_pos) * np / n * pt / (1 - pt),
               nb_all = cif_all - (1 - cif_all) * pt / (1 - pt), nb_none = 0)
  }))
}
## Binary outcome at t for NRI/IDI (censored before t without event are dropped)
y_at_t <- function(time, status, t) ifelse(time <= t & status == 1, 1, ifelse(time > t | status == 2, 0, NA))

## Continuous NRI + IDI with bootstrap CI
nri_idi <- function(p_old, p_new, y, B = 200) {
  ok <- !is.na(y) & !is.na(p_old) & !is.na(p_new); p0 <- p_old[ok]; p1 <- p_new[ok]; y <- y[ok]
  stat <- function(i) {
    yy <- y[i]; a <- p0[i]; b <- p1[i]; up <- b > a; dn <- b < a
    nri_e <- mean(up[yy == 1]) - mean(dn[yy == 1]); nri_ne <- mean(dn[yy == 0]) - mean(up[yy == 0])
    idi <- (mean(b[yy == 1]) - mean(a[yy == 1])) - (mean(b[yy == 0]) - mean(a[yy == 0]))
    c(nri = nri_e + nri_ne, nri_event = nri_e, nri_nonevent = nri_ne, idi = idi)
  }
  est <- stat(seq_along(y))
  bs <- t(replicate(B, stat(sample(seq_along(y), replace = TRUE))))
  ci <- apply(bs, 2, quantile, c(.025, .975), na.rm = TRUE)
  p <- apply(bs, 2, function(v) 2 * min(mean(v <= 0), mean(v >= 0)))
  data.frame(metric = names(est), est = est, lo = ci[1, ], hi = ci[2, ], p = pmin(1, pmax(p, 1 / B)))
}

## Calibration: observed (AJ) vs predicted by deciles + O/E + slope
calib_table <- function(p, time, status, t, g = 10) {
  grp <- dplyr::ntile(p, g)
  tab <- do.call(rbind, lapply(sort(unique(grp)), function(k) {
    i <- grp == k
    data.frame(group = k, pred = mean(p[i]), obs = aj_cif(time[i], status[i], t), n = sum(i))
  }))
  oe <- aj_cif(time, status, t) / mean(p)
  list(table = tab, OE = oe)
}
calib_slope <- function(p, time, status) {
  lp <- log(-log(1 - pmin(pmax(p, 1e-6), 1 - 1e-6)))
  if (any(status == 2)) {
    fg <- survival::finegray(survival::Surv(time, factor(status, 0:2)) ~ lp, data = data.frame(time, status, lp), etype = "1")
    f <- survival::coxph(survival::Surv(fgstart, fgstop, fgstatus) ~ lp, data = fg, weights = fgwt)
  } else f <- survival::coxph(survival::Surv(time, status) ~ lp)
  unname(coef(f))
}

## Save helpers
save_tab <- function(x, name) readr::write_csv(as.data.frame(x), file.path(DIR_TAB, paste0(name, ".csv")))
save_fig <- function(p, name, w = 7, h = 5) {
  ggplot2::ggsave(file.path(DIR_FIG, paste0(name, ".pdf")), p, width = w, height = h)
  ggplot2::ggsave(file.path(DIR_FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
}
log_msg <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " | ", ...); cat(m, "\n");
  cat(m, "\n", file = file.path(DIR_RES, "run_log.txt"), append = TRUE) }
