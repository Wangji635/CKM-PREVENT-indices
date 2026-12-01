## =============================================================
## 02_nhanes_build.R —— 从原始 XPT 重新构建 NHANES 2003-2018 分析队列
## Rebuild the analytic cohort from raw XPT so that every definition is transparent.
## 输出: data/nhanes_analytic.rds , results/tables/flow_nhanes.csv
## =============================================================
source("R/00_config.R"); source("R/00_packages.R"); source("R/functions.R")

folders <- c("2003-2004","2005-2006","2007-2008","2009-2010","2011-2012","2013-2014","2015-2016","2017-2018")

read_one <- function(folder, patterns, vars = NULL) {
  fl <- list.files(file.path(NHANES_RAW, folder), pattern = "\\.xpt$", ignore.case = TRUE, full.names = TRUE)
  b  <- toupper(tools::file_path_sans_ext(basename(fl)))
  hit <- fl[b %in% toupper(patterns)]
  if (!length(hit)) return(NULL)
  d <- haven::read_xpt(hit[1]); d <- haven::zap_labels(d)
  if (!is.null(vars)) d <- d[, intersect(c("SEQN", vars), names(d)), drop = FALSE]
  as.data.frame(d)
}

build_cycle <- function(folder) {
  s <- c("2003-2004"="C","2005-2006"="D","2007-2008"="E","2009-2010"="F",
         "2011-2012"="G","2013-2014"="H","2015-2016"="I","2017-2018"="J")[folder]
  p <- function(x) paste0(x, "_", s)
  demo <- read_one(folder, p("DEMO"), c("RIDAGEYR","RIAGENDR","RIDRETH1","DMDEDUC2","INDFMPIR","RIDEXPRG","WTMEC2YR","SDMVPSU","SDMVSTRA"))
  bmx  <- read_one(folder, p("BMX"),  c("BMXWT","BMXHT","BMXBMI","BMXWAIST"))
  bpx  <- read_one(folder, p("BPX"),  c(paste0("BPXSY",1:4), paste0("BPXDI",1:4)))
  bpq  <- read_one(folder, p("BPQ"),  c("BPQ020","BPQ040A","BPQ050A","BPQ090D","BPQ100D"))
  diq  <- read_one(folder, p("DIQ"),  c("DIQ010","DIQ050","DIQ070","DID070"))
  smq  <- read_one(folder, p("SMQ"),  c("SMQ020","SMQ040"))
  alq  <- read_one(folder, p("ALQ"),  c("ALQ101","ALQ111"))
  mcq  <- read_one(folder, p("MCQ"),  c("MCQ160B","MCQ160C","MCQ160D","MCQ160E","MCQ160F"))
  glu  <- read_one(folder, c(p("GLU"), "L10AM_C"), c("LBXGLU","WTSAF2YR"))
  trig <- read_one(folder, c(p("TRIGLY"), "L13AM_C"), c("LBXTR"))
  hdl  <- read_one(folder, c(p("HDL"), "L13_C"), c("LBDHDD","LBXHDD"))
  tch  <- read_one(folder, c(p("TCHOL"), "L13_C"), c("LBXTC"))
  bio  <- read_one(folder, c(p("BIOPRO"), "L40_C"), c("LBXSCR"))
  ghb  <- read_one(folder, c(p("GHB"), "L10_C"), c("LBXGH"))
  alb  <- read_one(folder, c(p("ALB_CR"), "L16_C"), c("URDACT","URXUMA","URXUCR"))
  if (is.null(ghb)) warning("HbA1c file missing for ", folder, " — run 01 first")
  if (is.null(alb)) warning("Urine ACR file missing for ", folder, " — run 01 first")

  d <- glu %>% inner_join(trig, by = "SEQN") %>% inner_join(demo, by = "SEQN")
  for (x in list(bmx, bpx, bpq, diq, smq, alq, mcq, hdl, tch, bio, ghb, alb))
    if (!is.null(x)) d <- d %>% left_join(x, by = "SEQN")
  d$cycle <- folder
  ## 统一 HDL 变量名
  d$HDL <- if ("LBDHDD" %in% names(d)) d$LBDHDD else d$LBXHDD
  ## 2005-2006 血肌酐校准 (CDC recommended): Scr_std = -0.016 + 0.978 * Scr
  if (folder == "2005-2006") d$LBXSCR <- -0.016 + 0.978 * d$LBXSCR
  ## uACR (mg/g)
  if (!"URDACT" %in% names(d)) d$URDACT <- NA_real_
  if (all(c("URXUMA","URXUCR") %in% names(d))) d$URDACT <- ifelse(is.na(d$URDACT), d$URXUMA / d$URXUCR * 100, d$URDACT)
  if (!"LBXGH" %in% names(d)) d$LBXGH <- NA_real_
  d
}

raw <- bind_rows(lapply(folders, build_cycle))
log_msg("NHANES raw fasting-subsample rows: ", nrow(raw))

mean_nz <- function(...) { m <- cbind(...); m[m == 0] <- NA; r <- rowMeans(m, na.rm = TRUE); r[is.nan(r)] <- NA; r }
g <- function(v) if (v %in% names(raw)) raw[[v]] else NA

nh <- data.frame(
  id = raw$SEQN, cycle = raw$cycle,
  age = raw$RIDAGEYR, female = as.integer(raw$RIAGENDR == 2),
  race = factor(raw$RIDRETH1, 1:5, c("Mexican American","Other Hispanic","NH White","NH Black","Other")),
  edu = cut(raw$DMDEDUC2, c(0, 2, 3, 5), labels = c("<High school","High school",">High school")),
  pir = raw$INDFMPIR, pregnant = as.integer(raw$RIDEXPRG %in% 1),
  wt_fast = raw$WTSAF2YR / length(folders), psu = raw$SDMVPSU, strata = raw$SDMVSTRA,
  height = raw$BMXHT, weight = raw$BMXWT, bmi = raw$BMXBMI, wc = raw$BMXWAIST,
  sbp = mean_nz(g("BPXSY1"), g("BPXSY2"), g("BPXSY3"), g("BPXSY4")),
  dbp = mean_nz(g("BPXDI1"), g("BPXDI2"), g("BPXDI3"), g("BPXDI4")),
  fpg = raw$LBXGLU, tg = raw$LBXTR, hdl = raw$HDL, tc = raw$LBXTC, scr = raw$LBXSCR,
  hba1c = raw$LBXGH, uacr = raw$URDACT,
  bp_med = as.integer(raw$BPQ050A %in% 1),
  lipid_med = as.integer(raw$BPQ100D %in% 1),
  dm_self = as.integer(raw$DIQ010 %in% 1),
  dm_med = as.integer(g("DIQ050") %in% 1 | g("DIQ070") %in% 1 | g("DID070") %in% 1),
  smoke_ever = ifelse(is.na(raw$SMQ020) | raw$SMQ020 > 2, NA, as.integer(raw$SMQ020 == 1)),
  smoke_cur = ifelse(is.na(raw$SMQ020) | raw$SMQ020 > 2, NA, as.integer(raw$SMQ020 == 1 & g("SMQ040") %in% c(1, 2))),
  drink_ever = ifelse(!is.na(g("ALQ101")), as.integer(g("ALQ101") == 1),
                      ifelse(!is.na(g("ALQ111")), as.integer(g("ALQ111") == 1), NA)),
  cvd_hx = as.integer(rowSums(sapply(c("MCQ160B","MCQ160C","MCQ160D","MCQ160E","MCQ160F"),
                                     function(v) g(v) %in% 1)) > 0)
)

## ---------- mortality linkage ----------
## Authorized data-import repair: the supplied mortality_all.csv split the
## follow-up fields at incorrect positions. Read the eight original CDC files
## using the official NHANES fixed-width specification; preserve the source CSV.
mort_files <- file.path(NHANES_RAW, "mortality",
                       paste0("NHANES_", gsub("-", "_", folders), "_MORT_2019_PUBLIC.dat"))
if (!all(file.exists(mort_files))) stop("Missing official mortality .dat file(s): ",
                                      paste(mort_files[!file.exists(mort_files)], collapse = ", "))
mort <- bind_rows(lapply(mort_files, function(f) readr::read_fwf(
  f, col_positions = readr::fwf_cols(
    SEQN = c(1, 6), ELIGSTAT = c(15, 15), MORTSTAT = c(16, 16),
    UCOD_LEADING = c(17, 19), DIABETES = c(20, 20), HYPERTEN = c(21, 21),
    PERMTH_INT = c(43, 45), PERMTH_EXM = c(46, 48)),
  col_types = readr::cols(.default = readr::col_double()),
  na = c("", "."), progress = FALSE)))
stopifnot(length(mort_files) == 8L, !anyDuplicated(mort$SEQN),
          all(is.na(mort$PERMTH_EXM) | (mort$PERMTH_EXM >= 0 & mort$PERMTH_EXM <= 205)))
log_msg("Mortality read from 8 official .dat files")
save_tab(data.frame(files = length(mort_files), rows = nrow(mort),
                    min_months = min(mort$PERMTH_EXM, na.rm = TRUE),
                    max_months = max(mort$PERMTH_EXM, na.rm = TRUE)), "mortality_import_checks")
mort <- mort %>% transmute(id = num(SEQN), eligstat = num(ELIGSTAT), mortstat = num(MORTSTAT),
                           ucod = num(UCOD_LEADING), fu_m = num(PERMTH_EXM))
nh <- nh %>% left_join(mort, by = "id")

## ---------- flow ----------
flow <- data.frame(step = "Fasting subsample with TG & FPG measured, 2003-2018", n = nrow(nh))
add <- function(df, lab) { flow <<- rbind(flow, data.frame(step = lab, n = nrow(df))); df }
nh <- nh %>% filter(!is.na(fpg), !is.na(tg)) %>% add("TG and FPG non-missing")
nh <- nh %>% filter(age >= AGE_MIN, age <= AGE_MAX) %>% add(paste0("Age ", AGE_MIN, "-", AGE_MAX))
nh <- nh %>% filter(pregnant == 0) %>% add("Not pregnant")
nh <- nh %>% filter(cvd_hx == 0) %>% add("No self-reported clinical CVD (excludes CKM stage 4)")
nh <- nh %>% filter(eligstat %in% 1, !is.na(mortstat), !is.na(fu_m)) %>% add("Eligible for mortality linkage")
nh <- nh %>% filter(!is.na(bmi), !is.na(wc), !is.na(height), !is.na(sbp), !is.na(tc), !is.na(hdl), !is.na(scr)) %>%
  add("Core anthropometric/lab variables non-missing")

## ---------- outcomes ----------
nh <- nh %>% mutate(
  time = pmax(fu_m, 0.5) / 12,
  status_cvd = case_when(mortstat == 0 ~ 0L, mortstat == 1 & ucod %in% c(1, 5) ~ 1L, mortstat == 1 ~ 2L),
  status_acm = as.integer(mortstat == 1))

## ---------- single imputation of secondary covariates (outcome NOT used) ----------
imp_vars <- c("age","female","race","edu","pir","bmi","wc","height","sbp","dbp","fpg","tg","hdl","tc","scr",
              "hba1c","uacr","bp_med","lipid_med","dm_self","dm_med","smoke_ever","smoke_cur","drink_ever")
miss_tab <- sapply(nh[imp_vars], function(x) mean(is.na(x)))
save_tab(data.frame(var = names(miss_tab), pct_missing = round(100 * miss_tab, 2)), "missing_nhanes")
nh$hba1c_missing <- as.integer(is.na(nh$hba1c)); nh$uacr_missing <- as.integer(is.na(nh$uacr))
bin_vars <- c("bp_med","lipid_med","dm_self","dm_med","smoke_ever","smoke_cur","drink_ever")
tmp <- nh[imp_vars]; tmp$uacr <- log(pmax(tmp$uacr, 0.1))
for (v in bin_vars) tmp[[v]] <- factor(tmp[[v]])
ini <- mice::mice(tmp, maxit = 0, printFlag = FALSE)
imp <- mice::mice(tmp, m = 1, maxit = 10, method = ini$method, seed = SEED, printFlag = FALSE)
cmp <- mice::complete(imp, 1)
for (v in imp_vars) nh[[v]] <- cmp[[v]]
for (v in bin_vars) nh[[v]] <- as.integer(as.character(nh[[v]]))
nh$uacr <- exp(nh$uacr)

## ---------- derived clinical definitions ----------
nh <- nh %>% mutate(
  egfr  = egfr_ckdepi2021(scr, age, female),
  dm    = as.integer(dm_self == 1 | dm_med == 1 | fpg >= 126 | hba1c >= 6.5),
  htn   = as.integer(sbp >= 130 | dbp >= 80 | bp_med == 1),
  kdigo = kdigo_risk(egfr, uacr),
  kdigo_noacr = kdigo_risk(egfr, NA))       # CHARLS-compatible (no uACR)
nh <- calc_indices(nh)
log_msg("Computing PREVENT for ", nrow(nh), " NHANES participants ...")
nh$prevent10 <- prevent_10y(nh)
nh$ckm_stage <- ckm_stage(nh, asian = FALSE)
nh$ckm_stage_noacr <- ckm_stage(transform(nh, kdigo = kdigo_noacr), asian = FALSE)

nh <- nh %>% filter(!is.na(prevent10), !is.na(ckm_stage)) %>% add("PREVENT computable; CKM stage 0-3 assigned")
save_tab(flow, "flow_nhanes")
saveRDS(nh, file.path(DIR_DATA, "nhanes_analytic.rds"))

log_msg("NHANES final N = ", nrow(nh), "; CVD deaths = ", sum(nh$status_cvd == 1),
        "; other deaths = ", sum(nh$status_cvd == 2), "; median FU = ", round(median(nh$time), 1), " y")
print(table(CKM_stage = nh$ckm_stage, CVD_death = nh$status_cvd))
