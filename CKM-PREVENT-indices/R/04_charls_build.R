## =============================================================
## 04_charls_build.R  (v2, 按你电脑上 CHARLS 字典的真实变量名重写)
## CHARLS 2011 基线 -> 随访至 2020 的外部验证队列
##   血检：2011/Blood2011.dta        体测：2011/biomarkers.dta
##   人口学/疾病/用药/吸烟/2013-2018 存活状态：H_CHARLS_D_Data.dta（Harmonized, 只到第 4 波 2018）
##   2020 存活状态：2020/Sample_Infor.dta (died, iyear, imonth) + 2020/Health_Status_and_Functioning.dta (是否受访)
##   死亡日期：H_CHARLS radyear/radmonth -> 2013/Exit_Interview -> 2020/Exit_Module -> 区间中点
## 主要结局：全因死亡（CHARLS 无可靠的死因编码，不做 CVD 死亡）
## 次要结局：2011-2018 新发心脏病/卒中（自报，死亡为竞争事件）
## =============================================================
source("R/00_config.R", encoding = "UTF-8"); source("R/00_packages.R", encoding = "UTF-8"); source("R/functions.R", encoding = "UTF-8")

## ---------- 读文件（优先精确路径；找不到时按文件名在 CHARLS 文件夹里搜索）----------
cfile <- function(rel) {
  p <- file.path(CHARLS_DIR, rel)
  if (file.exists(p)) return(p)
  hit <- list.files(CHARLS_DIR, pattern = paste0("^", basename(rel), "$"), recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
  yr <- dirname(rel); if (yr != ".") hit <- c(hit[grepl(yr, hit, fixed = TRUE)], hit)
  if (!length(hit)) stop("CHARLS 文件不存在：", rel)
  hit[1]
}
rd <- function(rel, vars) {
  d <- haven::read_dta(cfile(rel)); d <- as.data.frame(haven::zap_labels(d))
  miss <- setdiff(vars, names(d)); if (length(miss)) stop(rel, " 缺少变量：", paste(miss, collapse = ", "))
  d[, vars, drop = FALSE]
}
new_id <- function(x) { x <- as.character(x); ifelse(nchar(x) == 11, paste0(substr(x, 1, 9), "0", substr(x, 10, 11)), x) }
ym <- function(y, m) { y <- num(y); m <- num(m); m[is.na(m) | m < 1 | m > 12] <- 6.5; y + (m - 0.5) / 12 }

blood <- rd("2011/Blood2011.dta", c("ID", "newglu", "newtg", "newhdl", "newcho", "newldl", "newcrea", "newhba1c", "newcrp", "qc1_va003"))
bio   <- rd("2011/biomarkers.dta", c("ID", "qa003", "qa004", "qa007", "qa008", "qa011", "qa012", "qi002", "ql002", "qm002"))
H <- rd("H_CHARLS_D_Data.dta", c("ID", "ragender", "raeducl", "r1iwstat", "r1agey", "r1hibpe", "r1diabe", "r1hearte", "r1stroke",
                                 "r1rxhibp", "r1rxdiab", "r1rxdyslip", "r1smokev", "r1smoken", "r1iwy", "r1iwm",
                                 paste0("r", 2:4, "iwstat"), paste0("r", 2:4, "iwy"), paste0("r", 2:4, "iwm"),
                                 "radyear", "radmonth", paste0("r", 2:4, "hearte"), paste0("r", 2:4, "stroke")))
s18 <- rd("2018/Sample_Infor.dta", c("ID", "died", "iyear", "imonth"))
s20 <- rd("2020/Sample_Infor.dta", c("ID", "died", "iyear", "imonth"))
hs20 <- rd("2020/Health_Status_and_Functioning.dta", c("ID"))
ex13 <- rd("2013/Exit_Interview.dta", c("ID", "exb001_1", "exb001_2"))
ex20 <- rd("2020/Exit_Module.dta", c("ID", "exb001_1", "exb001_2"))

H$pid <- as.character(H$ID)
blood$pid <- new_id(blood$ID); bio$pid <- new_id(bio$ID)
for (nm in c("s18", "s20", "hs20", "ex13", "ex20")) { x <- get(nm); x$pid <- as.character(x$ID); assign(nm, x) }
idchk <- data.frame(file = c("Blood2011", "biomarkers", "Sample_Infor 2018", "Sample_Infor 2020", "Exit 2013", "Exit 2020"),
                    match_rate_with_H = c(mean(blood$pid %in% H$pid), mean(bio$pid %in% H$pid), mean(s18$pid %in% H$pid),
                                          mean(s20$pid %in% H$pid), mean(ex13$pid %in% H$pid), mean(ex20$pid %in% H$pid)))
save_tab(idchk, "charls_id_match_check"); print(idchk)
if (idchk$match_rate_with_H[1] < 0.9) stop("2011 血检 ID 与 Harmonized ID 匹配率 < 90%，请检查 new_id() 转换规则")

## ---------- 空腹编码自动核对：空腹组 TG 均值应更低 ----------
ftab <- blood %>% group_by(code = qc1_va003) %>% summarise(n = n(), mean_tg = mean(num(newtg), na.rm = TRUE), mean_glu = mean(num(newglu), na.rm = TRUE))
save_tab(ftab, "charls_fasting_code_check"); print(ftab)
fast_code <- ftab$code[!is.na(ftab$code)][which.min(ftab$mean_tg[!is.na(ftab$code)])]
log_msg("CHARLS fasting code used: qc1_va003 == ", fast_code)

## ---------- 基线变量 ----------
mean_ok <- function(...) { m <- cbind(...); m <- apply(m, 2, num); m[m <= 0 | m > 300] <- NA; r <- rowMeans(m, na.rm = TRUE); r[is.nan(r)] <- NA; r }
ch <- H %>% filter(r1iwstat == 1) %>%
  transmute(pid, age = num(r1agey), female = as.integer(num(ragender) == 2), edu_raw = num(raeducl),
            hibp = num(r1hibpe), diab = num(r1diabe), heart = num(r1hearte), stroke = num(r1stroke),
            bp_med = as.integer(num(r1rxhibp) %in% 1), dm_med = as.integer(num(r1rxdiab) %in% 1),
            lipid_med = as.integer(num(r1rxdyslip) %in% 1),
            smoke_ever = num(r1smokev), smoke_cur = ifelse(num(r1smokev) %in% 0, 0, num(r1smoken)),
            base_t = ym(r1iwy, r1iwm)) %>%
  inner_join(blood %>% transmute(pid, fasting = as.integer(qc1_va003 %in% fast_code),
                                 fpg = num(newglu), tg = num(newtg), hdl = num(newhdl), tc = num(newcho), ldl_direct = num(newldl),
                                 scr = num(newcrea), hba1c = num(newhba1c), crp = num(newcrp)), by = "pid") %>%
  inner_join(bio %>% transmute(pid, height = num(qi002), weight = num(ql002), wc = num(qm002),
                               sbp = mean_ok(qa003, qa007, qa011), dbp = mean_ok(qa004, qa008, qa012)), by = "pid")
ch$bmi <- ch$weight / (ch$height / 100)^2
ch$base_t[is.na(ch$base_t)] <- 2011.6

## ---------- 生存状态与随访时间（2011 -> 2020）----------
hh <- H[match(ch$pid, H$pid), ]
st  <- sapply(2:4, function(w) num(hh[[paste0("r", w, "iwstat")]]))         # 1 resp; 4 alive non-resp; 5 died this wave; 6 died earlier
wdt <- sapply(2:4, function(w) ym(hh[[paste0("r", w, "iwy")]], hh[[paste0("r", w, "iwm")]]))
nominal <- c(2013.6, 2015.6, 2018.6)
for (k in 1:3) wdt[is.na(wdt[, k]), k] <- nominal[k]
i18 <- match(ch$pid, s18$pid); i20 <- match(ch$pid, s20$pid)
d20 <- num(s20$died[i20]) %in% 1; d18 <- num(s18$died[i18]) %in% 1
t20 <- ym(s20$iyear[i20], s20$imonth[i20]); t20[is.na(t20)] <- 2020.7
resp20 <- ch$pid %in% hs20$pid
dH <- apply(st, 1, function(r) any(r %in% c(5, 6)))
ch$status_acm <- as.integer(dH | d18 | d20)

## 死亡日期
dt_H  <- ym(hh$radyear, hh$radmonth); dt_H[is.na(num(hh$radyear))] <- NA
e13 <- ex13[match(ch$pid, ex13$pid), ]; dt_13 <- ym(e13$exb001_1, e13$exb001_2); dt_13[is.na(num(e13$exb001_1))] <- NA
e20 <- ex20[match(ch$pid, ex20$pid), ]; dt_20 <- ym(e20$exb001_1, e20$exb001_2); dt_20[is.na(num(e20$exb001_1)) | num(e20$exb001_1) < 2011] <- NA
last_alive <- sapply(seq_len(nrow(ch)), function(i) {
  a <- which(st[i, ] %in% c(1, 4)); v <- if (length(a)) wdt[i, max(a)] else ch$base_t[i]
  if (resp20[i] && !d20[i]) v <- max(v, t20[i]); v })
first_dead_wave <- sapply(seq_len(nrow(ch)), function(i) {
  a <- which(st[i, ] %in% c(5, 6)); if (length(a)) return(wdt[i, min(a)])
  if (d18[i]) return(2018.6); if (d20[i]) return(t20[i]); NA })
dt_mid <- (last_alive + first_dead_wave) / 2
death_t <- dplyr::coalesce(dt_H, dt_13, dt_20, dt_mid)
death_t <- ifelse(ch$status_acm == 1 & !is.na(death_t), pmax(death_t, last_alive, ch$base_t + 1 / 24), death_t)
ch$death_date_source <- ifelse(ch$status_acm == 0, "alive",
                         ifelse(!is.na(dt_H), "harmonized", ifelse(!is.na(dt_13), "exit2013", ifelse(!is.na(dt_20), "exit2020", "interval_midpoint"))))
ch$time <- ifelse(ch$status_acm == 1, death_t - ch$base_t, last_alive - ch$base_t)

## 次要结局：新发心脏病/卒中（2013-2018 波次自报）
hw <- sapply(2:4, function(w) num(hh[[paste0("r", w, "hearte")]])); sw <- sapply(2:4, function(w) num(hh[[paste0("r", w, "stroke")]]))
ev <- (hw %in% 1) | (sw %in% 1); dim(ev) <- dim(hw)
fw <- apply(ev, 1, function(r) { a <- which(r); if (length(a)) a[1] else NA })
prev_t <- function(i, k) if (k == 1) ch$base_t[i] else wdt[i, k - 1]
ch$cvd_inc <- as.integer(!is.na(fw))
fu_cvd_end <- sapply(seq_len(nrow(ch)), function(i) { a <- which(st[i, ] %in% 1); if (length(a)) wdt[i, max(a)] else ch$base_t[i] })
ch$time_cvd <- sapply(seq_len(nrow(ch)), function(i) if (!is.na(fw[i])) (prev_t(i, fw[i]) + wdt[i, fw[i]]) / 2 - ch$base_t[i] else
  if (ch$status_acm[i] == 1 && death_t[i] <= 2018.9) death_t[i] - ch$base_t[i] else fu_cvd_end[i] - ch$base_t[i])
ch$status_cvdinc <- ifelse(ch$cvd_inc == 1, 1L, ifelse(ch$status_acm == 1 & death_t <= 2018.9, 2L, 0L))

## ---------- 纳排流程 ----------
flow <- data.frame(step = "CHARLS 2011 wave-1 respondents with blood + physical measurements", n = nrow(ch))
add <- function(df, lab) { flow <<- rbind(flow, data.frame(step = lab, n = nrow(df))); df }
ch <- ch %>% filter(age >= AGE_MIN, age <= AGE_MAX) %>% add(paste0("Age ", AGE_MIN, "-", AGE_MAX))
ch <- ch %>% filter(!(heart %in% 1), !(stroke %in% 1)) %>% add("No self-reported heart disease or stroke (excludes CKM stage 4)")
ch <- ch %>% filter(!is.na(fpg), !is.na(tg), !is.na(hdl), !is.na(tc), !is.na(scr), tg > 0, fpg > 0, hdl > 0) %>% add("TG, FPG, HDL, TC, creatinine available")
ch <- ch %>% filter(!is.na(bmi), !is.na(wc), !is.na(height), !is.na(sbp), bmi > 12, bmi < 60, wc > 40, wc < 200) %>% add("Anthropometry & BP available")
ch_all <- ch                                                                                     # 非空腹也保留做敏感性
ch <- ch %>% filter(fasting == 1) %>% add("Fasting blood sample (main analysis, consistent with NHANES)")
ch <- ch %>% filter(!is.na(time), time > 0) %>% add("Follow-up information available")

## ---------- 插补次要协变量；定义与 NHANES 完全一致 ----------
prep <- function(ch) {
  bin <- c("bp_med", "lipid_med", "dm_med", "smoke_ever", "smoke_cur", "diab", "hibp")
  tmp <- ch[c("age", "female", "bmi", "wc", "height", "sbp", "dbp", "fpg", "tg", "hdl", "tc", "scr", "hba1c", bin)]
  for (v in bin) tmp[[v]] <- factor(tmp[[v]])
  cmp <- mice::complete(mice::mice(tmp, m = 1, maxit = 10, seed = SEED, printFlag = FALSE), 1)
  for (v in names(cmp)) ch[[v]] <- if (is.factor(cmp[[v]])) as.integer(as.character(cmp[[v]])) else cmp[[v]]
  ch <- ch %>% mutate(egfr = egfr_ckdepi2021(scr, age, female),
                      dm = as.integer(diab == 1 | dm_med == 1 | fpg >= 126 | hba1c >= 6.5),
                      htn = as.integer(sbp >= 130 | dbp >= 80 | bp_med == 1),
                      uacr = NA_real_, kdigo = kdigo_risk(egfr, NA))
  ch <- calc_indices(ch)
  ch$prevent10 <- prevent_10y(ch)
  ch$ckm_stage <- ckm_stage(ch, asian = ASIAN_CUTOFFS)
  ch %>% filter(!is.na(prevent10))
}
save_tab(data.frame(var = c("hba1c", "dbp", "smoke_cur", "bp_med", "lipid_med"),
                    pct_missing = sapply(c("hba1c", "dbp", "smoke_cur", "bp_med", "lipid_med"), function(v) round(100 * mean(is.na(ch[[v]])), 2))),
         "missing_charls")
log_msg("Computing PREVENT for ", nrow(ch), " CHARLS participants ...")
ch <- prep(ch) %>% add("PREVENT computable; CKM stage 0-3 assigned (final)")
save_tab(flow, "flow_charls")
save_tab(as.data.frame(table(death_date_source = ch$death_date_source)), "charls_death_date_source")
saveRDS(ch, file.path(DIR_DATA, "charls_analytic.rds"))

## 敏感性：不限空腹
ch_all <- ch_all %>% filter(!is.na(time), time > 0)
saveRDS(prep(ch_all), file.path(DIR_DATA, "charls_analytic_allfasting.rds"))

log_msg("CHARLS final N = ", nrow(ch), "; deaths = ", sum(ch$status_acm), "; incident CVD (2011-2018) = ", sum(ch$cvd_inc),
        "; median FU = ", round(median(ch$time), 1), " y; max FU = ", round(max(ch$time), 1), " y")
print(table(CKM_stage = ch$ckm_stage))
stopifnot(all(ch$time > 0), max(ch$time) < 10.5)
