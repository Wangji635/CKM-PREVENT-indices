## =============================================================
## 01_nhanes_download_extra.R
## 你的 NHANES 文件夹缺 HbA1c (GHB) 和尿白蛋白/肌酐 (ALB_CR)，
## 而 AHA CKM 分期（糖尿病前期、KDIGO 风险）必须用到它们。本脚本自动从 CDC 下载。
## Downloads HbA1c and urine albumin-creatinine files that are missing from the NHANES folder.
## 如果网络下载失败：按打印出的网址手动下载 .xpt 放进对应年份文件夹即可。
## =============================================================
source("R/00_config.R"); source("R/00_packages.R")

cycles <- data.frame(
  folder = c("2003-2004","2005-2006","2007-2008","2009-2010","2011-2012","2013-2014","2015-2016","2017-2018"),
  year   = c(2003, 2005, 2007, 2009, 2011, 2013, 2015, 2017),
  sfx    = c("C","D","E","F","G","H","I","J"))

need <- do.call(rbind, lapply(seq_len(nrow(cycles)), function(i) {
  s <- cycles$sfx[i]
  f <- if (s == "C") c("L10_C", "L16_C") else c(paste0("GHB_", s), paste0("ALB_CR_", s))
  data.frame(folder = cycles$folder[i], year = cycles$year[i], file = f)
}))

dl <- function(folder, year, file) {
  dest <- file.path(NHANES_RAW, folder, paste0(file, ".xpt"))
  if (file.exists(dest) && file.size(dest) > 1000) return("exists")
  urls <- c(sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", year, file),
            sprintf("https://wwwn.cdc.gov/Nchs/Nhanes/%s/%s.XPT", folder, file))
  for (u in urls) {
    ok <- tryCatch({ download.file(u, dest, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
    if (ok && file.exists(dest) && file.size(dest) > 1000) {
      chk <- tryCatch(nrow(haven::read_xpt(dest)) > 0, error = function(e) FALSE)
      if (chk) return(paste("downloaded:", u))
    }
    if (file.exists(dest)) file.remove(dest)
  }
  paste("FAILED — please download manually:", urls[1])
}
res <- mapply(dl, need$folder, need$year, need$file)
print(data.frame(need, result = res), row.names = FALSE)
if (any(grepl("FAILED", res))) warning("部分文件下载失败，请按上面网址手动下载后放入对应文件夹再运行 02。")
