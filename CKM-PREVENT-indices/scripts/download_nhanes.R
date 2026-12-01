## =============================================================
## download_nhanes.R -- download every public NHANES file the pipeline reads (2003-2018)
## into <CKM_ROOT>/NHANES/<cycle>/ and the 2019 public-use Linked Mortality Files into
## <CKM_ROOT>/NHANES/mortality/.  Existing files are skipped.
##
##   CKM_ROOT=/path/to/CKM_root Rscript scripts/download_nhanes.R
##
## NCHS occasionally re-releases files; downloads made on a different date may differ slightly
## from the files used for the manuscript (downloaded November 2026).
## =============================================================
root <- Sys.getenv("CKM_ROOT"); if (!nzchar(root)) stop("Set CKM_ROOT first.")
cycles <- data.frame(folder = c("2003-2004","2005-2006","2007-2008","2009-2010","2011-2012","2013-2014","2015-2016","2017-2018"),
                     year = c(2003, 2005, 2007, 2009, 2011, 2013, 2015, 2017), sfx = c("C","D","E","F","G","H","I","J"))
base <- c("DEMO", "BMX", "BPX", "BPQ", "DIQ", "SMQ", "ALQ", "MCQ")
lab_2003 <- c("L10AM_C", "L13AM_C", "L13_C", "L40_C", "L10_C", "L16_C")   # glucose, TG, HDL/TC, biochemistry, HbA1c, urine ACR
lab_later <- c("GLU", "TRIGLY", "HDL", "TCHOL", "BIOPRO", "GHB", "ALB_CR")

get1 <- function(urls, dest) {
  if (file.exists(dest) && file.size(dest) > 1000) return("exists")
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  for (u in urls) {
    ok <- tryCatch({ utils::download.file(u, dest, mode = "wb", quiet = TRUE); TRUE }, error = function(e) FALSE)
    if (ok && file.exists(dest) && file.size(dest) > 1000) return(paste("downloaded:", u))
    if (file.exists(dest)) file.remove(dest)
  }
  paste("FAILED:", urls[1])
}
res <- character()
for (i in seq_len(nrow(cycles))) {
  cy <- cycles[i, ]
  files <- c(paste0(base, "_", cy$sfx), if (cy$sfx == "C") lab_2003 else paste0(lab_later, "_", cy$sfx))
  for (f in files) {
    urls <- c(sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", cy$year, f),
              sprintf("https://wwwn.cdc.gov/Nchs/Nhanes/%s/%s.XPT", cy$folder, f))
    res[paste(cy$folder, f)] <- get1(urls, file.path(root, "NHANES", cy$folder, paste0(f, ".xpt")))
  }
  mf <- paste0("NHANES_", gsub("-", "_", cy$folder), "_MORT_2019_PUBLIC.dat")
  res[mf] <- get1(paste0("https://ftp.cdc.gov/pub/Health_Statistics/NCHS/datalinkage/linked_mortality/", mf),
                  file.path(root, "NHANES", "mortality", mf))
}
print(data.frame(file = names(res), result = unname(res)), row.names = FALSE)
if (any(grepl("^FAILED", res))) warning("Some files failed to download; fetch them manually from the URLs shown.")
