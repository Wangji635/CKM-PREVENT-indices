## =============================================================
## 03_charls_inspect.R —— 先摸清 CHARLS 压缩包里有什么（文件名、变量名、标签）
## Writes a variable dictionary so 04_charls_build.R can be matched to YOUR CHARLS files.
## Outputs: results/charls_dictionary.csv and results/charls_files.txt (used to check CHARLS file and variable names).
## =============================================================
source("R/00_config.R"); source("R/00_packages.R")

zipf <- file.path(ROOT, "CHARLS.zip")
if (!dir.exists(CHARLS_DIR) && file.exists(zipf)) unzip(zipf, exdir = ROOT)
stopifnot(dir.exists(CHARLS_DIR))

files <- list.files(CHARLS_DIR, recursive = TRUE, full.names = TRUE)
writeLines(paste(files, round(file.size(files) / 1e6, 2), "MB"), file.path(DIR_RES, "charls_files.txt"))

read_any <- function(f, n = Inf) {
  ext <- tolower(tools::file_ext(f))
  switch(ext,
    dta = haven::read_dta(f, n_max = n), sav = haven::read_sav(f, n_max = n),
    csv = readr::read_csv(f, n_max = n, show_col_types = FALSE, guess_max = 5000),
    rds = readRDS(f),
    rdata = { e <- new.env(); load(f, e); get(ls(e)[1], e) },
    xlsx = readxl::read_excel(f, n_max = n), xls = readxl::read_excel(f, n_max = n),
    NULL)
}
dict <- list()
for (f in files) {
  d <- tryCatch(read_any(f), error = function(e) NULL)
  if (is.null(d) || !is.data.frame(d)) next
  lab <- vapply(d, function(x) { l <- attr(x, "label"); if (is.null(l)) "" else as.character(l)[1] }, "")
  ex  <- vapply(d, function(x) paste(head(unique(na.omit(as.character(haven::zap_labels(x)))), 5), collapse = " | "), "")
  dict[[f]] <- data.frame(file = sub(paste0(CHARLS_DIR, "/?"), "", f), nrow = nrow(d), var = names(d),
                          label = lab, n_nonmiss = vapply(d, function(x) sum(!is.na(x)), 1L), examples = ex)
}
dict <- bind_rows(dict)
readr::write_csv(dict, file.path(DIR_RES, "charls_dictionary.csv"))
cat("Data files read:", length(unique(dict$file)), " | variables:", nrow(dict), "\n")
print(tibble::as_tibble(dict %>% count(file, nrow, name = "n_vars")), n = 100)
