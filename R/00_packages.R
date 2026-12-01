## =============================================================
## 00_packages.R —— 安装并加载所需 R 包 (R >= 4.2)
## =============================================================
pkgs <- c(
  "haven", "dplyr", "tidyr", "readr", "data.table", "stringr", "purrr", "tibble",
  "survival", "prodlim", "riskRegression", "cmprsk",
  "randomForestSRC", "xgboost", "glmnet",
  "rms", "mice", "preventr", "survey", "tableone",
  "ggplot2", "patchwork", "shapviz", "scales", "pROC", "readxl"
)
new <- pkgs[!pkgs %in% rownames(installed.packages())]
if (length(new)) install.packages(new, dependencies = TRUE, repos = "https://cloud.r-project.org")
invisible(lapply(pkgs, function(p) suppressPackageStartupMessages(library(p, character.only = TRUE))))

## 防止 dplyr::select 被 MASS 等覆盖
select <- dplyr::select; filter <- dplyr::filter; mutate <- dplyr::mutate

cat("R version:", R.version.string, "\n")
cat("riskRegression:", as.character(packageVersion("riskRegression")),
    "| randomForestSRC:", as.character(packageVersion("randomForestSRC")),
    "| xgboost:", as.character(packageVersion("xgboost")),
    "| preventr:", as.character(packageVersion("preventr")), "\n")
