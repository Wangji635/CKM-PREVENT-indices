## =============================================================
## 00_config.R  —— 全局路径与参数（运行前只需改这里）
## Global paths & parameters. EDIT THIS FILE ONLY.
## =============================================================

## 项目根目录：放 NHANES/ 与 CHARLS/ 解压后文件夹的地方
## Root folder that contains the unzipped NHANES/ and CHARLS/ folders
ROOT <- Sys.getenv("CKM_ROOT", unset = "path/to/CKM_root")   # set the environment variable CKM_ROOT, or edit this default
if (!dir.exists(ROOT)) stop("Data root not found: ", ROOT, "\nSet CKM_ROOT to the folder that contains NHANES/ and CHARLS/ (see README).")

NHANES_RAW  <- file.path(ROOT, "NHANES")                 # 含 2003-2004 ... 2017-2018 子文件夹
NHANES_MORT <- file.path(ROOT, "NHANES", "final data", "mortality_all.csv")
CHARLS_DIR  <- file.path(ROOT, "CHARLS")                 # CHARLS.zip 解压后的文件夹

PROJ   <- file.path(ROOT, "CKM_project")                 # 本项目输出目录
DIR_DATA <- file.path(PROJ, "data")
DIR_RES  <- file.path(PROJ, "results")
DIR_FIG  <- file.path(PROJ, "results", "figures")
DIR_TAB  <- file.path(PROJ, "results", "tables")
DIR_MOD  <- file.path(PROJ, "results", "models")
for (d in c(DIR_DATA, DIR_RES, DIR_FIG, DIR_TAB, DIR_MOD)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

## 研究参数 / study parameters
AGE_MIN <- 45            # 与 CHARLS 对齐（CHARLS 只招募 >=45 岁）
AGE_MAX <- 79            # PREVENT 方程适用上限
HORIZONS_NH <- c(5, 8, 10)   # NHANES 评估时间点（年）
HORIZON_MAIN <- 10           # 主要时间点
HORIZONS_CH <- c(5, 8)       # CHARLS 外部验证时间点（2011-2020 随访约 9 年）
N_FOLDS  <- 5            # 外层交叉验证折数
N_BOOT   <- 200          # bootstrap 次数（NRI/IDI 置信区间）；电脑慢可改 100
SEED     <- 20261103
N_CORES  <- max(1, parallel::detectCores() - 1)

## Asian-specific obesity cut-offs for CHARLS (AHA CKM advisory)
ASIAN_CUTOFFS <- TRUE

set.seed(SEED)
options(stringsAsFactors = FALSE, scipen = 999)
