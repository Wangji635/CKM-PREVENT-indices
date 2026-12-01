# Composite cardiometabolic indices and the PREVENT equations in CKM stages 0–3

Analysis code for the manuscript:

> **Do composite cardiometabolic indices add to PREVENT? Cardiovascular and all-cause mortality prediction in cardiovascular–kidney–metabolic syndrome stages 0–3 across US and Chinese cohorts.** Submitted to *Diabetology & Metabolic Syndrome*.

The study benchmarks 12 composite indices (TyG family, eGDR, AIP, remnant cholesterol, CMI, non-HDL/HDL and eGFR) against the published PREVENT equation recalibrated to each outcome, using competing-risk methods, 5-fold out-of-fold estimation and false-discovery-rate control. It builds a stacked machine-learning score (CKM-ISS), isolates the contribution of the indices by ablation with identical routine variables, and validates the locked NHANES models externally in CHARLS.

No individual-level data are included in this repository.

## Repository layout

```
run_pipeline.R            runs all analysis stages in order (each stage in a fresh R process)
pipeline/stage_A.R … stage_G.R   the individual stages (can be run one at a time)
R/                        analysis scripts, exactly as used for the manuscript
  00_config.R             paths and study parameters (data root is read from CKM_ROOT)
  00_packages.R           installs/loads the R packages
  functions.R             shared functions (index formulas, CKM staging, performance measures)
  01–12                   cohort building, associations, incremental value, ML, validation, sensitivity
  13_stageE_revisions.R   final specification, run as independent variants (see below)
  14_stageG_revisions.R   supplementary analyses built on stage E
scripts/download_nhanes.R downloads every NHANES file the pipeline reads
figures/                  Python scripts that draw Figures 1–6 and S1–S6 from the result tables
  reference_inputs/       the aggregated tables used to draw the published figures
docs/output_map.md        which run folder and file produce each figure and table
docs/provenance/          R sessionInfo and package versions of the original runs
```

## Data

**NHANES 2003–2018** (public). Run `scripts/download_nhanes.R`, or place the files yourself as

```
<CKM_ROOT>/NHANES/2003-2004/DEMO_C.xpt, BMX_C.xpt, … (one folder per cycle)
<CKM_ROOT>/NHANES/mortality/NHANES_2003_2004_MORT_2019_PUBLIC.dat, … (2019 Linked Mortality Files)
```

Files read per cycle: DEMO, BMX, BPX, BPQ, DIQ, SMQ, ALQ, MCQ, GLU, TRIGLY, HDL, TCHOL, BIOPRO, GHB and ALB_CR (2003–2004: L10AM_C, L13AM_C, L13_C, L40_C, L10_C and L16_C).

**CHARLS 2011–2020** (registration required at <https://charls.pku.edu.cn>). Unzip the data into `<CKM_ROOT>/CHARLS/` so that these files can be found (exact sub-folders are optional; files are also located by name):

```
H_CHARLS_D_Data.dta                     Harmonized CHARLS (version D)
2011/Blood2011.dta, 2011/biomarkers.dta
2013/Exit_Interview.dta
2018/Sample_Infor.dta
2020/Sample_Infor.dta, 2020/Exit_Module.dta, 2020/Health_Status_and_Functioning.dta
```

## Requirements

- R ≥ 4.2 (the manuscript used R 4.6.2). `R/00_packages.R` installs the CRAN packages: survival, riskRegression, randomForestSRC, xgboost, glmnet, rms, mice, survey, preventr, shapviz and others. Versions used are listed in `docs/provenance/`.
- Python ≥ 3.10 with numpy, pandas and matplotlib (`figures/requirements.txt`) for the figures.

## Running the analysis

```bash
export CKM_ROOT=/path/to/CKM_root        # Windows PowerShell: $env:CKM_ROOT = "D:/CKM_root"
git clone https://github.com/Wangji635/CKM-PREVENT-indices.git
cd CKM-PREVENT-indices
Rscript scripts/download_nhanes.R        # optional, if NHANES is not yet in place
Rscript run_pipeline.R                   # all stages, about 8–12 hours
Rscript run_pipeline.R E F G             # or selected stages
```

Logs are written to `<CKM_ROOT>/pipeline_logs/`. All outputs are written under `<CKM_ROOT>`; the repository itself is never modified.

| Stage | Content | Output folder(s) under `CKM_ROOT` |
|---|---|---|
| A | NHANES cohort; associations; incremental value over PREVENT; ML (original specification); sensitivity analyses; CHARLS variable dictionary | `CKM_project/` |
| B | Ablation and within-stage heterogeneity (original specification); CHARLS cohort; external validation | `CKM_project/` |
| C | Curve data for figures, original specification (superseded by F) | `CKM_project/` |
| D | First baseline-cancer sensitivity analysis (superseded by G3) | `CKM_project_sens_nocancer/` |
| E | **Final specification** (routine variables include height), as independent variants: E1 `cvd0314` NHANES 2003–2014, CVD death (primary); E2 `heartonly`; E3 `full` NHANES 2003–2018, all-cause death and CHARLS validation (primary); E4 `charls_early`/`charls_late`; E5 `tg150` | `CKM_project_stageE_*/` |
| F | Curve data for Figure 5 and Figures S1/S6 from E1 and E3 | `CKM_project_stageE_cvd0314/`, `CKM_project_stageE_full/` |
| G | G1 CHARLS ablation; G2 Tables S3a/S4b on 2003–2014; G3a/G3b exclusion of baseline cancer (Table S5) | `CKM_project_stageG_*/` |

CVD-death analyses use the 2003–2014 cycles because the public-use mortality file does not identify cerebrovascular deaths for participants examined in 2015–2018. The random seed is fixed (`SEED <- 20261103` in `R/00_config.R`); XGBoost multithreading can change results in the fourth decimal place.

Stage E and G scripts copy `R/` into a separate working folder for each variant and change only the lines that define the variant (output folder, height in the routine feature set, CHARLS death-date weight, cycle restriction or triglyceride threshold). The edits are listed at the top of `R/13_stageE_revisions.R` and `R/14_stageG_revisions.R`.

## Figures

```bash
pip install -r figures/requirements.txt
python figures/collect_figure_inputs.py "$CKM_ROOT" fig_inputs        # gather the tables from a completed run
python figures/compare_figure_inputs.py figures/reference_inputs fig_inputs   # optional reproducibility check
python figures/make_figs.py        fig_inputs/tables out               # Figures 1–4, 6
python figures/make_supp_figs.py   fig_inputs/tables out               # Figures S2–S5
python figures/make_stageC_figs.py fig_inputs/curves fig_inputs/tables out   # Figure 5, S1, S6
```

To redraw the published figures without running the analysis, use `figures/reference_inputs/tables` and `figures/reference_inputs/curves` as inputs.

## Notes

- Code comments are partly in Chinese; function and variable names are in English.
- Large language models (Claude, Anthropic; ChatGPT, OpenAI) assisted with drafting analysis code. All code was reviewed, run and verified by the authors.

## License

MIT (see `LICENSE`). NHANES and CHARLS data are subject to their own terms of use.

## Citation

If you use this code, please cite the article (see `CITATION.cff`).
