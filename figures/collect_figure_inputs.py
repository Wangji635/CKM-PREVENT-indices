"""Collect the CSV files that the figure scripts read from a completed pipeline run.

    python figures/collect_figure_inputs.py <CKM_ROOT> <out_dir>

Writes <out_dir>/tables (20 files) and <out_dir>/curves (3 files), the same layout as
figures/reference_inputs/. CVD-death results come from the stage E variant cvd0314
(NHANES 2003-2014); all-cause results from the variant full (NHANES 2003-2018);
cohort flow, index correlations and conventionally adjusted all-cause associations
from the main run (CKM_project).
"""
import os, sys
import pandas as pd

root, out = sys.argv[1], sys.argv[2]
MAIN = os.path.join(root, "CKM_project", "results", "tables")
CVD = os.path.join(root, "CKM_project_stageE_cvd0314", "results", "tables")
ACM = os.path.join(root, "CKM_project_stageE_full", "results", "tables")

copy = {
    "tables": {
        MAIN: ["flow_nhanes", "flow_charls", "index_spearman_correlation"],
        CVD: ["calibration_deciles_cvd", "dca_ml_cvd", "incremental_contrasts_vs_PREVENT",
              "shap_axis_share_cvd", "shap_importance_cvd", "subgroup_auc_cvd"],
        ACM: ["calibration_deciles_acm", "dca_ml_acm", "external_charls_performance_acm",
              "replication_index_over_prevent_acm_both_cohorts", "shap_axis_share_acm",
              "shap_importance_acm", "subgroup_auc_acm"],
    },
    "curves": {CVD: ["figdata_cif_by_stage", "figdata_rcs_curves"]},
}
# (file, column, value taken from the second source, first source, second source)
merge = {
    "tables": [
        ("ablation_performance", "task", "acm", CVD, ACM),
        ("ablation_with_vs_without_indices", "task", "acm", CVD, ACM),
        ("within_stage_iss_tertiles", "task", "acm", CVD, ACM),
        ("assoc_per_sd_all_models", "outcome", "All-cause death (HR per SD)", CVD, MAIN),
    ],
    "curves": [("figdata_within_stage_cif", "task", "acm", CVD, ACM)],
}

for sub in ("tables", "curves"):
    os.makedirs(os.path.join(out, sub), exist_ok=True)
    for src, names in copy[sub].items():
        for n in names:
            pd.read_csv(os.path.join(src, n + ".csv")).to_csv(os.path.join(out, sub, n + ".csv"), index=False)
    for n, col, val, a_dir, b_dir in merge[sub]:
        a = pd.read_csv(os.path.join(a_dir, n + ".csv"))
        b = pd.read_csv(os.path.join(b_dir, n + ".csv"))
        m = pd.concat([a[a[col] != val], b[b[col] == val]], ignore_index=True)
        m.to_csv(os.path.join(out, sub, n + ".csv"), index=False)
print("collected:", {s: len(os.listdir(os.path.join(out, s))) for s in ("tables", "curves")})
