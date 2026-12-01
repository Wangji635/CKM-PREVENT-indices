# Where each manuscript item comes from

Folders are relative to `CKM_ROOT` after `run_pipeline.R` has finished. Result tables are in
`<folder>/results/tables/`.

Main analysis specification:
- **CVD death**: stage E variant E1, `CKM_project_stageE_cvd0314` (NHANES 2003–2014).
- **All-cause death and CHARLS validation**: stage E variant E3, `CKM_project_stageE_full` (NHANES 2003–2018).
- **Cohort flow, CHARLS cohort, index correlations and conventionally adjusted all-cause associations**: main run, `CKM_project` (stages A and B).

## Figures

The mapping below is implemented in `figures/collect_figure_inputs.py`. It was checked against the published
figure inputs in `figures/reference_inputs/` (identical files).

| Figure | Input file(s) | Source folder |
|---|---|---|
| 1 | flow_nhanes, flow_charls | CKM_project |
| 2 | assoc_per_sd_all_models | CVD rows: E1; all-cause rows: CKM_project |
| 3 | incremental_contrasts_vs_PREVENT | E1 |
| 4 | ablation_performance, ablation_with_vs_without_indices | CVD rows: E1; all-cause rows: E3 |
| 5 | figdata_within_stage_cif (curves), within_stage_iss_tertiles | CVD rows: E1; all-cause rows: E3 (curves from stage F) |
| 6 | external_charls_performance_acm, replication_index_over_prevent_acm_both_cohorts | E3 |
| S1 | figdata_rcs_curves (curves) | E1 (stage F) |
| S2 | index_spearman_correlation | CKM_project |
| S3 | calibration_deciles_cvd / _acm, dca_ml_cvd / _acm | E1 / E3 |
| S4 | shap_importance_cvd / _acm, shap_axis_share_cvd / _acm | E1 / E3 |
| S5 | subgroup_auc_cvd / _acm | E1 / E3 |
| S6 | figdata_cif_by_stage (curves) | E1 (stage F) |

## Tables

| Item | Source |
|---|---|
| Table 1 | E1, descriptive output of `05_descriptive_association.R` |
| Table 2 | E1 (CVD death), CKM_project (all-cause death), `05_descriptive_association.R` |
| Table 3 | E1 (CVD death); E3 (all-cause death, CHARLS); G1 `CKM_project_stageG_charls_ablation` (CHARLS rows for CKM-ISS without indices) |
| Table S1 | index definitions (`calc_indices()` in `R/functions.R`) |
| Table S2 | CKM_project (NHANES vs CHARLS baseline characteristics) |
| Table S3a, S4b | G2 `CKM_project_stageG_sens0314` |
| Table S3b | G1 `CKM_project_stageG_charls_ablation` |
| Table S4a | E1, `10_ablation_within_stage.R` |
| Table S5 | G3a `CKM_project_stageG_nocancer0314`, G3b `CKM_project_stageG_nocancer_full`; flow in `CKM_stageG_qc/G3_flow_exclude_cancer.csv` |
| Table S6 | E2 `CKM_project_stageE_heartonly` (heart-disease death); E4 `CKM_project_stageE_charls_early` / `_charls_late` and G1 (CHARLS death dates); E5 `CKM_project_stageE_tg150` (triglyceride threshold) |

Quality-control summaries of the event coding, follow-up and staging agreement are in `CKM_stageE_qc/`.
