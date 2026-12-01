"""Supplementary figures S2-S5 — ggplot2 theme_bw style, ggsci Lancet palette."""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ggstyle as gg
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

T, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
gg.apply()
rd = lambda f: pd.read_csv(os.path.join(T, f))
save = lambda fig, name, align=False, ex=(): gg.save(fig, OUT, name, align, ex)
LAB = {"tyg": "TyG", "tyg_bmi": "TyG-BMI", "tyg_wc": "TyG-WC", "tyg_whtr": "TyG-WHtR", "tyg_bri": "TyG-BRI",
       "tyg_absi": "TyG-ABSI", "egdr": "eGDR", "aip": "AIP", "rc": "Remnant cholesterol", "cmi": "CMI",
       "nonhdl_hdl": "Non-HDL/HDL", "egfr": "eGFR"}
MODELS = ["PREVENT (recalibrated)", "Cox, PREVENT variables refit", "CoxNet (elastic net)",
          "Random survival forest (CR)", "XGBoost-Cox", "CKM-ISS (stacked ensemble)"]
MLAB = {"PREVENT (recalibrated)": "PREVENT (recalibrated)", "Cox, PREVENT variables refit": "Extended clinical Cox",
        "CoxNet (elastic net)": "CoxNet", "Random survival forest (CR)": "RSF (competing risks)",
        "XGBoost-Cox": "XGBoost-Cox", "CKM-ISS (stacked ensemble)": "CKM-ISS"}
MCOL = {"PREVENT (recalibrated)": gg.NAVY, "Cox, PREVENT variables refit": gg.GREEN, "CoxNet (elastic net)": gg.TEAL,
        "Random survival forest (CR)": gg.CRIMSON, "XGBoost-Cox": gg.PURPLE, "CKM-ISS (stacked ensemble)": gg.RED}
MMK = {"PREVENT (recalibrated)": "o", "CKM-ISS (stacked ensemble)": "D", "XGBoost-Cox": "s"}

# ---------- Figure S2: Spearman correlation (scale_fill_gradient2, Lancet navy-white-red) ----------
cm = rd("index_spearman_correlation.csv").set_index("index")
keys = list(LAB); cm = cm.loc[keys, keys]
cmap = LinearSegmentedColormap.from_list("lancet_div", [gg.NAVY, "#FFFFFF", gg.RED])
fig, ax = plt.subplots(figsize=(7.2, 6.2))
ax.grid(False)
im = ax.imshow(cm.values, cmap=cmap, vmin=-1, vmax=1)
ax.set_xticks(range(12)); ax.set_xticklabels([LAB[k] for k in keys], rotation=45, ha="right")
ax.set_yticks(range(12)); ax.set_yticklabels([LAB[k] for k in keys])
ax.set_xticks(np.arange(-0.5, 12, 1), minor=True); ax.set_yticks(np.arange(-0.5, 12, 1), minor=True)
ax.grid(which="minor", color="white", lw=0.8); ax.tick_params(which="minor", length=0)
for i in range(12):
    for j in range(12):
        v = cm.values[i, j]
        ax.text(j, i, f"{v:.2f}".replace("-", "\u2212"), ha="center", va="center", fontsize=6.5, color="white" if abs(v) > 0.6 else "#1A1A1A")
for b in (6.5, 10.5):
    ax.axhline(b, color="black", lw=1.0); ax.axvline(b, color="black", lw=1.0)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("Spearman correlation")
cb.outline.set_linewidth(0.6); cb.ax.tick_params(labelsize=7.5)
save(fig, "FigureS2_index_correlation")

# ---------- Figure S3: calibration + DCA ----------
fig, axes = plt.subplots(2, 2, figsize=(9.2, 8.2))
for r, (task, ttl, tmax) in enumerate([("cvd", "CVD death, 10 years", 0.15), ("acm", "All-cause death, 10 years", 0.40)]):
    cal = rd(f"calibration_deciles_{task}.csv"); ax = axes[r, 0]
    mx = max(cal.pred.max(), cal.obs.max()) * 100 * 1.05
    ax.plot([0, mx], [0, mx], ls="--", color=gg.GREY50, lw=0.7)
    for m in ["PREVENT (recalibrated)", "CKM-ISS (stacked ensemble)", "XGBoost-Cox"]:
        d = cal[cal.model == m].sort_values("group")
        ax.plot(d.pred * 100, d.obs * 100, "-", marker=MMK[m], ms=4, lw=1.1, color=MCOL[m], mfc=MCOL[m], mec="white", mew=0.5,
                label=f"{MLAB[m]} (O/E {d.OE.iloc[0]:.2f}, slope {d.slope.iloc[0]:.2f})")
    ax.set_xlim(0, mx); ax.set_ylim(0, mx)
    ax.set_xlabel("Predicted risk, %"); ax.set_ylabel("Observed risk (Aalen–Johansen), %")
    gg.panel_title(ax, f"{'AC'[r]}  Calibration — {ttl}", size=9.5)
    ax.legend(fontsize=7, loc="upper left")
    dca = rd(f"dca_ml_{task}.csv"); dca = dca[dca.threshold <= tmax]; ax = axes[r, 1]
    base = dca[dca.model == MODELS[0]].sort_values("threshold")
    ax.plot(base.threshold * 100, base.nb_all, color=gg.GREY50, lw=0.9, ls=(0, (4, 2)), label="Treat all")
    ax.axhline(0, color="black", lw=0.8, label="Treat none")
    for m in ["PREVENT (recalibrated)", "Cox, PREVENT variables refit", "CKM-ISS (stacked ensemble)"]:
        d = dca[dca.model == m].sort_values("threshold")
        ax.plot(d.threshold * 100, d.nb_model, color=MCOL[m], lw=1.3, label=MLAB[m])
    top = dca.nb_model.max(); ax.set_ylim(-0.1 * top, top * 1.1); ax.set_xlim(0, tmax * 100)
    ax.set_xlabel("Threshold probability, %"); ax.set_ylabel("Net benefit")
    gg.panel_title(ax, f"{'BD'[r]}  Decision curve — {ttl}", size=9.5)
    ax.legend(fontsize=7, loc="upper right")
fig.tight_layout(h_pad=1.5, w_pad=1.5)
save(fig, "FigureS3_calibration_dca", align=True)

# ---------- Figure S4: SHAP ----------
AXCOL = {"PREVENT": gg.LGREY, "Clinical": gg.PURPLE, "IR axis": gg.RED, "Lipid axis": gg.NAVY,
         "Kidney axis": gg.GREEN, "Adiposity": gg.SALMON}
DARKTXT = {"PREVENT", "Adiposity"}
FLAB = LAB | {"lp0": "logit(PREVENT)", "age": "Age", "smoke_cur": "Current smoking", "dbp": "Diastolic BP",
              "sbp": "Systolic BP", "wc": "Waist circumference", "female": "Female sex", "hdl": "HDL cholesterol",
              "fpg": "Fasting glucose", "bmi": "BMI", "tc": "Total cholesterol", "tg": "Triglycerides",
              "dm": "Diabetes", "height": "Height", "hba1c": "HbA1c", "bp_med": "BP medication", "lipid_med": "Lipid-lowering therapy"}
fig, axes = plt.subplots(1, 3, figsize=(11, 5.6), gridspec_kw={"width_ratios": [1, 1, 0.8]})
for k, (task, ttl) in enumerate([("cvd", "CVD death"), ("acm", "All-cause death")]):
    s = rd(f"shap_importance_{task}.csv").sort_values("mean_abs_shap", ascending=False).head(20).iloc[::-1]
    ax = axes[k]; ax.grid(axis="y", visible=False)
    ax.barh(range(len(s)), s.mean_abs_shap, color=[AXCOL.get(a, gg.LGREY) for a in s.axis], height=0.72,
            edgecolor=gg.GREY20, lw=0.3, zorder=3)
    ax.set_yticks(range(len(s))); ax.set_yticklabels([FLAB.get(f, f) for f in s.feature], fontsize=7.5)
    ax.set_ylim(-0.6, len(s) - 0.4); ax.set_xlim(0, s.mean_abs_shap.max() * 1.08)
    ax.set_xlabel("Mean |SHAP| (XGBoost-Cox log-hazard)")
    gg.panel_title(ax, f"{'AB'[k]}  Top 20 features — {ttl}", size=9.5)
ax = axes[2]; ax.grid(axis="y", visible=False)
order = ["PREVENT", "Clinical", "IR axis", "Lipid axis", "Kidney axis", "Adiposity"]
left = np.zeros(2)
for a in order:
    v = [rd(f"shap_axis_share_{t}.csv").set_index("axis").loc[a, "share"] * 100 for t in ("cvd", "acm")]
    ax.barh([1, 0], v, left=left, color=AXCOL[a], label=a, height=0.55, edgecolor=gg.GREY20, lw=0.3, zorder=3)
    for y, vv, l in zip([1, 0], v, left):
        if vv > 6: ax.text(l + vv / 2, y, f"{vv:.0f}%", ha="center", va="center", fontsize=7,
                           color="#1A1A1A" if a in DARKTXT else "white", zorder=4)
    left += v
ax.set_yticks([1, 0]); ax.set_yticklabels(["CVD death", "All-cause\ndeath"]); ax.set_xlim(0, 100); ax.set_ylim(-0.5, 1.5)
ax.set_xlabel("Share of total mean |SHAP|, %")
gg.panel_title(ax, "C  Contribution by axis", size=9.5)
ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
fig.tight_layout()
save(fig, "FigureS4_shap", align=True, ex=[{"panels": ["c"], "checks": ["panel-width"], "reason": "Panel C is a deliberately narrower stacked-share summary (width ratio 0.8)"}])

# ---------- Figure S5: subgroup forest ----------
fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2))
for k, (task, ttl, col) in enumerate([("cvd", "CVD death", gg.C_CVD), ("acm", "All-cause death", gg.C_ACM)]):
    s = rd(f"subgroup_auc_{task}.csv").iloc[::-1].reset_index(drop=True); ax = axes[k]
    y = np.arange(len(s))
    ax.axvline(0, ls="--", color=gg.GREY20, lw=0.6, zorder=1)
    ax.errorbar(s.dAUC, y, xerr=[s.dAUC - s.lo, s.hi - s.dAUC], fmt="s", ms=4.5, color=col, ecolor=col,
                elinewidth=1.1, capsize=0, zorder=3)
    ax.set_yticks(y); ax.set_yticklabels([g.replace(">=", "\u2265 ").replace("<", "< ").replace("0-1", "0\u20131") for g in s.subgroup], fontsize=7.5); ax.set_ylim(-0.7, len(s) - 0.3)
    tr = ax.get_yaxis_transform()
    for yy, nn, a0, a1, e in zip(y, s.n, s.AUC_PREVENT, s.AUC_ISS, s.events):
        ax.text(1.12, yy, f"{nn:,}", transform=tr, va="center", ha="right", fontsize=7)
        ax.text(1.27, yy, f"{e}", transform=tr, va="center", ha="right", fontsize=7)
        ax.text(1.31, yy, f"{a0:.3f} → {a1:.3f}", transform=tr, va="center", ha="left", fontsize=7)
    for xx, lab, ha in [(1.12, "n", "right"), (1.27, "Events", "right"), (1.31, "AUC PREVENT → CKM-ISS", "left")]:
        ax.text(xx, len(s) - 0.25, lab, transform=tr, ha=ha, va="bottom", fontsize=7, fontweight="bold")
    ax.set_xlabel("ΔAUC at 10 years, CKM-ISS minus PREVENT (95% CI)")
    ax.xaxis.set_major_locator(plt.MaxNLocator(4))
    gg.panel_title(ax, f"{'AB'[k]}  {ttl}" + (", 2003–2014" if task == "cvd" else ", 2003–2018"), size=9.5)
fig.tight_layout(w_pad=2)
save(fig, "FigureS5_subgroups", align=True)
print("done")
