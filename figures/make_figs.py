"""Main figures 1-4, 6 — ggplot2 theme_bw style, ggsci Lancet palette."""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ggstyle as gg
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D

T, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
gg.apply()
C_IR, C_LIP, C_KID, C_US, C_CN = gg.C_IR, gg.C_LIP, gg.C_KID, gg.C_US, gg.C_CN
C_CVD, C_ACM = gg.C_CVD, gg.C_ACM
rd = lambda f: pd.read_csv(os.path.join(T, f))
save = lambda fig, name, align=False: gg.save(fig, OUT, name, align)
LAB = {"tyg": "TyG", "tyg_bmi": "TyG-BMI", "tyg_wc": "TyG-WC", "tyg_whtr": "TyG-WHtR", "tyg_bri": "TyG-BRI",
       "tyg_absi": "TyG-ABSI", "egdr": "eGDR", "aip": "AIP", "rc": "Remnant cholesterol", "cmi": "CMI",
       "nonhdl_hdl": "Non-HDL/HDL", "egfr": "eGFR"}
ORDER = list(LAB)
AXC = {k: C_IR for k in ORDER[:7]} | {k: C_LIP for k in ORDER[7:11]} | {"egfr": C_KID}
LW, MS = 1.1, 5          # CI line width, marker size


def sep(ax, ys=(4.5, 0.5)):
    for b in ys:
        ax.axhline(b, color=gg.GREY50, lw=0.5, ls=(0, (4, 2)), zorder=1)


# ---------------- Figure 1: flow chart ----------------
def box(ax, x, y, w, h, text, fc="white", ec=gg.GREY20, bold=False, lw=0.8):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="square,pad=0", fc=fc, ec=ec, lw=lw))
    ax.text(x, y, text, ha="center", va="center", fontsize=7.2, linespacing=1.15,
            fontweight="bold" if bold else "normal")


def arrow(ax, x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>,head_length=0.5,head_width=0.25", lw=0.8, color=gg.GREY20))


fn, fc_ = rd("flow_nhanes.csv"), rd("flow_charls.csv")
n = dict(zip(range(len(fn)), fn.n)); c = dict(zip(range(len(fc_)), fc_.n))
fig, ax = plt.subplots(figsize=(7.4, 8.2)); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
cols = [(0.135, "NHANES 2003–2018\n(development)", C_US, "#E6ECF3"),
        (0.635, "CHARLS 2011–2020\n(external validation)", C_CN, "#FDE6E6")]
for x, t, col, tint in cols:
    ax.add_patch(FancyBboxPatch((x - 0.125, 0.952), 0.47, 0.046, boxstyle="square,pad=0", fc=col, ec=col, lw=0))
    ax.text(x + 0.11, 0.975, t, ha="center", va="center", fontsize=8.5, fontweight="bold", color="white")
ys = [0.875, 0.69, 0.505, 0.32, 0.105]
nh_main = [f"Fasting-subsample\nparticipants\nn = {n[0]:,}",
           f"Aged 45–79 y with\nTG and FPG\nn = {n[2]:,}",
           f"Free of self-reported CVD\n(CKM stages 0–3)\nn = {n[4]:,}",
           f"Eligible for mortality\nlinkage\nn = {n[5]:,}",
           f"Analytic cohort\nn = {n[7]:,}; 872 deaths\nmedian FU 8.0 y\nCVD analyses (2003–2014):\nn = 5,798; 215 CVD deaths"]
nh_ex = [f"Excluded n = {n[0]-n[2]:,}\nmissing TG/FPG or\nage out of range",
         f"Excluded n = {n[2]-n[4]:,}\npregnancy or prior\nCHD, angina, MI,\nHF or stroke",
         f"Excluded n = {n[4]-n[5]:,}\nineligible for linkage",
         f"Excluded n = {n[5]-n[7]:,}\nmissing core\nmeasurements"]
ch_main = [f"Wave-1 respondents with\nblood and physical\nmeasurements\nn = {c[0]:,}",
           f"Aged 45–79 y\nn = {c[1]:,}",
           f"Free of self-reported\nheart disease or stroke\nn = {c[2]:,}",
           f"Complete measurements,\nfasting blood sample\nn = {c[5]:,}",
           f"Analytic cohort\nn = {c[7]:,}\n743 deaths\nmedian FU 9.0 y"]
ch_ex = [f"Excluded n = {c[0]-c[1]:,}\nage out of range",
         f"Excluded n = {c[1]-c[2]:,}\nprior heart disease\nor stroke",
         f"Excluded n = {c[2]-c[5]:,}\nmissing measurements\nor non-fasting blood",
         f"Excluded n = {c[5]-c[7]:,}\nno follow-up\ninformation"]
MW, EW = 0.25, 0.20
for (x, _, col, tint), mains, exs in [(cols[0], nh_main, nh_ex), (cols[1], ch_main, ch_ex)]:
    for i, (y, t) in enumerate(zip(ys, mains)):
        last = i == len(ys) - 1
        hh = 0.15 if last else 0.105
        box(ax, x, y, MW, hh, t, fc=tint if last else "white", ec=col if last else gg.GREY20, bold=last,
            lw=1.2 if last else 0.8)
        if i < len(ys) - 1:
            nh_ = 0.15 if i + 1 == len(ys) - 1 else 0.105
            arrow(ax, x, y - 0.0525, x, ys[i + 1] + nh_ / 2)
            ym = (y - 0.0525 + ys[i + 1] + nh_ / 2) / 2
            ex_x = x + MW / 2 + 0.02 + EW / 2
            box(ax, ex_x, ym, EW, 0.088, exs[i], fc="#F2F2F2", ec=gg.GREY50)
            ax.plot([x, ex_x - EW / 2], [ym, ym], lw=0.7, color=gg.GREY50)
save(fig, "Figure1_flowchart")

# ---------------- Figure 2: associations (Model 3) ----------------
a = rd("assoc_per_sd_all_models.csv"); a = a[a.model == "M3"]
outs = [("CVD death (cause-specific HR per SD)", "CVD death\ncause-specific HR"),
        ("CVD death (Fine-Gray sHR per SD)", "CVD death\nFine–Gray subdistribution HR"),
        ("All-cause death (HR per SD)", "All-cause death\nHR")]
fig, axs = plt.subplots(1, 3, figsize=(7.4, 4.3), sharey=True)
yy = np.arange(len(ORDER))[::-1]
for k, (o, title) in enumerate(outs):
    ax = axs[k]; s = a[a.outcome == o].set_index("index").loc[ORDER]
    ax.axvline(1, color=gg.GREY20, lw=0.6, ls="--", zorder=1); sep(ax)
    for i, idx in enumerate(ORDER):
        r = s.loc[idx]; sig = r.q_fdr < 0.05
        ax.plot([r.lo, r.hi], [yy[i]] * 2, color=AXC[idx], lw=LW, zorder=3)
        ax.plot(r.HR, yy[i], "o", ms=MS, mfc=AXC[idx] if sig else "white", mec=AXC[idx], mew=1.1, zorder=4)
    ax.set_xscale("log")
    ax.set_xticks([0.5, 0.7, 1, 1.4, 2]); ax.set_xticklabels(["0.5", "0.7", "1.0", "1.4", "2.0"]); ax.set_xlim(0.42, 1.75)
    ax.minorticks_off(); ax.set_ylim(-0.7, len(ORDER) - 0.3)
    gg.strip(ax, title)
axs[0].set_yticks(yy); axs[0].set_yticklabels([LAB[i] for i in ORDER])
axs[1].set_xlabel("Hazard ratio per 1-SD increase (log scale)", fontsize=9)
h = [Line2D([], [], color=C_IR, marker="o", lw=LW, label="Insulin-resistance axis"),
     Line2D([], [], color=C_LIP, marker="o", lw=LW, label="Atherogenic lipid axis"),
     Line2D([], [], color=C_KID, marker="o", lw=LW, label="Kidney axis"),
     Line2D([], [], color=gg.GREY20, marker="o", mfc="white", lw=0, label="FDR q ≥ 0.05 (open)")]
fig.tight_layout(rect=(0, 0.045, 1, 1), w_pad=0.6)
fig.legend(handles=h, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.01), fontsize=8); save(fig, "Figure2_associations", align=True)

# ---------------- Figure 3: incremental value over PREVENT ----------------
ic = rd("incremental_contrasts_vs_PREVENT.csv")
name2idx = {f"PREVENT + {v}": k for k, v in LAB.items()}
ic = ic[ic.model.isin(name2idx)].copy(); ic["idx"] = ic.model.map(name2idx)
fig, axs = plt.subplots(1, 3, figsize=(7.4, 4.0), sharey=True)
for k, t in enumerate([5, 8, 10]):
    ax = axs[k]; s = ic[ic.times == t].set_index("idx").loc[ORDER]
    ax.axvspan(-0.01, 0.01, color="#BDBDBD", alpha=0.3, zorder=0.5, lw=0)
    ax.axvline(0, color=gg.GREY20, lw=0.6, ls="--", zorder=1); sep(ax)
    for i, idx in enumerate(ORDER):
        r = s.loc[idx]
        ax.plot([r.dAUC_lo, r.dAUC_hi], [yy[i]] * 2, color=AXC[idx], lw=LW, zorder=3)
        ax.plot(r.dAUC, yy[i], "o", ms=MS - 0.3, color=AXC[idx], zorder=4)
    ax.set_xlim(-0.026, 0.012); ax.set_ylim(-0.7, len(ORDER) - 0.3)
    ax.set_xticks([-0.02, -0.01, 0, 0.01]); ax.set_xticklabels(["−0.02", "−0.01", "0", "0.01"])
    gg.strip(ax, f"{t}-year horizon")
axs[0].set_yticks(yy); axs[0].set_yticklabels([LAB[i] for i in ORDER])
axs[1].set_xlabel("ΔAUC for CVD death versus recalibrated PREVENT (out-of-fold, 95% CI)", fontsize=9)
fig.tight_layout(w_pad=0.6); save(fig, "Figure3_incremental_vs_PREVENT", align=True)

# ---------------- Figure 4: ML performance + ablation ----------------
ab = rd("ablation_performance.csv"); ab = ab[ab.times == 10]
abc = rd("ablation_with_vs_without_indices.csv"); abc = abc[abc.times == 10]
mods = [("PREVENT (recalibrated)", "Recalibrated PREVENT"), ("Extended clinical Cox", "Extended clinical Cox"),
        ("CoxNet", "CoxNet"), ("RSF", "Random survival forest"), ("XGBoost-Cox", "XGBoost-Cox"), ("CKM-ISS", "CKM-ISS (stacked)")]
fig = plt.figure(figsize=(7.4, 4.6)); gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1], wspace=0.95)
axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1])
yb = np.arange(len(mods))[::-1]
for task, col, dy in [("cvd", C_CVD, 0.17), ("acm", C_ACM, -0.17)]:
    s = ab[ab.task == task]
    ref = s[s.model == "PREVENT (recalibrated)"].AUC.iloc[0]
    axA.axvline(ref, color=col, lw=0.8, ls=":", zorder=1)
    for i, (key, nm) in enumerate(mods):
        if key in ("CoxNet", "RSF", "XGBoost-Cox", "CKM-ISS"):
            r = s[s.model == f"{key} - with indices"].iloc[0]
        else:
            r = s[s.model == key].iloc[0]
        axA.plot([r.lower, r.upper], [yb[i] + dy] * 2, color=col, lw=LW, zorder=3)
        axA.plot(r.AUC, yb[i] + dy, "D" if key == "CKM-ISS" else "o", ms=MS, color=col, zorder=4)
axA.set_yticks(yb); axA.set_yticklabels([m[1] for m in mods]); axA.set_xlim(0.70, 0.83); axA.set_ylim(-0.6, len(mods) - 0.4)
axA.set_xlabel("10-year time-dependent AUC (95% CI)")
gg.panel_title(axA, "A  Discrimination, NHANES (out-of-fold)")
comps = [("CoxNet - with indices vs CoxNet - without indices", "CoxNet"),
         ("RSF - with indices vs RSF - without indices", "Random survival forest"),
         ("XGBoost-Cox - with indices vs XGBoost-Cox - without indices", "XGBoost-Cox"),
         ("CKM-ISS - with indices vs CKM-ISS - without indices", "CKM-ISS (stacked)")]
yc = np.arange(len(comps))[::-1]
axB.axvline(0, color=gg.GREY20, lw=0.6, ls="--", zorder=1)
for task, col, dy in [("cvd", C_CVD, 0.15), ("acm", C_ACM, -0.15)]:
    s = abc[abc.task == task].set_index("comparison")
    for i, (cmp_, nm) in enumerate(comps):
        r = s.loc[cmp_]
        axB.plot([r.lo, r.hi], [yc[i] + dy] * 2, color=col, lw=LW, zorder=3)
        axB.plot(r.dAUC, yc[i] + dy, "o", ms=MS, color=col, mfc=col if r.p < 0.05 else "white", mew=1.1, zorder=4)
axB.set_yticks(yc); axB.set_yticklabels([c[1] for c in comps]); axB.set_ylim(-0.6, len(comps) - 0.4)
axB.set_xlim(-0.017, 0.016); axB.set_xlabel("ΔAUC from adding the 11 indices\n(same model, folds and seed)")
axB.set_xticks([-0.01, 0, 0.01]); axB.set_xticklabels(["−0.01", "0", "0.01"])
gg.panel_title(axB, "B  Ablation: what the indices add")
hl = [Line2D([], [], color=C_CVD, marker="o", lw=LW, label="CVD death"),
      Line2D([], [], color=C_ACM, marker="o", lw=LW, label="All-cause death"),
      Line2D([], [], color=gg.GREY20, marker="D", lw=0, label="Stacked ensemble"),
      Line2D([], [], color=gg.GREY20, marker="o", mfc="white", lw=0, label="P ≥ 0.05 (panel B)"),
      Line2D([], [], color=gg.GREY20, ls=":", lw=0.8, label="Recalibrated PREVENT")]
fig.legend(handles=hl, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.07), fontsize=7.5)
save(fig, "Figure4_ML_and_ablation", align=True)

# ---------------- Figure 6: external validation & direction reversal ----------------
ex = rd("external_charls_performance_acm.csv")
rp = rd("replication_index_over_prevent_acm_both_cohorts.csv"); rp = rp[rp.horizon == 8]
xm = [("PREVENT (recalibrated)", "Recalibrated PREVENT"), ("Extended clinical Cox", "Extended clinical Cox"),
      ("CoxNet (elastic net)", "CoxNet"), ("Random survival forest (CR)", "Random survival forest"),
      ("XGBoost-Cox", "XGBoost-Cox"), ("CKM-ISS (stacked ensemble)", "CKM-ISS (stacked)")]
C5, C8 = gg.GREEN, gg.PURPLE
fig = plt.figure(figsize=(7.4, 4.8)); gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1], wspace=0.75)
axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1])
yx = np.arange(len(xm))[::-1]
for t, col, dy in [(5, C5, 0.16), (8, C8, -0.16)]:
    s = ex[ex.times == t].set_index("model")
    for i, (key, nm) in enumerate(xm):
        r = s.loc[key]
        axA.plot([r.AUC_lo, r.AUC_hi], [yx[i] + dy] * 2, color=col, lw=LW, zorder=3)
        axA.plot(r.AUC, yx[i] + dy, "D" if "CKM" in key else "o", ms=MS, color=col, zorder=4)
axA.set_yticks(yx); axA.set_yticklabels([m[1] for m in xm]); axA.set_xlim(0.68, 0.81); axA.set_ylim(-0.6, len(xm) - 0.4)
axA.set_xlabel("Time-dependent AUC for\nall-cause death (95% CI)")
gg.panel_title(axA, "A  CHARLS external validation")
yr = np.arange(len(ORDER))[::-1]
axB.axvline(1, color=gg.GREY20, lw=0.6, ls="--", zorder=1); sep(axB)
for coh, col, dy in [("NHANES", C_US, 0.17), ("CHARLS", C_CN, -0.17)]:
    s = rp[rp.cohort == coh].copy(); s["idx"] = s.model.map(name2idx); s = s.set_index("idx").loc[ORDER]
    for i, idx in enumerate(ORDER):
        r = s.loc[idx]
        axB.plot([r.HR_lo, r.HR_hi], [yr[i] + dy] * 2, color=col, lw=LW, zorder=3)
        axB.plot(r.HR_per_SD_adj_PREVENT, yr[i] + dy, "o", ms=MS - 0.5, color=col, zorder=4)
axB.set_xscale("log"); axB.minorticks_off()
axB.set_xticks([0.6, 0.8, 1, 1.25, 1.5]); axB.set_xticklabels(["0.6", "0.8", "1.0", "1.25", "1.5"])
axB.set_yticks(yr); axB.set_yticklabels([LAB[i] for i in ORDER]); axB.set_ylim(-0.7, len(ORDER) - 0.3)
axB.set_xlabel("HR per SD for all-cause death,\nconditional on PREVENT (log scale)")
gg.panel_title(axB, "B  Association given PREVENT")
h6 = [Line2D([], [], color=C5, marker="o", lw=LW, label="A: 5-year"), Line2D([], [], color=C8, marker="o", lw=LW, label="A: 8-year"),
      Line2D([], [], color=gg.GREY20, marker="D", lw=0, label="A: stacked ensemble"),
      Line2D([], [], color=C_US, marker="o", lw=LW, label="B: NHANES"), Line2D([], [], color=C_CN, marker="o", lw=LW, label="B: CHARLS")]
fig.legend(handles=h6, loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.06), fontsize=7.5)
save(fig, "Figure6_external_validation", align=True)
print("done", sorted(os.listdir(OUT)))
