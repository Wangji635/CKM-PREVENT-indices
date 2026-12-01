"""Figure 5, Figure S1 and Figure S6 from stage C curve data (same style as other figures)."""
import sys, os
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ggstyle as gg
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.ticker

D, T, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUT, exist_ok=True)
gg.apply()
save = lambda fig, name, align=False: gg.save(fig, OUT, name, align)
C_IR, C_LIP, C_KID = gg.C_IR, gg.C_LIP, gg.C_KID

# ---------- Figure 5: within-stage tertiles ----------
w = pd.read_csv(os.path.join(D, "figdata_within_stage_cif.csv"))
tt = pd.read_csv(os.path.join(T, "within_stage_iss_tertiles.csv"))
TC = {"Low": gg.NAVY, "Middle": gg.GREEN, "High": gg.RED}
stages = ["Stage 0-1", "Stage 2", "Stage 3"]
fig, axes = plt.subplots(2, 3, figsize=(10.2, 6.6))
for r, (task, ttl) in enumerate([("cvd", "CVD death"), ("acm", "All-cause death")]):
    ymax = w[(w.task == task) & (w.time <= 10)].upper.max() * 100 * 1.35
    for c, st in enumerate(stages):
        ax = axes[r, c]
        for tert in ["Low", "Middle", "High"]:
            d = w[(w.task == task) & (w.stage == st) & (w.tertile == tert) & (w.time <= 10)]
            ax.step(d.time, d.cif * 100, where="post", color=TC[tert], lw=1.2, label=f"{tert} tertile")
            ax.fill_between(d.time, d.lower * 100, d.upper * 100, step="post", color=TC[tert], alpha=0.12, lw=0)
        hr = tt[(tt.task == task) & (tt.stage == st) & (tt.tertile == "HR High vs Low")].iss_range.iloc[0]
        hr = hr.replace("-", "\u2013")
        v10 = {t: w[(w.task == task) & (w.stage == st) & (w.tertile == t) & (w.time == 10)].cif.iloc[0] * 100 for t in TC}
        ax.text(0.03, 0.96, f"High vs low: {hr}", transform=ax.transAxes, fontsize=7.2, va="top")
        ax.text(0.03, 0.86, "10-year risk:", transform=ax.transAxes, fontsize=7.2, va="top")
        for j, t in enumerate(["High", "Middle", "Low"]):
            ax.text(0.06, 0.79 - 0.07 * j, f"{t} {v10[t]:.1f}%", transform=ax.transAxes, fontsize=7.2, va="top", color=TC[t])
        ax.set_xlim(0, 10.2); ax.set_ylim(0, ymax); ax.set_xticks([0, 2, 4, 6, 8, 10])
        n = w[(w.task == task) & (w.stage == st)].groupby("tertile").n.first().sum()
        lab = st.replace("-", "–")
        gg.strip(ax, f"{ttl} \u2014 {lab} (n = {n:,})", letter="ABCDEF"[r*3+c])
        if r == 1: ax.set_xlabel("Years of follow-up")
        if c == 0: ax.set_ylabel("Cumulative incidence, %")
h, l = axes[0, 0].get_legend_handles_labels()
fig.legend(h, [x + " of CKM-ISS" for x in l], loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.04, 1, 1))
save(fig, "Figure5_within_stage", align=True)

# ---------- Figure S1: RCS ----------
rc = pd.read_csv(os.path.join(D, "figdata_rcs_curves.csv"))
order = ["tyg", "tyg_bmi", "tyg_wc", "tyg_whtr", "tyg_bri", "tyg_absi", "egdr", "aip", "rc", "cmi", "nonhdl_hdl", "egfr"]
col = {k: C_IR for k in order[:7]} | {k: C_LIP for k in order[7:11]} | {"egfr": C_KID}
unit = {"rc": " (mg/dL)", "egfr": " (mL/min/1.73 m²)"}
pf = lambda p: "<0.001" if p < 0.001 else f"{p:.3f}"
fig, axes = plt.subplots(3, 4, figsize=(11, 8.2))
for k, ix in enumerate(order):
    ax = axes.flat[k]; d = rc[rc["index"] == ix]
    ax.axhline(1, color=gg.GREY20, lw=0.6, ls="--")
    ax.fill_between(d.x, d.lower.clip(0.1, 10), d.upper.clip(0.1, 10), color=col[ix], alpha=0.18, lw=0)
    ax.plot(d.x, d.hr, color=col[ix], lw=1.3)
    ax.axvline(d.ref.iloc[0], color=gg.GREY50, lw=0.8, ls=":")
    ax.set_yscale("log"); ax.set_ylim(0.2, 5)
    ax.set_yticks([0.25, 0.5, 1, 2, 4]); ax.set_yticklabels(["0.25", "0.5", "1", "2", "4"])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    gg.strip(ax, d.label.iloc[0], letter="ABCDEFGHIJKL"[k])
    ax.text(0.03, 0.96, f"P overall {pf(d.p_overall.iloc[0])}\nP non-linear {pf(d.p_nonlinear.iloc[0])}",
            transform=ax.transAxes, fontsize=7, va="top",
            bbox=dict(fc="white", ec="none", alpha=0.85, pad=1.2))
    ax.set_xlabel(d.label.iloc[0] + unit.get(ix, ""), fontsize=8)
    if k % 4 == 0: ax.set_ylabel("HR for CVD death (log scale)")
fig.tight_layout()
save(fig, "FigureS1_rcs", align=True)

# ---------- Figure S6: CIF by CKM stage ----------
c6 = pd.read_csv(os.path.join(D, "figdata_cif_by_stage.csv"))
SC = {"Stage 0": gg.GREEN, "Stage 1": gg.NAVY, "Stage 2": gg.PURPLE, "Stage 3": gg.RED}
fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.9))
for k, (ev, ttl) in enumerate([("cvd", "CVD death"), ("other", "Non-CVD death")]):
    ax = axes[k]
    for st in SC:
        d = c6[(c6.stage == st) & (c6.event == ev) & (c6.time <= 12)]
        ax.step(d.time, d.cif * 100, where="post", color=SC[st], lw=1.2, label=f"{st} (n = {d.n.iloc[0]:,})")
        ax.fill_between(d.time, d.lower * 100, d.upper * 100, step="post", color=SC[st], alpha=0.12, lw=0)
    ax.set_xlim(0, 12); ax.set_ylim(0, None); ax.set_xlabel("Years of follow-up"); ax.set_ylabel("Cumulative incidence, %")
    gg.panel_title(ax, f"{'AB'[k]}  {ttl}", size=9.5)
axes[0].legend(fontsize=7.5, loc="upper left")
axes[0].text(0.03, 0.62, "Gray's test P < 0.001", transform=axes[0].transAxes, fontsize=7.5)
fig.tight_layout()
save(fig, "FigureS6_cif_by_stage", align=True)
print("done")
