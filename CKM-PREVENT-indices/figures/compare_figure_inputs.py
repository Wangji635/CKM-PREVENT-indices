"""Compare figure inputs from a new pipeline run against the reference inputs used for the manuscript.

    python figures/compare_figure_inputs.py figures/reference_inputs <new_dir> [--tol 0.001]

Numeric columns are compared with an absolute tolerance (default 0.001, the precision reported
in the manuscript); text columns must match exactly. Small differences can arise from XGBoost
multithreading or from NHANES files that NCHS has re-released since November 2026.
"""
import os, sys
import numpy as np, pandas as pd

ref, new = sys.argv[1], sys.argv[2]
tol = float(sys.argv[sys.argv.index("--tol") + 1]) if "--tol" in sys.argv else 1e-3
bad = 0
for sub in ("tables", "curves"):
    for f in sorted(os.listdir(os.path.join(ref, sub))):
        a = pd.read_csv(os.path.join(ref, sub, f))
        p = os.path.join(new, sub, f)
        if not os.path.exists(p):
            print(f"MISSING  {sub}/{f}"); bad += 1; continue
        b = pd.read_csv(p)
        if a.shape != b.shape or list(a.columns) != list(b.columns):
            print(f"SHAPE    {sub}/{f}: {a.shape} vs {b.shape}"); bad += 1; continue
        worst, msg = 0.0, ""
        for c in a.columns:
            if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
                d = np.nanmax(np.abs(a[c].to_numpy(float) - b[c].to_numpy(float))) if len(a) else 0.0
                if not np.isnan(d) and d > worst: worst, msg = d, c
                if not (a[c].isna() == b[c].isna()).all(): worst, msg = np.inf, c + " (missing pattern)"
            elif not (a[c].astype(str) == b[c].astype(str)).all():
                worst, msg = np.inf, c + " (text)"
        status = "OK      " if worst <= tol else "DIFF    "
        bad += worst > tol
        print(f"{status}{sub}/{f}: max abs diff {worst:.4g}" + (f" in {msg}" if worst > tol else ""))
print("\nAll inputs match within tolerance." if not bad else f"\n{bad} file(s) differ beyond tolerance.")
sys.exit(1 if bad else 0)
