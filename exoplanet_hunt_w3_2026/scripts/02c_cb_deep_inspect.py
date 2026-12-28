"""Inspect the 10 CB triage survivors in detail:
Check transit shape (U/V vs ramp/jump/step), exact TESS orbit edge proximity,
SAP vs DET behavior, and whether any are genuine uncataloged circumbinary / tertiary transits.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
LC_DIR = ROOT / "data" / "cb_eb"

kept = json.loads((RES_DIR / "w3_cb_eb_triage_survivors.json").read_text())
print(f"Inspecting {len(kept)} CB triage survivors:")
real_cb = []
for c in kept:
    tic = int(c["tic"])
    t0 = float(c["t0_dip"])
    dur_h = float(c["dur_h_dip"])
    p_bin = float(c["p_bin"])
    p_dip = float(c["p_dip"])
    # Check higher harmonics up to 10x
    harm = False
    if p_dip > 0:
        for k in range(1, 12):
            if abs(p_dip - k * p_bin) / (k * p_bin) < 0.05 or abs(p_dip - p_bin / k) / (p_bin / k) < 0.05:
                harm = True
                break
    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    ts, saps, dets = [], [], []
    for fp in files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0)
        if m.sum() < 50:
            continue
        ts.append(z["t"][m])
        saps.append(z["sap"][m] / np.nanmedian(z["sap"][m]))
        dets.append(z["det"][m] / np.nanmedian(z["det"][m]))
    t = np.concatenate(ts)
    sap = np.concatenate(saps)
    det = np.concatenate(dets)
    order = np.argsort(t)
    t, sap, det = t[order], sap[order], det[order]

    # Inspect +/- 2 days around t0
    w = np.abs(t - t0) <= 2.0
    tw, sw, dw = t[w], sap[w], det[w]
    # Check distance to nearest gap > 0.3 d
    gaps = np.where(np.diff(t) > 0.3)[0]
    edge_times = np.concatenate([[t[0], t[-1]], t[gaps], t[gaps + 1]])
    dist_edge = float(np.min(np.abs(edge_times - t0)))

    half_d = max(0.05, (dur_h / 24.0) / 2.0)
    in_m = np.abs(tw - t0) <= half_d
    l_m = (tw >= t0 - 3.5 * half_d) & (tw < t0 - 1.5 * half_d)
    r_m = (tw > t0 + 1.5 * half_d) & (tw <= t0 + 3.5 * half_d)
    l_med = float(np.nanmedian(sw[l_m])) if l_m.sum() else np.nan
    r_med = float(np.nanmedian(sw[r_m])) if r_m.sum() else np.nan
    in_med = float(np.nanmedian(sw[in_m])) if in_m.sum() else np.nan
    in_min = float(np.nanmin(sw[in_m])) if in_m.sum() else np.nan
    oot_std = float(1.4826 * np.nanmedian(np.abs(np.concatenate([sw[l_m], sw[r_m]]) - 0.5 * (l_med + r_med)))) if (l_m.sum() and r_m.sum()) else np.nan
    depth = 0.5 * (l_med + r_med) - in_med
    # Check if there is a sharp flux jump/step or if it's a clean symmetric dip
    step_frac = abs(l_med - r_med) / max(depth, 1e-6)
    # Check if dip is purely 1-2 outlier points (spike)
    n_deep = int(np.sum((0.5 * (l_med + r_med) - sw[in_m]) > 0.5 * depth))
    print(
        f"  TIC {tic:9d} | {c['trigger']:8s} | Tmag={c['Tmag']:5.2f} | Pbin={p_bin:6.3f} Pdip={p_dip:6.3f} harm={str(harm):5s} | "
        f"t0={t0:8.3f} dur={dur_h:4.1f}h | d={depth*1e6:7.0f}ppm (oot_sig={oot_std*1e6:5.0f}) | "
        f"edge={dist_edge:4.2f}d | step={step_frac:.2f} | n_deep={n_deep}/{in_m.sum()}"
    )
    if not harm and dist_edge >= 0.8 and step_frac < 0.35 and n_deep >= 4 and depth * 1e6 >= 1000 and depth / max(oot_std, 1e-6) >= 4.0:
        real_cb.append(dict(c, depth_clean_ppm=round(depth * 1e6, 1), dist_edge_d=round(dist_edge, 2), step_frac=round(step_frac, 2), n_deep=n_deep))

print(f"\nClean high-confidence CB candidates for full PRF vetting: {len(real_cb)}")
(RES_DIR / "w3_cb_eb_final_candidates.json").write_text(json.dumps(real_cb, indent=2))
