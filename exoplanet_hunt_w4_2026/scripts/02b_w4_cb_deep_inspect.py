"""Phase 2B: Deep Inspection of Wave 4 Track B CB EB Triage Survivors.

Checks every CB triage survivor for:
  1. Positive SAP dip depth (>= 500 ppm) and symmetric left/right OOT (rejects ramps/steps).
  2. True binary period verification on raw SAP (catches Prsa catalog period errors like W3 TIC 197887879).
  3. Orbit-edge distance (>= 0.65 d from any gap > 0.3 d).
  4. Compact transit-like shape vs broad sinusoidal/spot modulation.
"""
import json
import os
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")

REPO_DIR = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get("W4_DATA_ROOT", REPO_DIR / "data"))
LC_DIR = DATA_ROOT / "cb_eb"
CAT_DIR = DATA_ROOT / "catalogs"
RES_DIR = REPO_DIR / "results"


def inspect_one(c, eb_row):
    tic = int(c["tic"])
    p_bin = float(c["p_bin"])
    t0_dip = float(c["t0_dip"])
    dur_h = float(c["dur_h_dip"])
    p_dip = float(c["p_dip"])

    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    ts, saps, dets = [], [], []
    for fp in files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0) & np.isfinite(z["det"]) & (z["det"] > 0)
        if m.sum() < 100:
            continue
        ts.append(z["t"][m])
        saps.append(z["sap"][m] / np.nanmedian(z["sap"][m]))
        dets.append(z["det"][m] / np.nanmedian(z["det"][m]))
    if not ts:
        return dict(tic=tic, verdict="REJECT", reason="no_data")

    t = np.concatenate(ts)
    sap = np.concatenate(saps)
    det = np.concatenate(dets)
    order = np.argsort(t)
    t, sap, det = t[order], sap[order], det[order]

    # 1. Check true binary period around p_bin (+/- 15%) using BLS on raw SAP
    mad_raw = float(1.4826 * np.nanmedian(np.abs(sap - 1.0)))
    bls_bin = BoxLeastSquares(t, sap, np.full(len(t), max(mad_raw, 1e-4)))
    p_grid = np.linspace(max(0.5, 0.85 * p_bin), 1.15 * p_bin, 2000)
    res_b = bls_bin.power(p_grid, [0.05, 0.12, 0.20], objective="snr")
    bi = int(np.argmax(res_b.power))
    p_true = float(res_b.period[bi])
    t0_true = float(res_b.transit_time[bi])
    p_err_pct = abs(p_true - p_bin) / p_bin * 100.0

    # Check if dip falls on true binary primary or secondary!
    ph_true = ((t0_dip - t0_true) % p_true) / p_true
    if min(ph_true, 1.0 - ph_true) < 0.06 or abs(ph_true - 0.5) < 0.06:
        return dict(
            tic=tic, verdict="REJECT",
            reason=f"prsa_period_error_true_binary_eclipse(P_cat={p_bin:.4f},P_true={p_true:.4f},err={p_err_pct:.2f}%,ph_true={ph_true:.3f})",
        )

    # 2. Check left/right OOT symmetry & positive depth at t0_dip (or folded if periodic)
    half_d = max(0.04, (dur_h / 24.0) / 2.0)
    if p_dip > 0:
        dt = ((t - t0_dip + 0.5 * p_dip) % p_dip) - 0.5 * p_dip
    else:
        dt = t - t0_dip

    in_m = np.abs(dt) <= half_d
    left_m = (dt >= -3.5 * half_d) & (dt < -1.5 * half_d)
    right_m = (dt > 1.5 * half_d) & (dt <= 3.5 * half_d)
    if in_m.sum() < 4 or left_m.sum() < 5 or right_m.sum() < 5:
        return dict(tic=tic, verdict="REJECT", reason="sparse_local_window")

    l_med = float(np.nanmedian(sap[left_m]))
    r_med = float(np.nanmedian(sap[right_m]))
    in_med = float(np.nanmedian(sap[in_m]))
    oot_med = 0.5 * (l_med + r_med)
    dep_sap = (oot_med - in_med) * 1e6
    step_ppm = abs(l_med - r_med) * 1e6

    if dep_sap < 500:
        return dict(tic=tic, verdict="REJECT", reason=f"weak_or_negative_sap_depth({dep_sap:.0f}ppm)")
    if step_ppm > 0.65 * dep_sap:
        return dict(tic=tic, verdict="REJECT", reason=f"asymmetric_step_or_ramp(step={step_ppm:.0f}ppm,dep={dep_sap:.0f}ppm)")

    # 3. Check distance to nearest gap > 0.3 d for mono events
    if p_dip == 0:
        gaps = np.where(np.diff(t) > 0.3)[0]
        edges = np.concatenate([[t[0], t[-1]], t[gaps], t[gaps + 1]])
        min_edge = float(np.min(np.abs(t0_dip - edges)))
        if min_edge < 0.65:
            return dict(tic=tic, verdict="REJECT", reason=f"orbit_edge_artifact(dist={min_edge:.2f}d)")
    else:
        # Check positive-event consistency for periodic CB candidates
        ev = np.rint((t - t0_dip) / p_dip).astype(int)
        pos_ev, tot_ev = 0, 0
        for k in np.unique(ev[in_m]):
            mk = (ev == k) & in_m
            mo = (ev == k) & (left_m | right_m)
            if mk.sum() >= 2 and mo.sum() >= 5:
                tot_ev += 1
                if np.nanmedian(sap[mo]) - np.nanmedian(sap[mk]) > 0:
                    pos_ev += 1
        if tot_ev < 3 or pos_ev < 0.7 * tot_ev:
            return dict(tic=tic, verdict="REJECT", reason=f"inconsistent_periodic_events({pos_ev}/{tot_ev})")

    # 4. Check if signal is broad sinusoidal/rotational modulation (wings 1.2-2.0x half_d already deeply depressed)
    wing_m = (np.abs(dt) > 1.2 * half_d) & (np.abs(dt) < 2.2 * half_d)
    far_m = (np.abs(dt) > 2.5 * half_d) & (np.abs(dt) < 4.5 * half_d)
    if wing_m.sum() >= 5 and far_m.sum() >= 10:
        wing_dep = (float(np.nanmedian(sap[far_m])) - float(np.nanmedian(sap[wing_m]))) * 1e6
        if wing_dep > 0.55 * dep_sap:
            return dict(tic=tic, verdict="REJECT", reason=f"broad_rotational_modulation(wing={wing_dep:.0f}ppm,dep={dep_sap:.0f}ppm)")

    return dict(
        tic=tic, verdict="SURVIVOR", trigger=c["trigger"], Tmag=c["Tmag"],
        p_bin=p_bin, p_true=round(p_true, 5), t0_dip=t0_dip, p_dip=p_dip,
        dur_h=dur_h, dep_sap_ppm=round(dep_sap, 1), step_ppm=round(step_ppm, 1),
    )


def main():
    cands = json.loads((RES_DIR / "w4_cb_eb_triage_survivors.json").read_text())
    eb_df = pd.read_csv(CAT_DIR / "w4_cb_eb_targets.csv").set_index("tic")
    out = [inspect_one(c, eb_df.loc[int(c["tic"])]) for c in cands]
    survs = [r for r in out if r["verdict"] == "SURVIVOR"]
    rejs = [r for r in out if r["verdict"] != "SURVIVOR"]
    (RES_DIR / "w4_cb_eb_deep_inspect.json").write_text(json.dumps(out, indent=2))
    (RES_DIR / "w4_cb_eb_final_candidates.json").write_text(json.dumps(survs, indent=2))
    print(f"CB Deep Inspection: {len(survs)} SURVIVORS, {len(rejs)} REJECTED out of {len(cands)} triage hits.")
    for r in survs:
        print("  SURVIVOR:", r)
    print("\nRejection breakdown:")
    for r in rejs:
        print(f"  REJECT TIC {r['tic']}: {r['reason']}")


if __name__ == "__main__":
    main()
