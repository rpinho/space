#!/usr/bin/env python3
"""
Track 1 v3 (Fast 2-Pass cKDTree):
  - Pass A: TNOs & Centaurs (0.5 - 15 "/h, r=180", |dt|<=85h, pair dt in [0.15, 48h])
  - Pass B: Main-Belt Asteroids & Fast Movers (15 - 120 "/h, r=420", |dt|<=8h, pair dt in [0.10, 4h])
Across 60 contiguous strictly-dithered (>=350s) Roman Program 1400 skycells.
Cross-matches EVERY candidate against Skydex (245 entries) and prints full table.
"""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(".")
RES_DIR = ROOT / "results"
t0 = time.time()

orph = pd.read_parquet(RES_DIR / "wave2_clean_orphans.parquet")
sub = orph[
    (orph["det_significance"] >= 9.0)
    & (orph["fwhm"].fillna(0.25) <= 0.55)
    & (orph["fwhm"].fillna(0.25) >= 0.08)
].copy().sort_values("t_hr").reset_index(drop=True)
print(f"Loaded {len(sub):,} compact orphans (SNR>=9, 0.08<=fwhm<=0.55\")", flush=True)

xi = sub["xi_arcsec"].values
eta = sub["eta_arcsec"].values
t = sub["t_hr"].values
coords = np.column_stack([xi, eta])
tree = cKDTree(coords)
n = len(sub)

def run_pass(name, r_ball, dt_pair_min, dt_pair_max, dt_win, spd_min, spd_max, tol_arcsec, min_span):
    tp = time.time()
    nbrs = tree.query_ball_point(coords, r=r_ball)
    found = []
    seen = set()
    for i in range(n):
        k_raw = np.asarray(nbrs[i], dtype=np.int32)
        if len(k_raw) < 4:
            continue
        tk_raw = t[k_raw] - t[i]
        k_idx = k_raw[np.abs(tk_raw) <= dt_win]
        if len(k_idx) < 4:
            continue
        tk = t[k_idx] - t[i]
        j_mask = (k_idx > i) & (tk >= dt_pair_min) & (tk <= dt_pair_max)
        j_idx = k_idx[j_mask]
        if len(j_idx) == 0:
            continue
        dt_ij = t[j_idx] - t[i]
        dist = np.hypot(xi[j_idx] - xi[i], eta[j_idx] - eta[i])
        spd = dist / dt_ij
        good_j = j_idx[(spd >= spd_min) & (spd <= spd_max) & (dist >= 1.0)]
        if len(good_j) == 0:
            continue

        xik = xi[k_idx]
        etak = eta[k_idx]
        vx = (xi[good_j] - xi[i]) / (t[good_j] - t[i])
        vy = (eta[good_j] - eta[i]) / (t[good_j] - t[i])

        for c0 in range(0, len(good_j), 256):
            c1 = min(c0 + 256, len(good_j))
            px = xi[i] + vx[c0:c1, None] * tk[None, :]
            py = eta[i] + vy[c0:c1, None] * tk[None, :]
            r2 = (xik[None, :] - px) ** 2 + (etak[None, :] - py) ** 2
            hits = r2 <= (tol_arcsec ** 2)
            cand_rows = np.where(hits.sum(axis=1) >= 4)[0]
            for r_idx in cand_rows:
                inliers = k_idx[hits[r_idx]]
                inlier_t = t[inliers]
                span = float(inlier_t.max() - inlier_t.min())
                if span < min_span:
                    continue
                ut_count = 1 + int(np.sum(np.diff(np.sort(inlier_t)) > 0.05))
                if ut_count < 4:
                    continue
                tm = inlier_t - inlier_t.mean()
                if span >= 20.0 and ut_count >= 5:
                    A = np.column_stack([np.ones(len(inliers)), tm, 0.5 * tm ** 2])
                else:
                    A = np.column_stack([np.ones(len(inliers)), tm])
                cx, _, _, _ = np.linalg.lstsq(A, xi[inliers], rcond=None)
                cy, _, _, _ = np.linalg.lstsq(A, eta[inliers], rcond=None)
                rms = float(np.sqrt(np.mean((xi[inliers] - A @ cx) ** 2 + (eta[inliers] - A @ cy) ** 2)))
                if rms > 0.20:
                    continue
                if A.shape[1] == 3 and (abs(cx[2]) > 0.05 or abs(cy[2]) > 0.05):
                    continue
                key = frozenset(inliers.tolist())
                if key in seen:
                    continue
                seen.add(key)
                so = sub.iloc[inliers].sort_values("t_hr")
                found.append({
                    "pass": name,
                    "n_det": int(len(so)),
                    "n_epochs": int(ut_count),
                    "filters": ",".join(sorted(so["filter"].unique())),
                    "n_filters": int(so["filter"].nunique()),
                    "span_hr": span,
                    "v_ra_arcsec_hr": float(cx[1]),
                    "v_dec_arcsec_hr": float(cy[1]),
                    "speed_arcsec_hr": float(np.hypot(cx[1], cy[1])),
                    "pa_deg": float(np.rad2deg(np.arctan2(cx[1], cy[1])) % 360.0),
                    "rms_arcsec": rms,
                    "med_snr": float(so["det_significance"].median()),
                    "med_mag": float(so["kron_abmag"].median()),
                    "med_fwhm": float(so["fwhm"].median()),
                    "ext_frac": float(so["is_extended"].mean()),
                    "ra_start": float(so["ra_best"].iloc[0]),
                    "dec_start": float(so["dec_best"].iloc[0]),
                    "mjd_start": float(so["mjd"].iloc[0]),
                    "mjd_end": float(so["mjd"].iloc[-1]),
                    "mjd_mid": float(so["mjd"].mean()),
                    "ra_mid": float(so["ra_best"].mean()),
                    "dec_mid": float(so["dec_best"].mean()),
                    "skycells": sorted(so["skycell_id"].unique().tolist()),
                    "detections": so[[
                        "obs_time", "mjd", "filter", "skycell_id", "fileSetName", "exposure_time",
                        "ra_best", "dec_best", "x_centroid", "y_centroid",
                        "kron_abmag", "det_significance", "fwhm", "ellipticity", "is_extended"
                    ]].to_dict(orient="records"),
                })
    print(f"  Pass {name}: {len(found)} raw tracklets in {time.time()-tp:.1f}s", flush=True)
    return found

all_tr = []
all_tr.extend(run_pass("TNO_Centaur", r_ball=180.0, dt_pair_min=0.15, dt_pair_max=48.0, dt_win=85.0, spd_min=0.50, spd_max=15.0, tol_arcsec=0.55, min_span=1.5))
all_tr.extend(run_pass("MBA_Fast", r_ball=360.0, dt_pair_min=0.10, dt_pair_max=4.0, dt_win=8.0, spd_min=15.0, spd_max=120.0, tol_arcsec=0.45, min_span=0.35))

all_tr.sort(key=lambda d: (d["n_epochs"], d["n_filters"], d["span_hr"], -d["rms_arcsec"]), reverse=True)
maximal = []
for tr in all_tr:
    pts = {(round(d["ra_best"], 6), round(d["dec_best"], 6), round(d["mjd"], 5)) for d in tr["detections"]}
    if any(len(pts & {(round(d["ra_best"], 6), round(d["dec_best"], 6), round(d["mjd"], 5)) for d in m["detections"]}) >= 0.5 * len(pts) for m in maximal):
        continue
    maximal.append(tr)

print(f"\nTotal time {time.time()-t0:.1f}s! FOUND {len(maximal)} MAXIMAL COMPACT MOVING-OBJECT TRACKLETS!", flush=True)

# Cross-match EVERY tracklet against Skydex 245 objects
skydex = pd.read_csv(ROOT / "raw_sources/skydex_objects.csv")
for idx, tr in enumerate(maximal, 1):
    tr["wave2_id"] = f"W2-M{idx:03d}"
    dt_h = (tr["mjd_mid"] - skydex["mjd_utc"].values) * 24.0
    pred_ra = skydex["ra_deg"].values + (skydex["rate_ra_arcsec_h"].values * dt_h) / (3600.0 * np.cos(np.deg2rad(skydex["dec_deg"].values)))
    pred_dec = skydex["dec_deg"].values + (skydex["rate_dec_arcsec_h"].values * dt_h) / 3600.0
    dra = (tr["ra_mid"] - pred_ra) * np.cos(np.deg2rad(tr["dec_mid"])) * 3600.0
    ddec = (tr["dec_mid"] - pred_dec) * 3600.0
    sep = np.hypot(dra, ddec)
    imin = int(np.argmin(sep))
    if sep[imin] <= 30.0:
        tr["skydex_match"] = str(skydex.iloc[imin]["id"])
        tr["skydex_group"] = str(skydex.iloc[imin]["group"])
        tr["skydex_sep_arcsec"] = float(sep[imin])
    else:
        tr["skydex_match"] = None
        tr["skydex_group"] = None
        tr["skydex_sep_arcsec"] = float(sep[imin])

n_skydex = sum(1 for tr in maximal if tr["skydex_match"] is not None)
print(f"Skydex cross-match: {n_skydex} matched Skydex, {len(maximal) - n_skydex} NOT in Skydex!", flush=True)

for tr in maximal[:50]:
    tag = f"SKYDEX:{tr['skydex_match']}({tr['skydex_sep_arcsec']:.1f}\")" if tr["skydex_match"] else "NEW_VS_SKYDEX"
    cls = "TNO-rate" if tr["speed_arcsec_hr"] < 5.0 else ("Centaur-rate" if tr["speed_arcsec_hr"] < 15.0 else "MBA-rate")
    print(f"  [{tr['wave2_id']}] {cls:12s} | {tag:22s} | n_ep={tr['n_epochs']:2d} ({tr['n_det']:2d} det) "
          f"bands={tr['filters']:22s} span={tr['span_hr']:5.1f}h "
          f"v=({tr['v_ra_arcsec_hr']:+6.2f},{tr['v_dec_arcsec_hr']:+6.2f})\"/h "
          f"RMS={tr['rms_arcsec']:.3f}\" SNR={tr['med_snr']:5.1f} mag={tr['med_mag']:.2f} fwhm={tr['med_fwhm']:.2f}\"", flush=True)

with open(RES_DIR / "track1_tracklets.json", "w") as f:
    json.dump(maximal, f, indent=2)
print(f"\nSaved {RES_DIR / 'track1_tracklets.json'}", flush=True)
