#!/usr/bin/env python3
"""Fast vectorized Track A moving-object (asteroid/TNO) tracklet finder on clean_orphans_v2.parquet."""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(".")
OUT_DIR = ROOT / "results"
t0 = time.time()

orph = pd.read_parquet(OUT_DIR / "clean_orphans_v2.parquet")
print(f"Loaded {len(orph):,} clean interior orphans", flush=True)

# Check how many orphans are per epoch/filter
print("Orphans by filter:", orph["filter"].value_counts().to_dict(), flush=True)
print("Orphans by is_extended:", orph["is_extended"].value_counts().to_dict(), flush=True)

# Focus first on high-SNR compact orphans (SNR >= 12, is_extended == False OR fwhm <= 0.6)
# Wait: also keep trailed asteroids! So keep SNR >= 12 (all fwhm <= 1.5)
sub = orph[orph["det_significance"] >= 12.0].copy().sort_values("t_hr").reset_index(drop=True)
print(f"Orphans with SNR >= 12: {len(sub):,}", flush=True)

xi = sub["xi_arcsec"].values
eta = sub["eta_arcsec"].values
t = sub["t_hr"].values
n = len(sub)

# Group by unique time epochs (within 0.02 hr)
# Vectorized pair search: only test pairs separated by 0.15 hr <= dt <= 24 hr with speed in [0.1, 120] "/hr
# Even better: to find >=4-epoch tracklets, test all pairs with dt <= 10 hr (consecutive or near-consecutive epochs!)
tracklets = []
seen = set()

for i in range(n):
    dt = t[i+1:] - t[i]
    # Look ahead up to 12 hours for the second point of a tracklet
    j_rel = np.where((dt >= 0.10) & (dt <= 12.0))[0]
    if len(j_rel) == 0:
        continue
    j_idx = i + 1 + j_rel
    dt_ij = dt[j_rel]
    dxi = xi[j_idx] - xi[i]
    deta = eta[j_idx] - eta[i]
    dist = np.hypot(dxi, deta)
    spd = dist / dt_ij
    good_mask = (spd >= 0.10) & (spd <= 120.0) & (dist >= 0.5)
    good_j = j_idx[good_mask]
    if len(good_j) == 0:
        continue

    # Vectorized check of ALL good_j simultaneously against all points within +-48h!
    # Restrict candidate points k to |t - t[i]| <= 48 hr
    k_idx = np.where(np.abs(t - t[i]) <= 48.0)[0]
    tk = t[k_idx] - t[i]
    xik = xi[k_idx]
    etak = eta[k_idx]

    vx = (xi[good_j] - xi[i]) / (t[good_j] - t[i])  # (M,)
    vy = (eta[good_j] - eta[i]) / (t[good_j] - t[i])  # (M,)

    # Process in chunks of 256 hypotheses to keep RAM tiny and cache-hot
    for c0 in range(0, len(good_j), 256):
        c1 = min(c0 + 256, len(good_j))
        vx_c = vx[c0:c1, None]  # (B, 1)
        vy_c = vy[c0:c1, None]
        px = xi[i] + vx_c * tk[None, :]  # (B, K)
        py = eta[i] + vy_c * tk[None, :]
        r2 = (xik[None, :] - px)**2 + (etak[None, :] - py)**2
        hits = r2 <= (0.40**2)
        counts = hits.sum(axis=1)
        cand_rows = np.where(counts >= 4)[0]
        for r_idx in cand_rows:
            inliers = k_idx[hits[r_idx]]
            inlier_t = t[inliers]
            if (inlier_t.max() - inlier_t.min()) < 0.3:
                continue
            # Count distinct epochs (> 3 min apart)
            ut_count = 1 + int(np.sum(np.diff(np.sort(inlier_t)) > 0.05))
            if ut_count < 4:
                continue
            # Linear least squares refit
            A = np.column_stack([np.ones(len(inliers)), inlier_t - inlier_t.mean()])
            cx, _, _, _ = np.linalg.lstsq(A, xi[inliers], rcond=None)
            cy, _, _, _ = np.linalg.lstsq(A, eta[inliers], rcond=None)
            rms = float(np.sqrt(np.mean((xi[inliers] - A @ cx)**2 + (eta[inliers] - A @ cy)**2)))
            if rms > 0.25:
                continue
            key = frozenset(inliers.tolist())
            if key in seen:
                continue
            seen.add(key)
            so = sub.iloc[inliers].sort_values("t_hr")
            tracklets.append({
                "n_det": int(len(so)),
                "n_epochs": int(ut_count),
                "filters": ",".join(sorted(so["filter"].unique())),
                "n_filters": int(so["filter"].nunique()),
                "span_hr": float(so["t_hr"].max() - so["t_hr"].min()),
                "v_ra_arcsec_hr": float(cx[1]),
                "v_dec_arcsec_hr": float(cy[1]),
                "speed_arcsec_hr": float(np.hypot(cx[1], cy[1])),
                "pa_deg": float(np.rad2deg(np.arctan2(cx[1], cy[1])) % 360.0),
                "rms_arcsec": rms,
                "med_snr": float(so["det_significance"].median()),
                "med_mag": float(so["kron_abmag"].median()),
                "med_fwhm": float(so["fwhm"].median()),
                "ra_start": float(so["ra_best"].iloc[0]),
                "dec_start": float(so["dec_best"].iloc[0]),
                "mjd_start": float(so["mjd"].iloc[0]),
                "mjd_end": float(so["mjd"].iloc[-1]),
                "detections": so[["obs_time", "mjd", "filter", "skycell_id", "ra_best", "dec_best",
                                  "x_centroid", "y_centroid", "kron_abmag", "det_significance",
                                  "fwhm", "ellipticity", "is_extended"]].to_dict(orient="records"),
            })

tracklets.sort(key=lambda d: (d["n_epochs"], d["n_det"], -d["rms_arcsec"]), reverse=True)
maximal = []
for tr in tracklets:
    pts = {(round(d["ra_best"], 6), round(d["dec_best"], 6), round(d["mjd"], 5)) for d in tr["detections"]}
    if any(len(pts & {(round(d["ra_best"], 6), round(d["dec_best"], 6), round(d["mjd"], 5)) for d in m["detections"]}) >= 0.5 * len(pts) for m in maximal):
        continue
    maximal.append(tr)

print(f"\nCompleted in {time.time()-t0:.1f}s! FOUND {len(maximal)} MAXIMAL LINEAR MOVING-OBJECT TRACKLETS (>=4 epochs, RMS<=0.25\")!", flush=True)
for k, tr in enumerate(maximal[:30]):
    print(f"  [M{k+1}] n_ep={tr['n_epochs']} (n_det={tr['n_det']}) bands={tr['filters']} span={tr['span_hr']:.2f}h "
          f"v=({tr['v_ra_arcsec_hr']:+.2f}, {tr['v_dec_arcsec_hr']:+.2f})\"/h (tot={tr['speed_arcsec_hr']:.2f}\"/h) "
          f"RMS={tr['rms_arcsec']:.3f}\" SNR={tr['med_snr']:.1f} mag={tr['med_mag']:.2f} fwhm={tr['med_fwhm']:.2f}\" "
          f"RA0={tr['ra_start']:.5f} Dec0={tr['dec_start']:.5f}", flush=True)

with open(OUT_DIR / "trackA_tracklets_v2.json", "w") as f:
    json.dump(maximal, f, indent=2)
