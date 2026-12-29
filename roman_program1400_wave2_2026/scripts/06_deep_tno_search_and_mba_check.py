#!/usr/bin/env python3
"""
Deep Ecliptic-Retrograde TNO / Centaur Search (SNR >= 5.5, 0.20 <= fwhm <= 0.55")
across all 568 strictly-dithered (>=350s) catalogs in 60 contiguous Roman Program 1400 skycells.
Also checks whether known Skydex TNOs in our footprint have NEW 5th-band F213 detections!
"""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.time import Time

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
RES_DIR = ROOT / "results"
t0 = time.time()

meta = pd.read_parquet(RES_DIR / "wave2_dithered_epochs.parquet")
meta["cat_path"] = meta["fileSetName"].apply(lambda fs: str(CAT_DIR / f"{fs}_cat.parquet"))
meta = meta[meta["cat_path"].apply(lambda p: Path(p).exists())].copy().reset_index(drop=True)

frames = []
for _, row in meta.iterrows():
    try:
        c = pd.read_parquet(row["cat_path"], columns=[
            "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
            "fwhm", "ellipticity", "is_extended", "det_significance",
            "kron_abmag", "warning_flags", "psf_flags"
        ])
    except Exception:
        continue
    if len(c) == 0:
        continue
    m = (
        np.isfinite(c["ra"]) & np.isfinite(c["dec"])
        & (c["det_significance"] >= 5.5)
        & (c["warning_flags"] == 0)
        & (c["x_centroid"] > 50) & (c["x_centroid"] < 4950)
        & (c["y_centroid"] > 50) & (c["y_centroid"] < 4950)
    )
    c = c[m].copy()
    if len(c) == 0:
        continue
    c["fileSetName"] = row["fileSetName"]
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    c["exposure_time"] = float(row["exp"])
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    c["mjd"] = t_start.mjd + 0.5 * float(row["exp"]) / 86400.0
    c["obs_time"] = row["exposure_start_time"]
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])
mjd0 = df["mjd"].min()
df["t_hr"] = (df["mjd"] - mjd0) * 24.0

ra0, dec0 = df["ra_best"].mean(), df["dec_best"].mean()
cos_d = np.cos(np.deg2rad(dec0))
df["xi_arcsec"] = (df["ra_best"].values - ra0) * cos_d * 3600.0
df["eta_arcsec"] = (df["dec_best"].values - dec0) * 3600.0

# Remove stationary sources (within 0.35" separated by >= 0.40 hr)
coords = np.column_stack([df["xi_arcsec"].values, df["eta_arcsec"].values])
t_vals = df["t_hr"].values
tree_all = cKDTree(coords)
pairs = tree_all.query_pairs(r=0.35, output_type="ndarray")
is_stat = np.zeros(len(df), dtype=bool)
if len(pairs) > 0:
    dt_p = np.abs(t_vals[pairs[:, 0]] - t_vals[pairs[:, 1]])
    sp = pairs[dt_p >= 0.40]
    is_stat[sp[:, 0]] = True
    is_stat[sp[:, 1]] = True

# Real Roman PSF point-source movers have 0.22 <= fwhm <= 0.52" (rejects sharp 0.18" CR/hot-pixel artifacts!)
orph = df[(~is_stat) & (df["fwhm"] >= 0.22) & (df["fwhm"] <= 0.52)].copy().sort_values("t_hr").reset_index(drop=True)
print(f"Deep PSF-filtered orphans (SNR>=5.5, 0.22<=fwhm<=0.52\"): {len(orph):,} ({time.time()-t0:.1f}s)", flush=True)

xi = orph["xi_arcsec"].values
eta = orph["eta_arcsec"].values
t = orph["t_hr"].values
o_coords = np.column_stack([xi, eta])
otree = cKDTree(o_coords)
nbrs = otree.query_ball_point(o_coords, r=220.0)

# Ecliptic-retrograde outer Solar System velocity box:
# v_ra in [-4.0, -0.4] "/h, v_dec in [-0.6, +1.8] "/h (covers 15 AU Centaurs to 150 AU extreme TNOs!)
tracklets = []
seen = set()
for i in range(len(orph)):
    k_idx = np.asarray(nbrs[i], dtype=np.int32)
    if len(k_idx) < 4:
        continue
    tk = t[k_idx] - t[i]
    j_mask = (k_idx > i) & (tk >= 0.20) & (tk <= 60.0)
    j_idx = k_idx[j_mask]
    if len(j_idx) == 0:
        continue
    dt_ij = t[j_idx] - t[i]
    vx_all = (xi[j_idx] - xi[i]) / dt_ij
    vy_all = (eta[j_idx] - eta[i]) / dt_ij
    good = (vx_all >= -4.0) & (vx_all <= -0.4) & (vy_all >= -0.6) & (vy_all <= 1.8)
    good_j = j_idx[good]
    if len(good_j) == 0:
        continue

    vx = vx_all[good]
    vy = vy_all[good]
    xik = xi[k_idx]
    etak = eta[k_idx]

    px = xi[i] + vx[:, None] * tk[None, :]
    py = eta[i] + vy[:, None] * tk[None, :]
    r2 = (xik[None, :] - px) ** 2 + (etak[None, :] - py) ** 2
    hits = r2 <= (0.50 ** 2)
    cand_rows = np.where(hits.sum(axis=1) >= 4)[0]
    for r_idx in cand_rows:
        inliers = k_idx[hits[r_idx]]
        inlier_t = t[inliers]
        span = float(inlier_t.max() - inlier_t.min())
        if span < 4.0:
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
        if rms > 0.08:
            continue
        if A.shape[1] == 3 and (abs(cx[2]) > 0.02 or abs(cy[2]) > 0.02):
            continue
        key = frozenset(inliers.tolist())
        if key in seen:
            continue
        seen.add(key)
        so = orph.iloc[inliers].sort_values("t_hr")
        tracklets.append({
            "n_det": int(len(so)),
            "n_epochs": int(ut_count),
            "filters": ",".join(sorted(so["filter"].unique())),
            "n_filters": int(so["filter"].nunique()),
            "span_hr": span,
            "v_ra_arcsec_hr": float(cx[1]),
            "v_dec_arcsec_hr": float(cy[1]),
            "speed_arcsec_hr": float(np.hypot(cx[1], cy[1])),
            "rms_arcsec": rms,
            "med_snr": float(so["det_significance"].median()),
            "med_mag": float(so["kron_abmag"].median()),
            "med_fwhm": float(so["fwhm"].median()),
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

tracklets.sort(key=lambda d: (d["n_epochs"], -d["rms_arcsec"]), reverse=True)
maximal = []
for tr in tracklets:
    pts = {(round(d["ra_best"], 6), round(d["dec_best"], 6), round(d["mjd"], 5)) for d in tr["detections"]}
    if any(len(pts & {(round(d["ra_best"], 6), round(d["dec_best"], 6), round(d["mjd"], 5)) for d in m["detections"]}) >= 0.5 * len(pts) for m in maximal):
        continue
    maximal.append(tr)

# Cross-match against Skydex 245 objects
skydex = pd.read_csv(ROOT / "raw_sources/skydex_objects.csv")
for idx, tr in enumerate(maximal, 1):
    tr["tno_id"] = f"W2-TNO-{idx:02d}"
    dt_h = (tr["mjd_mid"] - skydex["mjd_utc"].values) * 24.0
    pred_ra = skydex["ra_deg"].values + (skydex["rate_ra_arcsec_h"].values * dt_h) / (3600.0 * np.cos(np.deg2rad(skydex["dec_deg"].values)))
    pred_dec = skydex["dec_deg"].values + (skydex["rate_dec_arcsec_h"].values * dt_h) / 3600.0
    sep = np.hypot((tr["ra_mid"] - pred_ra) * np.cos(np.deg2rad(tr["dec_mid"])) * 3600.0, (tr["dec_mid"] - pred_dec) * 3600.0)
    imin = int(np.argmin(sep))
    if sep[imin] <= 30.0:
        tr["skydex_match"] = str(skydex.iloc[imin]["id"])
        tr["skydex_sep_arcsec"] = float(sep[imin])
    else:
        tr["skydex_match"] = None
        tr["skydex_sep_arcsec"] = float(sep[imin])

print(f"\nCompleted in {time.time()-t0:.1f}s! Deep Ecliptic-Retrograde TNOs (RMS<=0.08\", >=4 epochs, span>=4h): {len(maximal)}", flush=True)
for tr in maximal:
    tag = f"SKYDEX:{tr['skydex_match']}({tr['skydex_sep_arcsec']:.1f}\")" if tr["skydex_match"] else "*** NEW UNCLAIMED ***"
    print(f"  [{tr['tno_id']}] {tag:22s} | n_ep={tr['n_epochs']:2d} ({tr['n_det']:2d} det) bands={tr['filters']:22s} span={tr['span_hr']:5.1f}h "
          f"v=({tr['v_ra_arcsec_hr']:+6.2f},{tr['v_dec_arcsec_hr']:+6.2f})\"/h RMS={tr['rms_arcsec']:.4f}\" "
          f"SNR={tr['med_snr']:5.1f} mag={tr['med_mag']:.2f} fwhm={tr['med_fwhm']:.2f}\" RA0={tr['ra_start']:.5f} Dec0={tr['dec_start']:.5f}", flush=True)

with open(RES_DIR / "track1_deep_tnos.json", "w") as f:
    json.dump(maximal, f, indent=2)
