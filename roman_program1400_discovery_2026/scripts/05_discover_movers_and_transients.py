#!/usr/bin/env python3
"""
Dual-track discovery engine on NASA Roman WFI Program 1400 multi-epoch catalogs:
  - Track A: Moving Solar System Objects (TNOs, Centaurs, Trojans, Main-Belt Asteroids, NEOs)
  - Track B: Fast IR Transients & Extreme Multi-Epoch Variables
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.time import Time

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
OUT_DIR = ROOT / "results"

df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")

cat_files = sorted(CAT_DIR.rglob("*_cat.parquet"))
df_dl = pd.DataFrame({
    "fileSetName": [p.name.replace("_cat.parquet", "") for p in cat_files],
    "Local Path": [str(p) for p in cat_files],
})
meta = df_sky.merge(df_dl, on="fileSetName", how="inner")
print(f"Loaded {len(meta)} epoch-catalog files across {meta['skycell_id'].nunique()} skycells", flush=True)

# Read all catalogs
frames = []
for idx, row in meta.iterrows():
    p = Path(row["Local Path"])
    if not p.exists():
        continue
    c = pd.read_parquet(p)
    if len(c) == 0:
        continue
    # Keep essential columns
    keep = [col for col in [
        "label", "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
        "fwhm", "ellipticity", "sharpness", "roundness1", "is_extended",
        "det_significance", "psf_flux", "psf_flux_err", "aper04_flux", "aper04_flux_err",
        "kron_abmag", "kron_abmag_err", "warning_flags", "image_flags", "psf_flags", "psf_gof"
    ] if col in c.columns]
    c = c[keep].copy()
    c["fileSetName"] = row["fileSetName"]
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    t_mid_mjd = t_start.mjd + 0.5 * float(row["exposure_time"]) / 86400.0
    c["mjd"] = t_mid_mjd
    c["obs_time"] = row["exposure_start_time"]
    c["exptime"] = float(row["exposure_time"])
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
print(f"Total raw detections: {len(df):,}", flush=True)
print("Filter counts:", df["filter"].value_counts().to_dict(), flush=True)
print("warning_flags top 5:", df["warning_flags"].value_counts().head(5).to_dict(), flush=True)
print("is_extended counts:", df["is_extended"].value_counts(dropna=False).to_dict(), flush=True)

# Filter to clean, finite detections
df = df[np.isfinite(df["ra"]) & np.isfinite(df["dec"]) & (df["det_significance"] >= 6.0)].copy()
df["epoch_id"] = df["fileSetName"]
# Use PSF coords where available and finite, else centroid
use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])

# Convert to tangent-plane arcsec around field center
ra0 = df["ra_best"].mean()
dec0 = df["dec_best"].mean()
cos_dec0 = np.cos(np.deg2rad(dec0))
df["xi_arcsec"] = (df["ra_best"] - ra0) * cos_dec0 * 3600.0
df["eta_arcsec"] = (df["dec_best"] - dec0) * 3600.0
df["t_hr"] = (df["mjd"] - df["mjd"].min()) * 24.0
mjd0 = df["mjd"].min()

print(f"Clean detections (SNR>=6): {len(df):,}, time span: {df['t_hr'].max():.2f} hr ({df['t_hr'].max()/24:.2f} d)", flush=True)

# =====================================================================
# STEP 1: IDENTIFY STATIONARY SOURCES VS NON-STATIONARY ORPHANS
# =====================================================================
coords = np.column_stack([df["xi_arcsec"].values, df["eta_arcsec"].values])
tree = cKDTree(coords)
# Find neighbors within 0.35 arcsec
neighbors = tree.query_ball_point(coords, r=0.35)

t_hr_arr = df["t_hr"].values
is_stationary = np.zeros(len(df), dtype=bool)
n_epochs_matched = np.zeros(len(df), dtype=int)
dt_matched_hr = np.zeros(len(df), dtype=float)

for i, nbrs in enumerate(neighbors):
    if len(nbrs) > 1:
        ts = t_hr_arr[nbrs]
        span = ts.max() - ts.min()
        n_epochs_matched[i] = len(nbrs)
        dt_matched_hr[i] = span
        # If matched across >= 2 detections separated by >= 0.5 hr, it's stationary
        if span >= 0.5:
            is_stationary[i] = True

df["is_stationary"] = is_stationary
df["n_matched"] = n_epochs_matched
df["dt_matched_hr"] = dt_matched_hr

print(f"Stationary detections: {is_stationary.sum():,} ({100*is_stationary.mean():.1f}%)", flush=True)
print(f"Non-stationary (orphan) detections: {(~is_stationary).sum():,}", flush=True)

# =====================================================================
# STEP 2: TRACK A — MOVING OBJECT (TRACKLET) SEARCH
# =====================================================================
# Strict point-source orphan pool: high SNR, compact/PSF-like, away from extreme edges
orph = df[
    (~df["is_stationary"])
    & (df["det_significance"] >= 10.0)
    & (~df["is_extended"].fillna(True))
    & (df["fwhm"] > 0.5) & (df["fwhm"] < 5.0)
    & (df["ellipticity"] < 0.45)
].copy().reset_index(drop=True)

# Deduplicate simultaneous skycell-overlap detections (same obs_time, within 0.35")
if len(orph) > 0:
    ocoords = np.column_stack([orph["xi_arcsec"].values, orph["eta_arcsec"].values])
    otree = cKDTree(ocoords)
    keep_mask = np.ones(len(orph), dtype=bool)
    for i in range(len(orph)):
        if not keep_mask[i]:
            continue
        nbrs = otree.query_ball_point(ocoords[i], r=0.35)
        for j in nbrs:
            if j > i and abs(orph["t_hr"].iloc[j] - orph["t_hr"].iloc[i]) < 0.02:
                # Keep higher SNR
                if orph["det_significance"].iloc[j] > orph["det_significance"].iloc[i]:
                    keep_mask[i] = False
                    break
                else:
                    keep_mask[j] = False
    orph = orph[keep_mask].copy().reset_index(drop=True)

print(f"\n=== TRACK A: Clean point-source orphans (SNR>=10, compact): {len(orph):,} ===", flush=True)
orph.to_parquet(OUT_DIR / "clean_orphans.parquet", index=False)

# Search for linear constant-velocity tracklets!
# Speed range: 0.1 arcsec/hr (distant TNO/KBO) to 120 arcsec/hr (fast MBA/NEO)
# Pairwise hypothesis generation on pairs separated by 0.2 hr <= dt <= 24 hr
xi = orph["xi_arcsec"].values
eta = orph["eta_arcsec"].values
t = orph["t_hr"].values
n_orph = len(orph)

tracklets = []
seen_sets = set()

if n_orph >= 3:
    # Sort by time
    order = np.argsort(t)
    xi_s, eta_s, t_s = xi[order], eta[order], t[order]
    idx_orig = order

    # For each pair (i, j) with 0.15 hr <= dt <= 30 hr and speed in [0.1, 120] "/hr
    for i in range(n_orph):
        dt = t_s[i+1:] - t_s[i]
        valid_dt = np.where((dt >= 0.15) & (dt <= 30.0))[0] + (i + 1)
        if len(valid_dt) == 0:
            continue
        dxi = xi_s[valid_dt] - xi_s[i]
        deta = eta_s[valid_dt] - eta_s[i]
        dist = np.hypot(dxi, deta)
        spd = dist / (t_s[valid_dt] - t_s[i])
        good_pairs = valid_dt[(spd >= 0.10) & (spd <= 120.0) & (dist >= 0.5)]

        for j in good_pairs:
            dt_ij = t_s[j] - t_s[i]
            vx = (xi_s[j] - xi_s[i]) / dt_ij
            vy = (eta_s[j] - eta_s[i]) / dt_ij
            # Predict all orphan positions along this line
            pred_x = xi_s[i] + vx * (t_s - t_s[i])
            pred_y = eta_s[i] + vy * (t_s - t_s[i])
            resid = np.hypot(xi_s - pred_x, eta_s - pred_y)
            inliers = np.where(resid <= 0.35)[0]
            if len(inliers) < 4:
                continue
            # Require at least 4 distinct times (> 0.05 hr apart)
            inlier_t = t_s[inliers]
            if (inlier_t.max() - inlier_t.min()) < 0.3:
                continue
            # Refit linear least squares
            A = np.column_stack([np.ones(len(inliers)), inlier_t - inlier_t.mean()])
            cx, _, _, _ = np.linalg.lstsq(A, xi_s[inliers], rcond=None)
            cy, _, _, _ = np.linalg.lstsq(A, eta_s[inliers], rcond=None)
            fit_x = A @ cx
            fit_y = A @ cy
            rms = float(np.sqrt(np.mean((xi_s[inliers] - fit_x)**2 + (eta_s[inliers] - fit_y)**2)))
            if rms > 0.25:
                continue
            key = frozenset(idx_orig[inliers].tolist())
            if key in seen_sets:
                continue
            seen_sets.add(key)
            sub_o = orph.iloc[idx_orig[inliers]].sort_values("t_hr")
            # Count distinct time epochs (> 3 min apart)
            ut = []
            for tv in sub_o["t_hr"].values:
                if not ut or abs(tv - ut[-1]) > 0.05:
                    ut.append(tv)
            if len(ut) < 4:
                continue
            speed_tot = float(np.hypot(cx[1], cy[1]))
            tracklets.append({
                "n_det": int(len(sub_o)),
                "n_epochs": int(len(ut)),
                "filters": ",".join(sorted(sub_o["filter"].unique())),
                "n_filters": int(sub_o["filter"].nunique()),
                "span_hr": float(sub_o["t_hr"].max() - sub_o["t_hr"].min()),
                "v_ra_arcsec_hr": float(cx[1]),
                "v_dec_arcsec_hr": float(cy[1]),
                "speed_arcsec_hr": speed_tot,
                "pa_deg": float(np.rad2deg(np.arctan2(cx[1], cy[1])) % 360.0),
                "rms_arcsec": rms,
                "med_snr": float(sub_o["det_significance"].median()),
                "med_mag": float(sub_o["kron_abmag"].median()),
                "ra_start": float(sub_o["ra_best"].iloc[0]),
                "dec_start": float(sub_o["dec_best"].iloc[0]),
                "mjd_start": float(sub_o["mjd"].iloc[0]),
                "mjd_end": float(sub_o["mjd"].iloc[-1]),
                "indices": sorted(idx_orig[inliers].tolist()),
            })

# Prune subsets (keep maximal tracklets)
tracklets.sort(key=lambda d: (d["n_epochs"], d["n_det"], -d["rms_arcsec"]), reverse=True)
maximal = []
for tr in tracklets:
    s = set(tr["indices"])
    if any(len(s & set(m["indices"])) >= 0.6 * len(s) for m in maximal):
        continue
    maximal.append(tr)

print(f"\n*** FOUND {len(maximal)} MAXIMAL LINEAR MOVING-OBJECT TRACKLETS (>=4 epochs, RMS<=0.25\")! ***", flush=True)
for k, tr in enumerate(maximal[:25]):
    print(f"  [{k+1}] n_ep={tr['n_epochs']} (n_det={tr['n_det']}) bands={tr['filters']} span={tr['span_hr']:.2f}h "
          f"v=({tr['v_ra_arcsec_hr']:+.2f}, {tr['v_dec_arcsec_hr']:+.2f})\"/h (tot={tr['speed_arcsec_hr']:.2f}\"/h) "
          f"RMS={tr['rms_arcsec']:.3f}\" SNR={tr['med_snr']:.1f} mag={tr['med_mag']:.2f} "
          f"RA0={tr['ra_start']:.5f} Dec0={tr['dec_start']:.5f}", flush=True)

with open(OUT_DIR / "trackA_tracklets.json", "w") as f:
    json.dump(maximal, f, indent=2)

# =====================================================================
# STEP 3: TRACK B — FAST IR TRANSIENTS & EXTREME SAME-FILTER VARIABLES
# =====================================================================
print("\n=== TRACK B: Same-filter extreme variability / transient search ===", flush=True)
stat = df[
    df["is_stationary"]
    & (df["det_significance"] >= 10.0)
    & (~df["is_extended"].fillna(True))
    & np.isfinite(df["psf_flux"]) & (df["psf_flux"] > 0)
    & np.isfinite(df["psf_flux_err"]) & (df["psf_flux_err"] > 0)
    & (df["warning_flags"] == 0)
].copy().reset_index(drop=True)

# Cluster stationary point sources into unique objects (0.25" radius)
var_candidates = []
if len(stat) > 0:
    scoords = np.column_stack([stat["xi_arcsec"].values, stat["eta_arcsec"].values])
    stree = cKDTree(scoords)
    visited = np.zeros(len(stat), dtype=bool)
    for i in range(len(stat)):
        if visited[i]:
            continue
        nbrs = stree.query_ball_point(scoords[i], r=0.25)
        visited[nbrs] = True
        if len(nbrs) < 3:
            continue
        grp = stat.iloc[nbrs]
        # Check same-filter variability
        for filt, fg in grp.groupby("filter"):
            if len(fg) < 2:
                continue
            dt_f = fg["t_hr"].max() - fg["t_hr"].min()
            if dt_f < 0.2:
                continue
            fmax = fg["psf_flux"].max()
            fmin = fg["psf_flux"].min()
            if fmin <= 0:
                continue
            dmag = 2.5 * np.log10(fmax / fmin)
            if dmag < 0.75:
                continue
            imax = fg["psf_flux"].idxmax()
            imin = fg["psf_flux"].idxmin()
            err = np.hypot(fg.loc[imax, "psf_flux_err"], fg.loc[imin, "psf_flux_err"])
            sig = (fmax - fmin) / err if err > 0 else 0.0
            if sig >= 10.0:
                var_candidates.append({
                    "ra": float(fg["ra_best"].mean()),
                    "dec": float(fg["dec_best"].mean()),
                    "filter": filt,
                    "n_ep": int(len(fg)),
                    "span_hr": float(dt_f),
                    "dmag": float(dmag),
                    "sigma_var": float(sig),
                    "mag_bright": float(fg.loc[imax, "kron_abmag"]),
                    "mag_faint": float(fg.loc[imin, "kron_abmag"]),
                    "snr_max": float(fg.loc[imax, "det_significance"]),
                    "fwhm_med": float(fg["fwhm"].median()),
                })

var_candidates.sort(key=lambda d: (d["dmag"], d["sigma_var"]), reverse=True)
print(f"Found {len(var_candidates)} extreme same-filter variable point sources (dmag>=0.75, sigma>=10)", flush=True)
for k, v in enumerate(var_candidates[:15]):
    print(f"  [V{k+1}] {v['filter']} dmag={v['dmag']:.2f} ({v['sigma_var']:.1f}sig) n={v['n_ep']} span={v['span_hr']:.1f}h "
          f"mag={v['mag_bright']:.2f}->{v['mag_faint']:.2f} RA={v['ra']:.5f} Dec={v['dec']:.5f}", flush=True)

with open(OUT_DIR / "trackB_variables.json", "w") as f:
    json.dump(var_candidates, f, indent=2)
