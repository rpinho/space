#!/usr/bin/env python3
"""Check FWHM/ellipticity distributions for stars vs orphans, fix Track A, and inspect Track B candidates."""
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

frames = []
for _, row in meta.iterrows():
    c = pd.read_parquet(row["Local Path"])
    if len(c) == 0:
        continue
    keep = [col for col in [
        "label", "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
        "fwhm", "ellipticity", "sharpness", "roundness1", "is_extended",
        "det_significance", "psf_flux", "psf_flux_err", "aper04_flux", "aper04_flux_err",
        "kron_abmag", "kron_abmag_err", "warning_flags", "image_flags", "psf_flags", "psf_gof",
        "segment_area", "bbox_xmin", "bbox_xmax", "bbox_ymin", "bbox_ymax"
    ] if col in c.columns]
    c = c[keep].copy()
    c["fileSetName"] = row["fileSetName"]
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    c["mjd"] = t_start.mjd + 0.5 * float(row["exposure_time"]) / 86400.0
    c["obs_time"] = row["exposure_start_time"]
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
df = df[np.isfinite(df["ra"]) & np.isfinite(df["dec"]) & (df["det_significance"] >= 6.0)].copy()
use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])

print("=== FWHM quantiles by is_extended ===")
for ext, g in df.groupby("is_extended", dropna=False):
    print(f"is_extended={ext} (n={len(g):,}): fwhm quantiles =",
          g["fwhm"].quantile([0.01, 0.1, 0.5, 0.9, 0.99]).round(4).to_dict(),
          "ellip med =", round(g["ellipticity"].median(), 4))

print("\n=== Coordinate bounds (x_centroid, y_centroid) ===")
print("x:", df["x_centroid"].min(), "->", df["x_centroid"].max())
print("y:", df["y_centroid"].min(), "->", df["y_centroid"].max())

# Inspect Track B top 5 unique objects
with open(OUT_DIR / "trackB_variables.json") as f:
    vars_list = json.load(f)

seen_pos = []
print("\n=== Detailed Multi-Epoch Light Curves of Top Track B Candidates ===")
for v in vars_list:
    ra_v, dec_v = v["ra"], v["dec"]
    if any(np.hypot((ra_v - r)*np.cos(np.deg2rad(dec_v)), dec_v - d)*3600 < 1.0 for r, d in seen_pos):
        continue
    seen_pos.append((ra_v, dec_v))
    if len(seen_pos) > 8:
        break
    sep = np.hypot((df["ra_best"] - ra_v)*np.cos(np.deg2rad(dec_v)), df["dec_best"] - dec_v) * 3600.0
    m = df[sep < 0.5].sort_values(["filter", "mjd"])
    print(f"\n--- Candidate #{len(seen_pos)}: RA={ra_v:.6f}, Dec={dec_v:.6f} ({len(m)} total epochs) ---")
    cols = ["filter", "skycell_id", "obs_time", "x_centroid", "y_centroid", "kron_abmag", "psf_flux", "aper04_flux", "det_significance", "fwhm", "ellipticity", "is_extended", "warning_flags", "image_flags", "psf_flags"]
    print(m[cols].to_string(index=False))

# =====================================================================
# FIXED TRACK A: Proper FWHM range (in arcsec!) + allow trailed movers
# =====================================================================
ra0 = df["ra_best"].mean()
dec0 = df["dec_best"].mean()
cos_dec0 = np.cos(np.deg2rad(dec0))
df["xi_arcsec"] = (df["ra_best"] - ra0) * cos_dec0 * 3600.0
df["eta_arcsec"] = (df["dec_best"] - dec0) * 3600.0
df["t_hr"] = (df["mjd"] - df["mjd"].min()) * 24.0

coords = np.column_stack([df["xi_arcsec"].values, df["eta_arcsec"].values])
tree = cKDTree(coords)
neighbors = tree.query_ball_point(coords, r=0.35)
t_hr_arr = df["t_hr"].values
is_stat = np.array([
    (len(nbrs) > 1 and (t_hr_arr[nbrs].max() - t_hr_arr[nbrs].min()) >= 0.5)
    for nbrs in neighbors
])

# Clean orphans: away from skycell border (> 30 px from 0..5000), SNR >= 10, warning_flags == 0, fwhm in [0.05, 1.5] arcsec
orph = df[
    (~is_stat)
    & (df["det_significance"] >= 10.0)
    & (df["warning_flags"] == 0)
    & (df["fwhm"] >= 0.05) & (df["fwhm"] <= 1.5)
    & (df["x_centroid"] > 30) & (df["x_centroid"] < 4970)
    & (df["y_centroid"] > 30) & (df["y_centroid"] < 4970)
].copy().reset_index(drop=True)

# Deduplicate simultaneous skycell-overlap detections (within 0.35" and 0.02 hr)
if len(orph) > 0:
    ocoords = np.column_stack([orph["xi_arcsec"].values, orph["eta_arcsec"].values])
    otree = cKDTree(ocoords)
    keep = np.ones(len(orph), dtype=bool)
    for i in range(len(orph)):
        if not keep[i]:
            continue
        for j in otree.query_ball_point(ocoords[i], r=0.35):
            if j > i and abs(orph["t_hr"].iloc[j] - orph["t_hr"].iloc[i]) < 0.02:
                if orph["det_significance"].iloc[j] > orph["det_significance"].iloc[i]:
                    keep[i] = False
                    break
                else:
                    keep[j] = False
    orph = orph[keep].copy().reset_index(drop=True)

print(f"\n=== FIXED TRACK A: Clean interior orphans (SNR>=10, FWHM 0.05-1.5\"): {len(orph):,} ===", flush=True)
orph.to_parquet(OUT_DIR / "clean_orphans_v2.parquet", index=False)

# Search for linear tracklets (>= 4 epochs, RMS <= 0.25", speed 0.1 to 150 "/hr)
xi = orph["xi_arcsec"].values
eta = orph["eta_arcsec"].values
t = orph["t_hr"].values
order = np.argsort(t)
xi_s, eta_s, t_s = xi[order], eta[order], t[order]
n_orph = len(orph)

tracklets = []
seen = set()
for i in range(n_orph):
    dt = t_s[i+1:] - t_s[i]
    valid = np.where((dt >= 0.15) & (dt <= 36.0))[0] + (i + 1)
    if len(valid) == 0:
        continue
    dxi = xi_s[valid] - xi_s[i]
    deta = eta_s[valid] - eta_s[i]
    dist = np.hypot(dxi, deta)
    spd = dist / (t_s[valid] - t_s[i])
    good = valid[(spd >= 0.10) & (spd <= 150.0) & (dist >= 0.5)]
    for j in good:
        dt_ij = t_s[j] - t_s[i]
        vx = (xi_s[j] - xi_s[i]) / dt_ij
        vy = (eta_s[j] - eta_s[i]) / dt_ij
        pred_x = xi_s[i] + vx * (t_s - t_s[i])
        pred_y = eta_s[i] + vy * (t_s - t_s[i])
        resid = np.hypot(xi_s - pred_x, eta_s - pred_y)
        inliers = np.where(resid <= 0.35)[0]
        if len(inliers) < 4:
            continue
        inlier_t = t_s[inliers]
        if (inlier_t.max() - inlier_t.min()) < 0.3:
            continue
        A = np.column_stack([np.ones(len(inliers)), inlier_t - inlier_t.mean()])
        cx, _, _, _ = np.linalg.lstsq(A, xi_s[inliers], rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A, eta_s[inliers], rcond=None)
        rms = float(np.sqrt(np.mean((xi_s[inliers] - A @ cx)**2 + (eta_s[inliers] - A @ cy)**2)))
        if rms > 0.25:
            continue
        key = frozenset(order[inliers].tolist())
        if key in seen:
            continue
        seen.add(key)
        sub_o = orph.iloc[order[inliers]].sort_values("t_hr")
        ut = []
        for tv in sub_o["t_hr"].values:
            if not ut or abs(tv - ut[-1]) > 0.05:
                ut.append(tv)
        if len(ut) < 4:
            continue
        tracklets.append({
            "n_det": int(len(sub_o)),
            "n_epochs": int(len(ut)),
            "filters": ",".join(sorted(sub_o["filter"].unique())),
            "n_filters": int(sub_o["filter"].nunique()),
            "span_hr": float(sub_o["t_hr"].max() - sub_o["t_hr"].min()),
            "v_ra_arcsec_hr": float(cx[1]),
            "v_dec_arcsec_hr": float(cy[1]),
            "speed_arcsec_hr": float(np.hypot(cx[1], cy[1])),
            "pa_deg": float(np.rad2deg(np.arctan2(cx[1], cy[1])) % 360.0),
            "rms_arcsec": rms,
            "med_snr": float(sub_o["det_significance"].median()),
            "med_mag": float(sub_o["kron_abmag"].median()),
            "med_fwhm": float(sub_o["fwhm"].median()),
            "ra_start": float(sub_o["ra_best"].iloc[0]),
            "dec_start": float(sub_o["dec_best"].iloc[0]),
            "mjd_start": float(sub_o["mjd"].iloc[0]),
            "mjd_end": float(sub_o["mjd"].iloc[-1]),
            "indices": sorted(order[inliers].tolist()),
        })

tracklets.sort(key=lambda d: (d["n_epochs"], d["n_det"], -d["rms_arcsec"]), reverse=True)
maximal = []
for tr in tracklets:
    s = set(tr["indices"])
    if any(len(s & set(m["indices"])) >= 0.6 * len(s) for m in maximal):
        continue
    maximal.append(tr)

print(f"\n*** FIXED TRACK A: FOUND {len(maximal)} MAXIMAL LINEAR MOVING-OBJECT TRACKLETS! ***", flush=True)
for k, tr in enumerate(maximal[:30]):
    print(f"  [M{k+1}] n_ep={tr['n_epochs']} (n_det={tr['n_det']}) bands={tr['filters']} span={tr['span_hr']:.2f}h "
          f"v=({tr['v_ra_arcsec_hr']:+.2f}, {tr['v_dec_arcsec_hr']:+.2f})\"/h (tot={tr['speed_arcsec_hr']:.2f}\"/h) "
          f"RMS={tr['rms_arcsec']:.3f}\" SNR={tr['med_snr']:.1f} mag={tr['med_mag']:.2f} fwhm={tr['med_fwhm']:.2f}\" "
          f"RA0={tr['ra_start']:.5f} Dec0={tr['dec_start']:.5f}", flush=True)

with open(OUT_DIR / "trackA_tracklets_v2.json", "w") as f:
    json.dump(maximal, f, indent=2)
