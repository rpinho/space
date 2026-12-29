#!/usr/bin/env python3
"""
1. Extract the FULL multi-day, 5-band arc of moving object M1 (+ any other true non-star-halo movers).
2. Query JPL Small-Body Identification API (sb_ident) AND IMCCE SkyBoT at M1's exact epoch & coordinates.
3. Also check Candidate #2 (flaring/variable source) in SIMBAD/Gaia/Legacy/TNS.
"""
import json
import requests
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
OUT_DIR = ROOT / "results"

# Load ALL 146 catalogs again (fast, ~1.5s) to search along M1's exact linear trajectory across ALL filters & epochs!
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
        "kron_abmag", "kron_abmag_err", "warning_flags", "image_flags", "psf_flags", "psf_gof"
    ] if col in c.columns]
    c = c[keep].copy()
    c["fileSetName"] = row["fileSetName"]
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    c["mjd"] = t_start.mjd + 0.5 * float(row["exposure_time"]) / 86400.0
    c["obs_time"] = row["exposure_start_time"]
    c["exptime"] = float(row["exposure_time"])
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])

# Load M1 from trackA_tracklets_v2.json
with open(OUT_DIR / "trackA_tracklets_v2.json") as f:
    tracks = json.load(f)

m1 = tracks[0]
print("=== M1 initial tracklet ===", flush=True)
for d in m1["detections"]:
    print(f"  {d['obs_time']} {d['filter']} {d['skycell_id']} RA={d['ra_best']:.6f} Dec={d['dec_best']:.6f} mag={d['kron_abmag']:.2f} SNR={d['det_significance']:.1f} fwhm={d['fwhm']:.3f}")

# Fit linear motion to M1 initial detections and search ALL 146 catalogs within 3.0" of predicted trajectory!
d0 = m1["detections"][0]
ra_ref, dec_ref, mjd_ref = d0["ra_best"], d0["dec_best"], d0["mjd"]
cos_d = np.cos(np.deg2rad(dec_ref))
v_ra = m1["v_ra_arcsec_hr"]   # arcsec/hr (already *cos(dec))
v_dec = m1["v_dec_arcsec_hr"] # arcsec/hr

dt_hr = (df["mjd"] - mjd_ref) * 24.0
pred_ra = ra_ref + (v_ra * dt_hr) / (3600.0 * cos_d)
pred_dec = dec_ref + (v_dec * dt_hr) / 3600.0

sep_arcsec = np.hypot((df["ra_best"] - pred_ra) * cos_d, df["dec_best"] - pred_dec) * 3600.0
hits = df[sep_arcsec < 5.0].copy()
hits["sep_init_arcsec"] = sep_arcsec[sep_arcsec < 5.0]
hits = hits.sort_values("mjd")

# Iterative quadratic / linear refit on all hits within 1.5" of initial line
core = hits[hits["sep_init_arcsec"] < 2.0].copy()
t_h = (core["mjd"].values - mjd_ref) * 24.0
xi_h = (core["ra_best"].values - ra_ref) * cos_d * 3600.0
eta_h = (core["dec_best"].values - dec_ref) * 3600.0

# Fit linear and quadratic
A1 = np.column_stack([np.ones_like(t_h), t_h])
cx1, _, _, _ = np.linalg.lstsq(A1, xi_h, rcond=None)
cy1, _, _, _ = np.linalg.lstsq(A1, eta_h, rcond=None)
rms1 = float(np.sqrt(np.mean((xi_h - A1 @ cx1)**2 + (eta_h - A1 @ cy1)**2)))

A2 = np.column_stack([np.ones_like(t_h), t_h, 0.5 * t_h**2])
cx2, _, _, _ = np.linalg.lstsq(A2, xi_h, rcond=None)
cy2, _, _, _ = np.linalg.lstsq(A2, eta_h, rcond=None)
rms2 = float(np.sqrt(np.mean((xi_h - A2 @ cx2)**2 + (eta_h - A2 @ cy2)**2)))

# Re-search all catalogs within 1.0" of quadratic fit!
pred_xi2 = cx2[0] + cx2[1]*dt_hr + 0.5*cx2[2]*dt_hr**2
pred_eta2 = cy2[0] + cy2[1]*dt_hr + 0.5*cy2[2]*dt_hr**2
pred_ra2 = ra_ref + pred_xi2 / (3600.0 * cos_d)
pred_dec2 = dec_ref + pred_eta2 / 3600.0
sep2 = np.hypot((df["ra_best"] - pred_ra2) * cos_d, df["dec_best"] - pred_dec2) * 3600.0

m1_full = df[sep2 < 0.8].copy()
m1_full["resid_quad_arcsec"] = sep2[sep2 < 0.8]
m1_full = m1_full.sort_values("mjd")

print(f"\n=== FULL MULTI-DAY RECOVERY OF M1: {len(m1_full)} detections across {m1_full['filter'].nunique()} filters! ===", flush=True)
print(f"Linear fit:    v_ra={cx1[1]:+.4f}\"/h, v_dec={cy1[1]:+.4f}\"/h, RMS={rms1:.4f}\"", flush=True)
print(f"Quadratic fit: v_ra={cx2[1]:+.4f}\"/h, a_ra={cx2[2]:+.5f}\"/h^2; v_dec={cy2[1]:+.4f}\"/h, a_dec={cy2[2]:+.5f}\"/h^2, RMS={rms2:.4f}\"", flush=True)
print(f"Time span: {m1_full['mjd'].min():.5f} -> {m1_full['mjd'].max():.5f} ({(m1_full['mjd'].max()-m1_full['mjd'].min())*24:.2f} hr = {m1_full['mjd'].max()-m1_full['mjd'].min():.3f} days)", flush=True)

cols = ["obs_time", "mjd", "filter", "skycell_id", "ra_best", "dec_best", "x_centroid", "y_centroid",
        "kron_abmag", "det_significance", "fwhm", "ellipticity", "is_extended", "resid_quad_arcsec", "fileSetName"]
print(m1_full[cols].to_string(index=False), flush=True)
m1_full.to_parquet(OUT_DIR / "M1_full_arc.parquet", index=False)

# =====================================================================
# CHECK EXTERNAL CATALOGS FOR M1: IMCCE SkyBoT & JPL Small-Body Ident!
# =====================================================================
mid_row = m1_full.iloc[len(m1_full)//2]
ra_mid, dec_mid, mjd_mid = float(mid_row["ra_best"]), float(mid_row["dec_best"]), float(mid_row["mjd"])
jd_mid = mjd_mid + 2400000.5
iso_mid = Time(mjd_mid, format="mjd", scale="utc").isot

print(f"\n=== Querying IMCCE SkyBoT at RA={ra_mid:.6f}, Dec={dec_mid:.6f}, JD={jd_mid:.5f} ({iso_mid}) ===", flush=True)
try:
    skybot_url = (
        f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"
        f"-ep={jd_mid:.6f}&-ra={ra_mid:.6f}&-dec={dec_mid:.6f}&-rd=0.1&-mime=text&-output=all&-loc=500&-tscale=UTC"
    )
    r = requests.get(skybot_url, timeout=30)
    print("SkyBoT HTTP", r.status_code)
    print(r.text[:2000], flush=True)
except Exception as e:
    print("SkyBoT error:", e, flush=True)

print(f"\n=== Querying JPL Small-Body Identification API (sb_ident) ===", flush=True)
try:
    # JPL sb_ident expects obs-time in YYYY-MM-DD_HH:MM:SS or JD, location=500 (geocentric) or 500@399
    # Wait: Roman is at Sun-Earth L2! Parallax between Earth center (500) and L2 (0.01 AU) for a 30 AU TNO is ~68" (~1.1 arcmin)!
    # For a 3 AU MBA it is ~11 arcmin! So search a generous 0.5 deg (30 arcmin) radius!
    jpl_url = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
    params = {
        "mpc-code": "500",
        "obs-time": f"{jd_mid:.5f}",
        "fov-ra-center": f"{ra_mid:.5f}",
        "fov-dec-center": f"{dec_mid:.5f}",
        "fov-ra-hwidth": "0.5",
        "fov-dec-hwidth": "0.5",
        "mag-required": "false",
    }
    r2 = requests.get(jpl_url, params=params, timeout=30)
    print("JPL sb_ident HTTP", r2.status_code)
    if r2.status_code == 200:
        jd_res = r2.json()
        print("JPL count:", jd_res.get("n_second_pass"), "fields:", jd_res.get("fields_second"))
        for row_sb in (jd_res.get("data_second_pass") or [])[:25]:
            print(" ", row_sb)
    else:
        print(r2.text[:800])
except Exception as e:
    print("JPL sb_ident error:", e, flush=True)
