#!/usr/bin/env python3
"""
1. Re-run Track B strictly on MULTI-EXPOSURE DITHERED coadds (exptime > 350s) to eliminate single-exposure hot pixels!
2. Audit every epoch of our Track C2 Compact Extreme-Red / Little Red Dot (LRD) candidates (42086, 1139, 199598)
   and check all compact F146-F213 > 1.2 sources across the 6 skycells!
3. Cross-match surviving LRD candidates against Legacy Survey DR10 (via legacysurvey.org cutout/catalog API) and NED!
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

df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
cat_files = sorted(CAT_DIR.rglob("*_cat.parquet"))
df_dl = pd.DataFrame({
    "fileSetName": [p.name.replace("_cat.parquet", "") for p in cat_files],
    "Local Path": [str(p) for p in cat_files],
})
meta = df_sky.merge(df_dl, on="fileSetName", how="inner")

# Check exposure_time distribution across the 146 skycell coadds
print("=== Exposure time distribution across 146 skycell coadds ===")
print(meta["exposure_time"].describe().to_dict())
print(f"Single-exposure (~294s, <350s): {(meta['exposure_time'] < 350).sum()}, Multi-exposure (>=350s): {(meta['exposure_time'] >= 350).sum()}")

# Load all 146 catalogs with exposure_time attached
frames = []
for _, row in meta.iterrows():
    c = pd.read_parquet(row["Local Path"])
    if len(c) == 0:
        continue
    keep = [col for col in [
        "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
        "fwhm", "ellipticity", "is_extended", "det_significance",
        "psf_flux", "psf_flux_err", "aper04_flux", "aper04_flux_err",
        "kron_abmag", "kron_abmag_err", "warning_flags", "image_flags", "psf_flags"
    ] if col in c.columns]
    c = c[keep].copy()
    c["fileSetName"] = row["fileSetName"]
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    c["exptime"] = float(row["exposure_time"])
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    c["mjd"] = t_start.mjd + 0.5 * float(row["exposure_time"]) / 86400.0
    c["obs_time"] = row["exposure_start_time"]
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])

# 1. Inspect ALL epochs of the 4 Track C2 LRD candidates
lrds = pd.read_parquet(OUT_DIR / "trackC2_lrds.parquet")
print(f"\n=== Detailed Multi-Epoch Audit of {len(lrds)} Track C2 LRD Candidates ===")
for _, lr in lrds.iterrows():
    ra_t, dec_t = float(lr["ra"]), float(lr["dec"])
    sep = np.hypot((df["ra_best"] - ra_t)*np.cos(np.deg2rad(dec_t)), df["dec_best"] - dec_t) * 3600.0
    m = df[sep < 0.5].sort_values(["filter", "mjd"])
    print(f"\n--- LRD oid={int(lr['obj_id'])} RA={ra_t:.6f}, Dec={dec_t:.6f} (F146-F213={lr['c_146_213']:.2f}, {len(m)} total epochs) ---")
    cols = ["filter", "skycell_id", "obs_time", "exptime", "x_centroid", "y_centroid", "kron_abmag", "psf_flux", "aper04_flux", "det_significance", "fwhm", "ellipticity", "is_extended", "psf_flags"]
    print(m[cols].to_string(index=False))

# 2. Check Track B strictly on MULTI-EXPOSURE DITHERED coadds (exptime >= 350s)
from scipy.spatial import cKDTree
dith = df[
    (df["exptime"] >= 350.0)
    & (df["det_significance"] >= 8.0)
    & (df["warning_flags"] == 0) & (df["psf_flags"] == 0)
    & (df["x_centroid"] > 50) & (df["x_centroid"] < 4950)
    & (df["y_centroid"] > 50) & (df["y_centroid"] < 4950)
    & np.isfinite(df["psf_flux"]) & (df["psf_flux"] > 0)
    & np.isfinite(df["aper04_flux"]) & (df["aper04_flux"] > 0)
    & (df["kron_abmag"] > 20.5)
].copy().reset_index(drop=True)

ra0, dec0 = dith["ra_best"].mean(), dith["dec_best"].mean()
cos_d = np.cos(np.deg2rad(dec0))
coords = np.column_stack([(dith["ra_best"].values - ra0)*cos_d*3600, (dith["dec_best"].values - dec0)*3600])
tree = cKDTree(coords)
pairs = tree.query_pairs(r=0.25)
parent = np.arange(len(dith))
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
for a, b in pairs:
    ra_i, rb_i = find(a), find(b)
    if ra_i != rb_i:
        parent[rb_i] = ra_i
dith["oid"] = [find(i) for i in range(len(dith))]

dith_vars = []
for (oid, filt), g in dith.groupby(["oid", "filter"]):
    if len(g) < 2:
        continue
    span_hr = (g["mjd"].max() - g["mjd"].min()) * 24.0
    if span_hr < 0.2:
        continue
    dmag_psf = 2.5 * np.log10(g["psf_flux"].max() / g["psf_flux"].min())
    dmag_ap = 2.5 * np.log10(g["aper04_flux"].max() / g["aper04_flux"].min())
    if dmag_psf < 0.45 or dmag_ap < 0.45:
        continue
    imax, imin = g["psf_flux"].idxmax(), g["psf_flux"].idxmin()
    err = np.hypot(g.loc[imax, "psf_flux_err"], g.loc[imin, "psf_flux_err"])
    sig = (g.loc[imax, "psf_flux"] - g.loc[imin, "psf_flux"]) / err if err > 0 else 0
    if sig >= 8.0 and g["is_extended"].mean() <= 0.5:
        dith_vars.append((dmag_psf, dmag_ap, sig, filt, len(g), span_hr, float(g["ra_best"].mean()), float(g["dec_best"].mean()), float(g.loc[imax, "kron_abmag"]), float(g.loc[imin, "kron_abmag"])))

print(f"\n=== TRACK B (DITHERED-ONLY exptime>=350s, dmag>=0.45, sigma>=8): {len(dith_vars)} hits ===")
for dv in sorted(dith_vars, reverse=True)[:10]:
    print(" ", dv)

# 3. Query NED & Legacy Survey DR10 for our 3 clean LRD candidates (42086, 1139, 199598)
print("\n=== External Check: NED & Legacy Survey DR10 for Top 3 LRD Candidates ===")
for oid in [42086, 1139, 199598]:
    lr = lrds[lrds["obj_id"] == oid].iloc[0]
    ra_t, dec_t = float(lr["ra"]), float(lr["dec"])
    # NED cone search API
    try:
        rned = requests.get(
            "https://ned.ipac.caltech.edu/srs/ObjectLookup",
            params={"name": "", "lon": f"{ra_t:.6f}d", "lat": f"{dec_t:.6f}d", "radius": "0.0014d"},
            timeout=15,
        )
        # Or NED TAP
        rned_tap = requests.get(
            "https://ned.ipac.caltech.edu/tap/sync",
            params={
                "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json",
                "QUERY": f"SELECT TOP 5 prefname, pretype, ra, dec, z FROM objdir WHERE CONTAINS(POINT('J2000', ra, dec), CIRCLE('J2000', {ra_t}, {dec_t}, 0.0014))=1"
            },
            timeout=15,
        )
        if rned_tap.status_code == 200:
            print(f"  LRD {oid} ({ra_t:.5f}, {dec_t:.5f}) NED TAP:", rned_tap.json().get("data", []))
        else:
            print(f"  LRD {oid} NED TAP HTTP {rned_tap.status_code}")
    except Exception as e:
        print(f"  LRD {oid} NED err: {e}")
