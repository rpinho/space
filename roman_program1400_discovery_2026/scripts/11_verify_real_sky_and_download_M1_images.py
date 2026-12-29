#!/usr/bin/env python3
"""
1. Real-sky verification via ESA Gaia DR3 TAP (or STScI MAST Pan-STARRS/HSC) against 035m03x47y32.
2. Check Dec 25-26 coverage & download 4 calibrated *_coadd.asdf epochs for M1!
"""
import time
import requests
from pathlib import Path
import numpy as np
import pandas as pd
from astroquery.mast import MastMissions

ROOT = Path(".")
IMG_DIR = ROOT / "raw_sources/images"
IMG_DIR.mkdir(parents=True, exist_ok=True)

m1 = pd.read_parquet(ROOT / "results/M1_full_arc.parquet")
clean = m1[m1["det_significance"] > 30].copy().sort_values("mjd").reset_index(drop=True)

# 1. Real-sky verification using ESA Gaia DR3 TAP (15s timeout)
print("=== 1. Real-Sky Verification: ESA Gaia DR3 TAP vs Roman 035m03x47y32 ===", flush=True)
cat_files = sorted((ROOT / "raw_sources/catalogs").rglob("*035m03x47y32_f087_cat.parquet"))
cat = pd.read_parquet(cat_files[0])
try:
    adql = (
        "SELECT TOP 100 source_id, ra, dec, phot_g_mean_mag "
        "FROM gaiadr3.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', 34.8359, -4.2593, 0.06))"
    )
    rg = requests.get(
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql},
        timeout=20,
    )
    print("ESA Gaia TAP HTTP", rg.status_code, flush=True)
    if rg.status_code == 200:
        rows = rg.json().get("data", [])
        print(f"Gaia DR3 sources in skycell: {len(rows)}", flush=True)
        seps = []
        for r in rows:
            gra, gdec = float(r[1]), float(r[2])
            sep = np.hypot((cat["ra"] - gra)*np.cos(np.deg2rad(gdec)), cat["dec"] - gdec) * 3600.0
            if sep.min() < 1.0:
                seps.append(float(sep.min()))
        print(f"Matched {len(seps)}/{len(rows)} Gaia DR3 stars within 1.0\"! Median offset = {np.median(seps) if seps else -1:.4f}\"", flush=True)
        for r in rows[:5]:
            gra, gdec, gmag = float(r[1]), float(r[2]), r[3]
            sep = np.hypot((cat["ra"] - gra)*np.cos(np.deg2rad(gdec)), cat["dec"] - gdec) * 3600.0
            i_min = int(sep.idxmin())
            print(f"  Gaia ({gra:.6f}, {gdec:.6f}, G={gmag:.2f}) <-> Roman ({cat['ra'].iloc[i_min]:.6f}, {cat['dec'].iloc[i_min]:.6f}, F087={cat['kron_abmag'].iloc[i_min]:.2f}) sep={sep.iloc[i_min]:.4f}\"")
except Exception as e:
    print("ESA Gaia error:", e, flush=True)

# 2. Check Dec 25-26 coverage from local parquet (instant!)
print("\n=== 2. Dec 25 18:00+ coverage of M1 predicted track ===", flush=True)
df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
near = df_sky[df_sky["skycell_id"].isin(["035m03x47y32", "035m03x47y33", "035m03x48y32", "035m03x48y33"])]
late = near[near["exposure_start_time"] >= "2026-12-25T18:00:00"].sort_values("exposure_start_time")
print(late[["fileSetName", "skycell_id", "optical_element", "exposure_start_time", "exposure_time"]].to_string(index=False), flush=True)

# 3. Direct HTTP HEAD/GET check for M1's *_coadd.asdf & *_preview.png from MAST API (no slow MastMissions query needed!)
# Remember the exact MAST retrieve_product URL pattern we saw in task-42!
# https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name=<fs>%2F<fs>_coadd.asdf
print("\n=== 3. Checking direct MAST retrieve_product URLs for M1 calibrated *_coadd.asdf ===", flush=True)
pick_epochs = [
    ("E01_F087_Dec23_0610", clean.iloc[0]),
    ("E05_F146_Dec23_1432", clean.iloc[4]),
    ("E07_F146_Dec24_0606", clean.iloc[6]),
    ("E08_F129_Dec25_0144", clean.iloc[7]),
    ("E11_F106_Dec25_0310", clean.iloc[10]),
]
for tag, row in pick_epochs:
    fs = row["fileSetName"]
    url = f"https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name={fs}%2F{fs}_coadd.asdf"
    rh = requests.head(url, timeout=15, allow_redirects=True)
    cl = int(rh.headers.get("Content-Length", 0))
    print(f"  {tag}: {fs}_coadd.asdf -> HTTP {rh.status_code}, {cl/1e6:.1f} MB", flush=True)
