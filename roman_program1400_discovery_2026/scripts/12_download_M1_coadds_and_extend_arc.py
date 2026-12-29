#!/usr/bin/env python3
"""
1. Real-sky verification via STScI MAST Catalogs (Gaia DR3 + Pan-STARRS) vs Roman 035m03x47y32!
2. Download 6 late-epoch (Dec 25 21:49 - Dec 26 16:46) cat.parquet files for 035m03x48y33 to extend M1's arc!
3. Download 4 calibrated *_coadd.asdf epochs of M1 (F087, F146x2, F106) and inspect ASDF metadata!
"""
import time
import requests
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
from astroquery.mast import Catalogs
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(".")
IMG_DIR = ROOT / "raw_sources/images"
CAT_DIR = ROOT / "raw_sources/extra_cats"
IMG_DIR.mkdir(parents=True, exist_ok=True)
CAT_DIR.mkdir(parents=True, exist_ok=True)

def download_mast_product(fs: str, suffix: str, out_dir: Path, timeout: int = 120) -> Path:
    fname = f"{fs}_{suffix}"
    dest = out_dir / fname
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [CACHED] {fname} ({dest.stat().st_size/1e6:.1f} MB)", flush=True)
        return dest
    url = f"https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name={fs}%2F{fname}"
    t0 = time.time()
    with requests.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        total = int(r.headers.get("Content-Length", 0))
        with open(dest, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024*1024):
                if chunk:
                    f.write(chunk)
    print(f"  [OK] {fname} ({dest.stat().st_size/1e6:.1f} MB in {time.time()-t0:.1f}s)", flush=True)
    return dest

# 1. Real-sky verification via MAST Gaia DR3
print("=== 1. Real-Sky Verification: MAST Gaia DR3 vs Roman 035m03x47y32 ===", flush=True)
cat_files = sorted((ROOT / "raw_sources/catalogs").rglob("*035m03x47y32_f087_cat.parquet"))
cat = pd.read_parquet(cat_files[0])
try:
    sc = SkyCoord(ra=34.8359*u.deg, dec=-4.2593*u.deg)
    gcat = Catalogs.query_region(sc, radius=0.05*u.deg, catalog="Gaia", version=3)
    print(f"MAST Gaia DR3 sources in 0.05 deg cone: {len(gcat)}", flush=True)
    seps = []
    for row in gcat:
        gra, gdec = float(row["ra"]), float(row["dec"])
        sep = np.hypot((cat["ra"] - gra)*np.cos(np.deg2rad(gdec)), cat["dec"] - gdec) * 3600.0
        if sep.min() < 1.0:
            seps.append(float(sep.min()))
    print(f"Matched {len(seps)}/{len(gcat)} Gaia DR3 stars within 1.0\"! Median offset = {np.median(seps) if seps else -1:.4f}\"", flush=True)
    for row in gcat[:6]:
        gra, gdec, gmag = float(row["ra"]), float(row["dec"]), float(row["phot_g_mean_mag"])
        sep = np.hypot((cat["ra"] - gra)*np.cos(np.deg2rad(gdec)), cat["dec"] - gdec) * 3600.0
        i_min = int(sep.idxmin())
        print(f"  Gaia ({gra:.6f}, {gdec:.6f}, G={gmag:.2f}) <-> Roman ({cat['ra'].iloc[i_min]:.6f}, {cat['dec'].iloc[i_min]:.6f}, F087={cat['kron_abmag'].iloc[i_min]:.2f}) sep={sep.iloc[i_min]:.4f}\"")
except Exception as e:
    print("MAST Gaia error:", e, flush=True)

# 2. Download 035m03x48y33 Dec 25-26 cat.parquet files to check M1 extension!
print("\n=== 2. Downloading 035m03x48y33 Dec 25-26 catalogs ===", flush=True)
extra_fs = [
    "r01400_p_v01073001002003_035m03x48y33_f106",
    "r01400_p_v01073001002004_035m03x48y33_f106",
    "r01400_p_v01075001001030_035m03x48y33_f213",
    "r01400_p_v01075001001031_035m03x48y33_f213",
    "r01400_p_v01075001002002_035m03x48y33_f213",
    "r01400_p_v01075001002003_035m03x48y33_f213",
]
for fs in extra_fs:
    try:
        p = download_mast_product(fs, "cat.parquet", CAT_DIR, timeout=30)
        c = pd.read_parquet(p)
        # Check near M1 predicted Dec 25-26 track (RA 34.795..34.810, Dec -4.226..-4.218)
        sub = c[(c["ra"] > 34.795) & (c["ra"] < 34.810) & (c["dec"] > -4.226) & (c["dec"] < -4.218) & (c["det_significance"] >= 5)]
        if len(sub) > 0:
            print(f"    -> {len(sub)} sources near M1 track in {fs}:")
            for _, sr in sub.head(5).iterrows():
                print(f"       RA={sr['ra']:.6f} Dec={sr['dec']:.6f} mag={sr['kron_abmag']:.2f} SNR={sr['det_significance']:.1f} fwhm={sr['fwhm']:.3f}")
    except Exception as e:
        print(f"  [ERR] {fs}: {e}", flush=True)

# 3. Download 4 calibrated *_coadd.asdf images for M1 (F087 Dec23, F146 Dec23, F146 Dec24, F106 Dec25)
print("\n=== 3. Downloading 4 calibrated *_coadd.asdf epochs for M1 ===", flush=True)
coadd_fs = [
    "r01400_p_v01061001001018_035m03x47y32_f087",
    "r01400_p_v01061001002015_035m03x47y32_f146",
    "r01400_p_v01062001002004_035m03x47y32_f146",
    "r01400_p_v01072001002003_035m03x47y32_f106",
]
for fs in coadd_fs:
    p = download_mast_product(fs, "coadd.asdf", IMG_DIR, timeout=180)

# 4. Inspect ASDF metadata of the first coadd to confirm real on-orbit data vs simulation!
print("\n=== 4. Inspecting ASDF metadata of first coadd ===", flush=True)
with asdf.open(IMG_DIR / f"{coadd_fs[0]}_coadd.asdf", memmap=True) as af:
    r_meta = af["roman"]["meta"]
    print("Top-level roman keys:", list(af["roman"].keys()))
    print("Meta keys:", list(r_meta.keys()))
    for k in ["telescope", "origin", "prd_version", "calibration_software_version", "program", "observation", "instrument", "basic", "coadd_info", "photometry"]:
        if k in r_meta:
            val = r_meta[k]
            print(f"  meta.{k}: {str(val)[:300]}")
    print("Data shape & dtype:", af["roman"]["data"].shape, af["roman"]["data"].dtype)
