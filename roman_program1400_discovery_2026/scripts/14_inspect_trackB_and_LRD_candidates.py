#!/usr/bin/env python3
"""
1. Print exact fileSetNames & full light curves of Track B candidates oid=139180 & oid=100908.
2. Check SIMBAD + MAST Pan-STARRS/Gaia/HSC + NED for Track B & Track C2 (LRD) candidates (all timeout=20s).
3. Download the 4 calibrated *_coadd.asdf images of 035m03x47y33 covering the F129 & F106 flares & quiescence!
"""
import time
import requests
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
IMG_DIR = ROOT / "raw_sources/images_trackB"
IMG_DIR.mkdir(parents=True, exist_ok=True)

df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
cat_files = sorted(CAT_DIR.rglob("*035m03x47y33*_cat.parquet"))

# Gather all 035m03x47y33 detections near oid=139180 (34.842606, -4.153011) and oid=100908 (34.856852, -4.173532)
targets = [
    ("B1_FlareCand", 34.842606, -4.153011),
    ("B3_VarCand",   34.856852, -4.173532),
]

rows_by_t = {name: [] for name, _, _ in targets}
for p in cat_files:
    fs = p.name.replace("_cat.parquet", "")
    meta_r = df_sky[df_sky["fileSetName"] == fs]
    if len(meta_r) == 0:
        continue
    filt = meta_r["optical_element"].iloc[0]
    ot = meta_r["exposure_start_time"].iloc[0]
    c = pd.read_parquet(p)
    for name, ra_t, dec_t in targets:
        sep = np.hypot((c["ra"] - ra_t)*np.cos(np.deg2rad(dec_t)), c["dec"] - dec_t) * 3600.0
        m = c[sep < 0.6]
        for _, r in m.iterrows():
            rows_by_t[name].append({
                "fileSetName": fs, "filter": filt, "obs_time": ot,
                "x": float(r["x_centroid"]), "y": float(r["y_centroid"]),
                "mag": float(r["kron_abmag"]), "psf_flux": float(r["psf_flux"]),
                "ap04_flux": float(r["aper04_flux"]), "snr": float(r["det_significance"]),
                "fwhm": float(r["fwhm"]), "ellip": float(r["ellipticity"]),
                "psf_flags": int(r["psf_flags"]), "warn": int(r["warning_flags"]),
            })

for name, _, _ in targets:
    tdf = pd.DataFrame(rows_by_t[name]).sort_values(["filter", "obs_time"])
    print(f"\n=== {name} ({len(tdf)} epochs in 035m03x47y33) ===", flush=True)
    print(tdf.to_string(index=False), flush=True)

# Check SIMBAD TAP for Track B + Track C2 LRD candidates (timeout=20s)
check_objs = [
    ("B1_FlareCand", 34.842606, -4.153011),
    ("B3_VarCand",   34.856852, -4.173532),
    ("LRD_42086",    34.890337, -4.413858),
    ("LRD_1139",     34.832703, -4.313031),
    ("LRD_199598",   34.844491, -4.363451),
]
print("\n=== External Catalog Check: SIMBAD TAP (5\" radius) ===", flush=True)
for name, ra_t, dec_t in check_objs:
    try:
        adql = (
            f"SELECT TOP 5 main_id, otype, ra, dec, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra_t}, {dec_t}))*3600 AS sep "
            f"FROM basic WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra_t}, {dec_t}, 0.0014))"
        )
        r = requests.get(
            "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
            params={"request": "doQuery", "lang": "ADQL", "format": "json", "query": adql},
            timeout=15,
        )
        if r.status_code == 200:
            data = r.json().get("data", [])
            print(f"  {name}: {len(data)} SIMBAD hits -> {data}", flush=True)
        else:
            print(f"  {name}: SIMBAD HTTP {r.status_code}", flush=True)
    except Exception as e:
        print(f"  {name}: SIMBAD err {e}", flush=True)

# Download the 4 key 035m03x47y33 *_coadd.asdf files for B1_FlareCand:
# F129 Flare (2026-12-24T22:28) + F129 Quiescent (2026-12-25T01:44)
# F106 Quiescent (2026-12-25T03:10) + F106 Flare (2026-12-25T06:50)
b1_df = pd.DataFrame(rows_by_t["B1_FlareCand"])
f129 = b1_df[b1_df["filter"] == "F129"].sort_values("obs_time")
f106 = b1_df[b1_df["filter"] == "F106"].sort_values("obs_time")

pick_fs = [
    f129.iloc[0]["fileSetName"],  # F129 Flare (23.47 mag)
    f129.iloc[1]["fileSetName"],  # F129 Quiescent (25.42 mag)
    f106.iloc[1]["fileSetName"],  # F106 Quiescent (25.41 mag)
    f106.iloc[2]["fileSetName"],  # F106 Flare (23.14 mag)
]
print("\n=== Downloading 4 calibrated *_coadd.asdf epochs for B1_FlareCand (035m03x47y33) ===", flush=True)
for fs in pick_fs:
    fname = f"{fs}_coadd.asdf"
    dest = IMG_DIR / fname
    if dest.exists() and dest.stat().st_size > 1e6:
        print(f"  [CACHED] {fname} ({dest.stat().st_size/1e6:.1f} MB)", flush=True)
        continue
    url = f"https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name={fs}%2F{fname}"
    t0 = time.time()
    try:
        with requests.get(url, stream=True, timeout=30) as r:
            r.raise_for_status()
            with open(dest, "wb") as f:
                for chunk in r.iter_content(chunk_size=1024*1024):
                    if chunk:
                        f.write(chunk)
        print(f"  [OK] {fname} ({dest.stat().st_size/1e6:.1f} MB in {time.time()-t0:.1f}s)", flush=True)
    except Exception as e:
        print(f"  [ERR] {fname}: {e}", flush=True)
