#!/usr/bin/env python3
"""
Select 60 contiguous/clustered 5-band multi-epoch Roman Program 1400 skycells
(strictly dithered exposure_time >= 350s to eliminate romancal 1.2.0 single-exposure artifacts)
and download all *_cat.parquet catalogs with strict timeout=30 per HTTP request.
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astroquery.mast import MastMissions

W1_ROOT = Path("../roman_program1400_discovery_2026")
ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
RES_DIR = ROOT / "results"
CAT_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

# 1. Load Program 1400 skycell inventory
df_sky = pd.read_parquet(W1_ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
df_sky["exp"] = pd.to_numeric(df_sky["exposure_time"], errors="coerce")
df_sky["prefix"] = df_sky["skycell_id"].str[:6]
df_sky["sx"] = df_sky["skycell_id"].str.extract(r"x(\d{2})y").astype(float)
df_sky["sy"] = df_sky["skycell_id"].str.extract(r"y(\d{2})$").astype(float)

# Filter strictly to dithered coadds (exposure_time >= 350s)
dith = df_sky[(df_sky["exp"] >= 350.0) & (df_sky["prefix"] == "035m03")].copy()

g = dith.groupby("skycell_id").agg(
    n_tot=("fileSetName", "count"),
    n_filt=("optical_element", "nunique"),
    n_f087=("optical_element", lambda x: (x == "F087").sum()),
    n_f106=("optical_element", lambda x: (x == "F106").sum()),
    n_f129=("optical_element", lambda x: (x == "F129").sum()),
    n_f146=("optical_element", lambda x: (x == "F146").sum()),
    n_f213=("optical_element", lambda x: (x == "F213").sum()),
    sx=("sx", "first"),
    sy=("sy", "first"),
    ra=("ra", "median") if "ra" in dith.columns else ("s_ra", "median"),
    dec=("dec", "median") if "dec" in dith.columns else ("s_dec", "median"),
).reset_index()

# Select 60 contiguous/tightly clustered 5-band skycells with >=2 F146 and >=2 F213
# Center around (x=48, y=37) so it naturally spans Wave 1's (47,31-33) AND the richest (45..54, 30..44) block
rich = g[(g["n_filt"] >= 5) & (g["n_f146"] >= 2) & (g["n_f213"] >= 2)].copy()
rich["dist2"] = (rich["sx"] - 48.0) ** 2 + (rich["sy"] - 36.5) ** 2

# Always include Wave 1's 035m03x47y31 as positive control, plus 59 closest richest 5-band skycells
w1_anchor = rich[rich["skycell_id"] == "035m03x47y31"]
others = rich[rich["skycell_id"] != "035m03x47y31"].sort_values(["dist2", "n_tot"], ascending=[True, False]).head(59)
sel = pd.concat([w1_anchor, others], ignore_index=True).sort_values(["sx", "sy"]).reset_index(drop=True)

print(f"Selected {len(sel)} contiguous 035m03 5-band dithered (>=350s) skycells!", flush=True)
print(f"  x range: {int(sel['sx'].min())}..{int(sel['sx'].max())}, y range: {int(sel['sy'].min())}..{int(sel['sy'].max())}", flush=True)
print(f"  RA range: {sel['ra'].min():.4f}..{sel['ra'].max():.4f}, Dec range: {sel['dec'].min():.4f}..{sel['dec'].max():.4f}", flush=True)
print(f"  Total dithered catalog epochs: {int(sel['n_tot'].sum())}", flush=True)

sel.to_parquet(RES_DIR / "wave2_selected_skycells.parquet", index=False)

sub = dith[dith["skycell_id"].isin(sel["skycell_id"])].copy().sort_values(["skycell_id", "exposure_start_time"]).reset_index(drop=True)
sub.to_parquet(RES_DIR / "wave2_dithered_epochs.parquet", index=False)

# 2. Index already-downloaded Wave 1 catalogs so we can symlink instead of re-downloading
w1_cats = {p.name: p for p in (W1_ROOT / "raw_sources/catalogs").rglob("*_cat.parquet")}
w1_cats.update({p.name: p for p in (W1_ROOT / "raw_sources/extra_cats").rglob("*_cat.parquet")})

# 3. Download all *_cat.parquet files via deterministic STScI MAST roman_wfi URL with timeout=30
# Check URI pattern from Wave 1: <fileSetName>/<fileSetName>_cat.parquet
BASE_URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"
session = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=16, pool_maxsize=16)
session.mount("https://", adapter)

fs_list = sub["fileSetName"].unique().tolist()
print(f"Fetching {len(fs_list)} *_cat.parquet files (reusing Wave 1 cache where present)...", flush=True)

reused = 0
to_download = []
for fs in fs_list:
    fname = f"{fs}_cat.parquet"
    dst = CAT_DIR / fname
    if dst.exists() and dst.stat().st_size > 1000:
        reused += 1
        continue
    if fname in w1_cats and w1_cats[fname].stat().st_size > 1000:
        os.symlink(w1_cats[fname], dst)
        reused += 1
        continue
    to_download.append((fs, fname, dst))

print(f"  Reused/cached: {reused}, To download: {len(to_download)}", flush=True)

def fetch_one(item):
    fs, fname, dst = item
    uri = f"{fs}/{fname}"
    url = f"{BASE_URL}?product_name={uri}"
    for attempt in range(3):
        try:
            r = session.get(url, timeout=30, stream=True)
            if r.status_code == 200:
                tmp = dst.with_suffix(".tmp")
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=131072):
                        if chunk:
                            f.write(chunk)
                if tmp.stat().st_size > 500:
                    tmp.rename(dst)
                    return ("OK", fname, dst.stat().st_size)
                tmp.unlink(missing_ok=True)
            elif r.status_code == 404:
                return ("404", fname, 0)
        except Exception as e:
            if attempt == 2:
                return (f"ERR:{type(e).__name__}", fname, 0)
        time.sleep(0.5 * (attempt + 1))
    return ("FAIL", fname, 0)

t0 = time.time()
ok = 0
fail = []
total_bytes = 0
with ThreadPoolExecutor(max_workers=10) as ex:
    futs = [ex.submit(fetch_one, item) for item in to_download]
    for idx, fut in enumerate(as_completed(futs), 1):
        status, fname, sz = fut.result()
        if status == "OK":
            ok += 1
            total_bytes += sz
        else:
            fail.append((status, fname))
        if idx % 100 == 0 or idx == len(futs):
            print(f"  Progress: {idx}/{len(futs)} | OK={ok} Fail={len(fail)} | {total_bytes/1e6:.1f} MB in {time.time()-t0:.1f}s", flush=True)

# If any 404s or failures, check via MastMissions fallback for just those
if fail:
    print(f"Non-OK downloads ({len(fail)}): {fail[:10]}", flush=True)

avail = list(CAT_DIR.glob("*_cat.parquet"))
print(f"\nDONE! Total available *_cat.parquet catalogs in Wave 2: {len(avail)} / {len(fs_list)} ({time.time()-t0:.1f}s)", flush=True)
