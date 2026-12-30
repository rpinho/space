#!/usr/bin/env python3
"""
Step 2: Query STScI MAST Roman Mission Search for our contiguous 48-skycell block
in 035m06 (x=40..45, y=50..57, centered on RA=35.13, Dec=-5.63, containing 98au-object
as a built-in positive control) across ALL filters (F087, F106, F129, F146, F213)
and download all strictly-dithered (exposure_time >= 350s) *_cat.parquet catalogs.
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astroquery.mast import MastMissions

ROOT = Path(__file__).resolve().parent.parent
CAT_DIR = ROOT / "raw_sources/catalogs"
RES_DIR = ROOT / "results"
CAT_DIR.mkdir(parents=True, exist_ok=True)
RES_DIR.mkdir(parents=True, exist_ok=True)

TARGET_CELLS = {f"035m06x{x:02d}y{y:02d}" for x in range(40, 46) for y in range(50, 58)}
print(f"Target contiguous 035m06 block: {len(TARGET_CELLS)} skycells (x=40..45, y=50..57)", flush=True)

from astropy.coordinates import SkyCoord
import astropy.units as u

mm = MastMissions(mission="roman")
# Query by cone around center of 48-skycell block (RA=35.168, Dec=-5.630, radius=0.45 deg covers all 48 cells!)
center = SkyCoord(ra=35.168 * u.deg, dec=-5.630 * u.deg)
all_rows = []
for filt in ["F087", "F106", "F129", "F146", "F213"]:
    try:
        res = mm.query_region(
            center,
            radius=0.45 * u.deg,
            program="1400",
            productLevel="3, 4",
            optical_element=filt,
            select_cols=[
                "fileSetName", "dataset_category", "productLevel", "optical_element",
                "exposure_time", "exposure_start_time", "ra", "dec", "pass", "segment"
            ]
        )
        df_f = res.to_pandas()
        print(f"  {filt}: {len(df_f)} rows returned", flush=True)
        if len(df_f):
            all_rows.append(df_f)
    except Exception as e:
        print(f"  {filt}: query failed/empty ({e})", flush=True)

df = pd.concat(all_rows, ignore_index=True)
df["skycell_id"] = df["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
df["exp"] = pd.to_numeric(df["exposure_time"], errors="coerce")
df = df[df["skycell_id"].isin(TARGET_CELLS)].copy()
df = df.drop_duplicates(subset=["fileSetName"]).reset_index(drop=True)
df.to_parquet(RES_DIR / "block48_all_skycells.parquet", index=False)

dith = df[df["exp"] >= 350.0].copy().reset_index(drop=True)
dith.to_parquet(RES_DIR / "block48_dithered_skycells.parquet", index=False)
print(f"\nTotal rows in 48-skycell block: {len(df)} | Strictly dithered (>=350s): {len(dith)}", flush=True)
print("Dithered by filter & pass:")
print(dith.groupby(["optical_element", "pass"]).size(), flush=True)
print("Time range:", dith["exposure_start_time"].min(), "to", dith["exposure_start_time"].max(), flush=True)

# Download *_cat.parquet for all dithered skycell visits via direct MAST Roman URI
# Check exact URI pattern using MastMissions.get_product_list on one fileSetName first
sample_fs = dith["fileSetName"].iloc[0]
prods = mm.get_product_list(dith.iloc[:1]["fileSetName"].tolist())
pdf = prods.to_pandas()
cat_rows = pdf[pdf["filename"].str.endswith("_cat.parquet")]
print("Sample catalog product:", cat_rows[["filename", "dataURI"]].to_dict("records")[:2], flush=True)

# Build direct download URLs (standard MAST download endpoint)
def download_cat(fs_name):
    fname = f"{fs_name}_cat.parquet"
    out = CAT_DIR / fname
    if out.exists() and out.stat().st_size > 1000:
        return (fname, "cached", out.stat().st_size)
    uri = f"mast:Roman/product/{fname}"
    url = f"https://mast.stsci.edu/api/v0.1/Download/file?uri={uri}"
    for attempt in range(3):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200 and len(r.content) > 1000:
                out.write_bytes(r.content)
                return (fname, "ok", len(r.content))
            else:
                time.sleep(1.5 * (attempt + 1))
        except Exception as e:
            if attempt == 2:
                return (fname, f"err:{e}", 0)
            time.sleep(1.5 * (attempt + 1))
    return (fname, f"http:{r.status_code}", 0)

t0 = time.time()
ok = cached = fail = 0
total_bytes = 0
with ThreadPoolExecutor(max_workers=16) as ex:
    futs = [ex.submit(download_cat, fs) for fs in dith["fileSetName"].tolist()]
    for i, fut in enumerate(as_completed(futs), 1):
        fn, st, sz = fut.result()
        if st == "ok":
            ok += 1
            total_bytes += sz
        elif st == "cached":
            cached += 1
            total_bytes += sz
        else:
            fail += 1
            if fail <= 10:
                print(f"  FAIL {fn}: {st}", flush=True)
        if i % 100 == 0 or i == len(futs):
            print(f"  Progress: {i}/{len(futs)} (ok={ok}, cached={cached}, fail={fail}, {total_bytes/1e6:.1f} MB, {time.time()-t0:.1f}s)", flush=True)

print(f"DONE downloading catalogs: ok={ok}, cached={cached}, fail={fail}, total={total_bytes/1e6:.1f} MB", flush=True)
