#!/usr/bin/env python3
"""
Step 2b: Download all 646 strictly-dithered (>=350s) *_cat.parquet catalogs for the
48-skycell 035m06 block AND 32 calibrated *_coadd.asdf images (4 contiguous core skycells
x 4 IR bands [F087, F129, F146, F213] x 2 passes) for 4-band PSF-matched pixel difference imaging.
"""
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent.parent
CAT_DIR = ROOT / "raw_sources/catalogs"
IMG_DIR = ROOT / "raw_sources/images"
RES_DIR = ROOT / "results"
CAT_DIR.mkdir(parents=True, exist_ok=True)
IMG_DIR.mkdir(parents=True, exist_ok=True)

BASE_URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"
dith = pd.read_parquet(RES_DIR / "block48_dithered_skycells.parquet")

session = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=16, pool_maxsize=16)
session.mount("https://", adapter)

def fetch_file(fs, suffix, out_dir, timeout=60):
    fname = f"{fs}{suffix}"
    dst = out_dir / fname
    if dst.exists() and dst.stat().st_size > 1000:
        return ("CACHED", fname, dst.stat().st_size)
    url = f"{BASE_URL}?product_name={fs}/{fname}"
    for attempt in range(3):
        try:
            r = session.get(url, timeout=timeout, stream=True)
            if r.status_code == 200:
                tmp = dst.with_suffix(".tmp")
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=262144):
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
        time.sleep(1.0 * (attempt + 1))
    return ("FAIL", fname, 0)

# 1. Download all 646 *_cat.parquet
fs_list = dith["fileSetName"].unique().tolist()
print(f"Downloading {len(fs_list)} *_cat.parquet catalogs...", flush=True)
t0 = time.time()
ok = cached = fail = 0
tot_b = 0
with ThreadPoolExecutor(max_workers=16) as ex:
    futs = [ex.submit(fetch_file, fs, "_cat.parquet", CAT_DIR, 30) for fs in fs_list]
    for i, fut in enumerate(as_completed(futs), 1):
        st, fn, sz = fut.result()
        if st == "OK":
            ok += 1; tot_b += sz
        elif st == "CACHED":
            cached += 1; tot_b += sz
        else:
            fail += 1
            if fail <= 10:
                print(f"  CAT FAIL {fn}: {st}", flush=True)
        if i % 150 == 0 or i == len(futs):
            print(f"  CAT progress: {i}/{len(futs)} (ok={ok}, cached={cached}, fail={fail}, {tot_b/1e6:.1f} MB, {time.time()-t0:.1f}s)", flush=True)

# 2. Select 4 contiguous core skycells x 4 IR bands x 2 epochs = 32 *_coadd.asdf
CORE_CELLS = ["035m06x43y53", "035m06x43y54", "035m06x44y53", "035m06x44y54"]
BAND_PASS_PAIRS = {
    "F087": ("61", "62"),
    "F129": ("72", "73"),
    "F146": ("61", "63"),  # 4.4-day baseline!
    "F213": ("75", "76"),  # Dec 26 vs Dec 27!
}
asdf_rows = []
for cell in CORE_CELLS:
    for band, (p1, p2) in BAND_PASS_PAIRS.items():
        for p in (p1, p2):
            sub = dith[(dith["skycell_id"] == cell) & (dith["optical_element"] == band) & (dith["pass"].astype(str) == p)]
            if len(sub) > 0:
                # Pick highest exposure time visit in this pass
                row = sub.sort_values("exp", ascending=False).iloc[0]
                asdf_rows.append(row)
            else:
                print(f"  WARNING: Missing {cell} {band} pass {p}", flush=True)

asdf_df = pd.DataFrame(asdf_rows).reset_index(drop=True)
asdf_df.to_parquet(RES_DIR / "core4_asdf_manifest.parquet", index=False)
print(f"\nDownloading {len(asdf_df)} calibrated *_coadd.asdf images for 4-band PSF-matched diff imaging...", flush=True)
t1 = time.time()
ok = cached = fail = 0
tot_b = 0
with ThreadPoolExecutor(max_workers=6) as ex:
    futs = [ex.submit(fetch_file, fs, "_coadd.asdf", IMG_DIR, 120) for fs in asdf_df["fileSetName"].tolist()]
    for i, fut in enumerate(as_completed(futs), 1):
        st, fn, sz = fut.result()
        if st == "OK":
            ok += 1; tot_b += sz
        elif st == "CACHED":
            cached += 1; tot_b += sz
        else:
            fail += 1
            print(f"  ASDF FAIL {fn}: {st}", flush=True)
        if i % 4 == 0 or i == len(futs):
            print(f"  ASDF progress: {i}/{len(futs)} (ok={ok}, cached={cached}, fail={fail}, {tot_b/1e9:.2f} GB, {time.time()-t1:.1f}s)", flush=True)

print("ALL DOWNLOADS COMPLETE!", flush=True)
