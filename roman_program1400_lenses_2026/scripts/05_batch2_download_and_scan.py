#!/usr/bin/env python3
"""
Step 2b (Wide-Field Expansion — Batch 2):
Download F087, F146, F213 _coadd.asdf for the 12 richest massive-red-elliptical
skycells in Program 1400 XMM-LSS (selected from the 60 wave2 catalogs), then
scan ALL bright red elliptical deflectors with our SL2S-calibrated lens finder!
"""
import glob
import os
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import asdf
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, render_contact_sheet

ROOT = Path(".")
IMG = ROOT / "raw_sources/images"
RES = ROOT / "results"
FIG = ROOT / "figures"
W2_CAT = Path("../roman_program1400_wave2_2026/raw_sources/catalogs")
IMG.mkdir(parents=True, exist_ok=True)

TARGET_SCS = [
    "035m03x51y39",
    "035m03x46y34",
    "035m03x51y37",
    "035m03x49y37",
    "035m03x47y39",
    "035m03x48y33",
    "035m03x47y40",
    "035m03x47y35",
    "035m03x48y38",
    "035m03x49y40",
    "035m03x50y36",
    "035m03x47y34",
]

df_sky = pd.read_parquet(
    "../roman_program1400_discovery_2026/results/program1400_skycells.parquet"
)
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"([0-9]{3}[pm][0-9]{2}x[0-9]{2}y[0-9]{2})")

BASE_URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"
session = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=6, pool_maxsize=6)
session.mount("https://", adapter)

plan = []
sc_paths = {sc: {} for sc in TARGET_SCS}
for sc in TARGET_SCS:
    for band in ("F087", "F146", "F213"):
        sub = df_sky[(df_sky["skycell_id"] == sc) & (df_sky["optical_element"] == band)].sort_values("exposure_time", ascending=False)
        if len(sub) == 0:
            continue
        fs = sub.iloc[0]["fileSetName"]
        dst = IMG / f"{fs}_coadd.asdf"
        sc_paths[sc][band] = dst
        plan.append((sc, band, fs, dst))

print(f"Batch 2 download plan: {len(plan)} ASDF files across {len(TARGET_SCS)} LRG-rich skycells", flush=True)

def dl_one(item):
    sc, band, fs, dst = item
    fname = f"{fs}_coadd.asdf"
    if dst.exists() and dst.stat().st_size > 1e7:
        return ("CACHE", sc, band, dst.stat().st_size)
    url = f"{BASE_URL}?product_name={fs}/{fname}"
    for attempt in range(2):
        try:
            r = session.get(url, timeout=(20, 45), stream=True)
            if r.status_code == 200:
                tmp = dst.with_suffix(".tmp")
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1048576):
                        if chunk:
                            f.write(chunk)
                if tmp.stat().st_size > 1e7:
                    tmp.rename(dst)
                    return ("OK", sc, band, dst.stat().st_size)
                tmp.unlink(missing_ok=True)
        except Exception as e:
            if attempt == 1:
                return (f"ERR:{type(e).__name__}", sc, band, 0)
        time.sleep(1.5)
    return ("FAIL", sc, band, 0)

t0 = time.time()
done_cnt = 0
with ThreadPoolExecutor(max_workers=4) as ex:
    futs = [ex.submit(dl_one, p) for p in plan]
    for fut in as_completed(futs):
        st, sc, band, sz = fut.result()
        done_cnt += 1
        print(f"  [{done_cnt:02d}/{len(plan)}] [{st}] {sc} {band} ({sz/1e6:.1f} MB) [{time.time()-t0:.1f}s]", flush=True)

# Now scan all downloaded Batch 2 skycells!
print("\nScanning Batch 2 skycells for strong gravitational lenses...", flush=True)
half = 80
all_rows = []
top_cache = []
total_deflectors = 0

for sc in TARGET_SCS:
    if not all(b in sc_paths[sc] and sc_paths[sc][b].exists() for b in ("F087", "F146", "F213")):
        print(f"  [{sc}] Incomplete bands, skipping.", flush=True)
        continue
    cat_f146 = sorted(W2_CAT.glob(f"*_{sc}_f146_cat.parquet"))
    cat_f087 = sorted(W2_CAT.glob(f"*_{sc}_f087_cat.parquet"))
    cat_f213 = sorted(W2_CAT.glob(f"*_{sc}_f213_cat.parquet"))
    if not (cat_f146 and cat_f087 and cat_f213):
        continue

    df146 = pd.read_parquet(cat_f146[0])
    sel = df146[
        (df146["is_extended"].fillna(False))
        & (df146["kron_abmag"] > 16.5) & (df146["kron_abmag"] < 22.6)
        & (df146["ellipticity"].fillna(1.0) < 0.48)
        & (df146["fluxfrac_radius_50"].fillna(0.0) > 0.14)
        & (df146["fluxfrac_radius_50"].fillna(999.0) < 1.80)
        & (df146["x_centroid"] > 110) & (df146["x_centroid"] < 4890)
        & (df146["y_centroid"] > 110) & (df146["y_centroid"] < 4890)
    ].copy()
    if len(sel) == 0:
        continue

    df087 = pd.read_parquet(cat_f087[0], columns=["ra", "dec", "kron_abmag"])
    df213 = pd.read_parquet(cat_f213[0], columns=["ra", "dec", "kron_abmag"])
    t087 = cKDTree(np.column_stack([df087["ra"].values, df087["dec"].values]))
    t213 = cKDTree(np.column_stack([df213["ra"].values, df213["dec"].values]))
    qpts = np.column_stack([sel["ra"].values, sel["dec"].values])
    d087, i087 = t087.query(qpts, distance_upper_bound=0.5 / 3600.0)
    d213, i213 = t213.query(qpts, distance_upper_bound=0.5 / 3600.0)
    m087 = np.where(np.isfinite(d087), df087["kron_abmag"].values[np.minimum(i087, len(df087) - 1)], np.nan)
    m213 = np.where(np.isfinite(d213), df213["kron_abmag"].values[np.minimum(i213, len(df213) - 1)], np.nan)
    sel["col_087_213"] = m087 - m213
    # Focus on TRUE RED ELLIPTICAL deflectors (F087 - F213 > 1.15)
    sel = sel[sel["col_087_213"].fillna(0.0) > 1.15].copy()
    print(f"  [{sc}] Scanning {len(sel)} red elliptical deflectors (F087-F213 > 1.15)...", flush=True)

    with asdf.open(sc_paths[sc]["F087"], memmap=True) as af_b, \
         asdf.open(sc_paths[sc]["F146"], memmap=True) as af_g, \
         asdf.open(sc_paths[sc]["F213"], memmap=True) as af_r:
        dat_b, wcs_b = af_b["roman"]["data"], af_b["roman"]["meta"]["wcs"]
        dat_g, wcs_g = af_g["roman"]["data"], af_g["roman"]["meta"]["wcs"]
        dat_r, wcs_r = af_r["roman"]["data"], af_r["roman"]["meta"]["wcs"]
        h_img, w_img = dat_r.shape

        for _, row in sel.iterrows():
            ra, dec = float(row["ra"]), float(row["dec"])
            ixb, iyb = [int(round(float(v))) for v in wcs_b.world_to_pixel_values(ra, dec)]
            ixg, iyg = [int(round(float(v))) for v in wcs_g.world_to_pixel_values(ra, dec)]
            ixr, iyr = [int(round(float(v))) for v in wcs_r.world_to_pixel_values(ra, dec)]
            if (min(ixb, iyb, ixg, iyg, ixr, iyr) < half + 5 or
                max(ixb, ixg, ixr) >= w_img - half - 5 or
                max(iyb, iyg, iyr) >= h_img - half - 5):
                continue

            cb = np.array(dat_b[iyb - half:iyb + half + 1, ixb - half:ixb + half + 1], dtype=np.float32)
            cg = np.array(dat_g[iyg - half:iyg + half + 1, ixg - half:ixg + half + 1], dtype=np.float32)
            cr = np.array(dat_r[iyr - half:iyr + half + 1, ixr - half:ixr + half + 1], dtype=np.float32)
            if np.mean(np.isfinite(cr)) < 0.95 or np.mean(np.isfinite(cb)) < 0.95:
                continue

            total_deflectors += 1
            m = score_lens_candidate(cb, cg, cr, half)
            col_val = float(row["col_087_213"])
            pure_score = (
                m["arc_score"]
                + min(m["col_contrast"], 6.0) * 4.0
                + (min(col_val, 2.5) - 1.15) * 10.0
            )
            rec = {
                "skycell": sc,
                "ra": ra,
                "dec": dec,
                "mag_f146": round(float(row["kron_abmag"]), 2),
                "col_087_213": round(col_val, 2),
                "r50_arcsec": round(float(row["fluxfrac_radius_50"]), 2),
                "ellip": round(float(row["ellipticity"]), 2),
                "pure_score": round(float(pure_score), 2),
                "arc_score": m["arc_score"],
                "theta_e_arcsec": m["theta_e_arcsec"],
                "arc_span_deg": m["arc_span_deg"],
                "ring_span_deg": m["ring_span_deg"],
                "tang_ratio": m["tang_ratio"],
                "peak_snr": m["peak_snr"],
                "col_contrast": m["col_contrast"],
                "has_counter": m["has_counter"],
            }
            all_rows.append(rec)
            if m["arc_score"] >= 35.0 and m["col_contrast"] >= 1.5 and m["tang_ratio"] >= 2.2:
                top_cache.append({
                    "rec": rec,
                    "ra": ra,
                    "dec": dec,
                    "cut_b": cb,
                    "cut_g": cg,
                    "cut_r": cr,
                    "metrics": m,
                })

df_res = pd.DataFrame(all_rows).sort_values("pure_score", ascending=False).reset_index(drop=True)
df_res.to_csv(RES / "scan_batch2_candidates.csv", index=False)
print(f"\nBatch 2 complete: {total_deflectors} red ellipticals scanned across {len(TARGET_SCS)} skycells in {time.time()-t0:.1f}s", flush=True)
print(f"High-purity candidates cached: {len(top_cache)}", flush=True)
print(df_res.head(24)[["skycell", "ra", "dec", "mag_f146", "col_087_213", "pure_score", "arc_score", "theta_e_arcsec", "ring_span_deg", "tang_ratio", "col_contrast", "has_counter"]].to_string(index=False))

top_cache.sort(key=lambda x: x["rec"]["pure_score"], reverse=True)
for i, item in enumerate(top_cache[:36]):
    item["label"] = f"B2-{i+1:02d}"

if len(top_cache) > 0:
    render_contact_sheet(top_cache[:12], FIG / "contact_batch2_01_12.png", title="Batch 2 (12 LRG-Rich Skycells) — Top 1-12 Red-Elliptical Candidates", half=half, ncols=2)
if len(top_cache) > 12:
    render_contact_sheet(top_cache[12:24], FIG / "contact_batch2_13_24.png", title="Batch 2 (12 LRG-Rich Skycells) — Top 13-24 Red-Elliptical Candidates", half=half, ncols=2)
if len(top_cache) > 24:
    render_contact_sheet(top_cache[24:36], FIG / "contact_batch2_25_36.png", title="Batch 2 (12 LRG-Rich Skycells) — Top 25-36 Red-Elliptical Candidates", half=half, ncols=2)
print("Saved Batch 2 contact sheets!", flush=True)
