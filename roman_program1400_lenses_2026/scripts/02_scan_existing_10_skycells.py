#!/usr/bin/env python3
"""
Step 2a: Blind strong-lens scan of the 10 existing 3-band (F087, F146, F213)
Program 1400 skycells already on disk (~0.056 deg^2).
Selects bright, compact red elliptical deflector galaxies, runs smooth elliptical
Sersic + color-difference deflector subtraction, scores tangential arcs/rings,
and renders multi-panel visual vetting contact sheets.
"""
import glob
import os
import re
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
import asdf

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, render_contact_sheet

ROOT = Path(".")
RES = ROOT / "results"
FIG = ROOT / "figures"
W2_CAT = Path("../roman_program1400_wave2_2026/raw_sources/catalogs")
W1_CAT = Path("../roman_program1400_discovery_2026/raw_sources/catalogs")

# 1. Discover all 3-band (F087, F146, F213) skycells already on disk
asdfs = (
    glob.glob("../roman_program1400_discovery_2026/raw_sources/**/*coadd.asdf", recursive=True)
    + glob.glob("../roman_program1400_wave2_2026/raw_sources/**/*coadd.asdf", recursive=True)
)
by_sc = {}
pat = re.compile(r"_([0-9]{3}[pm][0-9]{2}x[0-9]{2}y[0-9]{2})_(f\d{3})_coadd\.asdf$")
for p in asdfs:
    m = pat.search(os.path.basename(p))
    if not m:
        continue
    sc, band = m.group(1), m.group(2).upper()
    # Keep largest file if multiple
    if sc not in by_sc:
        by_sc[sc] = {}
    if band not in by_sc[sc] or os.path.getsize(p) > os.path.getsize(by_sc[sc][band]):
        by_sc[sc][band] = p

ready_scs = sorted([sc for sc, d in by_sc.items() if all(b in d for b in ("F087", "F146", "F213"))])
print(f"Found {len(ready_scs)} complete 3-band (F087/F146/F213) skycells on disk: {ready_scs}", flush=True)

def find_cat(sc, band_low):
    for d in (W2_CAT, W1_CAT):
        cands = sorted(d.glob(f"*_{sc}_{band_low}_cat.parquet"))
        if cands:
            return cands[0]
    return None

half = 80  # 161x161 px = 8.85" x 8.85"
all_rows = []
top_cache = []  # store cutouts for top candidates

t0 = time.time()
total_deflectors = 0

for sc in ready_scs:
    cat_f146 = find_cat(sc, "f146")
    cat_f087 = find_cat(sc, "f087")
    cat_f213 = find_cat(sc, "f213")
    if not cat_f146:
        print(f"  [{sc}] No F146 catalog found, skipping.", flush=True)
        continue

    df146 = pd.read_parquet(cat_f146)
    # Select bright, compact extended galaxies (potential massive deflectors)
    # Note: fluxfrac_radius_50 is in ARCSECONDS (typical massive LRG at z=0.2-1.0 has r50 ~ 0.15"-1.8")
    sel = df146[
        (df146["is_extended"].fillna(False))
        & (df146["kron_abmag"] > 16.5) & (df146["kron_abmag"] < 22.8)
        & (df146["ellipticity"].fillna(1.0) < 0.48)
        & (df146["fluxfrac_radius_50"].fillna(0.0) > 0.14)
        & (df146["fluxfrac_radius_50"].fillna(999.0) < 1.80)
        & (df146["x_centroid"] > 110) & (df146["x_centroid"] < 4890)
        & (df146["y_centroid"] > 110) & (df146["y_centroid"] < 4890)
    ].copy()

    # Optional color cut via F087/F213 cross-match if available
    if cat_f087 and cat_f213 and len(sel) > 0:
        from scipy.spatial import cKDTree
        df087 = pd.read_parquet(cat_f087, columns=["ra", "dec", "kron_abmag"])
        df213 = pd.read_parquet(cat_f213, columns=["ra", "dec", "kron_abmag"])
        t087 = cKDTree(np.column_stack([df087["ra"].values, df087["dec"].values]))
        t213 = cKDTree(np.column_stack([df213["ra"].values, df213["dec"].values]))
        qpts = np.column_stack([sel["ra"].values, sel["dec"].values])
        d087, i087 = t087.query(qpts, distance_upper_bound=0.5 / 3600.0)
        d213, i213 = t213.query(qpts, distance_upper_bound=0.5 / 3600.0)
        m087 = np.where(np.isfinite(d087), df087["kron_abmag"].values[np.minimum(i087, len(df087) - 1)], np.nan)
        m213 = np.where(np.isfinite(d213), df213["kron_abmag"].values[np.minimum(i213, len(df213) - 1)], np.nan)
        sel["mag_f087"] = m087
        sel["mag_f213"] = m213
        sel["col_087_213"] = m087 - m213
        # Keep red/intermediate galaxies (F087 - F213 > 0.5) or unmatched
        sel = sel[(sel["col_087_213"].isna()) | (sel["col_087_213"] > 0.5)].copy()
    else:
        sel["mag_f087"] = np.nan
        sel["mag_f213"] = np.nan
        sel["col_087_213"] = np.nan

    print(f"  [{sc}] Scanning {len(sel)} candidate red elliptical deflectors...", flush=True)
    if len(sel) == 0:
        continue

    with asdf.open(by_sc[sc]["F087"], memmap=True) as af_b, \
         asdf.open(by_sc[sc]["F146"], memmap=True) as af_g, \
         asdf.open(by_sc[sc]["F213"], memmap=True) as af_r:
        dat_b, wcs_b = af_b["roman"]["data"], af_b["roman"]["meta"]["wcs"]
        dat_g, wcs_g = af_g["roman"]["data"], af_g["roman"]["meta"]["wcs"]
        dat_r, wcs_r = af_r["roman"]["data"], af_r["roman"]["meta"]["wcs"]
        h_img, w_img = dat_r.shape

        for _, row in sel.iterrows():
            ra, dec = float(row["ra"]), float(row["dec"])
            xb, yb = wcs_b.world_to_pixel_values(ra, dec)
            xg, yg = wcs_g.world_to_pixel_values(ra, dec)
            xr, yr = wcs_r.world_to_pixel_values(ra, dec)
            ixb, iyb = int(round(float(xb))), int(round(float(yb)))
            ixg, iyg = int(round(float(xg))), int(round(float(yg)))
            ixr, iyr = int(round(float(xr))), int(round(float(yr)))
            if (min(ixb, iyb, ixg, iyg, ixr, iyr) < half + 5 or
                max(ixb, ixg, ixr) >= w_img - half - 5 or
                max(iyb, iyg, iyr) >= h_img - half - 5):
                continue

            cut_b = np.array(dat_b[iyb - half:iyb + half + 1, ixb - half:ixb + half + 1], dtype=np.float32)
            cut_g = np.array(dat_g[iyg - half:iyg + half + 1, ixg - half:ixg + half + 1], dtype=np.float32)
            cut_r = np.array(dat_r[iyr - half:iyr + half + 1, ixr - half:ixr + half + 1], dtype=np.float32)

            if np.mean(np.isfinite(cut_r)) < 0.95 or np.mean(np.isfinite(cut_b)) < 0.95:
                continue

            total_deflectors += 1
            m = score_lens_candidate(cut_b, cut_g, cut_r, half)
            rec = {
                "skycell": sc,
                "ra": ra,
                "dec": dec,
                "mag_f146": round(float(row["kron_abmag"]), 2),
                "col_087_213": round(float(row["col_087_213"]), 2) if np.isfinite(row["col_087_213"]) else np.nan,
                "r50_px": round(float(row["fluxfrac_radius_50"]), 1),
                "ellip": round(float(row["ellipticity"]), 2),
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
            # Keep top 40 cutouts in memory for contact sheet
            if m["arc_score"] >= 18.0:
                top_cache.append({
                    "rec": rec,
                    "ra": ra,
                    "dec": dec,
                    "cut_b": cut_b,
                    "cut_g": cut_g,
                    "cut_r": cut_r,
                    "metrics": m,
                })

df_res = pd.DataFrame(all_rows).sort_values("arc_score", ascending=False).reset_index(drop=True)
df_res.to_csv(RES / "scan_batch1_candidates.csv", index=False)
print(f"\nBatch 1 complete: {total_deflectors} deflectors scanned across {len(ready_scs)} skycells in {time.time()-t0:.1f}s", flush=True)
print(f"Candidates with arc_score >= 18: {len(top_cache)}", flush=True)
print("\nTop 20 candidates:")
print(df_res.head(20)[["skycell", "ra", "dec", "mag_f146", "col_087_213", "arc_score", "theta_e_arcsec", "ring_span_deg", "tang_ratio", "peak_snr", "has_counter"]].to_string(index=False))

top_cache.sort(key=lambda x: x["rec"]["arc_score"], reverse=True)
for i, item in enumerate(top_cache[:24]):
    item["label"] = f"B1-{i+1:02d}"

if len(top_cache) > 0:
    render_contact_sheet(top_cache[:12], FIG / "contact_batch1_01_12.png", title="Batch 1 (10 Existing Skycells) — Top 1-12 Strong Lens Candidates", half=half, ncols=2)
if len(top_cache) > 12:
    render_contact_sheet(top_cache[12:24], FIG / "contact_batch1_13_24.png", title="Batch 1 (10 Existing Skycells) — Top 13-24 Strong Lens Candidates", half=half, ncols=2)
print("Saved contact sheets to figures/", flush=True)
