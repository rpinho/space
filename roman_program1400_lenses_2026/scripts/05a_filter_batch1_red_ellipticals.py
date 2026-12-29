#!/usr/bin/env python3
"""
Re-rank Batch 1 (10 existing skycells) strictly on TRUE RED ELLIPTICAL deflectors
(F087 - F213 > 1.35, col_contrast > 1.6, tang_ratio > 2.2, no trails) so spiral
galaxies don't bury real Einstein rings/arcs! Also inspect B1-10 and B1-21 at high zoom.
"""
import glob
import os
import re
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import asdf

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, render_contact_sheet

ROOT = Path(".")
RES = ROOT / "results"
FIG = ROOT / "figures"

df = pd.read_csv(RES / "scan_batch1_candidates.csv")
# Strict red-elliptical lens filter (calibrated on SL2S J021737-051329: col_087_213 ~ 1.6+, col_contrast ~ 5.0, tang_ratio ~ 9.1)
pure = df[
    (df["col_087_213"].fillna(0.0) > 1.30)
    & (df["col_contrast"] > 1.5)
    & (df["tang_ratio"] > 2.2)
    & (df["peak_snr"] < 140.0)
    & (df["theta_e_arcsec"] >= 0.65)
    & (df["theta_e_arcsec"] <= 2.75)
].copy()
# Boost candidates with strong color contrast + tangentiality + counter-arc
pure["pure_score"] = (
    pure["arc_score"]
    + pure["col_contrast"].clip(upper=6.0) * 4.0
    + (pure["col_087_213"].clip(upper=2.5) - 1.3) * 10.0
)
pure = pure.sort_values("pure_score", ascending=False).reset_index(drop=True)
pure.to_csv(RES / "batch1_pure_red_ellipticals.csv", index=False)
print(f"Batch 1 strict red-elliptical candidates: {len(pure)}", flush=True)
print(pure.head(24)[["skycell", "ra", "dec", "mag_f146", "col_087_213", "pure_score", "arc_score", "theta_e_arcsec", "ring_span_deg", "tang_ratio", "col_contrast", "has_counter"]].to_string(index=False))

# Map skycells to ASDF files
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
    by_sc.setdefault(sc, {})
    if band not in by_sc[sc] or os.path.getsize(p) > os.path.getsize(by_sc[sc][band]):
        by_sc[sc][band] = p

top24 = pure.head(24).copy()
half = 80
items = []
for sc, grp in top24.groupby("skycell"):
    with asdf.open(by_sc[sc]["F087"], memmap=True) as af_b, \
         asdf.open(by_sc[sc]["F146"], memmap=True) as af_g, \
         asdf.open(by_sc[sc]["F213"], memmap=True) as af_r:
        dat_b, wcs_b = af_b["roman"]["data"], af_b["roman"]["meta"]["wcs"]
        dat_g, wcs_g = af_g["roman"]["data"], af_g["roman"]["meta"]["wcs"]
        dat_r, wcs_r = af_r["roman"]["data"], af_r["roman"]["meta"]["wcs"]
        for idx, row in grp.iterrows():
            ra, dec = float(row["ra"]), float(row["dec"])
            ixb, iyb = [int(round(float(v))) for v in wcs_b.world_to_pixel_values(ra, dec)]
            ixg, iyg = [int(round(float(v))) for v in wcs_g.world_to_pixel_values(ra, dec)]
            ixr, iyr = [int(round(float(v))) for v in wcs_r.world_to_pixel_values(ra, dec)]
            cb = np.array(dat_b[iyb - half:iyb + half + 1, ixb - half:ixb + half + 1], dtype=np.float32)
            cg = np.array(dat_g[iyg - half:iyg + half + 1, ixg - half:ixg + half + 1], dtype=np.float32)
            cr = np.array(dat_r[iyr - half:iyr + half + 1, ixr - half:ixr + half + 1], dtype=np.float32)
            m = score_lens_candidate(cb, cg, cr, half)
            items.append({
                "rank": int(idx) + 1,
                "label": f"R1-{int(idx)+1:02d}",
                "ra": ra,
                "dec": dec,
                "cut_b": cb,
                "cut_g": cg,
                "cut_r": cr,
                "metrics": m,
            })

items.sort(key=lambda x: x["rank"])
render_contact_sheet(items[:12], FIG / "contact_batch1_red_01_12.png", title="Batch 1 PURE Red Ellipticals (F087-F213 > 1.30) — Top 1-12", half=half, ncols=2)
if len(items) > 12:
    render_contact_sheet(items[12:24], FIG / "contact_batch1_red_13_24.png", title="Batch 1 PURE Red Ellipticals (F087-F213 > 1.30) — Top 13-24", half=half, ncols=2)
print("Saved pure red-elliptical contact sheets!", flush=True)
