#!/usr/bin/env python3
"""
Query NOIRLab Astro Data Lab TAP (Legacy Surveys DR10 Tractor) across the
Program 1400 XMM-LSS 5-band footprint (RA 34.0-37.35, Dec -6.65 to -3.0) for
massive red elliptical galaxies (LRGs & cluster BCGs: DEV/SER, mag_z < 19.8,
r - z > 1.2, g - r > 1.1). Rank the 2,174 5-band Program 1400 skycells by
massive-LRG richness to prioritize wide-field strong-lens discovery!
"""
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"

# 1. Load 5-band Program 1400 skycells
df_sky = pd.read_parquet(
    "../roman_program1400_discovery_2026/results/program1400_skycells.parquet"
)
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"([0-9]{3}[pm][0-9]{2}x[0-9]{2}y[0-9]{2})")
sc = (
    df_sky.groupby("skycell_id")
    .agg(
        ra=("ra", "mean"),
        dec=("dec", "mean"),
        n_bands=("optical_element", "nunique"),
        bands=("optical_element", lambda x: ",".join(sorted(set(x)))),
        min_exp=("exposure_time", "min"),
        max_exp=("exposure_time", "max"),
    )
    .reset_index()
)
# Require F087, F146, F213 all present and deep (>= 350s)
has_3 = df_sky[df_sky["optical_element"].isin(["F087", "F146", "F213"])].groupby("skycell_id").agg(
    n3=("optical_element", "nunique"),
    exp_min3=("exposure_time", "min"),
).reset_index()
sc = sc.merge(has_3, on="skycell_id", how="inner")
sc = sc[(sc["n3"] == 3) & (sc["exp_min3"] >= 350.0)].reset_index(drop=True)
print(f"Deep (>=350s) 3-band (F087/F146/F213) Program 1400 skycells: {len(sc)}", flush=True)

# 2. Query NOIRLab Data Lab LS DR10 for massive red ellipticals in XMM-LSS
adql = """
SELECT ls_id, ra, dec, type, mag_g, mag_r, mag_i, mag_z, mag_w1, shape_r
FROM ls_dr10.tractor
WHERE ra BETWEEN 34.0 AND 37.35
  AND dec BETWEEN -6.65 AND -3.0
  AND type IN ('DEV', 'SER')
  AND mag_z > 15.0 AND mag_z < 19.6
  AND (mag_r - mag_z) > 1.25
  AND (mag_g - mag_r) > 1.05
  AND brick_primary = 1
"""
print("Querying NOIRLab Data Lab LS DR10 for massive red ellipticals in XMM-LSS...", flush=True)
r = requests.get(
    "https://datalab.noirlab.edu/tap/sync",
    params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
    timeout=30,
)
r.raise_for_status()
lrg_path = RAW / "ls_dr10_xmmlss_massive_lrgs.csv"
lrg_path.write_text(r.text)
df_lrg = pd.read_csv(lrg_path)
print(f"Retrieved {len(df_lrg)} massive red elliptical galaxies (z-mag < 19.6, r-z > 1.25, g-r > 1.05)!", flush=True)

# 3. Assign each LRG to its nearest deep 3-band skycell (within 110")
cos_dec = np.cos(np.radians(-4.8))
tree = cKDTree(np.column_stack([sc["ra"].values * cos_dec, sc["dec"].values]))
dists, idxs = tree.query(
    np.column_stack([df_lrg["ra"].values * cos_dec, df_lrg["dec"].values]),
    distance_upper_bound=110.0 / 3600.0,
)
valid = np.isfinite(dists)
df_lrg["skycell_id"] = np.where(valid, sc["skycell_id"].values[np.minimum(idxs, len(sc) - 1)], "")
df_lrg = df_lrg[df_lrg["skycell_id"] != ""].reset_index(drop=True)
df_lrg.to_csv(lrg_path, index=False)

# Count LRGs per skycell (weight brighter mag_z < 18.8 double for galaxy clusters/BCGs!)
df_lrg["weight"] = np.where(df_lrg["mag_z"] < 18.8, 2.0, 1.0)
counts = df_lrg.groupby("skycell_id").agg(
    n_lrgs=("ls_id", "count"),
    n_bright=("mag_z", lambda x: (x < 18.8).sum()),
    lrg_weight=("weight", "sum"),
).reset_index()

ranked = sc.merge(counts, on="skycell_id", how="left").fillna({"n_lrgs": 0, "n_bright": 0, "lrg_weight": 0})
ranked = ranked.sort_values(["lrg_weight", "n_lrgs", "exp_min3"], ascending=False).reset_index(drop=True)
ranked.to_csv(RES / "top_lrg_skycells.csv", index=False)
print("\nTop 25 most massive-LRG-rich skycells in Program 1400 XMM-LSS:")
print(ranked.head(25)[["skycell_id", "ra", "dec", "n_lrgs", "n_bright", "lrg_weight", "exp_min3"]].to_string(index=False))
