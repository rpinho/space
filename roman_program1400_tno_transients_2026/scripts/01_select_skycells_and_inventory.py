#!/usr/bin/env python3
"""
Step 1: Inventory 035m06 multi-epoch dithered (>=350s) skycells across Passes 61, 62, 63, 72, 73, 75, 76
and select a contiguous 4-band multi-epoch block for:
  - Track A: Multi-epoch moving-object (TNO/KBO 0.5-5"/hr) catalog + pixel search
  - Track B: 4-band PSF-matched pixel difference-imaging fast IR transient search
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)

df = pd.read_parquet(ROOT / "mast_passes_summary.parquet")
df["exp"] = pd.to_numeric(df["exposure_time"], errors="coerce")
df["skycell_id"] = df["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
df["prefix"] = df["skycell_id"].str[:6]
df["sx"] = df["skycell_id"].str.extract(r"x(\d{2})y").astype(float)
df["sy"] = df["skycell_id"].str.extract(r"y(\d{2})$").astype(float)

# Strictly dithered (>=350s) in 035m06
d06 = df[(df["prefix"] == "035m06") & (df["exp"] >= 350.0)].copy()
print(f"035m06 strictly dithered (>=350s) rows: {len(d06)}")
print("By filter & pass:")
print(d06.groupby(["optical_element", "pass"]).size())

# Count distinct passes per filter per skycell
piv = d06.pivot_table(index="skycell_id", columns="optical_element", values="pass", aggfunc="nunique", fill_value=0)
tot = d06.groupby("skycell_id").agg(
    n_tot=("fileSetName", "count"),
    n_passes=("pass", "nunique"),
    sx=("sx", "first"),
    sy=("sy", "first"),
    ra=("ra", "median"),
    dec=("dec", "median"),
    t_min=("exposure_start_time", "min"),
    t_max=("exposure_start_time", "max"),
)
summary = tot.join(piv).reset_index()

# Require >=2 distinct passes in at least 3 bands (and ideally all 4: F087, F129, F146, F213)
for col in ["F087", "F106", "F129", "F146", "F213"]:
    if col not in summary.columns:
        summary[col] = 0

m4 = summary[(summary["F087"] >= 2) & (summary["F129"] >= 2) & (summary["F146"] >= 2) & (summary["F213"] >= 2)]
m3 = summary[((summary["F087"] >= 2).astype(int) + (summary["F129"] >= 2).astype(int) +
              (summary["F146"] >= 2).astype(int) + (summary["F213"] >= 2).astype(int)) >= 3]
print(f"\nSkycells with >=2 passes in ALL 4 bands (F087,F129,F146,F213): {len(m4)}")
print(f"Skycells with >=2 passes in >=3 of 4 bands: {len(m3)}")

# Check where 98au-object (RA=35.129673, Dec=-5.633402) sits!
summary["d_98au_arcmin"] = np.hypot((summary["ra"] - 35.129673) * np.cos(np.deg2rad(-5.633402)), summary["dec"] - (-5.633402)) * 60.0
print("\nClosest skycells to 98au-object (RA=35.1297, Dec=-5.6334):")
print(summary.sort_values("d_98au_arcmin").head(6)[["skycell_id", "ra", "dec", "n_tot", "n_passes", "F087", "F129", "F146", "F213", "d_98au_arcmin"]].to_string(index=False))

# Check Skydex objects overlap in 035m06
sk = pd.read_csv(ROOT / "raw_sources/skydex_objects.csv")
print(f"\nTotal Skydex objects in cached CSV: {len(sk)}")
if len(m4) > 0:
    print("\nTop 4-band >=2-pass skycells:")
    print(m4.sort_values(["n_tot", "n_passes"], ascending=False).head(15)[["skycell_id", "sx", "sy", "ra", "dec", "n_tot", "n_passes", "F087", "F129", "F146", "F213"]].to_string(index=False))
else:
    print("\nTop >=3-band >=2-pass skycells:")
    print(m3.sort_values(["n_tot", "n_passes"], ascending=False).head(15)[["skycell_id", "sx", "sy", "ra", "dec", "n_tot", "n_passes", "F087", "F129", "F146", "F213"]].to_string(index=False))

summary.to_csv(RES / "035m06_skycell_inventory.csv", index=False)
