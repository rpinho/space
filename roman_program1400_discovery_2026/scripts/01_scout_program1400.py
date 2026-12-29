#!/usr/bin/env python3
"""Scout NASA Roman WFI Program 1400 (XMM-LSS) on STScI MAST."""
import json
from pathlib import Path
from astroquery.mast import MastMissions
import pandas as pd

OUT_DIR = Path("./results")
OUT_DIR.mkdir(parents=True, exist_ok=True)

roman = MastMissions(mission="roman_wfi")

# First inspect available columns
cols = roman.get_column_list()
print(f"Available columns ({len(cols)}):")
col_names = list(cols["name"]) if "name" in cols.colnames else list(cols[cols.colnames[0]])
print(col_names[:40])
if len(col_names) > 40:
    print(col_names[40:80])
if len(col_names) > 80:
    print(col_names[80:])

# Find program column name
prog_cols = [c for c in col_names if "prog" in c.lower() or "prop" in c.lower()]
print("Program-like columns:", prog_cols)

# Query Program 1400
for pc in prog_cols:
    try:
        res = roman.query_criteria(**{pc: "1400"})
        print(f"Query {pc}='1400' -> {len(res)} rows")
        if len(res) > 0:
            break
    except Exception as e:
        print(f"Query {pc}='1400' failed: {e}")
        try:
            res = roman.query_criteria(**{pc: 1400})
            print(f"Query {pc}=1400 -> {len(res)} rows")
            if len(res) > 0:
                break
        except Exception as e2:
            print(f"Query {pc}=1400 failed: {e2}")

if "res" in dir() and len(res) > 0:
    df = res.to_pandas()
    df.to_parquet(OUT_DIR / "program1400_obs.parquet", index=False)
    print("\n--- Summary of Program 1400 ---")
    print("Total rows:", len(df))
    print("Columns in result:", list(df.columns))
    for col in ["element", "opt_elem", "filter", "detector", "data_type", "productLevel", "calib_level", "targname", "target_name", "obs_type", "exposure_type", "exptype"]:
        if col in df.columns:
            print(f"\nValue counts for {col}:")
            print(df[col].value_counts(dropna=False).head(25))
    for col in df.columns:
        if any(k in col.lower() for k in ["time", "date", "mjd", "ra", "dec", "exp", "filt", "elem", "det", "level", "cat", "file", "uri"]):
            s = df[col].dropna()
            if len(s) > 0:
                print(f"  {col}: n={len(s)}, min={s.min()}, max={s.max()}, sample={s.iloc[0]}")
    # Sample products for first 5 observations
    print("\n--- Sampling products for first 5 observations ---")
    prods = roman.get_product_list(res[:5])
    pdf = prods.to_pandas()
    print(f"Products for 5 obs: {len(pdf)} rows")
    print("Product columns:", list(pdf.columns))
    for c in ["productType", "productSubGroupDescription", "description", "calib_level", "type"]:
        if c in pdf.columns:
            print(f"  {c}:", pdf[c].value_counts(dropna=False).to_dict())
    if "size" in pdf.columns:
        print("  size summary (MB):", (pdf["size"] / 1e6).describe().to_dict())
    print("\nFirst 10 product filenames & sizes:")
    cols_show = [c for c in ["filename", "productFilename", "size", "calib_level", "productSubGroupDescription", "description", "uri", "dataURI"] if c in pdf.columns]
    print(pdf[cols_show].head(15).to_string())
