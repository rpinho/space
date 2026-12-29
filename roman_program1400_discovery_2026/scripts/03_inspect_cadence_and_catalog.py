#!/usr/bin/env python3
"""Inspect Program 1400 multi-epoch cadence and a sample skycell *_cat.parquet schema."""
from pathlib import Path
import pandas as pd
import numpy as np
from astroquery.mast import MastMissions

ROOT = Path(".")
df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_l2 = pd.read_parquet(ROOT / "results/program1400_l2.parquet")

df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
df_sky["dt"] = pd.to_datetime(df_sky["exposure_start_time"], utc=True)

# Summarize skycells by number of unique filters, number of total rows, and time span
agg = df_sky.groupby("skycell_id").agg(
    n_rows=("fileSetName", "count"),
    n_filters=("optical_element", "nunique"),
    filters=("optical_element", lambda s: ",".join(sorted(s.unique()))),
    t_min=("dt", "min"),
    t_max=("dt", "max"),
    ra=("ra", "mean"),
    dec=("dec", "mean"),
).reset_index()
agg["span_days"] = (agg["t_max"] - agg["t_min"]).dt.total_seconds() / 86400.0

print("=== Top 20 richest skycells (most epochs + filters + span) ===")
rich = agg.sort_values(["n_rows", "n_filters", "span_days"], ascending=False)
print(rich.head(20).to_string(index=False))

# Also check within a single filter (e.g. F158, F146, F129, F213) which skycells have >=4 epochs spanning >1 day
by_sf = df_sky.groupby(["skycell_id", "optical_element"]).agg(
    n_epochs=("fileSetName", "count"),
    t_min=("dt", "min"),
    t_max=("dt", "max"),
    ra=("ra", "mean"),
    dec=("dec", "mean"),
).reset_index()
by_sf["span_days"] = (by_sf["t_max"] - by_sf["t_min"]).dt.total_seconds() / 86400.0
print("\n=== Top 20 single-filter multi-epoch (skycell, filter) pairs ===")
print(by_sf.sort_values(["n_epochs", "span_days"], ascending=False).head(20).to_string(index=False))

# Check what time spans exist for >=2 epochs in same filter
multi = by_sf[by_sf["n_epochs"] >= 2]
print(f"\nMulti-epoch (skycell, filter) pairs: {len(multi)}")
print("Span days quantiles:", multi["span_days"].quantile([0, 0.25, 0.5, 0.75, 0.9, 0.99, 1.0]).to_dict())

# Download 1 sample cat.parquet via MastMissions to inspect schema
roman = MastMissions(mission="roman_wfi")
roman.TIMEOUT = 30
sample_fs = rich.iloc[0]["skycell_id"]
sample_rows = df_sky[df_sky["skycell_id"] == sample_fs].sort_values("dt")
print(f"\n=== Detailed epochs for richest skycell {sample_fs} ===")
print(sample_rows[["fileSetName", "optical_element", "exposure_time", "exposure_start_time", "pass", "segment"]].to_string(index=False))

# Fetch product list for first 1 row of this skycell
one_q = roman.query_criteria(fileSetName=sample_rows.iloc[0]["fileSetName"])
prods = roman.get_product_list(one_q)
pdf = prods.to_pandas()
print("\n=== Products for 1 skycell ===")
print(pdf[["filename", "type", "size", "uri"]].to_string(index=False))

# Download just the cat.parquet
cat_prod = prods[prods["filename"].str.endswith("_cat.parquet") if hasattr(prods["filename"], "str") else [str(f).endswith("_cat.parquet") for f in prods["filename"]]]
dl = roman.download_products(cat_prod, download_dir=str(ROOT / "raw_sources"))
print("\nDownloaded:", dl)
local_path = dl["Local Path"][0]
cat = pd.read_parquet(local_path)
print(f"\n=== Sample catalog: {local_path} ({len(cat)} sources, {len(cat.columns)} columns) ===")
print("Columns:", list(cat.columns))
print("\nFirst 3 rows (transposed):")
print(cat.head(3).T.head(45).to_string())
