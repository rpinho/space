#!/usr/bin/env python3
"""Download *_cat.parquet catalogs for the 6 richest contiguous multi-epoch skycells in Program 1400."""
import time
from pathlib import Path
import pandas as pd
from astroquery.mast import MastMissions

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
CAT_DIR.mkdir(parents=True, exist_ok=True)

df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
df_sky["dt"] = pd.to_datetime(df_sky["exposure_start_time"], utc=True)

# Pick a contiguous 6-skycell block of the richest multi-epoch skycells
target_skycells = [
    "035m03x47y32",
    "035m03x47y33",
    "035m03x47y31",
    "035m03x46y31",
    "035m03x46y30",
    "035m03x48y32",
]
sub = df_sky[df_sky["skycell_id"].isin(target_skycells)].copy().sort_values(["skycell_id", "dt"])
print(f"Target skycells: {len(target_skycells)}, total epoch-filter rows: {len(sub)}", flush=True)
print(sub.groupby(["skycell_id", "optical_element"]).size().unstack(fill_value=0), flush=True)

roman = MastMissions(mission="roman_wfi")
roman.TIMEOUT = 30

# Query product lists in batches of 30 fileSetNames
fs_list = sub["fileSetName"].unique().tolist()
all_prods = []
for i in range(0, len(fs_list), 30):
    batch = fs_list[i:i+30]
    t0 = time.time()
    q = roman.query_criteria(fileSetName=batch, limit=5000)
    p = roman.get_product_list(q)
    # Filter only _cat.parquet
    mask = [str(f).endswith("_cat.parquet") for f in p["filename"]]
    p_cat = p[mask]
    all_prods.append(p_cat)
    print(f"Batch {i//30+1}: {len(batch)} datasets -> {len(p_cat)} cat.parquet ({time.time()-t0:.1f}s)", flush=True)

from astropy.table import vstack
prods_cat = vstack(all_prods)
total_mb = sum(prods_cat["size"]) / 1e6
print(f"\nTotal cat.parquet files: {len(prods_cat)}, total size: {total_mb:.1f} MB", flush=True)

# Save product table for provenance
prods_cat.to_pandas().to_parquet(ROOT / "results/target_catalog_products.parquet", index=False)

# Download all cat.parquet files
t0 = time.time()
dl = roman.download_products(prods_cat, download_dir=str(CAT_DIR))
print(f"Downloaded {len(dl)} files in {time.time()-t0:.1f}s", flush=True)
dl_df = dl.to_pandas()
print(dl_df["Status"].value_counts().to_dict(), flush=True)
dl_df.to_parquet(ROOT / "results/downloaded_catalogs.parquet", index=False)
