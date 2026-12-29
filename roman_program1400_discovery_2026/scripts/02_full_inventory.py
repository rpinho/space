#!/usr/bin/env python3
"""Fast bounded MAST inventory for Roman WFI Program 1400 (timeout=30s)."""
import sys
import time
from pathlib import Path
import pandas as pd
from astroquery.mast import MastMissions

OUT_DIR = Path("./results")
roman = MastMissions(mission="roman_wfi")
roman.TIMEOUT = 30

# First check a 10-row sample of productLevel=2 to see exact column values
print("=== Sample productLevel=2 ===", flush=True)
r2_samp = roman.query_criteria(
    program="1400", productLevel="2", limit=10,
    select_cols=["fileSetName", "dataset_category", "productLevel", "optical_element",
                 "detector", "exposure_time", "exposure_start_time", "ra", "dec", "visit", "pass", "segment"]
)
print(r2_samp.to_pandas().to_string(), flush=True)

filters = ["F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213"]
cols_l2 = ["fileSetName", "productLevel", "optical_element", "detector",
           "exposure_time", "exposure_start_time", "ra", "dec", "visit", "pass", "segment"]
cols_sky = ["fileSetName", "dataset_category", "productLevel", "optical_element",
            "exposure_time", "exposure_start_time", "ra", "dec", "pass", "segment"]

all_l2 = []
all_sky = []

for filt in filters:
    t0 = time.time()
    try:
        r2 = roman.query_criteria(
            program="1400", optical_element=filt, productLevel="2",
            limit=5000, select_cols=cols_l2
        )
        n2 = len(r2)
        print(f"L2 {filt}: {n2} rows ({time.time()-t0:.1f}s)", flush=True)
        if n2 > 0:
            all_l2.append(r2.to_pandas())
    except Exception as e:
        print(f"L2 {filt}: ERR {e} ({time.time()-t0:.1f}s)", flush=True)

    t1 = time.time()
    try:
        r3 = roman.query_criteria(
            program="1400", optical_element=filt, dataset_category="skycell",
            limit=5000, select_cols=cols_sky
        )
        n3 = len(r3)
        print(f"Skycell {filt}: {n3} rows ({time.time()-t1:.1f}s)", flush=True)
        if n3 > 0:
            all_sky.append(r3.to_pandas())
    except Exception as e:
        print(f"Skycell {filt}: ERR {e} ({time.time()-t1:.1f}s)", flush=True)

if all_l2:
    df_l2 = pd.concat(all_l2, ignore_index=True)
    df_l2.to_parquet(OUT_DIR / "program1400_l2.parquet", index=False)
    print(f"\n=== TOTAL L2: {len(df_l2)} ===", flush=True)
    print("Filters:", df_l2["optical_element"].value_counts().to_dict(), flush=True)
    print("Detectors:", df_l2["detector"].value_counts(dropna=False).to_dict(), flush=True)
    print("Time range:", df_l2["exposure_start_time"].min(), "->", df_l2["exposure_start_time"].max(), flush=True)
    print("By date:", df_l2["exposure_start_time"].astype(str).str.slice(0, 10).value_counts().sort_index().to_dict(), flush=True)

if all_sky:
    df_sky = pd.concat(all_sky, ignore_index=True)
    df_sky.to_parquet(OUT_DIR / "program1400_skycells.parquet", index=False)
    print(f"\n=== TOTAL SKYCELLS: {len(df_sky)} ===", flush=True)
    print("Filters:", df_sky["optical_element"].value_counts().to_dict(), flush=True)
    print("Time range:", df_sky["exposure_start_time"].min(), "->", df_sky["exposure_start_time"].max(), flush=True)
    df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
    print("Unique skycell_ids:", df_sky["skycell_id"].nunique(), flush=True)
    print("By date:", df_sky["exposure_start_time"].astype(str).str.slice(0, 10).value_counts().sort_index().to_dict(), flush=True)
    fcounts = df_sky.groupby("skycell_id")["optical_element"].nunique()
    print("Unique filters per skycell_id:", fcounts.value_counts().sort_index().to_dict(), flush=True)
    ecounts = df_sky.groupby(["skycell_id", "optical_element"]).size()
    print("Epochs per (skycell_id, filter):", ecounts.value_counts().sort_index().to_dict(), flush=True)
