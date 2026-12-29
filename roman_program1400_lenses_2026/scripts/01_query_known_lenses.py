#!/usr/bin/env python3
"""
Step 1: Query VizieR CfA Harvard mirror for ALL known strong gravitational lenses
inside the Roman Program 1400 XMM-LSS 5-band footprint (RA 33.8-37.6, Dec -7.0 to -2.8).
Also download the positive-control skycell 035m06x53y59 (SL2S J021737-051329)
in F087, F146, F213.
"""
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"
IMG = RAW / "images"
IMG.mkdir(parents=True, exist_ok=True)

# 1. Load Program 1400 skycells
df_sky = pd.read_parquet(
    "../roman_program1400_discovery_2026/results/program1400_skycells.parquet"
)
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"([0-9]{3}[pm][0-9]{2}x[0-9]{2}y[0-9]{2})")
sc_5band = (
    df_sky.groupby("skycell_id")
    .agg(
        ra=("ra", "mean"),
        dec=("dec", "mean"),
        n_bands=("optical_element", "nunique"),
        bands=("optical_element", lambda x: ",".join(sorted(set(x)))),
        max_exp=("exposure_time", "max"),
    )
    .reset_index()
)
sc_5band = sc_5band[sc_5band["n_bands"] >= 3].copy().reset_index(drop=True)
print(f"Program 1400 >=3-band skycells: {len(sc_5band)}", flush=True)

# 2. Query VizieR CfA Harvard mirror for major strong lens catalogs in XMM-LSS
center = SkyCoord(ra=35.7 * u.deg, dec=-4.85 * u.deg)
v = Vizier(columns=["*"], row_limit=2000, timeout=25, vizier_server="vizier.cfa.harvard.edu")

viz_catalogs = [
    ("J/ApJ/749/38", "SL2S_More2012"),
    ("J/ApJ/777/97", "SL2S_Sonnenfeld2013"),
    ("J/ApJ/777/98", "SL2S_Sonnenfeld2013b"),
    ("J/PASJ/70/S29", "SuGOHI_I_Sonnenfeld2018"),
    ("J/ApJ/867/107", "SuGOHI_II_Wong2018"),
    ("J/A+A/636/A87", "SuGOHI_IV_Chan2020"),
    ("J/MNRAS/495/1291", "SuGOHI_V_Jaelani2020"),
    ("J/A+A/642/A148", "SuGOHI_VI_Sonnenfeld2020"),
    ("J/MNRAS/535/1625", "SuGOHI_X_Jaelani2024"),
    ("J/ApJ/894/78", "DESI_Huang2020"),
    ("J/ApJ/909/27", "DESI_Huang2021"),
    ("J/ApJS/274/16", "DESI_Storfer2024"),
    ("J/A+A/644/A163", "HSC_Canameras2020"),
    ("J/A+A/653/L6", "HSC_Canameras2021"),
    ("J/MNRAS/512/5960", "HSC_Shu2022"),
    ("J/A+A/668/A73", "HSC_Canameras2022"),
]

all_known = []
for cat_id, label in viz_catalogs:
    try:
        res = v.query_region(center, width=4.0 * u.deg, height=4.2 * u.deg, catalog=cat_id)
        cnt = 0
        for tname in res.keys():
            tbl = res[tname]
            # Find RA/Dec columns
            ra_col = next((c for c in ["RAJ2000", "_RAJ2000", "RA_ICRS", "RAdeg", "RA"] if c in tbl.colnames), None)
            dec_col = next((c for c in ["DEJ2000", "_DEJ2000", "DE_ICRS", "DEdeg", "DE"] if c in tbl.colnames), None)
            name_col = next((c for c in ["Name", "SL2S", "ID", "Lens", "Object", "HSC"] if c in tbl.colnames), None)
            if not ra_col or not dec_col:
                continue
            for row in tbl:
                try:
                    ra_v = float(row[ra_col])
                    dec_v = float(row[dec_col])
                except Exception:
                    continue
                if not (33.8 <= ra_v <= 37.6 and -7.0 <= dec_v <= -2.8):
                    continue
                nm = str(row[name_col]) if name_col else f"{label}_{cnt}"
                all_known.append({"name": nm, "ra": ra_v, "dec": dec_v, "catalog": label, "table": tname})
                cnt += 1
        print(f"  {label} ({cat_id}): {cnt} lenses in XMM-LSS", flush=True)
    except Exception as e:
        print(f"  {label} ({cat_id}): ERR {type(e).__name__}: {e}", flush=True)

# Ensure SL2S J021737-051329 is included
all_known.append({"name": "SL2S J021737-051329", "ra": 34.4048, "dec": -5.2249, "catalog": "SL2S_control", "table": "manual"})

with open(RAW / "known_lenses_raw.json", "w") as f:
    json.dump(all_known, f, indent=2)

df_k = pd.DataFrame(all_known).dropna(subset=["ra", "dec"]).reset_index(drop=True)
keep = []
used = np.zeros(len(df_k), dtype=bool)
for i in range(len(df_k)):
    if used[i]:
        continue
    dra = (df_k["ra"].values - df_k.loc[i, "ra"]) * np.cos(np.radians(df_k.loc[i, "dec"]))
    ddec = df_k["dec"].values - df_k.loc[i, "dec"]
    sep_arcsec = np.hypot(dra, ddec) * 3600.0
    grp = np.where(sep_arcsec < 5.0)[0]
    used[grp] = True
    cats = ",".join(sorted(set(df_k.loc[grp, "catalog"])))
    names = "; ".join(dict.fromkeys(df_k.loc[grp, "name"].astype(str)))
    sc_dist = np.hypot(
        (sc_5band["ra"].values - df_k.loc[i, "ra"]) * np.cos(np.radians(df_k.loc[i, "dec"])),
        sc_5band["dec"].values - df_k.loc[i, "dec"],
    ) * 3600.0
    best_idx = int(np.argmin(sc_dist))
    keep.append({
        "name": names,
        "ra": df_k.loc[i, "ra"],
        "dec": df_k.loc[i, "dec"],
        "catalogs": cats,
        "nearest_skycell": sc_5band.loc[best_idx, "skycell_id"],
        "skycell_sep_arcsec": round(float(sc_dist[best_idx]), 1),
        "in_footprint": bool(sc_dist[best_idx] < 130.0),
        "bands": sc_5band.loc[best_idx, "bands"],
    })

df_dedup = pd.DataFrame(keep)
df_dedup.to_csv(RAW / "known_lenses_xmmlss.csv", index=False)
in_fp = df_dedup[df_dedup["in_footprint"]].reset_index(drop=True)
print(f"\nDeduplicated known lenses in XMM-LSS: {len(df_dedup)} ({len(in_fp)} inside >=3-band Program 1400 skycells)", flush=True)
print(in_fp[["name", "ra", "dec", "catalogs", "nearest_skycell", "skycell_sep_arcsec"]].head(30).to_string(index=False))

# 3. Download positive-control skycell 035m06x53y59 (SL2S J021737-051329) in F087, F146, F213
print("\nDownloading positive-control skycell 035m06x53y59 (SL2S J021737-051329) in F087, F146, F213...", flush=True)
BASE_URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"
session = requests.Session()
plan = []
for band in ["F087", "F146", "F213"]:
    sub = df_sky[(df_sky["skycell_id"] == "035m06x53y59") & (df_sky["optical_element"] == band)].sort_values("exposure_time", ascending=False)
    if len(sub) > 0:
        fs = sub.iloc[0]["fileSetName"]
        dst = IMG / f"{fs}_coadd.asdf"
        plan.append((fs, dst, sub.iloc[0]["exposure_time"]))
        print(f"  Planned {band}: {fs} (exp={sub.iloc[0]['exposure_time']:.1f}s)", flush=True)

def dl_one(item):
    fs, dst, exp = item
    fname = f"{fs}_coadd.asdf"
    if dst.exists() and dst.stat().st_size > 1e7:
        return ("CACHE", fname, dst.stat().st_size)
    url = f"{BASE_URL}?product_name={fs}/{fname}"
    for attempt in range(2):
        try:
            r = session.get(url, timeout=30, stream=True)
            if r.status_code == 200:
                tmp = dst.with_suffix(".tmp")
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1048576):
                        if chunk:
                            f.write(chunk)
                if tmp.stat().st_size > 1e7:
                    tmp.rename(dst)
                    return ("OK", fname, dst.stat().st_size)
                tmp.unlink(missing_ok=True)
        except Exception as e:
            if attempt == 1:
                return (f"ERR:{type(e).__name__}", fname, 0)
        time.sleep(1.0)
    return ("FAIL", fname, 0)

t0 = time.time()
with ThreadPoolExecutor(max_workers=3) as ex:
    for fut in as_completed([ex.submit(dl_one, p) for p in plan]):
        st, fn, sz = fut.result()
        print(f"  [{st}] {fn} ({sz/1e6:.1f} MB) [{time.time()-t0:.1f}s]", flush=True)
