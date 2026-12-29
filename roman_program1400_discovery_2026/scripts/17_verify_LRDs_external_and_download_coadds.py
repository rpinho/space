#!/usr/bin/env python3
"""
1. Cross-match LRD-1 (34.832703, -4.313031), LRD-2 (34.844491, -4.363451), LRD-3 (34.890337, -4.413858)
   against MAST Observations (JWST/HST/Spitzer/GALEX), Legacy Survey DR10 (legacysurvey.org), and VizieR/IRSA (Spitzer SERVS/VISTA VIDEO/CatWISE).
2. Download 4 calibrated dithered *_coadd.asdf images of skycell 035m03x47y31 (F087, F129, F146, F213)
   covering BOTH LRD-1 and LRD-2!
"""
import time
import requests
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.mast import Observations

ROOT = Path(".")
IMG_DIR = ROOT / "raw_sources/images_lrd"
IMG_DIR.mkdir(parents=True, exist_ok=True)

lrds = [
    ("LRD-1 (oid=1139)",   34.832703, -4.313031),
    ("LRD-2 (oid=199598)", 34.844491, -4.363451),
    ("LRD-3 (oid=42086)",  34.890337, -4.413858),
]

# 1. Check MAST Observations (JWST, HST, Spitzer, etc.) within 5 arcsec
print("=== 1. MAST Archival Coverage Check (JWST / HST / Spitzer / etc., 5\" cone) ===", flush=True)
for name, ra, dec in lrds:
    try:
        sc = SkyCoord(ra=ra*u.deg, dec=dec*u.deg)
        obs = Observations.query_region(sc, radius=5*u.arcsec)
        if len(obs) > 0:
            colls = pd.Series(list(obs["obs_collection"])).value_counts().to_dict()
            print(f"  {name}: {len(obs)} MAST obs -> {colls}", flush=True)
        else:
            print(f"  {name}: 0 MAST obs", flush=True)
    except Exception as e:
        print(f"  {name}: MAST err {e}", flush=True)

# 2. Check Legacy Survey DR10 viewer / cutout + IRSA CatWISE/Spitzer SERVS via IRSA TAP (timeout=20s)
print("\n=== 2. IRSA TAP Check (Spitzer SERVS / SWIRE / AllWISE / CatWISE, 3\" cone) ===", flush=True)
for name, ra, dec in lrds:
    for tbl, label in [
        ("catwise_2020", "CatWISE2020"),
        ("spitzer.seip_source", "Spitzer_SEIP"),
    ]:
        try:
            adql = (
                f"SELECT TOP 3 * FROM {tbl} "
                f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.00085))=1"
            )
            r = requests.get(
                "https://irsa.ipac.caltech.edu/TAP/sync",
                params={"QUERY": adql, "FORMAT": "json"},
                timeout=20,
            )
            if r.status_code == 200:
                j = r.json()
                rows = j.get("data", [])
                cols = [m["name"] for m in j.get("metadata", [])]
                if rows:
                    d = dict(zip(cols, rows[0]))
                    # Keep key photometric columns
                    sub = {k: v for k, v in d.items() if any(t in k.lower() for t in ["ra", "dec", "mag", "flux", "w1", "w2", "i1", "i2", "ch1", "ch2", "desig", "obj"])}
                    print(f"  {name} {label}: {len(rows)} hit(s) -> {dict(list(sub.items())[:12])}", flush=True)
                else:
                    print(f"  {name} {label}: 0 hits", flush=True)
            else:
                print(f"  {name} {label}: HTTP {r.status_code}", flush=True)
        except Exception as e:
            print(f"  {name} {label}: err {e}", flush=True)

# 3. Check Legacy Survey DR10 optical image cutout (g,r,i,z) & catalog via legacysurvey.org
print("\n=== 3. Legacy Survey DR10 Cutout Check ===", flush=True)
for name, ra, dec in lrds:
    tag = name.split()[0]
    url = f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra:.6f}&dec={dec:.6f}&size=64&layer=ls-dr10&pixscale=0.262"
    try:
        r = requests.get(url, timeout=20)
        if r.status_code == 200 and len(r.content) > 500:
            p = IMG_DIR / f"{tag}_ls_dr10.jpg"
            p.write_bytes(r.content)
            print(f"  {name}: saved {p.name} ({len(r.content)} bytes)", flush=True)
        else:
            print(f"  {name}: LS DR10 HTTP {r.status_code}", flush=True)
    except Exception as e:
        print(f"  {name}: LS DR10 err {e}", flush=True)

# 4. Download 4 calibrated dithered *_coadd.asdf images of 035m03x47y31 (F087, F129, F146, F213)
print("\n=== 4. Downloading 4 dithered calibrated *_coadd.asdf images of 035m03x47y31 ===", flush=True)
coadds_47y31 = [
    "r01400_p_v01061001001030_035m03x47y31_f087",  # 488.7s dithered F087
    "r01400_p_v01072001001030_035m03x47y31_f129",  # 597.0s dithered F129
    "r01400_p_v01062001002003_035m03x47y31_f146",  # 526.0s dithered F146
    "r01400_p_v01075001001030_035m03x47y31_f213",  # 524.5s dithered F213
]
for fs in coadds_47y31:
    fname = f"{fs}_coadd.asdf"
    dest = IMG_DIR / fname
    if dest.exists() and dest.stat().st_size > 1e6:
        print(f"  [CACHED] {fname} ({dest.stat().st_size/1e6:.1f} MB)", flush=True)
        continue
    url = f"https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product?product_name={fs}%2F{fname}"
    t0 = time.time()
    try:
        with requests.get(url, stream=True, timeout=30) as r:
            r.raise_for_status()
            with open(dest, "wb") as f:
                for chunk in r.iter_content(chunk_size=1024*1024):
                    if chunk:
                        f.write(chunk)
        print(f"  [OK] {fname} ({dest.stat().st_size/1e6:.1f} MB in {time.time()-t0:.1f}s)", flush=True)
    except Exception as e:
        print(f"  [ERR] {fname}: {e}", flush=True)
