#!/usr/bin/env python3
"""
Cross-match LRD-1 (34.832703, -4.313031) and LRD-2 (34.844491, -4.363451)
using live mirrors: VizieR CfA Harvard mirror, NOIRLab Astro Data Lab TAP (LS DR10 + CatWISE2020 + DES DR2), and MAST Catalogs!
"""
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier
from astroquery.mast import Catalogs

targets = [
    ("LRD-1", 34.832703, -4.313031),
    ("LRD-2", 34.844491, -4.363451),
]

# 1. VizieR CfA Harvard mirror (timeout=20s)
print("=== 1. VizieR CfA Harvard Mirror (2.5\" radius) ===", flush=True)
v = Vizier(row_limit=5, timeout=20, vizier_server="vizier.cfa.harvard.edu")
for name, ra, dec in targets:
    try:
        sc = SkyCoord(ra=ra*u.deg, dec=dec*u.deg)
        cats = v.query_region(sc, radius=2.5*u.arcsec)
        print(f"  {name}: {len(cats)} VizieR catalog(s) matched within 2.5\":", flush=True)
        for cname in list(cats.keys())[:25]:
            tbl = cats[cname]
            row0 = {col: str(tbl[col][0]) for col in tbl.colnames[:8]}
            print(f"    - {cname} (n={len(tbl)}): {row0}", flush=True)
    except Exception as e:
        print(f"  {name}: VizieR CfA err {e}", flush=True)

# 2. NOIRLab Astro Data Lab TAP (LS DR10 Tractor + CatWISE2020)
print("\n=== 2. NOIRLab Astro Data Lab TAP (LS DR10 Tractor & CatWISE2020, 3\" radius) ===", flush=True)
dl_url = "https://datalab.noirlab.edu/tap/sync"
for name, ra, dec in targets:
    for tbl, cols in [
        ("ls_dr10.tractor", "ls_id, type, ra, dec, mag_g, mag_r, mag_i, mag_z, mag_w1, mag_w2, snr_z, snr_w1, snr_w2"),
        ("catwise2020.main", "source_id, ra, dec, w1mpro, w2mpro, w1snr, w2snr, pmra, pmdec"),
    ]:
        try:
            adql = (
                f"SELECT TOP 3 {cols} FROM {tbl} "
                f"WHERE q3c_radial_query(ra, dec, {ra}, {dec}, 0.00085)"
            )
            r = requests.get(dl_url, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": adql}, timeout=20)
            if r.status_code == 200:
                j = r.json()
                rows = j.get("data", [])
                cnames = [m["name"] for m in j.get("metadata", [])]
                if rows:
                    print(f"  {name} {tbl}: {len(rows)} hit(s) -> {dict(zip(cnames, rows[0]))}", flush=True)
                else:
                    print(f"  {name} {tbl}: 0 hits", flush=True)
            else:
                print(f"  {name} {tbl}: HTTP {r.status_code}", flush=True)
        except Exception as e:
            print(f"  {name} {tbl}: err {e}", flush=True)

# 3. MAST Catalogs (Pan-STARRS DR2 & Gaia DR3, 3" radius)
print("\n=== 3. STScI MAST Catalogs (PS1 DR2 & Gaia DR3, 3\" radius) ===", flush=True)
for name, ra, dec in targets:
    sc = SkyCoord(ra=ra*u.deg, dec=dec*u.deg)
    for cat_name in ["Panstarrs", "Gaia"]:
        try:
            res = Catalogs.query_region(sc, radius=3*u.arcsec, catalog=cat_name)
            print(f"  {name} {cat_name}: {len(res)} hits", flush=True)
            if len(res) > 0:
                show = [c for c in ["objID", "raMean", "decMean", "gMeanPSFMag", "rMeanPSFMag", "iMeanPSFMag", "zMeanPSFMag", "yMeanPSFMag", "ra", "dec", "phot_g_mean_mag"] if c in res.colnames]
                print("   ", dict(zip(show, [res[c][0] for c in show])))
        except Exception as e:
            print(f"  {name} {cat_name}: err {e}", flush=True)
