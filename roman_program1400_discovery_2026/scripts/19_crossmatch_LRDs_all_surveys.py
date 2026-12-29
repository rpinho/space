#!/usr/bin/env python3
"""
Cross-match LRD-1 (34.832703, -4.313031) and LRD-2 (34.844491, -4.363451)
against VizieR (VISTA VIDEO, Spitzer SERVS/SWIRE, HSC-SSP, XMM/Chandra, CatWISE), SIMBAD, and NED!
"""
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier
from astroquery.simbad import Simbad

Vizier.TIMEOUT = 20
Simbad.TIMEOUT = 20

targets = [
    ("LRD-1", 34.832703, -4.313031),
    ("LRD-2", 34.844491, -4.363451),
]

# 1. SIMBAD via astroquery
print("=== 1. SIMBAD (5\" radius) ===", flush=True)
for name, ra, dec in targets:
    try:
        sc = SkyCoord(ra=ra*u.deg, dec=dec*u.deg)
        res = Simbad.query_region(sc, radius=5*u.arcsec)
        print(f"  {name}: {0 if res is None else len(res)} hits", flush=True)
        if res is not None:
            print(res[:5])
    except Exception as e:
        print(f"  {name}: SIMBAD err {e}", flush=True)

# 2. NED Near Position Search (ASCII table, 5" = 0.0833 arcmin)
print("\n=== 2. NED Near Position Search (5\" radius) ===", flush=True)
for name, ra, dec in targets:
    try:
        url = (
            f"https://ned.ipac.caltech.edu/cgi-bin/objsearch?"
            f"search_type=Near+Position+Search&in_csys=Equatorial&in_equinox=J2000.0&"
            f"lon={ra:.6f}d&lat={dec:.6f}d&radius=0.1&of=ascii_tab"
        )
        r = requests.get(url, timeout=20)
        lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#") and "\t" in ln]
        print(f"  {name}: NED HTTP {r.status_code}, {len(lines)} tab-lines", flush=True)
        for ln in lines[:6]:
            print("   ", ln[:160])
    except Exception as e:
        print(f"  {name}: NED err {e}", flush=True)

# 3. VizieR broad search (2.5" radius) across ALL catalogs (VIDEO, SERVS, SWIRE, XMM, Chandra, HSC, CatWISE, SDSS, DESI)!
print("\n=== 3. VizieR All-Catalog Cone Search (2.5\" radius) ===", flush=True)
v = Vizier(row_limit=5, timeout=20)
for name, ra, dec in targets:
    try:
        sc = SkyCoord(ra=ra*u.deg, dec=dec*u.deg)
        cats = v.query_region(sc, radius=2.5*u.arcsec)
        print(f"\n  {name}: {len(cats)} VizieR catalog(s) matched within 2.5\":", flush=True)
        for cname in cats.keys():
            tbl = cats[cname]
            row0 = {col: str(tbl[col][0]) for col in tbl.colnames[:10]}
            print(f"    - {cname} (n={len(tbl)}): {row0}", flush=True)
    except Exception as e:
        print(f"  {name}: VizieR err {e}", flush=True)
