#!/usr/bin/env python3
"""
1. Render Batch 1 pure red-elliptical ranks 25-48 for visual inspection.
2. Run deep archival & novelty audit (VizieR CfA all-catalog search within 5",
   NED object search, Legacy Surveys DR10 cutout) on R1-07 and R1-24.
"""
import glob, json, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import asdf
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, render_contact_sheet

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"
FIG = ROOT / "figures"

# Part 1: Render Batch 1 pure red-elliptical ranks 25-48
pure = pd.read_csv(RES / "batch1_pure_red_ellipticals.csv")
asdfs = (
    glob.glob("../roman_program1400_discovery_2026/raw_sources/**/*coadd.asdf", recursive=True)
    + glob.glob("../roman_program1400_wave2_2026/raw_sources/**/*coadd.asdf", recursive=True)
)
by_sc = {}
pat = re.compile(r"_([0-9]{3}[pm][0-9]{2}x[0-9]{2}y[0-9]{2})_(f\d{3})_coadd\.asdf$")
for p in asdfs:
    m = pat.search(os.path.basename(p))
    if not m: continue
    sc, band = m.group(1), m.group(2).upper()
    by_sc.setdefault(sc, {})
    if band not in by_sc[sc] or os.path.getsize(p) > os.path.getsize(by_sc[sc][band]):
        by_sc[sc][band] = p

sub = pure.iloc[24:48].copy()
half = 80
items = []
for sc, grp in sub.groupby("skycell"):
    with asdf.open(by_sc[sc]["F087"], memmap=True) as af_b, \
         asdf.open(by_sc[sc]["F146"], memmap=True) as af_g, \
         asdf.open(by_sc[sc]["F213"], memmap=True) as af_r:
        dat_b, wcs_b = af_b["roman"]["data"], af_b["roman"]["meta"]["wcs"]
        dat_g, wcs_g = af_g["roman"]["data"], af_g["roman"]["meta"]["wcs"]
        dat_r, wcs_r = af_r["roman"]["data"], af_r["roman"]["meta"]["wcs"]
        for idx, row in grp.iterrows():
            ra, dec = float(row["ra"]), float(row["dec"])
            ixb, iyb = [int(round(float(v))) for v in wcs_b.world_to_pixel_values(ra, dec)]
            ixg, iyg = [int(round(float(v))) for v in wcs_g.world_to_pixel_values(ra, dec)]
            ixr, iyr = [int(round(float(v))) for v in wcs_r.world_to_pixel_values(ra, dec)]
            cb = np.array(dat_b[iyb - half:iyb + half + 1, ixb - half:ixb + half + 1], dtype=np.float32)
            cg = np.array(dat_g[iyg - half:iyg + half + 1, ixg - half:ixg + half + 1], dtype=np.float32)
            cr = np.array(dat_r[iyr - half:iyr + half + 1, ixr - half:ixr + half + 1], dtype=np.float32)
            m = score_lens_candidate(cb, cg, cr, half)
            items.append({
                "rank": int(idx) + 1,
                "label": f"R1-{int(idx)+1:02d}",
                "ra": ra,
                "dec": dec,
                "cut_b": cb,
                "cut_g": cg,
                "cut_r": cr,
                "metrics": m,
            })
items.sort(key=lambda x: x["rank"])
render_contact_sheet(items[:12], FIG / "contact_batch1_red_25_36.png", title="Batch 1 PURE Red Ellipticals — Ranks 25-36", half=half, ncols=2)
if len(items) > 12:
    render_contact_sheet(items[12:24], FIG / "contact_batch1_red_37_48.png", title="Batch 1 PURE Red Ellipticals — Ranks 37-48", half=half, ncols=2)

# Part 2: Deep Novelty Audit on R1-07 and R1-24
targets = [
    ("R1-07", 34.734359, -3.927481),
    ("R1-24", 34.747692, -3.864994),
]
v = Vizier(row_limit=10, timeout=25, vizier_server="vizier.cfa.harvard.edu")
audit = {}
for name, ra, dec in targets:
    print(f"\n=== Archival Audit: {name} ({ra:.6f}, {dec:.6f}) ===", flush=True)
    rec = {"ra": ra, "dec": dec, "vizier_cats": [], "lens_hits": [], "ned_text": ""}
    try:
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
        cats = v.query_region(sc, radius=5.0 * u.arcsec)
        for cname in cats.keys():
            rec["vizier_cats"].append(cname)
            low = cname.lower()
            if any(k in low for k in ["lens", "sugo", "sl2s", "642/a148", "495/1291", "867/107", "653/l6", "894/78", "909/27", "274/16", "512/5960", "644/a163", "668/a73"]):
                rec["lens_hits"].append(cname)
        print(f"  VizieR catalogs within 5\": {len(cats)} -> {list(cats.keys())[:15]}", flush=True)
        print(f"  Strong-lens catalog hits: {rec['lens_hits']}", flush=True)
    except Exception as e:
        print(f"  VizieR err: {e}", flush=True)

    # NED query
    try:
        r = requests.get(
            "https://ned.ipac.caltech.edu/cgi-bin/objsearch",
            params={"search_type": "Near Position Search", "in_csys": "Equatorial", "in_equinox": "J2000.0",
                    "lon": f"{ra:.6f}d", "lat": f"{dec:.6f}d", "radius": "0.1", "out_csys": "Equatorial",
                    "of": "ascii_tab"},
            timeout=25,
        )
        lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")]
        rec["ned_lines"] = lines[:15]
        print(f"  NED lines ({len(lines)}):", flush=True)
        for ln in lines[:6]:
            print("   ", ln[:120], flush=True)
    except Exception as e:
        print(f"  NED err: {e}", flush=True)

    # Download Legacy Surveys DR10 cutout (8"x8" at 0.262"/px = 31px -> 60px = 15.7")
    try:
        url = f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra:.6f}&dec={dec:.6f}&size=60&layer=ls-dr10&pixscale=0.15"
        r = requests.get(url, timeout=20)
        if r.status_code == 200 and len(r.content) > 500:
            (RAW / f"lsdr10_{name}.jpg").write_bytes(r.content)
            print(f"  Saved Legacy DR10 cutout: raw_sources/lsdr10_{name}.jpg", flush=True)
    except Exception as e:
        print(f"  Legacy cutout err: {e}", flush=True)

    audit[name] = rec

with open(RAW / "batch1_novelty_audit.json", "w") as f:
    json.dump(audit, f, indent=2)
print("\nSaved raw_sources/batch1_novelty_audit.json", flush=True)
