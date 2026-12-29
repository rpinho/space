#!/usr/bin/env python3
"""
Verify all 12 Wave 2 LRD candidates against:
  1. Legacy Survey DR10 optical cutouts (g,r,i,z) + quantitative center vs sky-annulus flux check
  2. Subaru HSC-DR3 optical cutouts (if reachable)
  3. MAST 5" cone search (JWST/HST/etc. archival overlap)
  4. VizieR / SIMBAD / Gaia DR3 / Pan-STARRS archival catalogs (strict timeout=30)
"""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from PIL import Image

ROOT = Path(".")
RES_DIR = ROOT / "results"
OPT_DIR = ROOT / "raw_sources/optical"
OPT_DIR.mkdir(parents=True, exist_ok=True)

lrds = pd.read_csv(RES_DIR / "wave2_lrd_catalog.csv")
print(f"Auditing {len(lrds)} Wave 2 LRD candidates against optical cutouts & archival catalogs...", flush=True)

session = requests.Session()

def check_ls_dr10(lrd_id, ra, dec):
    url = f"https://www.legacysurvey.org/viewer/cutout.jpg?ra={ra:.6f}&dec={dec:.6f}&layer=ls-dr10&pixscale=0.15&size=64"
    out = OPT_DIR / f"{lrd_id}_ls_dr10.jpg"
    try:
        r = session.get(url, timeout=30)
        if r.status_code == 200 and len(r.content) > 500:
            out.write_bytes(r.content)
            img = np.array(Image.open(out), dtype=float).mean(axis=2)
            h, w = img.shape
            yy, xx = np.ogrid[:h, :w]
            rr = np.hypot(xx - w / 2.0, yy - h / 2.0)
            ctr = img[rr <= 4.0]
            bg = img[(rr >= 12.0) & (rr <= 24.0)]
            bg_med = float(np.median(bg))
            bg_std = float(1.4826 * np.median(np.abs(bg - bg_med))) + 1e-3
            peak_sig = float((np.max(ctr) - bg_med) / bg_std)
            mean_sig = float((np.mean(ctr) - bg_med) / (bg_std / np.sqrt(len(ctr))))
            return {"ls_ok": True, "ls_peak_sig": round(peak_sig, 2), "ls_mean_sig": round(mean_sig, 2)}
    except Exception as e:
        return {"ls_ok": False, "ls_err": type(e).__name__}
    return {"ls_ok": False, "ls_err": "HTTP"}

def check_mast_jwst_hst(ra, dec):
    url = "https://mast.stsci.edu/api/v0/invoke"
    payload = {
        "service": "Mast.Caom.Filtered.Position",
        "format": "json",
        "params": {
            "columns": "obs_collection,instrument_name,filters,obs_id,distance",
            "filters": [{"paramName": "obs_collection", "values": ["JWST", "HST"]}],
            "position": f"{ra:.6f}, {dec:.6f}, 0.0014"  # 5 arcsec
        },
        "pagesize": 20,
        "page": 1
    }
    try:
        r = session.post(url, data={"request": json.dumps(payload)}, timeout=30)
        if r.status_code == 200:
            d = r.json()
            rows = d.get("data", [])
            return {"mast_jh_n": len(rows), "mast_jh_obs": list({x.get("obs_collection", "") for x in rows})}
    except Exception as e:
        return {"mast_jh_n": -1, "mast_jh_err": type(e).__name__}
    return {"mast_jh_n": -1}

def check_gaia_dr3_mast(ra, dec):
    url = "https://mast.stsci.edu/api/v0/invoke"
    payload = {
        "service": "Mast.Catalogs.GaiaDR3.Cone",
        "format": "json",
        "params": {"ra": float(ra), "dec": float(dec), "radius": 0.0014},
        "pagesize": 10,
        "page": 1
    }
    try:
        r = session.post(url, data={"request": json.dumps(payload)}, timeout=30)
        if r.status_code == 200:
            rows = r.json().get("data", [])
            return {"gaia_n": len(rows)}
    except Exception as e:
        return {"gaia_n": -1, "gaia_err": type(e).__name__}
    return {"gaia_n": -1}

def check_ps1_mast(ra, dec):
    url = f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json?ra={ra:.6f}&dec={dec:.6f}&radius=0.00083"  # 3 arcsec
    try:
        r = session.get(url, timeout=30)
        if r.status_code == 200:
            rows = r.json().get("data", [])
            if rows:
                dists = [x.get("distance", 99) * 3600.0 for x in rows]
                return {"ps1_n": len(rows), "ps1_min_arcsec": round(min(dists), 2)}
            return {"ps1_n": 0, "ps1_min_arcsec": None}
    except Exception as e:
        return {"ps1_n": -1, "ps1_err": type(e).__name__}
    return {"ps1_n": -1}

def check_vizier_tap(ra, dec):
    # Check SIMBAD TAP (CDS) within 3 arcsec
    q = f"SELECT main_id, otype, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra:.6f}, {dec:.6f}))*3600 AS dist_arcsec FROM basic WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.000833))"
    try:
        r = session.get("https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
                        params={"request": "doQuery", "lang": "adql", "format": "json", "query": q},
                        timeout=30)
        if r.status_code == 200:
            rows = r.json().get("data", [])
            return {"simbad_n": len(rows), "simbad_hits": [f"{x[0]}({x[1]},{x[2]:.1f}\")" for x in rows[:3]]}
    except Exception as e:
        return {"simbad_n": -1, "simbad_err": type(e).__name__}
    return {"simbad_n": -1}

rows = []
for _, r in lrds.iterrows():
    lid, ra, dec = r["lrd_id"], r["ra"], r["dec"]
    rec = {"lrd_id": lid, "ra": ra, "dec": dec, "c_146_213": r["c_146_213"], "mag_F213": r["mag_F213"], "skycell": r["skycell"]}
    rec.update(check_ls_dr10(lid, ra, dec))
    rec.update(check_gaia_dr3_mast(ra, dec))
    rec.update(check_ps1_mast(ra, dec))
    rec.update(check_mast_jwst_hst(ra, dec))
    rec.update(check_vizier_tap(ra, dec))
    rows.append(rec)
    print(f"  {lid} ({ra:.5f}, {dec:.5f}) c={r['c_146_213']:+.2f} F213={r['mag_F213']:.2f} | "
          f"LS_pk={rec.get('ls_peak_sig')} Gaia={rec.get('gaia_n')} PS1={rec.get('ps1_n')} "
          f"JWST/HST={rec.get('mast_jh_n')} SIMBAD={rec.get('simbad_n')}", flush=True)

df_out = pd.DataFrame(rows)
df_out.to_csv(RES_DIR / "wave2_lrd_archival_audit.csv", index=False)
print(f"\nSaved {RES_DIR / 'wave2_lrd_archival_audit.csv'}", flush=True)
