#!/opt/homebrew/bin/python3
"""Positive Control Check: M31-2014-DS1 in NEOWISE-R single-exposure PSD via IRSA Gator."""
import math
import urllib.parse
import urllib.request
from collections import defaultdict
import numpy as np

RA_DS1 = 11.3061458   # 00h 45m 13.475s
DEC_DS1 = 41.5425417  # +41d 32m 33.15s

def query_irsa_gator(ra, dec, radius_arcsec=8.0, catalog="neowiser_p1bs_psd", timeout=30):
    params = {
        "catalog": catalog,
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:+.6f}",
        "radius": f"{radius_arcsec}",
        "radunits": "arcsec",
        "outfmt": "1",
        "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked",
    }
    url = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-4/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    return parse_ipac_table(text)

def parse_ipac_table(text):
    lines = text.splitlines()
    cols = None
    rows = []
    for line in lines:
        if not line or line.startswith("\\"):
            continue
        if line.startswith("|"):
            if cols is None:
                cols = [c.strip() for c in line.strip("|").split("|")]
            continue
        if cols is None:
            continue
        parts = line.split()
        if len(parts) < len(cols):
            continue
        row = dict(zip(cols, parts))
        rows.append(row)
    return rows

def angsep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * math.cos(math.radians(0.5 * (dec1 + dec2)))
    ddec = dec1 - dec2
    return math.hypot(dra, ddec) * 3600.0

def fval(s):
    if s is None or s == "null" or s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None

def main():
    with open("/tmp/cosmic-hunt-4-failed-sn/ds1_gator.tbl") as f:
        rows = parse_ipac_table(f.read())
    print(f"Total NEOWISE-R rows within 8 arcsec of M31-2014-DS1: {len(rows)}")

    epochs_all = defaultdict(list)
    epochs_close = defaultdict(list)
    for r in rows:
        ra = fval(r.get("ra"))
        dec = fval(r.get("dec"))
        mjd = fval(r.get("mjd"))
        w1 = fval(r.get("w1mpro"))
        w2 = fval(r.get("w2mpro"))
        qf = fval(r.get("qual_frame")) or 0.0
        qi = fval(r.get("qi_fact")) or 0.0
        saa = fval(r.get("saa_sep")) or 0.0
        mm = r.get("moon_masked", "00")
        if ra is None or dec is None or mjd is None:
            continue
        if qf <= 0 or qi < 0.5 or saa < 5 or mm != "00":
            continue
        sep = angsep_arcsec(ra, dec, RA_DS1, DEC_DS1)
        ep = int((mjd - 56600.0) // 180.0)
        epochs_all[ep].append((mjd, sep, w1, w2))
        if sep <= 3.5:
            epochs_close[ep].append((mjd, sep, w1, w2))

    print("\n--- ALL clean detections within 8 arcsec (shows centroid pull + blended flux) ---")
    print(f"{'Ep':>3} {'MJD':>8} {'Year':>7} {'N':>3} {'MedSep\"':>7} {'W1med':>7} {'W2med':>7} {'W1-W2':>7}")
    for ep in sorted(epochs_all):
        pts = epochs_all[ep]
        mjds = [p[0] for p in pts]
        seps = [p[1] for p in pts]
        w1s = [p[2] for p in pts if p[2] is not None]
        w2s = [p[3] for p in pts if p[3] is not None]
        m_mjd = float(np.median(mjds))
        yr = 2000.0 + (m_mjd - 51544.5) / 365.25
        m_w1 = float(np.median(w1s)) if w1s else float("nan")
        m_w2 = float(np.median(w2s)) if w2s else float("nan")
        print(f"{ep:3d} {m_mjd:8.1f} {yr:7.2f} {len(pts):3d} {np.median(seps):7.2f} {m_w1:7.3f} {m_w2:7.3f} {m_w1-m_w2:7.3f}")

    print("\n--- Detections strictly within 3.5 arcsec of M31-2014-DS1 ---")
    for ep in sorted(epochs_close):
        pts = epochs_close[ep]
        mjds = [p[0] for p in pts]
        w1s = [p[2] for p in pts if p[2] is not None]
        w2s = [p[3] for p in pts if p[3] is not None]
        m_mjd = float(np.median(mjds))
        yr = 2000.0 + (m_mjd - 51544.5) / 365.25
        m_w1 = float(np.median(w1s)) if w1s else float("nan")
        m_w2 = float(np.median(w2s)) if w2s else float("nan")
        print(f"{ep:3d} {m_mjd:8.1f} {yr:7.2f} {len(pts):3d} {np.median([p[1] for p in pts]):7.2f} {m_w1:7.3f} {m_w2:7.3f}")

if __name__ == "__main__":
    main()
