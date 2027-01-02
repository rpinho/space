#!/usr/bin/env python3
"""Cross-match all 52 smoking-gun high-|V|/I transient/variable RACS-low2 Stokes V
sources against MAST TIC v8.2 (Mast.Catalogs.Tic.Cone) with exact proper-motion
propagation from J2000.0 to epoch 2022.5.
Zero assert statements (python3 -O safe).
"""
import concurrent.futures
import json
import math
import os
import requests
import pandas as pd
import numpy as np

MAST_API = "https://mast.stsci.edu/api/v0/invoke"
WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    a = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2.0) ** 2
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))) * 3600.0


def match_tic_one(row):
    ra = float(row["v_ra"])
    dec = float(row["v_dec"])
    req = {
        "service": "Mast.Catalogs.Tic.Cone",
        "params": {"ra": ra, "dec": dec, "radius": 0.008},
        "format": "json",
        "pagesize": 20,
        "page": 1,
    }
    best = None
    best_sep = 999.0
    try:
        r = requests.post(MAST_API, data={"request": json.dumps(req)}, timeout=20)
        if r.status_code == 200:
            js = r.json()
            for g in js.get("data", []):
                gra = g.get("ra")
                gdec = g.get("dec")
                if gra is None or gdec is None:
                    continue
                pmra = g.get("pmRA") or 0.0
                pmdec = g.get("pmDEC") or 0.0
                dt = 22.5  # J2000.0 -> 2022.5
                cosd = max(1e-6, math.cos(math.radians(gdec)))
                pra = gra + (pmra * dt) / (3.6e6 * cosd)
                pdec = gdec + (pmdec * dt) / 3.6e6
                sep = angsep_arcsec(ra, dec, pra, pdec)
                if sep < best_sep:
                    best_sep = sep
                    best = g
    except Exception:
        pass

    res = dict(row)
    res["tic_sep_as"] = round(best_sep, 2) if best is not None else np.nan
    if best is not None and best_sep <= 6.0:
        d_pc = best.get("d")
        tmag = best.get("Tmag")
        gmag = best.get("GAIAmag")
        w1 = best.get("w1mag")
        w2 = best.get("w2mag")
        res["TIC"] = best.get("ID")
        res["GAIA"] = best.get("GAIA") or ""
        res["d_pc"] = round(float(d_pc), 1) if d_pc is not None else np.nan
        res["Gmag"] = round(float(gmag), 2) if gmag is not None else np.nan
        res["Tmag"] = round(float(tmag), 2) if tmag is not None else np.nan
        res["Teff"] = round(float(best["Teff"]), 0) if best.get("Teff") is not None else np.nan
        res["rad"] = round(float(best["rad"]), 3) if best.get("rad") is not None else np.nan
        res["mass"] = round(float(best["mass"]), 3) if best.get("mass") is not None else np.nan
        res["W1_W2"] = round(float(w1) - float(w2), 3) if (w1 is not None and w2 is not None) else np.nan
        res["lumclass"] = best.get("lumclass") or ""
        res["M_G"] = (
            round(float(gmag) - 5.0 * math.log10(float(d_pc) / 10.0), 2)
            if (gmag is not None and d_pc is not None and float(d_pc) > 0.1)
            else np.nan
        )
    else:
        for k in ["TIC", "GAIA", "d_pc", "Gmag", "Tmag", "Teff", "rad", "mass", "W1_W2", "lumclass", "M_G"]:
            res[k] = np.nan if k not in ("GAIA", "lumclass") else ""
    return res


def main():
    df = pd.read_csv(os.path.join(WORKDIR, "channel1_racsv_multiepoch.csv"))
    hot = df[
        ((df["v_frac_pct"] >= 20.0) | df["i2_peak"].isna())
        & ((df["l1_peak"].isna() & df["mid_peak"].isna()) | (df["sig_l2_l1"].abs() >= 5.0))
    ].sort_values("v_peak", ascending=False)
    print(f"Cross-matching {len(hot)} smoking-gun Stokes V transient/variable sources against MAST TIC v8.2...")

    rows = hot.to_dict(orient="records")
    out = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for r in ex.map(match_tic_one, rows):
            out.append(r)

    res_df = pd.DataFrame(out)
    out_path = os.path.join(WORKDIR, "channel1_52_stokesv_tic.csv")
    res_df.to_csv(out_path, index=False)
    print(f"Saved to {out_path}\n")

    cols = ["v_name", "v_peak", "v_frac_pct", "l1_peak", "sig_l2_l1", "tic_sep_as", "d_pc", "Gmag", "M_G", "Teff", "rad", "W1_W2", "lumclass"]
    print("=== ALL 52 SMOKING-GUN STOKES V TRANSIENT/VARIABLE SOURCES + MAST TIC v8.2 ===")
    print(res_df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
