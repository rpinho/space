#!/usr/bin/env python3
"""Cross-match all 52 smoking-gun high-|V|/I transient/variable RACS-low2 Stokes V
sources against MAST TIC v8.2 (Gaia ID, distance, PM, Tmag, Teff, mass, W1-W2)
with exact proper-motion alignment to epoch 2022.5.
Zero assert statements (python3 -O safe).
"""
import concurrent.futures
import io
import math
import os
import requests
import pandas as pd
import numpy as np

WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    a = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2.0) ** 2
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))) * 3600.0


def match_tic_one(row):
    ra = float(row["v_ra"])
    dec = float(row["v_dec"])
    cols = "[ID,GAIA,ra,dec,pmRA,pmDEC,plx,d,Tmag,Vmag,Jmag,Kmag,w1mag,w2mag,Teff,rad,mass,lumclass]"
    url = f"https://catalogs.mast.stsci.edu/api/v0.1/tic/catalog.csv?ra={ra:.6f}&dec={dec:.6f}&radius=0.004&columns={cols}"
    best = None
    best_sep = 999.0
    try:
        r = requests.get(url, timeout=20)
        if r.status_code == 200 and len(r.text.splitlines()) > 1:
            df = pd.read_csv(io.StringIO(r.text))
            for _, g in df.iterrows():
                gra, gdec = float(g["ra"]), float(g["dec"])
                pmra = float(g["pmRA"]) if pd.notna(g["pmRA"]) else 0.0
                pmdec = float(g["pmDEC"]) if pd.notna(g["pmDEC"]) else 0.0
                # TIC coordinates are epoch J2000.0! Propagate 22.5 yr to 2022.5
                dt = 22.5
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
    if best is not None and best_sep <= 5.0:
        res["TIC"] = int(best["ID"]) if pd.notna(best["ID"]) else None
        res["GAIA"] = str(best["GAIA"]) if pd.notna(best["GAIA"]) else ""
        res["d_pc"] = round(float(best["d"]), 1) if pd.notna(best["d"]) else np.nan
        res["Tmag"] = round(float(best["Tmag"]), 2) if pd.notna(best["Tmag"]) else np.nan
        res["Teff"] = round(float(best["Teff"]), 0) if pd.notna(best["Teff"]) else np.nan
        res["rad"] = round(float(best["rad"]), 3) if pd.notna(best["rad"]) else np.nan
        res["mass"] = round(float(best["mass"]), 3) if pd.notna(best["mass"]) else np.nan
        res["W1_W2"] = (
            round(float(best["w1mag"]) - float(best["w2mag"]), 3)
            if (pd.notna(best["w1mag"]) and pd.notna(best["w2mag"]))
            else np.nan
        )
        res["lumclass"] = str(best["lumclass"]) if pd.notna(best["lumclass"]) else ""
        res["M_T"] = (
            round(float(best["Tmag"]) - 5.0 * math.log10(float(best["d"]) / 10.0), 2)
            if (pd.notna(best["Tmag"]) and pd.notna(best["d"]) and float(best["d"]) > 0.1)
            else np.nan
        )
    else:
        for k in ["TIC", "GAIA", "d_pc", "Tmag", "Teff", "rad", "mass", "W1_W2", "lumclass", "M_T"]:
            res[k] = np.nan if k not in ("GAIA", "lumclass") else ""
    return res


def main():
    df = pd.read_csv(os.path.join(WORKDIR, "channel1_racsv_multiepoch.csv"))
    hot = df[
        ((df["v_frac_pct"] >= 20.0) | df["i2_peak"].isna())
        & ((df["l1_peak"].isna() & df["mid_peak"].isna()) | (df["sig_l2_l1"].abs() >= 5.0))
    ].sort_values("v_peak", ascending=False)
    print(f"Cross-matching {len(hot)} smoking-gun Stokes V transient/variable sources against MAST TIC...")

    rows = hot.to_dict(orient="records")
    out = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for r in ex.map(match_tic_one, rows):
            out.append(r)

    res_df = pd.DataFrame(out)
    out_path = os.path.join(WORKDIR, "channel1_52_stokesv_tic.csv")
    res_df.to_csv(out_path, index=False)
    print(f"Saved to {out_path}\n")

    cols = ["v_name", "v_peak", "v_frac_pct", "l1_peak", "sig_l2_l1", "tic_sep_as", "d_pc", "Tmag", "M_T", "Teff", "mass", "W1_W2", "lumclass"]
    print("=== ALL 52 SMOKING-GUN STOKES V TRANSIENT/VARIABLE SOURCES + MAST TIC ===")
    print(res_df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
