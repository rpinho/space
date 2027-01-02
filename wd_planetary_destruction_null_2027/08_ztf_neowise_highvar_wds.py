#!/usr/bin/env python3
"""
Phase 6b: ZTF DR24 + NEOWISE-R Scan of all 72 High-Variability Clean Gaia DR3 WDs
(NO AllWISE pre-cut, catching post-2010 planetary disruptions or AllWISE-faint debris WDs).
Applies strict ZTF frame quality cuts (catflags==0, |sharp|<0.15, chi<3.0, limitmag > med+1.5)
to eliminate single-frame PSF/cloud artifacts up front.
"""

import concurrent.futures
import io
import json
import os
import time
import numpy as np
import pandas as pd
import requests
from astropy.timeseries import LombScargle
from scipy import stats

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
IRSA_GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"


def fetch_ztf_lc(ra: float, dec: float, radius_arcsec: float = 2.0) -> pd.DataFrame:
    r_deg = radius_arcsec / 3600.0
    params = {
        "POS": f"CIRCLE {ra:.6f} {dec:.6f} {r_deg:.6f}",
        "BAD_CATFLAGS_MASK": "32768",
        "FORMAT": "CSV",
    }
    for attempt in range(3):
        try:
            resp = requests.get(ZTF_LC_URL, params=params, timeout=35)
            if resp.status_code == 200:
                text = resp.text.strip()
                if not text or text.startswith("<!"):
                    return pd.DataFrame()
                return pd.read_csv(io.StringIO(text))
        except Exception:
            pass
        time.sleep(1.5 * (attempt + 1))
    return pd.DataFrame()


def clean_band_metrics(df: pd.DataFrame, band: str) -> dict:
    if df.empty or "filtercode" not in df.columns:
        return {}
    sub = df[(df["filtercode"] == band) & (df["catflags"] == 0)].copy()
    if len(sub) < 15:
        return {"n_obs": int(len(sub))}
    med0 = float(np.median(sub["mag"]))
    # Strict frame-quality filter to veto bad pixels, cosmic rays, and clouds
    sub = sub[
        (sub["sharp"].abs() < 0.15)
        & (sub["chi"] < 3.0)
        & (sub["limitmag"] > med0 + 1.5)
    ].copy()
    if len(sub) < 15:
        return {"n_obs": int(len(sub))}
    t = sub["mjd"].to_numpy(dtype=float)
    mags = sub["mag"].to_numpy(dtype=float)
    errs = sub["magerr"].to_numpy(dtype=float)
    med = float(np.median(mags))
    resid = mags - med
    z = resid / np.maximum(errs, 0.01)
    n_dip_3 = int(np.sum(z > 3.0))
    n_dip_5 = int(np.sum(z > 5.0))
    n_brt_3 = int(np.sum(z < -3.0))
    unique_dip_nights = int(len(np.unique(np.floor(t[z > 5.0])))) if n_dip_5 > 0 else 0
    w = 1.0 / np.maximum(errs, 0.005) ** 2
    wmean = float(np.sum(w * mags) / np.sum(w))
    red_chi2 = float(np.sum(w * (mags - wmean) ** 2) / max(len(mags) - 1, 1))
    return {
        "n_obs": int(len(sub)),
        "med_mag": round(med, 3),
        "red_chi2": round(red_chi2, 2),
        "skew": round(float(stats.skew(mags)), 3),
        "max_dip_mag": round(float(np.max(resid)), 3),
        "n_dip_5sig": n_dip_5,
        "dip_nights": unique_dip_nights,
        "dip_asym": round((n_dip_3 + 0.5) / (n_brt_3 + 0.5), 2),
    }


def process_row(row_dict: dict) -> dict:
    ra, dec = float(row_dict["ra"]), float(row_dict["dec"])
    df = fetch_ztf_lc(ra, dec, 2.0)
    zg = clean_band_metrics(df, "zg")
    zr = clean_band_metrics(df, "zr")
    out = {
        "source_id": str(row_dict["source_id"]),
        "ra": round(ra, 6),
        "dec": round(dec, 6),
        "Gmag": round(float(row_dict["phot_g_mean_mag"]), 3),
        "bp_rp": round(float(row_dict["bp_rp"]), 3),
        "mg": round(float(row_dict["mg"]), 3),
        "gaia_scatter": round(float(row_dict["gaia_scatter"]), 4),
    }
    for prefix, bm in [("zg", zg), ("zr", zr)]:
        for k in ["n_obs", "red_chi2", "skew", "max_dip_mag", "n_dip_5sig", "dip_nights", "dip_asym"]:
            out[f"{prefix}_{k}"] = bm.get(k, np.nan)
    return out


def parse_ipac_table(text: str) -> pd.DataFrame:
    lines = text.splitlines()
    header = None
    data_lines = []
    for line in lines:
        if line.startswith("\\") or not line.strip():
            continue
        if line.startswith("|"):
            if header is None:
                header = [c.strip() for c in line.strip("|").split("|")]
            continue
        data_lines.append(line)
    if header is None or not data_lines:
        return pd.DataFrame()
    rows = [dl.split()[: len(header)] for dl in data_lines if len(dl.split()) >= len(header)]
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=header)
    for col in df.columns:
        df[col] = df[col].replace("null", np.nan)
        try:
            df[col] = pd.to_numeric(df[col])
        except Exception:
            pass
    return df


def fetch_neowise(ra: float, dec: float) -> dict:
    params = {
        "catalog": "neowiser_p1bs_psd",
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:.6f}",
        "radius": "3.0",
        "radunits": "arcsec",
        "outfmt": "1",
    }
    try:
        resp = requests.get(IRSA_GATOR, params=params, timeout=30)
        df = parse_ipac_table(resp.text)
    except Exception:
        return {"n_raw": 0, "n_visits": 0}
    if df.empty or "w1mpro" not in df.columns:
        return {"n_raw": 0, "n_visits": 0}
    sub = df.copy()
    for c in ["qual_frame", "qi_fact", "saa_sep"]:
        if c in sub.columns:
            sub = sub[pd.to_numeric(sub[c], errors="coerce") > 0]
    if "moon_masked" in sub.columns:
        sub = sub[sub["moon_masked"].astype(str).str.strip().isin(["00", "0"])]
    sub = sub.dropna(subset=["mjd", "w1mpro", "w1sigmpro"])
    if len(sub) < 5:
        return {"n_raw": int(len(sub)), "n_visits": 0}
    sub["visit"] = np.floor((sub["mjd"] - sub["mjd"].min()) / 150.0).astype(int)
    grp = sub.groupby("visit").agg(
        mjd=("mjd", "median"),
        w1=("w1mpro", "median"),
        w1_err=("w1sigmpro", lambda x: np.median(x) / np.sqrt(len(x))),
        w2=("w2mpro", "median"),
        n=("w1mpro", "count"),
    ).reset_index()
    grp = grp[grp["n"] >= 3]
    if len(grp) < 3:
        return {"n_raw": int(len(sub)), "n_visits": int(len(grp))}
    t_yr = (grp["mjd"].to_numpy(dtype=float) - grp["mjd"].min()) / 365.25
    w1 = grp["w1"].to_numpy(dtype=float)
    err = np.maximum(grp["w1_err"].to_numpy(dtype=float), 0.02)
    slope, _, _, p_val, std_err = stats.linregress(t_yr, w1)
    chi2 = float(np.sum(((w1 - np.median(w1)) / err) ** 2) / max(len(w1) - 1, 1))
    return {
        "n_raw": int(len(sub)),
        "n_visits": int(len(grp)),
        "w1_med": round(float(np.median(w1)), 3),
        "w1_ptp": round(float(np.max(w1) - np.min(w1)), 3),
        "w1_slope": round(float(slope), 4),
        "w1_slope_z": round(float(slope / max(std_err, 1e-6)), 2),
        "w1_red_chi2": round(chi2, 2),
        "w1_minus_w2": round(float(np.nanmedian(grp["w1"] - grp["w2"])), 3) if grp["w2"].notna().any() else None,
    }


def main():
    df = pd.read_csv(os.path.join(OUTDIR, "gaia_highvar_wds.csv"), dtype={"source_id": str})
    print(f"Scanning ZTF DR24 (strict quality cuts) for {len(df)} high-variability Gaia DR3 WDs...")
    rows = df.to_dict(orient="records")
    t0 = time.time()
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for i, res in enumerate(ex.map(process_row, rows), 1):
            results.append(res)
            if i % 20 == 0 or i == len(rows):
                print(f"  Completed {i}/{len(rows)} ({time.time()-t0:.1f}s)")
    res_df = pd.DataFrame(results)
    res_df.to_csv(os.path.join(OUTDIR, "ztf_scanned_highvar_wds.csv"), index=False)

    zg_dip = (res_df["zg_red_chi2"] >= 2.2) & (res_df["zg_skew"] >= 0.5) & (res_df["zg_n_dip_5sig"] >= 3) & (res_df["zg_dip_asym"] >= 1.2)
    zr_dip = (res_df["zr_red_chi2"] >= 2.2) & (res_df["zr_skew"] >= 0.5) & (res_df["zr_n_dip_5sig"] >= 3) & (res_df["zr_dip_asym"] >= 1.2)
    dippers = res_df[zg_dip | zr_dip].copy()
    dippers["max_chi2"] = dippers[["zg_red_chi2", "zr_red_chi2"]].max(axis=1)
    dippers = dippers.sort_values("max_chi2", ascending=False)
    print(f"\nFound {len(dippers)} clean optical-dipping WDs in the high-variability Gaia sample!")
    if not dippers.empty:
        print(dippers[["source_id", "ra", "dec", "Gmag", "bp_rp", "mg", "zg_red_chi2", "zg_skew", "zg_n_dip_5sig", "zg_dip_nights", "zr_red_chi2", "zr_skew", "zr_n_dip_5sig", "zr_dip_nights"]].to_string(index=False))
        print("\nChecking NEOWISE-R for all optical-dipping survivors:")
        nw_list = []
        for _, r in dippers.iterrows():
            nw = fetch_neowise(float(r["ra"]), float(r["dec"]))
            print(f"  {r['source_id']} (RA={r['ra']}, Dec={r['dec']}, G={r['Gmag']}): NEOWISE={nw}")
            nw_list.append({"source_id": r["source_id"], "ra": float(r["ra"]), "dec": float(r["dec"]), "Gmag": float(r["Gmag"]), "neowise": nw})
        with open(os.path.join(OUTDIR, "highvar_dippers_neowise.json"), "w") as f:
            json.dump(nw_list, f, indent=2)


if __name__ == "__main__":
    main()
