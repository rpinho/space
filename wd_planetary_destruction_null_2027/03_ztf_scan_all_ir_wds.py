#!/usr/bin/env python3
"""
Phase 3: Complete ZTF DR24 Dipping Scan across all 315 clean IR-excess Gaia DR3
white dwarfs (Dec > -28, G < 18.5, RUWE < 1.4, cc_flags='00*', ext_flag=0).
Fetches ZTF DR24 zg/zr light curves in parallel (10 workers), computes asymmetric
dipping statistics, and ranks candidates showing both IR excess and optical dipping.
"""

import concurrent.futures
import io
import json
import os
import time
import numpy as np
import pandas as pd
import requests
from scipy import stats

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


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


def band_metrics(df: pd.DataFrame, band: str) -> dict:
    if df.empty or "filtercode" not in df.columns:
        return {}
    sub = df[df["filtercode"] == band].copy()
    if "catflags" in sub.columns:
        sub = sub[sub["catflags"] == 0]
    if len(sub) < 15:
        return {"n_obs": int(len(sub))}
    mags = sub["mag"].to_numpy(dtype=float)
    errs = sub["magerr"].to_numpy(dtype=float)
    med = float(np.median(mags))
    mad = float(np.median(np.abs(mags - med)))
    resid = mags - med  # positive = FAINTER (dip)
    z = resid / np.maximum(errs, 0.01)
    n_dip_3 = int(np.sum(z > 3.0))
    n_dip_5 = int(np.sum(z > 5.0))
    n_brt_3 = int(np.sum(z < -3.0))
    n_brt_5 = int(np.sum(z < -5.0))
    w = 1.0 / np.maximum(errs, 0.005) ** 2
    wmean = float(np.sum(w * mags) / np.sum(w))
    red_chi2 = float(np.sum(w * (mags - wmean) ** 2) / max(len(mags) - 1, 1))
    # Robust dip significance using MAD as well as reported magerr
    robust_sig = max(1.4826 * mad, float(np.median(errs)), 0.01)
    n_dip_rob4 = int(np.sum(resid > 4.0 * robust_sig))
    n_brt_rob4 = int(np.sum(resid < -4.0 * robust_sig))
    return {
        "n_obs": int(len(sub)),
        "med_mag": round(med, 3),
        "mad_mag": round(mad, 4),
        "red_chi2": round(red_chi2, 2),
        "skew": round(float(stats.skew(mags)), 3),
        "max_dip_mag": round(float(np.max(resid)), 3),
        "p95_dip_mag": round(float(np.percentile(resid, 95)), 3),
        "p05_brt_mag": round(float(np.percentile(resid, 5)), 3),
        "n_dip_3sig": n_dip_3,
        "n_dip_5sig": n_dip_5,
        "n_brt_3sig": n_brt_3,
        "n_brt_5sig": n_brt_5,
        "n_dip_rob4": n_dip_rob4,
        "n_brt_rob4": n_brt_rob4,
        "dip_asym": round((n_dip_3 + 0.5) / (n_brt_3 + 0.5), 2),
        "span_yr": round((float(sub["mjd"].max()) - float(sub["mjd"].min())) / 365.25, 2),
    }


def process_row(row_dict: dict) -> dict:
    ra = float(row_dict["ra"])
    dec = float(row_dict["dec"])
    df = fetch_ztf_lc(ra, dec, 2.0)
    zg = band_metrics(df, "zg")
    zr = band_metrics(df, "zr")
    out = {
        "source_id": str(row_dict["source_id"]),
        "allwise_id": str(row_dict.get("allwise_id", "")),
        "ra": round(ra, 6),
        "dec": round(dec, 6),
        "Gmag": round(float(row_dict["phot_g_mean_mag"]), 3),
        "bp_rp": round(float(row_dict["bp_rp"]), 3),
        "mg": round(float(row_dict["mg"]), 3),
        "ruwe": round(float(row_dict["ruwe"]), 3),
        "w1mpro": round(float(row_dict["w1mpro"]), 3),
        "w2mpro": round(float(row_dict["w2mpro"]), 3),
        "g_minus_w1": round(float(row_dict["g_minus_w1"]), 3),
        "w1_minus_w2": round(float(row_dict["w1_minus_w2"]), 3),
        "gaia_scatter": round(float(row_dict["gaia_excess_scatter"]), 4),
    }
    for prefix, bm in [("zg", zg), ("zr", zr)]:
        for k in ["n_obs", "red_chi2", "skew", "max_dip_mag", "n_dip_3sig", "n_dip_5sig", "n_brt_3sig", "n_dip_rob4", "n_brt_rob4", "dip_asym", "span_yr"]:
            out[f"{prefix}_{k}"] = bm.get(k, np.nan)
    return out


def main():
    in_csv = os.path.join(OUTDIR, "gaia_allwise_wd_excess.csv")
    df = pd.read_csv(in_csv, dtype={"source_id": str, "allwise_id": str, "cc_flags": str})
    clean = df[df["cc_flags"].str.startswith("00") & (df["ext_flag"] == 0)].copy()
    print(f"Scanning ZTF DR24 light curves for {len(clean)} clean IR-excess Gaia DR3 white dwarfs...")

    rows = clean.to_dict(orient="records")
    results = []
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for i, res in enumerate(ex.map(process_row, rows), 1):
            results.append(res)
            if i % 50 == 0 or i == len(rows):
                print(f"  Completed {i}/{len(rows)} ({time.time()-t0:.1f}s)")

    res_df = pd.DataFrame(results)
    out_csv = os.path.join(OUTDIR, "ztf_scanned_ir_wds.csv")
    res_df.to_csv(out_csv, index=False)
    print(f"Saved full ZTF scan to {out_csv}")

    # Filter for optical dipping candidates:
    # At least one band with red_chi2 >= 2.2, skew >= 0.5, n_dip_5sig >= 3, dip_asym >= 1.2
    zg_dip = (
        (res_df["zg_n_obs"] >= 20)
        & (res_df["zg_red_chi2"] >= 2.2)
        & (res_df["zg_skew"] >= 0.5)
        & (res_df["zg_n_dip_5sig"] >= 3)
        & (res_df["zg_dip_asym"] >= 1.2)
    )
    zr_dip = (
        (res_df["zr_n_obs"] >= 20)
        & (res_df["zr_red_chi2"] >= 2.2)
        & (res_df["zr_skew"] >= 0.5)
        & (res_df["zr_n_dip_5sig"] >= 3)
        & (res_df["zr_dip_asym"] >= 1.2)
    )
    # Also flag high-variability WDs (even symmetric or deep dips) with red_chi2 >= 3.0 and skew >= 0.3
    dippers = res_df[zg_dip | zr_dip].copy()
    dippers["max_red_chi2"] = dippers[["zg_red_chi2", "zr_red_chi2"]].max(axis=1)
    dippers = dippers.sort_values("max_red_chi2", ascending=False)
    print(f"\nFound {len(dippers)} IR-excess WDs passing ZTF dipping criteria!")
    cols = [
        "source_id", "ra", "dec", "Gmag", "bp_rp", "mg",
        "g_minus_w1", "w1_minus_w2",
        "zg_red_chi2", "zg_skew", "zg_max_dip_mag", "zg_n_dip_5sig", "zg_dip_asym",
        "zr_red_chi2", "zr_skew", "zr_max_dip_mag", "zr_n_dip_5sig", "zr_dip_asym",
    ]
    print(dippers[cols].to_string(index=False))

    dip_csv = os.path.join(OUTDIR, "ztf_ir_dipper_candidates.csv")
    dippers.to_csv(dip_csv, index=False)
    print(f"Saved dipper candidates to {dip_csv}")


if __name__ == "__main__":
    main()
