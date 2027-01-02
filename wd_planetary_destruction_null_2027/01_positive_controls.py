#!/usr/bin/env python3
"""
Phase 1: Positive Control Verification for COSMIC HUNT #5
Verifies that our public Gaia DR3 + IRSA Gator (AllWISE + NEOWISE-R) + IRSA ZTF DR24
pipeline cleanly recovers three known transiting-debris white dwarfs:
  - WD 1145+017 (Vanderburg et al. 2015)
  - ZTF J0139+5245 (Vanderbosch et al. 2020)
  - ZTF J0328-1219 (Vanderbosch et al. 2021)
"""

import io
import json
import os
import numpy as np
import pandas as pd
import requests
from scipy import stats

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
os.makedirs(OUTDIR, exist_ok=True)

DATALAB_TAP = "https://datalab.noirlab.edu/tap/sync"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
IRSA_GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"

CONTROLS = [
    {"name": "WD 1145+017", "source_id": 3796414192429498880},
    {"name": "ZTF J0139+5245", "source_id": 407197396840413696},
    {"name": "ZTF J0328-1219", "source_id": 5161807767825277184},
]


def query_gaia_by_id(source_id: int) -> pd.DataFrame:
    adql = f"""
    SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec,
           phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp, ruwe
    FROM gaiadr3.gaia_source
    WHERE source_id = {source_id}
    """
    import time
    for attempt in range(4):
        try:
            resp = requests.post(
                GAIA_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=30,
            )
            if resp.status_code == 200 and not resp.text.strip().startswith("<?xml"):
                df = pd.read_csv(io.StringIO(resp.text.strip()))
                if not df.empty:
                    df["mg"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"] / 1000.0) + 5.0
                return df
        except Exception:
            pass
        time.sleep(2 * (attempt + 1))
    return pd.DataFrame()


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
    rows = []
    for dl in data_lines:
        parts = dl.split()
        if len(parts) >= len(header):
            rows.append(parts[: len(header)])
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


def query_gator(catalog: str, ra: float, dec: float, radius_arcsec: float = 4.0) -> pd.DataFrame:
    params = {
        "catalog": catalog,
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:.6f}",
        "radius": f"{radius_arcsec}",
        "radunits": "arcsec",
        "outfmt": "1",
    }
    resp = requests.get(IRSA_GATOR, params=params, timeout=30)
    resp.raise_for_status()
    return parse_ipac_table(resp.text)


def query_ztf_lc(ra: float, dec: float, radius_arcsec: float = 2.0) -> pd.DataFrame:
    r_deg = radius_arcsec / 3600.0
    params = {
        "POS": f"CIRCLE {ra} {dec} {r_deg}",
        "BAD_CATFLAGS_MASK": "32768",
        "FORMAT": "CSV",
    }
    resp = requests.get(ZTF_LC_URL, params=params, timeout=45)
    resp.raise_for_status()
    text = resp.text.strip()
    if not text or text.startswith("<!"):
        return pd.DataFrame()
    return pd.read_csv(io.StringIO(text))


def compute_ztf_dip_metrics(df: pd.DataFrame) -> dict:
    if df.empty or "mag" not in df.columns:
        return {"n_obs_total": 0}
    out = {"n_obs_total": int(len(df))}
    for band in ["zg", "zr"]:
        sub = df[df["filtercode"] == band].copy()
        if "catflags" in sub.columns:
            sub = sub[sub["catflags"] == 0]
        if len(sub) < 10:
            continue
        mags = sub["mag"].to_numpy(dtype=float)
        errs = sub["magerr"].to_numpy(dtype=float)
        med = float(np.median(mags))
        mad = float(np.median(np.abs(mags - med)))
        resid = mags - med  # positive = FAINTER (dip!)
        z_dip = resid / np.maximum(errs, 0.01)
        n_dip_3sig = int(np.sum(z_dip > 3.0))
        n_dip_5sig = int(np.sum(z_dip > 5.0))
        n_bright_3sig = int(np.sum(z_dip < -3.0))
        w = 1.0 / np.maximum(errs, 0.005) ** 2
        wmean = float(np.sum(w * mags) / np.sum(w))
        red_chi2 = float(np.sum(w * (mags - wmean) ** 2) / max(len(mags) - 1, 1))
        out[band] = {
            "n_obs": int(len(sub)),
            "med_mag": round(med, 3),
            "mad_mag": round(mad, 4),
            "red_chi2": round(red_chi2, 2),
            "skew": round(float(stats.skew(mags)), 3),
            "max_dip_mag": round(float(np.max(resid)), 3),
            "p95_dip_mag": round(float(np.percentile(resid, 95)), 3),
            "p05_bright_mag": round(float(np.percentile(resid, 5)), 3),
            "n_dip_3sig": n_dip_3sig,
            "n_dip_5sig": n_dip_5sig,
            "n_bright_3sig": n_bright_3sig,
            "dip_asymmetry": round((n_dip_3sig + 0.5) / (n_bright_3sig + 0.5), 2),
            "mjd_span_yr": round((float(sub["mjd"].max()) - float(sub["mjd"].min())) / 365.25, 2),
        }
    return out


def compute_neowise_metrics(df: pd.DataFrame) -> dict:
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
    grouped = sub.groupby("visit").agg(
        mjd=("mjd", "median"),
        w1=("w1mpro", "median"),
        w1_err=("w1sigmpro", lambda x: np.median(x) / np.sqrt(len(x))),
        n=("w1mpro", "count"),
    ).reset_index()
    grouped = grouped[grouped["n"] >= 3]
    if len(grouped) < 3:
        return {"n_raw": int(len(sub)), "n_visits": int(len(grouped))}
    t_yr = (grouped["mjd"].to_numpy(dtype=float) - grouped["mjd"].min()) / 365.25
    w1 = grouped["w1"].to_numpy(dtype=float)
    err = np.maximum(grouped["w1_err"].to_numpy(dtype=float), 0.02)
    slope, intercept, r_val, p_val, std_err = stats.linregress(t_yr, w1)
    chi2 = float(np.sum(((w1 - np.median(w1)) / err) ** 2) / max(len(w1) - 1, 1))
    return {
        "n_raw": int(len(sub)),
        "n_visits": int(len(grouped)),
        "w1_med": round(float(np.median(w1)), 3),
        "w1_ptp": round(float(np.max(w1) - np.min(w1)), 3),
        "w1_slope_mag_yr": round(float(slope), 4),
        "w1_slope_p": round(float(p_val), 5),
        "w1_red_chi2": round(chi2, 2),
        "span_yr": round(float(t_yr.max() - t_yr.min()), 2),
    }


def main():
    results = []
    for ctrl in CONTROLS:
        print(f"\n=== Positive Control: {ctrl['name']} ===")
        gaia = query_gaia_by_id(ctrl["source_id"])
        if gaia.empty:
            print("  Gaia DR3 lookup failed!")
            continue
        g = gaia.iloc[0]
        ra, dec = float(g["ra"]), float(g["dec"])
        print(
            f"  Gaia DR3 {int(g['source_id'])}: RA={ra:.5f} Dec={dec:.5f} "
            f"G={g['phot_g_mean_mag']:.2f} BP-RP={g['bp_rp']:.2f} M_G={g['mg']:.2f} RUWE={g['ruwe']:.2f}"
        )

        aw = query_gator("allwise_p3as_psd", ra, dec, 5.0)
        aw_rec = {}
        if not aw.empty:
            row = aw.iloc[0]
            w1 = float(row["w1mpro"]) if pd.notna(row.get("w1mpro")) else None
            w2 = float(row["w2mpro"]) if pd.notna(row.get("w2mpro")) else None
            g_w1 = round(float(g["phot_g_mean_mag"]) - w1, 3) if w1 is not None else None
            aw_rec = {
                "designation": str(row.get("designation", "")),
                "w1mpro": w1,
                "w2mpro": w2,
                "w1snr": float(row["w1snr"]) if pd.notna(row.get("w1snr")) else None,
                "w2snr": float(row["w2snr"]) if pd.notna(row.get("w2snr")) else None,
                "G_minus_W1": g_w1,
                "W1_minus_W2": round(w1 - w2, 3) if (w1 is not None and w2 is not None) else None,
            }
            print(f"  AllWISE: W1={w1} W2={w2} G-W1={g_w1} W1-W2={aw_rec['W1_minus_W2']}")
        else:
            print("  AllWISE: no match within 5 arcsec")

        nw = query_gator("neowiser_p1bs_psd", ra, dec, 3.0)
        nw_metrics = compute_neowise_metrics(nw)
        print(f"  NEOWISE-R: {nw_metrics}")

        ztf = query_ztf_lc(ra, dec, 2.0)
        ztf_metrics = compute_ztf_dip_metrics(ztf)
        print(f"  ZTF DR24: {ztf_metrics}")

        results.append({
            "name": ctrl["name"],
            "gaia_source_id": int(g["source_id"]),
            "ra": ra,
            "dec": dec,
            "Gmag": round(float(g["phot_g_mean_mag"]), 3),
            "bp_rp": round(float(g["bp_rp"]), 3),
            "M_G": round(float(g["mg"]), 3),
            "ruwe": round(float(g["ruwe"]), 3),
            "allwise": aw_rec,
            "neowise": nw_metrics,
            "ztf": ztf_metrics,
        })

    out_path = os.path.join(OUTDIR, "positive_controls.json")
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved positive control results to {out_path}")


if __name__ == "__main__":
    main()
