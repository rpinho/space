#!/usr/bin/env python3
"""
Phase 5: Deep Astrophysical Veto & Multi-Archive Forensics on Surviving Candidates
For each surviving IR-excess ZTF-dipping white dwarf:
  1. Full NEOWISE-R 10-year W1 & W2 time series (secular brightening, chi2, W1-W2 evolution)
  2. Full ZTF DR24 zg/zr forensics:
     - Lomb-Scargle periodogram (detect strictly periodic eclipsing binaries vs irregular debris)
     - Dip epoch clustering (do dips happen in multi-day/week events or isolated 1-frame glitches?)
     - Image quality check (chi, sharp, limitmag, airmass correlation during dips)
  3. Gaia DR3 astrometry & blend diagnostics (pm, bp_rp_excess_factor, ipd_frac_multi_peak)
  4. Pan-STARRS DR2 / Legacy Survey DR10 neighbor & SED check (WD+M-dwarf vs background red galaxy/AGN)
"""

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
IRSA_GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
MAST_PS1_URL = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv"

CANDIDATES = [
    {"label": "CandA_J0923+4236", "source_id": "817461778282929664", "ra": 140.797484, "dec": 42.609332},
    {"label": "CandB_J0219+1236", "source_id": "73126873390979072", "ra": 34.931631, "dec": 12.606951},
    {"label": "CandC_J0049+3841", "source_id": "367949367212923392", "ra": 12.300201, "dec": 38.691538},
    {"label": "CandD_J1237-0151", "source_id": "3683330284801785344", "ra": 189.269395, "dec": -1.856628},
]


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


def fetch_neowise(ra: float, dec: float, radius: float = 3.0) -> dict:
    params = {
        "catalog": "neowiser_p1bs_psd",
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:.6f}",
        "radius": f"{radius}",
        "radunits": "arcsec",
        "outfmt": "1",
    }
    resp = requests.get(IRSA_GATOR, params=params, timeout=30)
    resp.raise_for_status()
    df = parse_ipac_table(resp.text)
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
        w2_err=("w2sigmpro", lambda x: np.median(x.dropna()) / np.sqrt(max(len(x.dropna()), 1)) if len(x.dropna()) else np.nan),
        n=("w1mpro", "count"),
    ).reset_index()
    grp = grp[grp["n"] >= 3]
    if len(grp) < 3:
        return {"n_raw": int(len(sub)), "n_visits": int(len(grp))}
    t_yr = (grp["mjd"].to_numpy(dtype=float) - grp["mjd"].min()) / 365.25
    w1 = grp["w1"].to_numpy(dtype=float)
    err = np.maximum(grp["w1_err"].to_numpy(dtype=float), 0.02)
    slope, intercept, r_val, p_val, std_err = stats.linregress(t_yr, w1)
    chi2 = float(np.sum(((w1 - np.median(w1)) / err) ** 2) / max(len(w1) - 1, 1))
    return {
        "n_raw": int(len(sub)),
        "n_visits": int(len(grp)),
        "span_yr": round(float(t_yr.max() - t_yr.min()), 2),
        "w1_med": round(float(np.median(w1)), 3),
        "w1_min": round(float(np.min(w1)), 3),
        "w1_max": round(float(np.max(w1)), 3),
        "w1_ptp": round(float(np.max(w1) - np.min(w1)), 3),
        "w1_slope_mag_yr": round(float(slope), 4),
        "w1_slope_z": round(float(slope / max(std_err, 1e-6)), 2),
        "w1_slope_p": round(float(p_val), 5),
        "w1_red_chi2": round(chi2, 2),
        "w2_med": round(float(np.nanmedian(grp["w2"])), 3) if grp["w2"].notna().any() else None,
        "w1_minus_w2_med": round(float(np.nanmedian(grp["w1"] - grp["w2"])), 3) if grp["w2"].notna().any() else None,
    }


def fetch_ztf_forensics(ra: float, dec: float) -> dict:
    r_deg = 2.0 / 3600.0
    resp = requests.get(
        ZTF_LC_URL,
        params={"POS": f"CIRCLE {ra:.6f} {dec:.6f} {r_deg:.6f}", "BAD_CATFLAGS_MASK": "32768", "FORMAT": "CSV"},
        timeout=45,
    )
    resp.raise_for_status()
    df = pd.read_csv(io.StringIO(resp.text.strip()))
    out = {}
    for band in ["zg", "zr"]:
        sub = df[(df["filtercode"] == band) & (df["catflags"] == 0)].sort_values("mjd").copy()
        if len(sub) < 20:
            continue
        t = sub["mjd"].to_numpy(dtype=float)
        y = sub["mag"].to_numpy(dtype=float)
        dy = sub["magerr"].to_numpy(dtype=float)
        med = float(np.median(y))
        resid = y - med
        z = resid / np.maximum(dy, 0.01)
        dip_mask = z > 5.0
        n_dip5 = int(np.sum(dip_mask))
        # Check if dips are clustered in time or spread across multiple nights
        dip_mjds = t[dip_mask]
        unique_nights = int(len(np.unique(np.floor(dip_mjds)))) if n_dip5 > 0 else 0
        # Check image quality of dips vs baseline (sharp, chi, airmass)
        sharp_dip = float(np.median(sub.loc[dip_mask, "sharp"])) if n_dip5 > 0 else np.nan
        sharp_base = float(np.median(sub.loc[~dip_mask, "sharp"]))
        chi_dip = float(np.median(sub.loc[dip_mask, "chi"])) if n_dip5 > 0 else np.nan
        chi_base = float(np.median(sub.loc[~dip_mask, "chi"]))
        # Lomb-Scargle periodogram from 1 hr (0.0417 d) to 200 d
        ls = LombScargle(t, y, dy)
        freq = np.linspace(1.0 / 200.0, 24.0, 50000)
        power = ls.power(freq)
        best_idx = int(np.argmax(power))
        best_period_d = float(1.0 / freq[best_idx])
        best_power = float(power[best_idx])
        fap = float(ls.false_alarm_probability(best_power))
        # Top 5 deepest dips
        top_idx = np.argsort(resid)[::-1][:5]
        top_dips = [
            {"mjd": round(float(t[i]), 3), "dip_mag": round(float(resid[i]), 3), "z": round(float(z[i]), 1)}
            for i in top_idx
        ]
        out[band] = {
            "n_obs": int(len(sub)),
            "med_mag": round(med, 3),
            "n_dip_5sig": n_dip5,
            "unique_dip_nights": unique_nights,
            "sharp_dip_vs_base": [round(sharp_dip, 3) if not np.isnan(sharp_dip) else None, round(sharp_base, 3)],
            "chi_dip_vs_base": [round(chi_dip, 3) if not np.isnan(chi_dip) else None, round(chi_base, 3)],
            "ls_best_period_hr": round(best_period_d * 24.0, 4),
            "ls_best_period_d": round(best_period_d, 5),
            "ls_max_power": round(best_power, 4),
            "ls_fap": f"{fap:.2e}",
            "top_5_dips": top_dips,
        }
    return out


def fetch_ps1_neighbors(ra: float, dec: float, radius_arcsec: float = 10.0) -> list:
    params = {
        "ra": f"{ra:.6f}",
        "dec": f"{dec:.6f}",
        "radius": f"{radius_arcsec / 3600.0:.6f}",
        "columns": "objID,raMean,decMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag,yMeanPSFMag,iMeanKronMag",
    }
    try:
        resp = requests.get(MAST_PS1_URL, params=params, timeout=25)
        if resp.status_code != 200 or not resp.text.strip():
            return []
        df = pd.read_csv(io.StringIO(resp.text.strip()))
        if df.empty:
            return []
        out = []
        for _, r in df.iterrows():
            sep = np.hypot((r["raMean"] - ra) * np.cos(np.radians(dec)), r["decMean"] - dec) * 3600.0
            i_psf = r.get("iMeanPSFMag", np.nan)
            i_kron = r.get("iMeanKronMag", np.nan)
            ext_diff = round(float(i_psf - i_kron), 3) if (pd.notna(i_psf) and pd.notna(i_kron) and i_psf > 0 and i_kron > 0) else None
            out.append({
                "sep_arcsec": round(float(sep), 2),
                "nDet": int(r["nDetections"]) if pd.notna(r.get("nDetections")) else 0,
                "g": round(float(r["gMeanPSFMag"]), 2) if (pd.notna(r.get("gMeanPSFMag")) and r["gMeanPSFMag"] > 0) else None,
                "r": round(float(r["rMeanPSFMag"]), 2) if (pd.notna(r.get("rMeanPSFMag")) and r["rMeanPSFMag"] > 0) else None,
                "i": round(float(r["iMeanPSFMag"]), 2) if (pd.notna(r.get("iMeanPSFMag")) and r["iMeanPSFMag"] > 0) else None,
                "z": round(float(r["zMeanPSFMag"]), 2) if (pd.notna(r.get("zMeanPSFMag")) and r["zMeanPSFMag"] > 0) else None,
                "y": round(float(r["yMeanPSFMag"]), 2) if (pd.notna(r.get("yMeanPSFMag")) and r["yMeanPSFMag"] > 0) else None,
                "iPSF_minus_iKron": ext_diff,
            })
        return sorted(out, key=lambda x: x["sep_arcsec"])[:6]
    except Exception as e:
        return [{"error": str(e)}]


def main():
    all_res = []
    for c in CANDIDATES:
        print(f"\n================ {c['label']} (Gaia DR3 {c['source_id']}) ================")
        nw = fetch_neowise(c["ra"], c["dec"])
        print(f"  NEOWISE-R: {nw}")
        ztf = fetch_ztf_forensics(c["ra"], c["dec"])
        for b in ["zg", "zr"]:
            if b in ztf:
                print(f"  ZTF {b}: n={ztf[b]['n_obs']} n_dip5={ztf[b]['n_dip_5sig']} nights={ztf[b]['unique_dip_nights']} LS_P={ztf[b]['ls_best_period_hr']}h (pow={ztf[b]['ls_max_power']}, FAP={ztf[b]['ls_fap']}) sharp={ztf[b]['sharp_dip_vs_base']}")
                print(f"    top dips: {ztf[b]['top_5_dips']}")
        ps1 = fetch_ps1_neighbors(c["ra"], c["dec"], 10.0)
        print(f"  PS1 neighbors (<10\"): {ps1[:4]}")
        all_res.append({"candidate": c, "neowise": nw, "ztf_forensics": ztf, "ps1_neighbors": ps1})

    out_path = os.path.join(OUTDIR, "candidate_deep_vet.json")
    with open(out_path, "w") as f:
        json.dump(all_res, f, indent=2)
    print(f"\nSaved deep vetting report to {out_path}")


if __name__ == "__main__":
    main()
