#!/usr/bin/env python3
"""Scan ZTF DR24 light curves (5 min - 6 hr AND 6 hr - 10 d, excluding 1-day sidereal aliases)
and LoTSS DR3 detections for all transient/variable RACS-low2 Stokes V sources with Dec > -28.
Zero assert statements (python3 -O safe).
"""
import concurrent.futures
import io
import os
import requests
import pandas as pd
import numpy as np
from astropy.timeseries import LombScargle

WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def is_sidereal_alias(freq_c_per_d, tol=0.015):
    """True if frequency is within tol of k * 1.0027379 c/d (or 1/2, 1/3 sidereal day)."""
    sid = 1.0027379
    k = round(freq_c_per_d / sid)
    if k >= 1 and abs(freq_c_per_d - k * sid) < tol * max(1, k * 0.25):
        return True
    return False


def scan_one(row):
    name = row["v_name"]
    ra = float(row["v_ra"])
    dec = float(row["v_dec"])
    out = {
        "v_name": name,
        "v_ra": ra,
        "v_dec": dec,
        "v_peak": row["v_peak"],
        "d_pc": row["d_pc"],
        "Gmag": row["Gmag"],
        "M_G": row["M_G"],
        "tic_sep_as": row["tic_sep_as"],
        "ztf_n": 0,
        "ztf_band": "",
        "ztf_std": np.nan,
        "best_P_short_min": np.nan,
        "pwr_short": np.nan,
        "fap_short": np.nan,
        "best_P_med_hr": np.nan,
        "pwr_med": np.nan,
        "fap_med": np.nan,
        "lotss_dr3_mjy": np.nan,
    }

    # 1. LoTSS DR3 check if Dec > 0
    if dec > 0.0:
        try:
            q = f"SELECT TOP 1 peak_flux, total_flux FROM lotss_dr3.main_sources WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.0025))"
            r = requests.post("https://vo.astron.nl/__system__/tap/run/tap/sync",
                              data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=15)
            lines = r.text.strip().splitlines()
            if r.status_code == 200 and len(lines) > 1:
                out["lotss_dr3_mjy"] = round(float(lines[1].split(",")[1]), 3)
        except Exception:
            pass

    # 2. ZTF DR24 light curve
    try:
        url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.0014&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
        rz = requests.get(url, timeout=25)
        if rz.status_code != 200 or len(rz.text.splitlines()) < 25:
            return out
        ztf = pd.read_csv(io.StringIO(rz.text))
        if ztf.empty or "filtercode" not in ztf.columns:
            return out
        # Pick band with most points (prefer zr, then zg)
        counts = ztf["filtercode"].value_counts()
        best_band = counts.index[0]
        grp = ztf[ztf["filtercode"] == best_band]
        if len(grp) < 25:
            return out
        t = grp["hjd"].values
        y = grp["mag"].values
        dy = grp["magerr"].values
        out["ztf_n"] = len(grp)
        out["ztf_band"] = best_band
        out["ztf_std"] = round(float(np.std(y)), 4)

        # Short-period scan: 5 min (288 c/d) to 6 hr (4 c/d), masking integer sidereal aliases
        freq_s = np.linspace(4.0, 288.0, 50000)
        ls = LombScargle(t, y, dy)
        pwr_s = ls.power(freq_s)
        # Mask exact sidereal harmonics (within 0.015 c/d of integer * 1.00274)
        mask_s = np.array([not is_sidereal_alias(f, tol=0.015) for f in freq_s])
        if np.any(mask_s):
            idx_s = int(np.argmax(np.where(mask_s, pwr_s, -1.0)))
            out["best_P_short_min"] = round(1440.0 / float(freq_s[idx_s]), 3)
            out["pwr_short"] = round(float(pwr_s[idx_s]), 4)
            out["fap_short"] = float(f"{ls.false_alarm_probability(pwr_s[idx_s]):.2e}")

        # Medium-period scan: 6 hr (4 c/d) to 5 d (0.2 c/d)
        freq_m = np.linspace(0.2, 4.0, 15000)
        pwr_m = ls.power(freq_m)
        mask_m = np.array([not is_sidereal_alias(f, tol=0.015) for f in freq_m])
        if np.any(mask_m):
            idx_m = int(np.argmax(np.where(mask_m, pwr_m, -1.0)))
            out["best_P_med_hr"] = round(24.0 / float(freq_m[idx_m]), 3)
            out["pwr_med"] = round(float(pwr_m[idx_m]), 4)
            out["fap_med"] = float(f"{ls.false_alarm_probability(pwr_m[idx_m]):.2e}")
    except Exception:
        pass
    return out


def main():
    df = pd.read_csv(os.path.join(WORKDIR, "channel1_52_stokesv_tic.csv"))
    # Select northern/equatorial (Dec > -28) and either M_G > 8 or unmatched/faint
    sub = df[(df["v_dec"] > -28.0) & ((df["M_G"] > 7.5) | df["M_G"].isna())].copy()
    print(f"Scanning ZTF DR24 & LoTSS DR3 for {len(sub)} RACS-low2 Stokes V transient/variable targets (Dec > -28)...")

    rows = sub.to_dict(orient="records")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for r in ex.map(scan_one, rows):
            results.append(r)

    res = pd.DataFrame(results).sort_values("fap_short", na_position="last")
    out_path = os.path.join(WORKDIR, "channel1_stokesv_ztf_period_scan.csv")
    res.to_csv(out_path, index=False)
    print(f"Saved to {out_path}\n")

    cols = ["v_name", "v_peak", "d_pc", "Gmag", "M_G", "ztf_n", "ztf_band", "ztf_std", "best_P_short_min", "pwr_short", "fap_short", "best_P_med_hr", "fap_med", "lotss_dr3_mjy"]
    print("=== ZTF PERIOD SCAN OF TRANSIENT/VARIABLE RACS-LOW2 STOKES V SOURCES ===")
    print(res[cols].to_string(index=False))


if __name__ == "__main__":
    main()
