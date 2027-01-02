#!/usr/bin/env python3
"""
Step 2: NEOWISE-R 10-Year Mid-IR Screening of Short-Period Contact Binaries
Queries IRSA Gator neowiser_p1bs_psd for clean Gaia DR3 EW systems,
applies strict photometric quality filters, and identifies statistically significant
secular W2 brightening (w2_z < -4, LOO < -3.5) or W1-W2 reddening (col_z > 4, LOO > 3.5).
"""

import concurrent.futures
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import spearmanr

sys.path.insert(0, "/tmp/cosmic-hunt-8-mergers")
from step1_injection_recovery import fit_neowise_trend


GATOR_URL = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
SELCOLS = (
    "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,"
    "qual_frame,qi_fact,saa_sep,moon_masked,w1rchi2,w2rchi2,nb"
)


def parse_ipac_table(text):
    """Parse IRSA Gator IPAC ASCII table into list of dicts."""
    lines = text.splitlines()
    col_names = None
    data_start = 0
    for idx, line in enumerate(lines):
        if line.startswith("|") and col_names is None:
            col_names = [c.strip() for c in line.strip("|").split("|")]
            data_start = idx + 4
            break
    if col_names is None:
        return []
    rows = []
    for line in lines[data_start:]:
        s = line.strip()
        if not s or s.startswith("\\") or s.startswith("|"):
            continue
        parts = s.split()
        if len(parts) < len(col_names):
            continue
        row = dict(zip(col_names, parts[: len(col_names)]))
        rows.append(row)
    return rows


def query_neowise_one(row_dict, max_retries=2):
    """Fetch and fit NEOWISE-R 10-year light curve for one Gaia contact binary."""
    sid = row_dict["source_id"]
    ra = float(row_dict["ra"])
    dec = float(row_dict["dec"])
    params = {
        "catalog": "neowiser_p1bs_psd",
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:.6f}",
        "radius": "3",
        "radunits": "arcsec",
        "outfmt": "1",
        "selcols": SELCOLS,
    }
    text = None
    for attempt in range(max_retries + 1):
        try:
            r = requests.get(GATOR_URL, params=params, timeout=25)
            if r.status_code == 200 and "|" in r.text:
                text = r.text
                break
        except Exception:
            pass
        time.sleep(0.5 * (attempt + 1))

    out = dict(row_dict)
    out["nw_status"] = "failed"
    out["nw_n_raw"] = 0
    out["nw_n_clean"] = 0
    out["nw_n_visits"] = 0
    out["nw_nb_gt1_frac"] = np.nan

    if text is None:
        return out

    rows = parse_ipac_table(text)
    out["nw_n_raw"] = len(rows)
    if len(rows) < 20:
        out["nw_status"] = "too_few_raw"
        return out

    mjds, w1s, w1es, w2s, w2es, nbs = [], [], [], [], [], []
    for rec in rows:
        try:
            qf = int(float(rec["qual_frame"]))
            qi = float(rec["qi_fact"])
            saa = float(rec["saa_sep"])
            mm = rec["moon_masked"]
            dist = float(rec.get("dist", "0.0"))
            nb = int(float(rec["nb"]))
            r1 = float(rec["w1rchi2"])
            r2 = float(rec["w2rchi2"])
            mjd = float(rec["mjd"])
            w1 = float(rec["w1mpro"])
            w1e = float(rec["w1sigmpro"])
            w2 = float(rec["w2mpro"])
            w2e = float(rec["w2sigmpro"])
        except Exception:
            continue

        if qf <= 0 or qi <= 0.0 or saa <= 5.0 or mm != "00":
            continue
        if dist > 2.5 or r1 > 50.0 or r2 > 50.0 or nb > 2:
            continue
        if not (math.isfinite(w1) and math.isfinite(w2) and math.isfinite(w1e) and math.isfinite(w2e)):
            continue
        if w1e <= 0 or w2e <= 0 or w1e > 0.5 or w2e > 0.5:
            continue

        mjds.append(mjd)
        w1s.append(w1)
        w1es.append(w1e)
        w2s.append(w2)
        w2es.append(w2e)
        nbs.append(nb)

    out["nw_n_clean"] = len(mjds)
    if len(mjds) < 30:
        out["nw_status"] = "too_few_clean"
        return out

    out["nw_nb_gt1_frac"] = float(np.mean(np.array(nbs) > 1))
    mjd_a = np.array(mjds)
    w1_a = np.array(w1s)
    w1e_a = np.array(w1es)
    w2_a = np.array(w2s)
    w2e_a = np.array(w2es)

    fit = fit_neowise_trend(mjd_a, w1_a, w1e_a, w2_a, w2e_a)
    if not fit.get("ok"):
        out["nw_status"] = "too_few_visits"
        out["nw_n_visits"] = fit.get("n_visits", 0)
        return out

    # Also compute visit-level Spearman monotonicity
    order = np.argsort(mjd_a)
    ms = mjd_a[order]
    splits = np.where(np.diff(ms) > 30.0)[0] + 1
    groups = np.split(np.arange(len(ms)), splits)
    vt, vw2, vcol = [], [], []
    for idx in groups:
        if len(idx) < 4:
            continue
        vt.append(float(np.median(ms[idx])))
        vw2.append(float(np.median(w2_a[order][idx])))
        vcol.append(float(np.median((w1_a - w2_a)[order][idx])))
    rho_w2 = float(spearmanr(vt, vw2).statistic) if len(vt) >= 6 else 0.0
    rho_col = float(spearmanr(vt, vcol).statistic) if len(vt) >= 6 else 0.0

    out["nw_status"] = "ok"
    out["nw_n_visits"] = fit["n_visits"]
    out["nw_baseline_yr"] = fit["baseline_yr"]
    out["nw_w1_med"] = fit["w1_med"]
    out["nw_w2_med"] = fit["w2_med"]
    out["nw_col_med"] = fit["col_med"]
    out["nw_w1_slope"] = fit["w1_slope"]
    out["nw_w1_z"] = fit["w1_z"]
    out["nw_w1_loo_z"] = fit["w1_loo_z"]
    out["nw_w2_slope"] = fit["w2_slope"]
    out["nw_w2_err"] = fit["w2_err"]
    out["nw_w2_z"] = fit["w2_z"]
    out["nw_w2_loo_z"] = fit["w2_loo_z"]
    out["nw_col_slope"] = fit["col_slope"]
    out["nw_col_err"] = fit["col_err"]
    out["nw_col_z"] = fit["col_z"]
    out["nw_col_loo_z"] = fit["col_loo_z"]
    out["nw_rho_w2"] = rho_w2
    out["nw_rho_col"] = rho_col
    return out


def main():
    cat_path = Path("/tmp/cosmic-hunt-8-mergers/gaia_ew_catalog.csv")
    df = pd.read_csv(cat_path)
    # Sort by shortest period first, then brightest G mag (prioritizing merger regime)
    df = df.sort_values(["period_d", "phot_g_mean_mag"]).reset_index(drop=True)
    max_targets = int(sys.argv[1]) if len(sys.argv) > 1 else min(len(df), 800)
    sub = df.iloc[:max_targets].copy()
    print(f"Screening {len(sub)} / {len(df)} clean Gaia DR3 EW contact binaries via NEOWISE-R...")

    t0 = time.time()
    records = sub.to_dict(orient="records")
    results = []
    done = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(query_neowise_one, rec) for rec in records]
        for fut in concurrent.futures.as_completed(futs):
            results.append(fut.result())
            done += 1
            if done % 100 == 0 or done == len(records):
                elapsed = time.time() - t0
                ok_n = sum(1 for r in results if r["nw_status"] == "ok")
                print(f"  Progress: {done}/{len(records)} ({ok_n} ok) in {elapsed:.1f}s", flush=True)

    res_df = pd.DataFrame(results)
    out_all = Path("/tmp/cosmic-hunt-8-mergers/neowise_screen_results.csv")
    res_df.to_csv(out_all, index=False)

    ok_df = res_df[res_df["nw_status"] == "ok"].copy()
    # Select > 4 sigma brightening in W2 OR > 4 sigma reddening in W1-W2 (with LOO robustness)
    cand_mask = (
        ((ok_df["nw_w2_z"] < -4.0) & (ok_df["nw_w2_loo_z"] < -3.5))
        | ((ok_df["nw_col_z"] > 4.0) & (ok_df["nw_col_loo_z"] > 3.5))
    )
    cands = ok_df[cand_mask].copy()
    # Rank by combined IR dust score: (-w2_loo_z) + (+col_loo_z)
    cands["ir_dust_score"] = (-cands["nw_w2_loo_z"]) + cands["nw_col_loo_z"]
    cands = cands.sort_values("ir_dust_score", ascending=False).reset_index(drop=True)

    out_cands = Path("/tmp/cosmic-hunt-8-mergers/neowise_top_candidates.csv")
    cands.to_csv(out_cands, index=False)

    summary = {
        "total_queried": len(res_df),
        "neowise_ok": len(ok_df),
        "ir_candidates_gt4sig": len(cands),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    print("SUMMARY:", json.dumps(summary, indent=2))
    if len(cands) > 0:
        cols = [
            "source_id", "ra", "dec", "phot_g_mean_mag", "period_d",
            "nw_w2_slope", "nw_w2_z", "nw_w2_loo_z", "nw_col_slope", "nw_col_z", "nw_col_loo_z",
            "nw_rho_w2", "nw_rho_col", "nw_nb_gt1_frac", "ir_dust_score"
        ]
        print(cands[cols].head(25).to_string(index=False))


if __name__ == "__main__":
    main()
