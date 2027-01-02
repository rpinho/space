#!/usr/bin/env python3
"""
Step 3b: Full NEOWISE-R + ZTF O-C + Gaia Blend Check on ALL 14 Red-AllWISE Contact Binaries
(9 short-period P=0.18-0.35 d with W1-W2 > 0.15 + 5 V1309-Sco-period P=0.32-2.0 d with W1-W2 > 0.25)
"""

import concurrent.futures
import json
import sys
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, "/tmp/cosmic-hunt-8-mergers")
from step1_injection_recovery import fit_quadratic_ephemeris
from step2_neowise_screen import query_neowise_one
from step3_optical_oc_and_veto import fetch_ztf_lc, check_gaia_neighbors, compute_seasonal_oc


def main():
    df1 = pd.read_csv("/tmp/cosmic-hunt-8-mergers/gaia_ew_allwise_red.csv")
    df1["subset"] = "short_P_red_AW"
    df2 = pd.read_csv("/tmp/cosmic-hunt-8-mergers/gaia_ew_v1309_red.csv")
    df2["subset"] = "v1309_P_red_AW"
    df = pd.concat([df1, df2], ignore_index=True).drop_duplicates("source_id")

    print(f"Checking {len(df)} red-AllWISE contact binaries (NEOWISE-R + ZTF O-C + Gaia neighbors)...")
    def work_one(row_dict):
        rec = query_neowise_one(row_dict)
        sid = int(row_dict["source_id"])
        ra, dec, p0 = float(row_dict["ra"]), float(row_dict["dec"]), float(row_dict["period_d"])
        ztf_df = fetch_ztf_lc(ra, dec)
        rec["ztf_n_tot"] = len(ztf_df)
        band_fits = {}
        for band in ["zr", "zg"]:
            bdf = ztf_df[ztf_df["filtercode"] == band] if len(ztf_df) > 0 else pd.DataFrame()
            rec[f"ztf_n_{band}"] = len(bdf)
            if len(bdf) >= 60:
                t_b = bdf["hjd"].to_numpy(dtype=float) - 2400000.5
                m_b = bdf["mag"].to_numpy(dtype=float)
                e_b = bdf["magerr"].to_numpy(dtype=float)
                med_m = float(np.median(m_b))
                mad_m = 1.4826 * float(np.median(np.abs(m_b - med_m)))
                keep = np.abs(m_b - med_m) < max(5.0 * mad_m, 1.5)
                t_b, m_b, e_b = t_b[keep], m_b[keep], e_b[keep]
                if len(t_b) >= 60 and (t_b.max() - t_b.min()) > 365.0:
                    fit = fit_quadratic_ephemeris(t_b, m_b, e_b, p0)
                    band_fits[band] = fit
                    rec[f"pdot_{band}"] = fit["pdot_d_yr"]
                    rec[f"snr_pdot_{band}"] = fit["snr_pdot"]
                    if fit["pdot_d_yr"] < -1.0e-6 and fit["snr_pdot"] < -4.0:
                        band_fits[f"{band}_oc"] = compute_seasonal_oc(
                            t_b, m_b, e_b, fit["p_quad"], fit["pdot_d_yr"], fit["t_mid"]
                        )
        best_band = None
        for b in ["zr", "zg"]:
            if b in band_fits:
                if best_band is None or band_fits[b]["n_pts"] > band_fits[best_band]["n_pts"]:
                    best_band = b
        rec["best_ztf_band"] = best_band if best_band else "none"
        rec["best_pdot"] = band_fits[best_band]["pdot_d_yr"] if best_band else np.nan
        rec["best_snr_pdot"] = band_fits[best_band]["snr_pdot"] if best_band else np.nan
        gn = check_gaia_neighbors(sid, ra, dec, row_dict.get("pmra"), row_dict.get("pmdec"))
        rec.update({k: v for k, v in gn.items() if k != "neighbors_detail"})
        print(f"  Done red-AW Gaia {sid} (P={p0:.4f}, AW_col={row_dict['aw_w1_w2']:.2f}, nw_w2_z={rec.get('nw_w2_z', np.nan):.1f}, pdot={rec['best_pdot']:.2e}, snr={rec['best_snr_pdot']:.1f})", flush=True)
        return str(sid), rec, {"row": rec, "ztf_band_fits": band_fits, "gaia_neighbors": gn}

    rows = []
    details = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for sid_s, rec, det in ex.map(work_one, df.to_dict(orient="records")):
            rows.append(rec)
            details[sid_s] = det

    out = pd.DataFrame(rows)
    out.to_csv("/tmp/cosmic-hunt-8-mergers/step3b_red_allwise_vetted.csv", index=False)
    Path("/tmp/cosmic-hunt-8-mergers/step3b_red_allwise_details.json").write_text(
        json.dumps(details, indent=2, default=str)
    )
    cols = [
        "subset", "source_id", "ra", "dec", "phot_g_mean_mag", "period_d", "aw_w1_w2",
        "nw_w2_slope", "nw_w2_z", "nw_col_slope", "nw_col_z",
        "best_ztf_band", "best_pdot", "best_snr_pdot", "n_gaia_within_6p5"
    ]
    avail = [c for c in cols if c in out.columns]
    print(out[avail].to_string(index=False))


if __name__ == "__main__":
    main()
