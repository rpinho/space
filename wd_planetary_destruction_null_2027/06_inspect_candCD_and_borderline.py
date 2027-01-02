#!/usr/bin/env python3
"""
Phase 5b: Frame-by-frame ZTF artifact check for CandC (J0049+3841) and CandD (J1237-0151),
plus check of ALL high-variability objects (red_chi2 >= 2.0) in the 313 IR-excess WD scan.
"""

import io
import os
import numpy as np
import pandas as pd
import requests

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
ZTF_LC_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"


def inspect_ztf_dips(label: str, ra: float, dec: float):
    r_deg = 2.0 / 3600.0
    resp = requests.get(
        ZTF_LC_URL,
        params={"POS": f"CIRCLE {ra:.6f} {dec:.6f} {r_deg:.6f}", "BAD_CATFLAGS_MASK": "32768", "FORMAT": "CSV"},
        timeout=45,
    )
    df = pd.read_csv(io.StringIO(resp.text.strip()))
    print(f"\n=== Frame-by-Frame Dip Inspection: {label} ===")
    for band in ["zg", "zr"]:
        sub = df[(df["filtercode"] == band) & (df["catflags"] == 0)].sort_values("mjd").copy()
        if sub.empty:
            continue
        med = float(np.median(sub["mag"]))
        sub["dip"] = sub["mag"] - med
        sub["z"] = sub["dip"] / np.maximum(sub["magerr"], 0.01)
        dips = sub[sub["z"] > 4.5].sort_values("dip", ascending=False)
        print(f"  Band {band} (med={med:.3f}, n={len(sub)}, n_dip>4.5sig={len(dips)}):")
        for _, r in dips.head(10).iterrows():
            # Check same-night observations (within +-0.5 day)
            same_night = sub[(np.abs(sub["mjd"] - r["mjd"]) < 0.5) & (sub["mjd"] != r["mjd"])]
            sn_str = f"same_night_n={len(same_night)} med_dip={same_night['dip'].median():+.3f}" if len(same_night) else "isolated_night"
            print(
                f"    mjd={r['mjd']:.4f} dip={r['dip']:+.3f} z={r['z']:.1f} "
                f"sharp={r['sharp']:+.3f} chi={r['chi']:.2f} lim={r['limitmag']:.2f} air={r['airmass']:.2f} | {sn_str}"
            )


def main():
    inspect_ztf_dips("CandC_J0049+3841", 12.300201, 38.691538)
    inspect_ztf_dips("CandD_J1237-0151", 189.269395, -1.856628)

    # Also inspect ALL objects in the 313 scan with max(zg_red_chi2, zr_red_chi2) >= 2.5
    df = pd.read_csv(os.path.join(OUTDIR, "ztf_scanned_ir_wds.csv"), dtype={"source_id": str})
    df["max_chi2"] = df[["zg_red_chi2", "zr_red_chi2"]].max(axis=1)
    hv = df[df["max_chi2"] >= 2.5].sort_values("max_chi2", ascending=False)
    print(f"\n=== ALL IR-Excess WDs with ZTF red_chi2 >= 2.5 ({len(hv)} objects) ===")
    cols = [
        "source_id", "ra", "dec", "Gmag", "bp_rp", "w1_minus_w2",
        "zg_red_chi2", "zg_skew", "zg_n_dip_5sig", "zg_dip_asym",
        "zr_red_chi2", "zr_skew", "zr_n_dip_5sig", "zr_dip_asym",
    ]
    print(hv[cols].to_string(index=False))


if __name__ == "__main__":
    main()
