#!/usr/bin/env python3
"""Channel 1: Cross-match all 221 RACS-low2 Stokes V circularly polarized sources
against IRSA Gaia DR3 (gaia_dr3_source) with proper-motion alignment to epoch 2022.5.
Zero assert statements (python3 -O safe).
"""
import concurrent.futures
import io
import math
import os
import sys
import requests
import pandas as pd
import numpy as np

IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    """Great-circle angular separation in arcseconds."""
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    sin_d = math.sin((d2 - d1) / 2.0)
    sin_r = math.sin((r2 - r1) / 2.0)
    a = sin_d * sin_d + math.cos(d1) * math.cos(d2) * sin_r * sin_r
    c = 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))
    return math.degrees(c) * 3600.0


def query_one(row_dict):
    ra = float(row_dict["ra"])
    dec = float(row_dict["dec"])
    adql = (
        "SELECT source_id, ra, dec, ref_epoch, parallax, parallax_error, "
        "pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, astrometric_excess_noise, "
        "astrometric_excess_noise_sig, non_single_star, phot_variable_flag, "
        "radial_velocity, radial_velocity_error "
        f"FROM gaia_dr3_source "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.005)) = 1"
    )
    try:
        r = requests.post(
            IRSA_TAP,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
            timeout=25,
        )
        if r.status_code != 200 or not r.text.startswith("source_id,"):
            return []
        df = pd.read_csv(io.StringIO(r.text))
        if df.empty:
            return []
    except Exception:
        return []

    epoch_racs = 2022.5
    out = []
    for _, g in df.iterrows():
        g_ra = float(g["ra"])
        g_dec = float(g["dec"])
        ref_ep = float(g["ref_epoch"]) if pd.notna(g["ref_epoch"]) else 2016.0
        pmra = float(g["pmra"]) if pd.notna(g["pmra"]) else 0.0
        pmdec = float(g["pmdec"]) if pd.notna(g["pmdec"]) else 0.0
        dt = epoch_racs - ref_ep
        cosd = max(1e-6, math.cos(math.radians(g_dec)))
        prop_ra = g_ra + (pmra * dt) / (3.6e6 * cosd)
        prop_dec = g_dec + (pmdec * dt) / 3.6e6
        sep_raw = angsep_arcsec(ra, dec, g_ra, g_dec)
        sep_pm = angsep_arcsec(ra, dec, prop_ra, prop_dec)
        if sep_pm <= 5.0:
            plx = float(g["parallax"]) if pd.notna(g["parallax"]) else np.nan
            gmag = float(g["phot_g_mean_mag"]) if pd.notna(g["phot_g_mean_mag"]) else np.nan
            bprp = float(g["bp_rp"]) if pd.notna(g["bp_rp"]) else np.nan
            d_pc = 1000.0 / plx if (pd.notna(plx) and plx > 0.1) else np.nan
            m_g = (
                gmag + 5.0 * math.log10(plx / 100.0)
                if (pd.notna(plx) and plx > 0.1 and pd.notna(gmag))
                else np.nan
            )
            out.append({
                "racs_name": row_dict["name"],
                "racs_ra": ra,
                "racs_dec": dec,
                "v_total_mjy": float(row_dict["total_flux"]) if pd.notna(row_dict["total_flux"]) else np.nan,
                "v_peak_mjy": float(row_dict["peak_flux"]) if pd.notna(row_dict["peak_flux"]) else np.nan,
                "gaia_source_id": int(g["source_id"]),
                "gaia_ra": g_ra,
                "gaia_dec": g_dec,
                "sep_raw_arcsec": round(sep_raw, 3),
                "sep_pm_arcsec": round(sep_pm, 3),
                "parallax": round(plx, 3) if pd.notna(plx) else np.nan,
                "d_pc": round(d_pc, 1) if pd.notna(d_pc) else np.nan,
                "Gmag": round(gmag, 3) if pd.notna(gmag) else np.nan,
                "BP_RP": round(bprp, 3) if pd.notna(bprp) else np.nan,
                "M_G": round(m_g, 3) if pd.notna(m_g) else np.nan,
                "ruwe": round(float(g["ruwe"]), 3) if pd.notna(g["ruwe"]) else np.nan,
                "aen_sig": round(float(g["astrometric_excess_noise_sig"]), 2) if pd.notna(g["astrometric_excess_noise_sig"]) else np.nan,
                "nss": g["non_single_star"],
                "var_flag": g["phot_variable_flag"],
            })
    return out


def main():
    racs = pd.read_csv(os.path.join(WORKDIR, "racs_low2_v.csv"))
    rows = racs.to_dict(orient="records")
    print(f"Querying IRSA Gaia DR3 for all {len(rows)} RACS-low2 Stokes V sources...")

    matches = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for res in ex.map(query_one, rows):
            matches.extend(res)

    if not matches:
        print("No matches found.")
        return

    df_m = pd.DataFrame(matches).sort_values("sep_pm_arcsec")
    out_path = os.path.join(WORKDIR, "channel1_stokesv_gaia3_matches.csv")
    df_m.to_csv(out_path, index=False)
    print(f"Total matches within 5.0'' (PM-aligned): {len(df_m)} (saved to {out_path})")

    faint = df_m[(df_m["M_G"] > 8.0) & (df_m["d_pc"] < 500.0) & (df_m["sep_pm_arcsec"] <= 3.0)]
    print(f"\n=== Faint/Compact Stars (M_G > 8, d < 500 pc, sep <= 3''): {len(faint)} ===")

    wd_or_bin = faint[
        ((faint["M_G"] > 9.0) & (faint["BP_RP"] < 2.2))
        | (faint["ruwe"] > 1.4)
        | (faint["nss"].fillna(0) > 0)
    ]
    print(f"\n=== PRIORITY: WD / WD+M-Dwarf Bridge / High-RUWE / NSS ({len(wd_or_bin)}) ===")
    if not wd_or_bin.empty:
        print(wd_or_bin[["racs_name", "v_peak_mjy", "sep_pm_arcsec", "d_pc", "Gmag", "BP_RP", "M_G", "ruwe", "nss", "var_flag"]].to_string(index=False))

    print(f"\n=== ALL Faint Matches (M_G > 8, d < 500 pc, sep <= 2.5'') ===")
    tight = faint[faint["sep_pm_arcsec"] <= 2.5]
    print(tight[["racs_name", "v_peak_mjy", "sep_pm_arcsec", "d_pc", "Gmag", "BP_RP", "M_G", "ruwe", "nss"]].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
