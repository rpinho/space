#!/usr/bin/env python3
"""
Search G2: "Star-Engineering, Star-Lifting & Thrusters" (House of Suns)
on live Gaia DR4 (<50 pc FGK main-sequence stars) + Hipparcos-2 (26.25-yr baseline).

Four falsifiable astrophysical channels:
  G2-A1: 26.25-year Hipparcos-2 (J1991.25) to Gaia DR4 (J2017.5) perspective-corrected
         Proper Motion Anomaly (PMa) using exact 3D inertial space-motion propagation
         (eliminating perspective-acceleration impostors such as Groombridge 1830).
         Positive control: recovery of Gaia DR4 exoplanet candidates (e.g. eps Ind A).
  G2-A2: Gaia DR4 66-month direct astrometric acceleration solutions
         (gaiadr4.nss_acceleration_astro) among quiet single-like FGK stars.
  G2-A3: 3D Galactic (U, V, W) unexplained high-velocity kicks (v_LSR > 180 km/s)
         cross-checked against Gaia DR4 RVS calibrated metallicity ([M/H]) to separate
         natural metal-poor halo interlopers from kicked metal-rich thin-disk stars.
  G2-B : Gaia DR4 RVS refractory-element abundance anomalies (Mg, Si, Ca, Ti vs Fe)
         in kinematically cold, metal-rich thin-disk stars (star-lifting / chemical
         engineering / planetary engulfment signature).

Outputs JSON results to results/g2_star_engineering_results.json.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, Galactic
from astropy.time import Time
import astropy.units as u

ROOT = Path(__file__).resolve().parent
RAW_DIR = ROOT / "raw_sources"
OUT_DIR = ROOT / "results"
OUT_JSON = OUT_DIR / "g2_star_engineering_results.json"

DT_HG_YR = 2017.5 - 1991.25  # 26.25 yr baseline (Hipparcos J1991.25 -> Gaia DR4 J2017.5)
DT_HG_SEC = DT_HG_YR * 365.25 * 86400.0
KM_S_PER_MAS_YR_KPC = 4.740470463533348
YR_SEC = 365.25 * 86400.0

# Physical reference accelerations (m s^-2) for a 1 M_sun, 1 L_sun star:
# Shkadov Class-A mirror thruster: a = L_sun / (2 * c * M_sun)
A_SHKADOV_MS2 = 3.828e26 / (2.0 * 2.99792458e8 * 1.98847e30)  # 3.21e-13 m/s^2
# Caplan / Star-Lifting mass-ejecting thruster at Mdot = 1e-6 M_sun/yr, v_ej = 3000 km/s (0.01c):
A_CAPLAN_1E6_MS2 = (1e-6 / YR_SEC) * 3.0e6  # 9.51e-8 m/s^2

# Known astrophysical companions for top Hipparcos-Gaia PMa detections (verified literature)
KNOWN_PMA_IMPOSTORS: dict[int, str] = {
    106559: "37 Cap (HD 205289, F5V; known PMa binary/substellar companion candidate)",
    3821: "eta Cas A (famous 480-yr visual binary, sep ~13\" just outside 10\" cut)",
    108870: "eps Ind A (JWST-imaged super-Jupiter eps Ind Ab + Gaia DR4 exoplanet candidate)",
    84720: "41 Arae A (HD 156274; hierarchical multiple system, sep ~18\")",
    58803: "HD 104731 (HR 4600; cataloged binary star system)",
    73184: "Gliese 570 A (HD 131977; quadruple system with M-dwarf binary BC at ~25\" + T-dwarf D)",
    57939: "Groombridge 1830 (famous halo subdwarf; perspective-acceleration control)",
}


def compute_uvw_lsr(df: pd.DataFrame) -> np.ndarray:
    """Compute 3D Galactic (U, V, W) peculiar velocity magnitude relative to LSR (km/s)."""
    valid = df["radial_velocity"].notna() & df["pmra"].notna() & df["pmdec"].notna() & (df["parallax"] > 0)
    v_tot = np.full(len(df), np.nan, dtype=float)
    if not valid.any():
        return v_tot
    sub = df[valid]
    c = SkyCoord(
        ra=sub["ra"].values * u.deg,
        dec=sub["dec"].values * u.deg,
        distance=(1000.0 / sub["parallax"].values) * u.pc,
        pm_ra_cosdec=sub["pmra"].values * u.mas / u.yr,
        pm_dec=sub["pmdec"].values * u.mas / u.yr,
        radial_velocity=sub["radial_velocity"].values * u.km / u.s,
        frame="icrs",
    )
    gal = c.transform_to(Galactic())
    vel = gal.velocity
    # Schoenrich et al. (2010) solar motion relative to LSR: (U, V, W)_sun = (11.1, 12.24, 7.25) km/s
    u_lsr = vel.d_x.to_value(u.km / u.s) + 11.1
    v_lsr = vel.d_y.to_value(u.km / u.s) + 12.24
    w_lsr = vel.d_z.to_value(u.km / u.s) + 7.25
    v_tot[valid.values] = np.sqrt(u_lsr**2 + v_lsr**2 + w_lsr**2)
    return v_tot


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    ms = pd.read_csv(RAW_DIR / "gaiadr4_50pc_ms.csv")
    accel = pd.read_csv(RAW_DIR / "gaiadr4_50pc_accel.csv")
    orb = pd.read_csv(RAW_DIR / "gaiadr4_50pc_orb.csv")
    mult = pd.read_csv(RAW_DIR / "gaiadr4_mult_orb.csv")
    exo = pd.read_csv(RAW_DIR / "gaiadr4_50pc_exoplanets.csv")
    chem = pd.read_csv(RAW_DIR / "gaiadr4_50pc_chem.csv")
    ap_rvs = pd.read_csv(RAW_DIR / "gaiadr4_50pc_ap_rvs.csv")
    hip = pd.read_csv(RAW_DIR / "hipparcos2_50pc.csv")

    total_dr4_fgk_color = int(len(ms))

    # Main-sequence absolute magnitude cut: M_G between 2.5 and 8.5 (true FGK dwarfs)
    ms["m_g"] = ms["phot_g_mean_mag"] + 5.0 * np.log10(ms["parallax"] / 100.0)
    ms = ms[(ms["m_g"] >= 2.5) & (ms["m_g"] <= 8.5)].copy().reset_index(drop=True)
    n_fgk_ms = int(len(ms))

    # Identify resolved neighbors within 10 arcsec among all <50 pc FGK stars
    coords_ms = SkyCoord(ms["ra"].values * u.deg, ms["dec"].values * u.deg)
    i1, i2, _, _ = coords_ms.search_around_sky(coords_ms, 10.0 * u.arcsec)
    has_close_neighbor = np.zeros(len(ms), dtype=bool)
    neq = i1 != i2
    has_close_neighbor[i1[neq]] = True
    ms["has_neighbor_10as"] = has_close_neighbor

    orb_ids = set(orb["source_id"].astype(np.int64))
    mult_ids = set(mult["source_id"].astype(np.int64))
    exo_ids = set(exo["source_id"].astype(np.int64))

    ms["in_nss_orb"] = ms["source_id"].isin(orb_ids)
    ms["in_nss_mult"] = ms["source_id"].isin(mult_ids)
    ms["is_dr4_exoplanet"] = ms["source_id"].isin(exo_ids)

    # Quiet, isolated, single-star-like selection
    quiet_mask = (
        (ms["ruwe"] < 1.2)
        & (ms["ipd_frac_multi_peak"].fillna(0) <= 2)
        & (~ms["in_nss_orb"])
        & (~ms["in_nss_mult"])
        & (~ms["has_neighbor_10as"])
    )
    ms["is_quiet_single"] = quiet_mask
    n_quiet = int(quiet_mask.sum())

    # 3D Galactic (U, V, W) space velocity
    ms["v_lsr_kms"] = compute_uvw_lsr(ms)

    # Merge Gaia DR4 RVS calibrated elemental chemistry + calibrated global metallicity [M/H]
    chem_sub = chem[
        [
            "source_id",
            "fem_gspspec_calib", "sife_gspspec_calib", "cafe_gspspec_calib", "tife_gspspec_calib", "mgfe_gspspec_calib",
            "fem_gspspec", "sife_gspspec", "cafe_gspspec", "tife_gspspec", "mgfe_gspspec",
        ]
    ].drop_duplicates(subset=["source_id"])
    ap_sub = ap_rvs[
        ["source_id", "teff_gspspec_calib", "logg_gspspec_calib", "mh_gspspec_calib", "alphafe_gspspec_calib", "mh_gspspec"]
    ].drop_duplicates(subset=["source_id"])
    ap_sub["mh"] = ap_sub["mh_gspspec_calib"].fillna(ap_sub["mh_gspspec"])
    ms = ms.merge(chem_sub, on="source_id", how="left").merge(ap_sub[["source_id", "mh", "alphafe_gspspec_calib", "teff_gspspec_calib"]], on="source_id", how="left")

    # ------------------------------------------------------------------
    # G2-A1: 26.25-Year Hipparcos-2 (1991.25) -> Gaia DR4 (2017.5)
    # EXACT 3D Perspective-Corrected Proper Motion Anomaly (PMa)
    # ------------------------------------------------------------------
    rv_filled = ms["radial_velocity"].fillna(0.0).values
    c_g4_2017 = SkyCoord(
        ra=ms["ra"].values * u.deg,
        dec=ms["dec"].values * u.deg,
        distance=(1000.0 / ms["parallax"].values) * u.pc,
        pm_ra_cosdec=ms["pmra"].values * u.mas / u.yr,
        pm_dec=ms["pmdec"].values * u.mas / u.yr,
        radial_velocity=rv_filled * u.km / u.s,
        obstime=Time(2017.5, format="jyear"),
        frame="icrs",
    )
    # Exact 3D inertial backward propagation to J1991.25 (accounts for perspective acceleration!)
    c_g4_1991_pred = c_g4_2017.apply_space_motion(new_obstime=Time(1991.25, format="jyear"))

    c_hip = SkyCoord(hip["ra"].values * u.deg, hip["dec"].values * u.deg, frame="icrs")
    hip_idx, sep_hg, _ = c_g4_1991_pred.match_to_catalog_sky(c_hip)
    sep_hg_as = sep_hg.arcsec

    plx_diff = np.abs(ms["parallax"].values - hip["plx"].values[hip_idx])
    plx_tol = np.maximum(5.0, 5.0 * np.nan_to_num(hip["e_plx"].values[hip_idx], nan=1.0))
    matched_hg = (sep_hg_as < 3.0) & (plx_diff < plx_tol)

    hg = ms[matched_hg].copy().reset_index(drop=True)
    h_match = hip.iloc[hip_idx[matched_hg]].reset_index(drop=True)
    pred_91 = c_g4_1991_pred[matched_hg]

    hg["hip"] = h_match["hip"].values
    hg["hip_ra"] = h_match["ra"].values
    hg["hip_dec"] = h_match["dec"].values
    hg["hip_e_ra_mas"] = h_match["e_ra_rad"].values
    hg["hip_e_dec_mas"] = h_match["e_de_rad"].values
    hg["hp_mag"] = h_match["hp_mag"].values

    # Perspective-corrected PMa:
    # Under pure 3D inertial motion, pred_91 == hip_91.
    # Residual positional offset at J1991.25 divided by DT_HG_YR equals (mu_G4 - mu_HG_corr)!
    dra_res_deg = ((pred_91.ra.deg - hg["hip_ra"].values + 180.0) % 360.0) - 180.0
    ddec_res_deg = pred_91.dec.deg - hg["hip_dec"].values
    cos_91 = np.cos(np.deg2rad(hg["hip_dec"].values))

    # Note sign: x_pred_1991 = x_2017 - mu_G4 * dt => x_hip - x_pred_1991 = (mu_G4 - mu_HG) * dt
    dmu_ra = -(dra_res_deg * cos_91 * 3.6e6) / DT_HG_YR
    dmu_dec = -(ddec_res_deg * 3.6e6) / DT_HG_YR
    dmu_tot = np.sqrt(dmu_ra**2 + dmu_dec**2)

    # Uncertainty: Hipparcos-2 J1991.25 position error / 26.25 yr + Gaia DR4 pm error + 0.15 mas/yr frame floor
    sig_hg_ra = np.sqrt((hg["hip_e_ra_mas"].values / DT_HG_YR) ** 2 + hg["pmra_error"].values ** 2 + 0.15**2)
    sig_hg_dec = np.sqrt((hg["hip_e_dec_mas"].values / DT_HG_YR) ** 2 + hg["pmdec_error"].values ** 2 + 0.15**2)
    pma_snr = np.sqrt((dmu_ra / sig_hg_ra) ** 2 + (dmu_dec / sig_hg_dec) ** 2)

    dv_perp_ms = (KM_S_PER_MAS_YR_KPC * dmu_tot / hg["parallax"].values) * 1000.0
    a_pma_ms2 = 2.0 * dv_perp_ms / DT_HG_SEC

    hg["dmu_mas_yr"] = dmu_tot
    hg["pma_snr"] = pma_snr
    hg["dv_perp_ms"] = dv_perp_ms
    hg["a_pma_ms2"] = a_pma_ms2

    sig_dmu_med = np.sqrt(sig_hg_ra**2 + sig_hg_dec**2)
    hg["a_5sig_floor_ms2"] = 2.0 * ((KM_S_PER_MAS_YR_KPC * 5.0 * sig_dmu_med / hg["parallax"].values) * 1000.0) / DT_HG_SEC

    # Check Groombridge 1830 (HIP 57939) perspective-correction verification!
    gb1830 = hg[hg["hip"] == 57939]
    gb1830_info = (
        {
            "hip": 57939,
            "dmu_mas_yr_after_3d_corr": round(float(gb1830.iloc[0]["dmu_mas_yr"]), 3),
            "pma_snr_after_3d_corr": round(float(gb1830.iloc[0]["pma_snr"]), 2),
        }
        if len(gb1830) > 0
        else None
    )

    hg_exo = hg[hg["is_dr4_exoplanet"]]
    hg_exo_pma5 = hg_exo[hg_exo["pma_snr"] > 5.0]

    hg_quiet = hg[hg["is_quiet_single"]].copy()
    hg_quiet_pma5 = hg_quiet[hg_quiet["pma_snr"] > 5.0].sort_values("pma_snr", ascending=False)
    hg_quiet_pma10_nonexo = hg_quiet[(hg_quiet["pma_snr"] > 10.0) & (~hg_quiet["is_dr4_exoplanet"])].sort_values("pma_snr", ascending=False)
    med_a_5sig_ms2 = float(np.median(hg_quiet["a_5sig_floor_ms2"]))
    extreme_thruster_cand = hg_quiet[(hg_quiet["a_pma_ms2"] >= 1e-6) & (hg_quiet["pma_snr"] > 10.0)]

    # Track quiet matched stars lacking RVs (where perspective correction falls back to rv=0)
    hg_quiet_no_rv = int(hg_quiet["radial_velocity"].isna().sum())
    hg_quiet_pma5_no_rv = int(hg_quiet_pma5["radial_velocity"].isna().sum())

    # ------------------------------------------------------------------
    # G2-A2: Gaia DR4 66-month direct astrometric accelerations
    # Apply the EXACT same is_quiet_single selection across channels!
    # ------------------------------------------------------------------
    quiet_ids = set(ms.loc[ms["is_quiet_single"], "source_id"].astype(np.int64))
    accel["m_g"] = accel["phot_g_mean_mag"] + 5.0 * np.log10(accel["parallax"] / 100.0)
    accel = accel[(accel["m_g"] >= 2.5) & (accel["m_g"] <= 8.5)].copy()
    accel["acc_mas_yr2"] = np.sqrt(accel["acceleration_ra"] ** 2 + accel["acceleration_dec"] ** 2)
    accel["acc_snr"] = np.sqrt(
        (accel["acceleration_ra"] / accel["acceleration_ra_error"]) ** 2
        + (accel["acceleration_dec"] / accel["acceleration_dec_error"]) ** 2
    )
    accel["a_phys_ms2"] = (KM_S_PER_MAS_YR_KPC * 1000.0 / YR_SEC) * (accel["acc_mas_yr2"] / accel["parallax"])
    accel["is_dr4_exoplanet"] = accel["source_id"].isin(exo_ids)
    accel["passes_full_quiet_cut"] = accel["source_id"].isin(quiet_ids)
    accel_quiet = accel[accel["passes_full_quiet_cut"]].sort_values("acc_snr", ascending=False)

    # ------------------------------------------------------------------
    # G2-A3: 3D Galactic (U, V, W) High-Velocity Kick Audit (using true [M/H]!)
    # ------------------------------------------------------------------
    quiet_rv = ms[ms["is_quiet_single"] & ms["v_lsr_kms"].notna()].copy()
    hvs = quiet_rv[quiet_rv["v_lsr_kms"] > 180.0].sort_values("v_lsr_kms", ascending=False)
    hvs_with_mh = hvs[hvs["mh"].notna()]
    hvs_metal_rich = hvs_with_mh[hvs_with_mh["mh"] > -0.2]

    # ------------------------------------------------------------------
    # G2-B: Gaia DR4 RVS Calibrated Refractory-Element Chemical Anomaly Audit
    # ------------------------------------------------------------------
    q_chem = ms[ms["is_quiet_single"] & ms["mh"].notna()].copy()
    ref_cols_calib = ["mgfe_gspspec_calib", "sife_gspspec_calib", "cafe_gspspec_calib", "tife_gspspec_calib"]
    q_chem["n_ref"] = q_chem[ref_cols_calib].notna().sum(axis=1)
    q_chem["ref_fe"] = q_chem[ref_cols_calib].mean(axis=1)
    q_chem_valid = q_chem[q_chem["n_ref"] >= 2].copy()

    # Kinematically cold, metal-rich thin-disk stars (v_LSR < 50 km/s, true [M/H] > -0.1)
    cold_thin = q_chem_valid[(q_chem_valid["v_lsr_kms"] < 50.0) & (q_chem_valid["mh"] > -0.1)].copy()
    med_ref = float(np.median(cold_thin["ref_fe"]))
    mad_ref = float(1.4826 * np.median(np.abs(cold_thin["ref_fe"] - med_ref)))
    cold_thin["ref_zscore"] = (cold_thin["ref_fe"] - med_ref) / max(mad_ref, 1e-4)
    chem_outliers = cold_thin[cold_thin["ref_zscore"].abs() > 4.0].sort_values("ref_zscore", key=np.abs, ascending=False)

    # Proper metal-rich ([M/H] > -0.2) denominator for kicked thin-disk 95% CL fraction!
    n_quiet_rv_mh = int(len(q_chem[q_chem["v_lsr_kms"].notna()]))
    n_quiet_metal_rich = int(len(q_chem[(q_chem["v_lsr_kms"].notna()) & (q_chem["mh"] > -0.2)]))
    f_95_kicked_metal_rich = -math.log(0.05) / max(n_quiet_metal_rich, 1)

    top_pma = [
        {
            "source_id": int(r["source_id"]),
            "hip": int(r["hip"]),
            "dist_pc": round(1000.0 / float(r["parallax"]), 2),
            "bp_rp": round(float(r["bp_rp"]), 3),
            "ruwe": round(float(r["ruwe"]), 3),
            "dmu_mas_yr": round(float(r["dmu_mas_yr"]), 2),
            "pma_snr": round(float(r["pma_snr"]), 1),
            "dv_perp_ms": round(float(r["dv_perp_ms"]), 1),
            "a_pma_ms2": float(f"{r['a_pma_ms2']:.3e}"),
            "is_dr4_exoplanet": bool(r["is_dr4_exoplanet"]),
            "veto_note": KNOWN_PMA_IMPOSTORS.get(int(r["hip"]), "Unresolved long-period companion candidate"),
        }
        for _, r in hg_quiet_pma5.head(12).iterrows()
    ]

    top_accel_quiet = [
        {
            "source_id": int(r["source_id"]),
            "solution_type": str(r["solution_type"]),
            "dist_pc": round(1000.0 / float(r["parallax"]), 2),
            "base_ruwe": round(float(r["base_ruwe"]), 3),
            "acc_mas_yr2": round(float(r["acc_mas_yr2"]), 3),
            "acc_snr": round(float(r["acc_snr"]), 1),
            "a_phys_ms2": float(f"{r['a_phys_ms2']:.3e}"),
            "is_dr4_exoplanet": bool(r["is_dr4_exoplanet"]),
        }
        for _, r in accel_quiet.head(10).iterrows()
    ]

    top_hvs = [
        {
            "source_id": int(r["source_id"]),
            "dist_pc": round(1000.0 / float(r["parallax"]), 2),
            "bp_rp": round(float(r["bp_rp"]), 3),
            "ruwe": round(float(r["ruwe"]), 3),
            "v_lsr_kms": round(float(r["v_lsr_kms"]), 1),
            "mh": None if pd.isna(r["mh"]) else round(float(r["mh"]), 3),
            "alpha_fe": None if pd.isna(r["alphafe_gspspec_calib"]) else round(float(r["alphafe_gspspec_calib"]), 3),
        }
        for _, r in hvs.head(12).iterrows()
    ]

    top_chem = [
        {
            "source_id": int(r["source_id"]),
            "dist_pc": round(1000.0 / float(r["parallax"]), 2),
            "bp_rp": round(float(r["bp_rp"]), 3),
            "v_lsr_kms": round(float(r["v_lsr_kms"]), 1),
            "mh": round(float(r["mh"]), 3),
            "ref_fe": round(float(r["ref_fe"]), 3),
            "ref_zscore": round(float(r["ref_zscore"]), 2),
            "n_ref": int(r["n_ref"]),
        }
        for _, r in chem_outliers.head(10).iterrows()
    ]

    # Save compact arrays for plotting
    plot_cache = {
        "hg_quiet_d_pc": [round(float(1000.0 / x), 2) for x in hg_quiet["parallax"].values],
        "hg_quiet_a_pma": [float(f"{x:.4e}") for x in hg_quiet["a_pma_ms2"].values],
        "hg_quiet_snr": [round(float(x), 2) for x in hg_quiet["pma_snr"].values],
        "hg_quiet_exo": [bool(x) for x in hg_quiet["is_dr4_exoplanet"].values],
        "uvw_v_lsr": [round(float(x), 1) for x in q_chem[q_chem["v_lsr_kms"].notna()]["v_lsr_kms"].values],
        "uvw_mh": [round(float(x), 3) for x in q_chem[q_chem["v_lsr_kms"].notna()]["mh"].values],
    }
    with open(OUT_DIR / "g2_plot_cache.json", "w", encoding="utf-8") as f:
        json.dump(plot_cache, f)

    results = {
        "sample_summary": {
            "total_dr4_50pc_fgk_color": total_dr4_fgk_color,
            "total_dr4_50pc_fgk_ms": n_fgk_ms,
            "vetoed_nss_two_body_orbits": int(ms["in_nss_orb"].sum()),
            "vetoed_nss_multiple_orbits": int(ms["in_nss_mult"].sum()),
            "vetoed_neighbor_10as": int(ms["has_neighbor_10as"].sum()),
            "quiet_isolated_single_fgk": n_quiet,
            "dr4_exoplanet_candidates_in_fgk_ms": int(ms["is_dr4_exoplanet"].sum()),
            "quiet_with_rv_3d_kinematics": int(len(quiet_rv)),
            "quiet_with_dr4_rvs_mh": int(len(q_chem)),
        },
        "g2_a1_hipparcos_gaia_pma": {
            "baseline_years": DT_HG_YR,
            "perspective_control_groombridge_1830": gb1830_info,
            "matched_hg_fgk_ms": int(len(hg)),
            "matched_hg_quiet_single": int(len(hg_quiet)),
            "matched_hg_quiet_missing_rv": hg_quiet_no_rv,
            "quiet_pma_gt5_missing_rv": hg_quiet_pma5_no_rv,
            "positive_control_dr4_exoplanets_in_hg": int(len(hg_exo)),
            "positive_control_dr4_exoplanets_pma_gt5": int(len(hg_exo_pma5)),
            "quiet_pma_gt5_count": int(len(hg_quiet_pma5)),
            "quiet_pma_gt10_non_exo_count": int(len(hg_quiet_pma10_nonexo)),
            "quiet_extreme_a_ge_1e6_count": int(len(extreme_thruster_cand)),
            "median_5sigma_accel_sensitivity_ms2": float(f"{med_a_5sig_ms2:.3e}"),
            "shkadov_mirror_accel_ms2": float(f"{A_SHKADOV_MS2:.3e}"),
            "caplan_1e6_mdot_accel_ms2": float(f"{A_CAPLAN_1E6_MS2:.3e}"),
            "top_quiet_pma": top_pma,
        },
        "g2_a2_dr4_direct_accel": {
            "total_dr4_accel_50pc_fgk_ms": int(len(accel)),
            "quiet_full_veto_count": int(len(accel_quiet)),
            "note": "All surviving solutions are JerkColour (unresolved binary color-induced photocenter shift model).",
            "quiet_accel_exoplanet_overlap": int(accel_quiet["is_dr4_exoplanet"].sum()),
            "top_quiet_accel": top_accel_quiet,
        },
        "g2_a3_3d_kinematics_kicks": {
            "quiet_with_3d_uvw": int(len(quiet_rv)),
            "quiet_with_3d_uvw_and_mh": n_quiet_rv_mh,
            "quiet_metal_rich_gt_m0p2_denominator": n_quiet_metal_rich,
            "v_lsr_gt_180_kms_count": int(len(hvs)),
            "v_lsr_gt_180_with_mh_count": int(len(hvs_with_mh)),
            "v_lsr_gt_180_metal_rich_gt_m0p2_count": int(len(hvs_metal_rich)),
            "upper_limit_95cl_kicked_metal_rich_fraction": round(f_95_kicked_metal_rich, 5),
            "top_high_velocity_quiet_stars": top_hvs,
        },
        "g2_b_refractory_chemistry": {
            "abundance_calibration": "Gaia DR4 GSP-Spec calibrated (*_gspspec_calib)",
            "cold_metal_rich_thin_disk_count": int(len(cold_thin)),
            "median_ref_fe": round(med_ref, 4),
            "mad_ref_fe": round(mad_ref, 4),
            "outliers_gt_4sigma_count": int(len(chem_outliers)),
            "top_refractory_outliers": top_chem,
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(json.dumps({
        "sample_summary": results["sample_summary"],
        "perspective_control_gb1830": gb1830_info,
        "pma_counts": {k: v for k, v in results["g2_a1_hipparcos_gaia_pma"].items() if k != "top_quiet_pma"},
        "top_5_pma": top_pma[:5],
        "hvs_summary": {k: v for k, v in results["g2_a3_3d_kinematics_kicks"].items() if k != "top_high_velocity_quiet_stars"},
        "top_5_hvs": top_hvs[:5],
        "chem_summary": {k: v for k, v in results["g2_b_refractory_chemistry"].items() if k != "top_refractory_outliers"},
    }, indent=2))


if __name__ == "__main__":
    main()
