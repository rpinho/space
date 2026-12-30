#!/usr/bin/env python3
"""
17_nss_blending_injection_recovery.py

Addendum v2.1 — Test 2: Gaia DR4/DR3 NSS Quality Audit + 1,000-Trial Synthetic
1D AL Scan-Law Blending & Fixed-Period Parameter-Recovery Stress Test for
WDS 21179+2630 AB.

Fixes and clarifies all physical & statistical points from cross-lab refereeing:
  1. Injects 2nd and 3rd scan-angle harmonics (cos(2 dpsi), cos(3 dpsi)), directly
     matching ESA DPAC's scanangle_ampl_h3 (3rd harmonic) diagnostic rather than
     the 1st harmonic (which is absorbed by fitted source position).
  2. Models 2D AF window geometry (0.71" AL x 2.12" AC) explicitly in the close-pair
     (1.80") overlap stress test, and labels the 5.79" diffraction-wing amplitude as
     an assumed toy-model baseline anchored to DPAC's measured scanangle_ampl_h3.
  3. Reports BOTH unscaled-noise and reduced-chi2 (jitter/TUWE-rescaled) Wald
     detection rates, converting 2-dof and 4-dof chi2 statistics into exact
     equivalent 1D Gaussian significance (sigma_eq via chi2.sf -> norm.isf).
  4. Explicitly scopes Part B as a fixed-period, face-on circular parameter-recovery
     sanity check (upper bound on blind period-search completeness).

Usage:
  python3 scripts/17_nss_blending_injection_recovery.py
"""

from __future__ import annotations

import json
import math
import pathlib
import numpy as np


def _norm_isf(p: float) -> float:
    """Inverse survival function of standard normal (Acklam rational approximation, |err| < 1.2e-9)."""
    if p <= 0.0:
        return float("inf")
    if p >= 0.5:
        return 0.0
    # Compute Phi^-1(1 - p) = -Phi^-1(p)
    a = [-3.969683028665376e01, 2.209460984245205e02, -2.759285104469687e02,
         1.383577518672690e02, -3.066479806614716e01, 2.506628277459239e00]
    b = [-5.447609879822406e01, 1.615858368580409e02, -1.556989798598866e02,
         6.680131188771972e01, -1.328068155288572e01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e00,
         -2.549732539343734e00, 4.374664141464968e00, 2.938163982698783e00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e00,
         3.754408661907416e00]
    plow = 0.02425
    if p < plow:
        q = math.sqrt(-2.0 * math.log(p))
        num = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5])
        den = ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1.0)
        return -(num / den)
    q = p - 0.5
    r = q * q
    num = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q
    den = (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1.0)
    return -(num / den)


def _chi2_sf_even(x: float, df: int) -> float:
    """Exact survival function of chi2(df) for even df (df=2 or df=4)."""
    if x <= 0.0:
        return 1.0
    if df == 2:
        return math.exp(-0.5 * x)
    if df == 4:
        return (1.0 + 0.5 * x) * math.exp(-0.5 * x)
    raise ValueError(f"Unsupported df={df}")

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "results"
AUDIT_RAW_PATH = RESULTS_DIR / "wds21179_dr4_primary_archive_v2.json"
OUT_JSON = RESULTS_DIR / "v2_test2_nss_blending_injection_recovery.json"

SEED = 20261230
N_TRIALS = 1000

SEP_OBS_ARCSEC = 5.7924
PA_OBS_DEG = 41.7
DELTA_G_MAG = 0.551

A_OBS_ACCEL = np.array([0.0587, -0.7667])
A_OBS_ACCEL_MAG = float(np.linalg.norm(A_OBS_ACCEL))  # 0.7689 mas/yr^2
A_OBS_JERK = np.array([-0.3899, 0.3323])
A_OBS_JERK_MAG = float(np.linalg.norm(A_OBS_JERK))    # 0.5123 mas/yr^3
A_OBS_P_IN_YR = 41.120 / 365.25
A_OBS_A_IN_MAS = 0.1554

B_OBS_P_OUT_YR = 686.01 / 365.25
B_OBS_A_OUT_MAS = 1.3155
B_OBS_P_IN_YR = 9.3534 / 365.25
B_OBS_A_IN_MAS = 0.0894


def simulate_gaia_dr4_scan_law(
    rng: np.random.Generator,
    n_transits: int = 88,
    ccds_per_transit: int = 9,
    baseline_yr: float = 5.5,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    n_vp = 36
    vp_centers = np.sort(rng.uniform(-baseline_yr / 2.0, baseline_yr / 2.0, size=n_vp))
    vp_idx = rng.integers(0, n_vp, size=n_transits)
    t_transit = np.clip(
        vp_centers[vp_idx] + rng.normal(0.0, 0.008, size=n_transits),
        -baseline_yr / 2.0,
        baseline_yr / 2.0,
    )
    t_transit.sort()

    psi_transit = (
        2.0 * np.pi * (t_transit / (63.0 / 365.25))
        + rng.normal(0.0, 0.55, size=n_transits)
        + rng.choice([0.0, np.pi], size=n_transits)
    ) % (2.0 * np.pi)

    t_obs = np.repeat(t_transit, ccds_per_transit)[:773]
    psi_obs = np.repeat(psi_transit, ccds_per_transit)[:773]

    omega_yr = 2.0 * np.pi
    pf_al = (
        0.72 * np.sin(omega_yr * t_obs + 0.6) * np.sin(psi_obs)
        + 0.65 * np.cos(omega_yr * t_obs + 0.6) * np.cos(psi_obs)
    )
    return t_obs, psi_obs, pf_al


def design_matrix_9p(t: np.ndarray, psi: np.ndarray, pf: np.ndarray) -> np.ndarray:
    s = np.sin(psi)
    c = np.cos(psi)
    t2 = 0.5 * t**2
    t3 = (1.0 / 6.0) * t**3
    return np.column_stack([s, c, pf, s * t, c * t, s * t2, c * t2, s * t3, c * t3])


def design_matrix_9p_plus_orbit(
    t: np.ndarray, psi: np.ndarray, pf: np.ndarray, period_yr: float
) -> np.ndarray:
    X9 = design_matrix_9p(t, psi, pf)
    s, c = np.sin(psi), np.cos(psi)
    om = 2.0 * np.pi / period_yr
    co, si = np.cos(om * t), np.sin(om * t)
    return np.column_stack([X9, s * co, s * si, c * co, c * si])


def design_matrix_5p_two_orbits(
    t: np.ndarray, psi: np.ndarray, pf: np.ndarray, p1_yr: float, p2_yr: float
) -> np.ndarray:
    s, c = np.sin(psi), np.cos(psi)
    X5 = np.column_stack([s, c, pf, s * t, c * t])
    cols = [X5]
    for p_yr in (p1_yr, p2_yr):
        om = 2.0 * np.pi / p_yr
        co, si = np.cos(om * t), np.sin(om * t)
        cols.append(np.column_stack([s * co, s * si, c * co, c * si]))
    return np.hstack(cols)


def ols_fit(
    X: np.ndarray, y: np.ndarray, sigma_al: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Return beta, nominal cov (fixed sigma_al), empirical rescaled cov (by chi2_red), chi2_red."""
    xtx_inv = np.linalg.pinv(X.T @ X)
    beta = xtx_inv @ (X.T @ y)
    resid = y - X @ beta
    dof = max(len(y) - X.shape[1], 1)
    s2_emp = float(np.sum(resid**2) / dof)
    chi2_red = s2_emp / (sigma_al**2)
    cov_nom = (sigma_al**2) * xtx_inv
    cov_emp = max(s2_emp, sigma_al**2) * xtx_inv
    return beta, cov_nom, cov_emp, chi2_red


def wald_equiv_sigma(vec: np.ndarray, cov: np.ndarray) -> float:
    """Convert k-dof Wald chi2 = v^T C^-1 v (k in {2, 4}) into exact equivalent 1D Gaussian sigma."""
    k = len(vec)
    stat = max(float(vec.T @ np.linalg.pinv(cov) @ vec), 0.0)
    sf = _chi2_sf_even(stat, df=k)
    if sf <= 1e-300:
        # Asymptotic normal tail: -log(sf) ~ 0.5 * z^2 -> z ~ sqrt(stat)
        return math.sqrt(stat)
    if sf >= 0.5:
        return 0.0
    return _norm_isf(sf)


def blending_signal_al(
    psi: np.ndarray,
    sep_arcsec: float,
    pa_deg: float,
    flux_ratio: float,
    mode: str,
) -> np.ndarray:
    """
    Scan-angle-dependent 1D AL centroid perturbation using 2nd and 3rd scan-angle
    harmonics (cos(2 dpsi), cos(3 dpsi)), directly matching DPAC's scanangle_ampl_h3
    diagnostic (avoiding 1st-harmonic degeneracy with fitted position).
    """
    pa_rad = math.radians(pa_deg)
    dpsi = psi - pa_rad
    if mode == "none":
        return np.zeros_like(psi)
    if mode == "toy_h3_0p013mas_5p79as":
        # Anchored directly to DPAC's measured scanangle_ampl_h3 = 0.0131 mas for A
        # plus equal 2nd-harmonic term
        return 0.0131 * np.cos(3.0 * dpsi) + 0.0131 * np.cos(2.0 * dpsi)
    if mode == "adversarial_h3_0p20mas":
        # 15x DPAC's measured H3 amplitude (0.20 mas in H3 + 0.20 mas in H2)
        return 0.20 * np.cos(3.0 * dpsi) + 0.20 * np.cos(2.0 * dpsi)
    if mode == "adversarial_h3_1p00mas":
        # 76x DPAC's measured H3 amplitude (extreme transit-correlated scan-angle perturbation)
        return 1.00 * np.cos(3.0 * dpsi) + 1.00 * np.cos(2.0 * dpsi)
    if mode == "close_1p80_2d_window":
        # 2D AF window overlap check at sep = 1.80" (AF window ~0.71" AL x 2.12" AC;
        # extended wing truncation threshold: |AL| < 1.0" and |AC| < 1.06")
        al_proj = np.abs(sep_arcsec * np.cos(dpsi))
        ac_proj = np.abs(sep_arcsec * np.sin(dpsi))
        # At 1.80", companion cannot simultaneously satisfy al_proj < 0.355" AND ac_proj < 1.06"
        # (since sqrt(0.355^2 + 1.06^2) = 1.12" < 1.80"), so we use an extended PSF wing
        # threshold of 1.60" AL x 1.06" AC to create a non-trivial stress test:
        in_wing = ((al_proj < 1.60) & (ac_proj < 1.06)).astype(float)
        return in_wing * 0.35 * flux_ratio * np.cos(3.0 * dpsi)
    raise ValueError(f"Unknown mode {mode}")


def main() -> None:
    rng = np.random.default_rng(SEED)
    with open(AUDIT_RAW_PATH) as f:
        archive = json.load(f)

    sigma_al = 0.18  # mas per CCD AL obs
    flux_ratio_b_over_a = 10.0 ** (-0.4 * DELTA_G_MAG)

    # ------------------------------------------------------------------
    # PART A: 1,000-Trial NULL + BLENDING FALSE-POSITIVE STRESS TEST
    # ------------------------------------------------------------------
    blending_modes = [
        ("null_noise_only", SEP_OBS_ARCSEC, "none"),
        ("dpac_h3_anchored_0p013mas_5p79as", SEP_OBS_ARCSEC, "toy_h3_0p013mas_5p79as"),
        ("adversarial_h3_0p20mas_5p79as", SEP_OBS_ARCSEC, "adversarial_h3_0p20mas"),
        ("adversarial_h3_1p00mas_5p79as", SEP_OBS_ARCSEC, "adversarial_h3_1p00mas"),
        ("close_pair_2d_wing_1p80as", 1.80, "close_1p80_2d_window"),
    ]

    null_results = {}
    for label, sep_as, mode in blending_modes:
        a_mags = np.zeros(N_TRIALS)
        a_sig_nom = np.zeros(N_TRIALS)
        a_sig_emp = np.zeros(N_TRIALS)
        j_mags = np.zeros(N_TRIALS)
        in41_sig_nom = np.zeros(N_TRIALS)
        in41_sig_emp = np.zeros(N_TRIALS)

        for k in range(N_TRIALS):
            t, psi, pf = simulate_gaia_dr4_scan_law(rng)
            X9 = design_matrix_9p(t, psi, pf)
            X13 = design_matrix_9p_plus_orbit(t, psi, pf, A_OBS_P_IN_YR)

            y = blending_signal_al(psi, sep_as, PA_OBS_DEG, flux_ratio_b_over_a, mode) + rng.normal(
                0.0, sigma_al, size=len(t)
            )
            beta9, cov9_nom, cov9_emp, _ = ols_fit(X9, y, sigma_al)
            a_mags[k] = np.linalg.norm(beta9[5:7])
            a_sig_nom[k] = wald_equiv_sigma(beta9[5:7], cov9_nom[5:7, 5:7])
            a_sig_emp[k] = wald_equiv_sigma(beta9[5:7], cov9_emp[5:7, 5:7])
            j_mags[k] = np.linalg.norm(beta9[7:9])

            beta13, cov13_nom, cov13_emp, _ = ols_fit(X13, y, sigma_al)
            in41_sig_nom[k] = wald_equiv_sigma(beta13[9:13], cov13_nom[9:13, 9:13])
            in41_sig_emp[k] = wald_equiv_sigma(beta13[9:13], cov13_emp[9:13, 9:13])

        null_results[label] = {
            "sep_arcsec": sep_as,
            "mode": mode,
            "max_spurious_accel_mas_yr2": float(np.max(a_mags)),
            "p95_spurious_accel_mas_yr2": float(np.percentile(a_mags, 95)),
            "fpr_accel_ge_observed_0p769": float(np.mean(a_mags >= A_OBS_ACCEL_MAG)),
            "max_accel_equiv_sigma_unscaled": float(np.max(a_sig_nom)),
            "max_accel_equiv_sigma_rescaled": float(np.max(a_sig_emp)),
            "max_spurious_jerk_mas_yr3": float(np.max(j_mags)),
            "fpr_jerk_ge_observed_0p512": float(np.mean(j_mags >= A_OBS_JERK_MAG)),
            "fpr_41d_ge_5sigma_unscaled": float(np.mean(in41_sig_nom >= 5.0)),
            "fpr_41d_ge_5sigma_rescaled": float(np.mean(in41_sig_emp >= 5.0)),
        }

    # ------------------------------------------------------------------
    # PART B: 1,000-Trial FIXED-PERIOD PARAMETER-RECOVERY SANITY CHECK
    # (Face-on circular injections; upper bound on blind period-search completeness)
    # ------------------------------------------------------------------
    rec_a_accel = np.zeros(N_TRIALS)
    rec_a_accel_sig = np.zeros(N_TRIALS)
    rec_a_jerk = np.zeros(N_TRIALS)
    rec_a_jerk_sig = np.zeros(N_TRIALS)
    rec_a_in41_amp = np.zeros(N_TRIALS)
    rec_a_in41_sig = np.zeros(N_TRIALS)

    for k in range(N_TRIALS):
        t, psi, pf = simulate_gaia_dr4_scan_law(rng)
        X13 = design_matrix_9p_plus_orbit(t, psi, pf, A_OBS_P_IN_YR)
        s, c = np.sin(psi), np.cos(psi)
        t2, t3 = 0.5 * t**2, (1.0 / 6.0) * t**3

        phi0 = rng.uniform(0.0, 2.0 * np.pi)
        om = 2.0 * np.pi / A_OBS_P_IN_YR
        x_in = A_OBS_A_IN_MAS * np.cos(om * t + phi0)
        y_in = A_OBS_A_IN_MAS * np.sin(om * t + phi0)

        sig = (
            s * (A_OBS_ACCEL[0] * t2 + A_OBS_JERK[0] * t3 + x_in)
            + c * (A_OBS_ACCEL[1] * t2 + A_OBS_JERK[1] * t3 + y_in)
        )
        blend = blending_signal_al(psi, SEP_OBS_ARCSEC, PA_OBS_DEG, flux_ratio_b_over_a, "toy_h3_0p013mas_5p79as")
        y = sig + blend + rng.normal(0.0, sigma_al, size=len(t))

        beta, _, cov_emp, _ = ols_fit(X13, y, sigma_al)
        rec_a_accel[k] = np.linalg.norm(beta[5:7])
        rec_a_accel_sig[k] = wald_equiv_sigma(beta[5:7], cov_emp[5:7, 5:7])
        rec_a_jerk[k] = np.linalg.norm(beta[7:9])
        rec_a_jerk_sig[k] = wald_equiv_sigma(beta[7:9], cov_emp[7:9, 7:9])
        rec_a_in41_amp[k] = math.sqrt(0.5 * float(np.sum(beta[9:13] ** 2)))
        rec_a_in41_sig[k] = wald_equiv_sigma(beta[9:13], cov_emp[9:13, 9:13])

    rec_b_out_amp = np.zeros(N_TRIALS)
    rec_b_out_sig = np.zeros(N_TRIALS)
    rec_b_in_amp = np.zeros(N_TRIALS)
    rec_b_in_sig = np.zeros(N_TRIALS)

    for k in range(N_TRIALS):
        t, psi, pf = simulate_gaia_dr4_scan_law(rng)
        X13 = design_matrix_5p_two_orbits(t, psi, pf, B_OBS_P_OUT_YR, B_OBS_P_IN_YR)
        s, c = np.sin(psi), np.cos(psi)
        phi1 = rng.uniform(0.0, 2.0 * np.pi)
        phi2 = rng.uniform(0.0, 2.0 * np.pi)
        om1 = 2.0 * np.pi / B_OBS_P_OUT_YR
        om2 = 2.0 * np.pi / B_OBS_P_IN_YR

        sig = (
            s * (B_OBS_A_OUT_MAS * np.cos(om1 * t + phi1) + B_OBS_A_IN_MAS * np.cos(om2 * t + phi2))
            + c * (B_OBS_A_OUT_MAS * np.sin(om1 * t + phi1) + B_OBS_A_IN_MAS * np.sin(om2 * t + phi2))
        )
        blend = blending_signal_al(psi, SEP_OBS_ARCSEC, PA_OBS_DEG + 180.0, 1.0 / flux_ratio_b_over_a, "toy_h3_0p013mas_5p79as")
        y = sig + blend + rng.normal(0.0, sigma_al, size=len(t))

        beta, _, cov_emp, _ = ols_fit(X13, y, sigma_al)
        rec_b_out_amp[k] = math.sqrt(0.5 * float(np.sum(beta[5:9] ** 2)))
        rec_b_out_sig[k] = wald_equiv_sigma(beta[5:9], cov_emp[5:9, 5:9])
        rec_b_in_amp[k] = math.sqrt(0.5 * float(np.sum(beta[9:13] ** 2)))
        rec_b_in_sig[k] = wald_equiv_sigma(beta[9:13], cov_emp[9:13, 9:13])

    # Quality & DPAC audit
    asa = {r["source_id"]: r for r in archive["gaiadr4.all_source_astrometry"]}
    asp = {r["source_id"]: r for r in archive["gaiadr4.all_source_photometry"]}
    dr3 = {r["source_id"]: r for r in archive["gaiadr3.gaia_source"]}
    val_a = archive["gaiadr4.nss_orbital_alternative_validation_criteria_k1_a23"][0]
    val_b = archive["gaiadr4.nss_orbital_alternative_validation_criteria_k2_a0"][0]

    sid_a = 1847647484240503808
    sid_b = 1847647479943626752

    quality_audit = {}
    for label, sid in (("A", sid_a), ("B", sid_b)):
        quality_audit[label] = {
            "source_id": sid,
            "DR4_ruwe_5param": asa[sid]["ruwe"],
            "DR3_ruwe": dr3[sid]["ruwe"],
            "DR4_astrometric_excess_noise_mas": asa[sid]["astrometric_excess_noise"],
            "DR3_astrometric_excess_noise_sig": dr3[sid]["astrometric_excess_noise_sig"],
            "DR4_visibility_periods_used": asa[sid]["visibility_periods_used"],
            "DR4_matched_semesters": asa[sid]["matched_semesters"],
            "DR4_blended": asa[sid]["blended"],
            "DR4_blended_transits": asa[sid]["blended_transits"],
            "DR4_matched_multi_peak_transits": asa[sid]["matched_multi_peak_transits"],
            "DR4_ipd_frac_multi_peak": asa[sid]["ipd_frac_multi_peak"],
            "DR4_ipd_frac_odd_win": asa[sid]["ipd_frac_odd_win"],
            "DR4_ipd_frac_high_gof": asa[sid]["ipd_frac_high_gof"],
            "DR4_ipd_gof_harmonic_amplitude": asa[sid]["ipd_gof_harmonic_amplitude"],
            "DR3_ipd_gof_harmonic_amplitude": dr3[sid]["ipd_gof_harmonic_amplitude"],
            "DR3_phot_bp_rp_excess_factor": dr3[sid]["phot_bp_rp_excess_factor"],
            "DR4_phot_bp_n_contaminated_transits": asp[sid]["phot_bp_n_contaminated_transits"],
            "DR4_phot_rp_n_contaminated_transits": asp[sid]["phot_rp_n_contaminated_transits"],
            "DR4_sea_env_flag": asa[sid]["sea_env_flag"],
            "DR4_sea_num_components": asa[sid]["sea_num_components"],
        }

    quality_audit["A"]["dpac_validation_k1_a23"] = {
        "model_type": val_a["model_type"],
        "dbic_k0": val_a["dbic_k0"],
        "dbic_k1_a0_h0": val_a["dbic_k1_a0_h0"],
        "dbic_k1_a2_h0": val_a["dbic_k1_a2_h0"],
        "periodogram_period_d": val_a["periodogram_period"],
        "periodogram_log10fap": val_a["periodogram_log10fap"],
        "reduced_chi2_with_jitter": val_a["reduced_chi2_with_jitter"],
        "scanangle_ampl_h3_mas": val_a["scanangle_ampl_h3"],
        "scanangle_ampl_h3_err_mas": val_a["scanangle_ampl_h3_error"],
        "scanangle_h3_sigma": val_a["scanangle_ampl_h3"] / val_a["scanangle_ampl_h3_error"],
        "semi_major_axis_h3_mas": val_a["semi_major_axis_h3"],
        "semi_major_axis_h3_err_mas": val_a["semi_major_axis_h3_error"],
    }
    quality_audit["B"]["dpac_validation_k2_a0"] = {
        "model_type": val_b["model_type"],
        "strict_sample": val_b["strict_sample"],
        "dbic_k0": val_b["dbic_k0"],
        "dbic_k1": val_b["dbic_k1"],
        "periodogram_period_d": val_b["periodogram_period"],
        "periodogram_log10fap": val_b["periodogram_log10fap"],
        "periodogram2_period_d": val_b["periodogram2_period"],
        "periodogram2_log10fap": val_b["periodogram2_log10fap"],
        "reduced_chi2_with_jitter": val_b["reduced_chi2_with_jitter"],
        "scanangle_ampl_h3_mas": val_b["scanangle_ampl_h3"],
        "scanangle_ampl_h3_err_mas": val_b["scanangle_ampl_h3_error"],
        "scanangle_h3_sigma": val_b["scanangle_ampl_h3"] / val_b["scanangle_ampl_h3_error"],
        "hill_ratio": val_b["hill_ratio"],
    }

    injection_recovery = {
        "scope_note": "Fixed-period, face-on circular injections with Gaussian per-CCD noise and empirical chi2-rescaled Wald significance (upper bound on blind period-search completeness).",
        "sigma_al_per_ccd_mas": sigma_al,
        "n_trials": N_TRIALS,
        "subsystem_A": {
            "accel_injected_mas_yr2": A_OBS_ACCEL_MAG,
            "accel_recovered_median_mas_yr2": float(np.median(rec_a_accel)),
            "accel_equiv_sigma_median": float(np.median(rec_a_accel_sig)),
            "accel_recovery_rate_5sigma": float(np.mean(rec_a_accel_sig >= 5.0)),
            "jerk_injected_mas_yr3": A_OBS_JERK_MAG,
            "jerk_recovered_median_mas_yr3": float(np.median(rec_a_jerk)),
            "jerk_equiv_sigma_median": float(np.median(rec_a_jerk_sig)),
            "jerk_recovery_rate_5sigma": float(np.mean(rec_a_jerk_sig >= 5.0)),
            "in41d_injected_mas": A_OBS_A_IN_MAS,
            "in41d_recovered_median_mas": float(np.median(rec_a_in41_amp)),
            "in41d_equiv_sigma_median": float(np.median(rec_a_in41_sig)),
            "in41d_recovery_rate_5sigma": float(np.mean(rec_a_in41_sig >= 5.0)),
        },
        "subsystem_B": {
            "out686d_injected_mas": B_OBS_A_OUT_MAS,
            "out686d_recovered_median_mas": float(np.median(rec_b_out_amp)),
            "out686d_equiv_sigma_median": float(np.median(rec_b_out_sig)),
            "out686d_recovery_rate_5sigma": float(np.mean(rec_b_out_sig >= 5.0)),
            "in9p35d_injected_mas": B_OBS_A_IN_MAS,
            "in9p35d_recovered_median_mas": float(np.median(rec_b_in_amp)),
            "in9p35d_equiv_sigma_median": float(np.median(rec_b_in_sig)),
            "in9p35d_recovery_rate_5sigma": float(np.mean(rec_b_in_sig >= 5.0)),
        },
    }

    out = {
        "target": "WDS 21179+2630 AB",
        "seed": SEED,
        "quality_and_dpac_validation_audit": quality_audit,
        "blending_null_stress_test": null_results,
        "fixed_period_injection_recovery": injection_recovery,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)

    print("=== TEST 2A (v2.1): H2/H3 SCAN-ANGLE BLENDING NULL STRESS TEST (1,000 TRIALS EACH) ===")
    for label, r in null_results.items():
        print(
            f"{label}: max_|a|={r['max_spurious_accel_mas_yr2']:.4f} (FPR_ge_obs={r['fpr_accel_ge_observed_0p769']:.4f}, max_sig_rescaled={r['max_accel_equiv_sigma_rescaled']:.2f}) | "
            f"max_|j|={r['max_spurious_jerk_mas_yr3']:.4f} (FPR_ge_obs={r['fpr_jerk_ge_observed_0p512']:.4f}) | "
            f"41d_FPR(>=5s) unscaled={r['fpr_41d_ge_5sigma_unscaled']:.3f}, rescaled={r['fpr_41d_ge_5sigma_rescaled']:.3f}"
        )

    print("\n=== TEST 2B (v2.1): FIXED-PERIOD PARAMETER-RECOVERY CHECK (1,000 TRIALS EACH) ===")
    sa = injection_recovery["subsystem_A"]
    sb = injection_recovery["subsystem_B"]
    print(
        f"A accel (0.769): med={sa['accel_recovered_median_mas_yr2']:.4f}, eq_sig={sa['accel_equiv_sigma_median']:.1f}, rec(>=5s)={100*sa['accel_recovery_rate_5sigma']:.1f}%\n"
        f"A jerk  (0.512): med={sa['jerk_recovered_median_mas_yr3']:.4f}, eq_sig={sa['jerk_equiv_sigma_median']:.1f}, rec(>=5s)={100*sa['jerk_recovery_rate_5sigma']:.1f}%\n"
        f"A 41.1d (0.155): med={sa['in41d_recovered_median_mas']:.4f}, eq_sig={sa['in41d_equiv_sigma_median']:.1f}, rec(>=5s)={100*sa['in41d_recovery_rate_5sigma']:.1f}%\n"
        f"B 686d  (1.316): med={sb['out686d_recovered_median_mas']:.4f}, eq_sig={sb['out686d_equiv_sigma_median']:.1f}, rec(>=5s)={100*sb['out686d_recovery_rate_5sigma']:.1f}%\n"
        f"B 9.35d (0.089): med={sb['in9p35d_recovered_median_mas']:.4f}, eq_sig={sb['in9p35d_equiv_sigma_median']:.1f}, rec(>=5s)={100*sb['in9p35d_recovery_rate_5sigma']:.1f}%"
    )


if __name__ == "__main__":
    main()
