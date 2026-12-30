#!/usr/bin/env python3
"""
16_archival_rv_and_barycentric_posterior.py

Addendum v2.1 — Test 1: Archival Multi-Epoch RV Harvest & 3D Barycentric Velocity
Binding Posterior for WDS 21179+2630 AB (Gaia DR4 1847647484240503808 / 1847647479943626752).

Reproducibly queries VizieR CfA for external spectroscopic/orbit catalogs (caching
live HTTP status and row counts in results/wds21179_vizier_rv_receipts.json),
loads cached ESA Gaia DR2/DR3/DR4 primary archive tables, and computes a
100,000-trial Monte Carlo 3D velocity & conditional escape-speed fraction posterior
across six explicit RV regimes, including both radial and tangential orbital-reflex
marginalization and isotropic 3D separation deprojection.

Usage:
  python3 scripts/16_archival_rv_and_barycentric_posterior.py [--refresh-vizier]
"""

from __future__ import annotations

import argparse
import datetime
import json
import math
import pathlib
import urllib.parse
import urllib.request
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS_DIR = ROOT / "results"
AUDIT_RAW_PATH = RESULTS_DIR / "wds21179_dr4_primary_archive_v2.json"
VIZIER_RECEIPTS_PATH = RESULTS_DIR / "wds21179_vizier_rv_receipts.json"
OUT_JSON = RESULTS_DIR / "v2_test1_barycentric_binding_posterior.json"

G_AU_MSUN_KMS2 = 887.128  # (km/s)^2 * AU / M_sun
KMS_PER_MASYR_KPC = 4.740470463533349

SEED = 20261230
N_MC = 100_000

VIZIER_CATALOGS = [
    ("WDS", "B/wds/wds"),
    ("ORB6", "B/wds/orb6"),
    ("INT4", "B/wds/int4"),
    ("LAMOST_DR5", "V/164/dr5"),
    ("LAMOST_DR7", "V/156/dr7lrs"),
    ("APOGEE_DR17", "III/286/catalog"),
    ("RAVE_DR6", "III/283/rave6"),
    ("GALAH_DR3", "J/MNRAS/506/150/catalog"),
    ("GALAH_DR4", "J/MNRAS/535/1/catalog"),
    ("SB9", "B/sb9/main"),
    ("ELBADRY21", "J/MNRAS/506/2269/catalog"),
]


def query_vizier_receipts(refresh: bool = False) -> dict:
    if VIZIER_RECEIPTS_PATH.exists() and not refresh:
        with open(VIZIER_RECEIPTS_PATH) as f:
            return json.load(f)

    receipts = {
        "query_center_icrs": "319.746855 +26.551460",
        "search_radius_arcsec": 10.0,
        "queried_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "endpoint": "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        "catalogs": {},
    }
    for label, cat in VIZIER_CATALOGS:
        params = {
            "-source": cat,
            "-c": "319.746855 +26.551460",
            "-c.rs": "10",
            "-out.max": "20",
        }
        url = receipts["endpoint"] + "?" + urllib.parse.urlencode(params)
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=25) as r:
            status = r.status
            txt = r.read().decode("utf-8", errors="replace")
        raw_lines = txt.splitlines()
        error_lines = [l for l in raw_lines if l.startswith("#") and any(w in l.lower() for w in ("error", "unknown", "not found", "invalid"))]
        lines = [l for l in raw_lines if l.strip() and not l.startswith("#")]
        n_rows = max(0, len(lines) - 3) if len(lines) >= 4 else 0
        receipts["catalogs"][label] = {
            "catalog_id": cat,
            "http_status": status,
            "n_rows": n_rows,
            "error_comments": error_lines,
            "verified_clean_query": (status == 200 and len(error_lines) == 0),
            "url": url,
        }

    with open(VIZIER_RECEIPTS_PATH, "w") as f:
        json.dump(receipts, f, indent=2)
    return receipts


def compute_binding_posterior(
    rng: np.random.Generator,
    rv_a_draws: np.ndarray,
    rv_b_draws: np.ndarray,
    dv_tan_draws: np.ndarray,
    s_perp_au: np.ndarray,
    m_tot_grid: tuple[float, ...] = (2.0, 2.5, 3.0),
) -> dict:
    """Compute conditional 3D velocity & escape-speed fraction under projected & 3D-deprojected r."""
    n = len(rv_a_draws)
    drv = rv_a_draws - rv_b_draws
    dv_3d = np.sqrt(dv_tan_draws**2 + drv**2)

    # Isotropic 3D deprojection: r_3D = s_perp / sin(theta), cos(theta) ~ U(-1, 1)
    cos_th = rng.uniform(-1.0, 1.0, size=n)
    sin_th = np.sqrt(np.maximum(1.0 - cos_th**2, 1e-12))
    r_3d_au = s_perp_au / sin_th

    # Realistic system mass prior: M_tot ~ N(2.35, 0.25^2) clipped to [1.8, 3.2] M_sun
    m_tot_prior = np.clip(rng.normal(2.35, 0.25, size=n), 1.8, 3.2)

    out = {
        "drv_median_kms": float(np.median(drv)),
        "drv_abs_median_kms": float(np.median(np.abs(drv))),
        "drv_std_kms": float(np.std(drv)),
        "dv_3d_median_kms": float(np.median(dv_3d)),
        "dv_3d_p16_kms": float(np.percentile(dv_3d, 16)),
        "dv_3d_p84_kms": float(np.percentile(dv_3d, 84)),
        "dv_3d_p95_kms": float(np.percentile(dv_3d, 95)),
        "by_mass": {},
    }

    for m in m_tot_grid:
        v_esc_proj = np.sqrt(2.0 * G_AU_MSUN_KMS2 * m / s_perp_au)
        v_esc_3d = np.sqrt(2.0 * G_AU_MSUN_KMS2 * m / r_3d_au)
        out["by_mass"][f"{m:.1f}_Msun"] = {
            "v_esc_proj_kms": float(np.median(v_esc_proj)),
            "p_bound_proj": float(np.mean(dv_3d < v_esc_proj)),
            "p_bound_deproj_3d": float(np.mean(dv_3d < v_esc_3d)),
        }

    v_esc_proj_prior = np.sqrt(2.0 * G_AU_MSUN_KMS2 * m_tot_prior / s_perp_au)
    v_esc_3d_prior = np.sqrt(2.0 * G_AU_MSUN_KMS2 * m_tot_prior / r_3d_au)
    out["marginalized_mass_2.35pm0.25"] = {
        "p_bound_proj": float(np.mean(dv_3d < v_esc_proj_prior)),
        "p_bound_deproj_3d": float(np.mean(dv_3d < v_esc_3d_prior)),
    }
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh-vizier", action="store_true")
    args = parser.parse_args()

    vizier_receipts = query_vizier_receipts(refresh=args.refresh_vizier)
    with open(AUDIT_RAW_PATH) as f:
        archive = json.load(f)

    rng = np.random.default_rng(SEED)

    # Exact Gaia DR4 nss_multiple_orbits astrometry
    plx_a, e_plx_a = 6.046649559668947, 0.01802032
    plx_b, e_plx_b = 6.020524541013373, 0.017486908
    pmra_a, e_pmra_a = -6.2725973026892445, 0.007272859
    pmdec_a, e_pmdec_a = -43.51195137786945, 0.00991158
    pmra_b, e_pmra_b = -7.261106205999748, 0.005995291
    pmdec_b, e_pmdec_b = -42.90803228661469, 0.00624612
    sep_arcsec = 5.7924

    plx_mean_draws = 0.5 * (
        rng.normal(plx_a, e_plx_a, N_MC) + rng.normal(plx_b, e_plx_b, N_MC)
    )
    d_kpc = 1.0 / plx_mean_draws
    s_perp_au = sep_arcsec * (1000.0 / plx_mean_draws)

    dpmra = rng.normal(pmra_a, e_pmra_a, N_MC) - rng.normal(pmra_b, e_pmra_b, N_MC)
    dpmdec = rng.normal(pmdec_a, e_pmdec_a, N_MC) - rng.normal(pmdec_b, e_pmdec_b, N_MC)
    dv_ra_draws = dpmra * KMS_PER_MASYR_KPC * d_kpc
    dv_dec_draws = dpmdec * KMS_PER_MASYR_KPC * d_kpc
    dv_tan_draws = np.sqrt(dv_ra_draws**2 + dv_dec_draws**2)

    # Also build tangential-reflex-marginalized dv_tan_bary for Regimes 5a/5b:
    # A's unresolved outer companion Ac (P ~ 9.4 yr, m_Ac ~ 0.065-0.091 M_sun) induces a
    # photocenter tangential reflex velocity ~0.3-0.6 km/s over the 5.5 yr baseline;
    # we marginalize over an isotropic 2D tangential perturbation of sigma = 0.40 km/s per axis.
    dv_tan_bary_draws = np.sqrt(
        (dv_ra_draws + rng.normal(0.0, 0.40, N_MC)) ** 2
        + (dv_dec_draws + rng.normal(0.0, 0.40, N_MC)) ** 2
    )

    rvs_dr4 = {r["source_id"]: r for r in archive["gaiadr4.all_source_rvs"]}
    rvs_2b = {r["source_id"]: r for r in archive["gaiadr4.rvs_two_body_orbit"]}
    dr3_gs = {r["source_id"]: r for r in archive["gaiadr3.gaia_source"]}
    dr2_gs = {r["source_id"]: r for r in archive["gaiadr2.gaia_source"]}

    sid_a = 1847647484240503808
    sid_b = 1847647479943626752

    rv_a_dr4_single = rvs_dr4[sid_a]["radial_velocity_single"]
    e_rv_a_dr4_single = rvs_dr4[sid_a]["radial_velocity_single_error"]
    rv_b_dr4_single = rvs_dr4[sid_b]["radial_velocity_single"]
    e_rv_b_dr4_single = rvs_dr4[sid_b]["radial_velocity_single_error"]

    rv_b_dr4_sb1 = -42.51115804067698
    e_rv_b_dr4_sb1 = 0.61889434

    # Note: per ESA Gaia DR4 CU6 documentation, gaiadr4.rvs_two_body_orbit inherits its
    # period and orbital geometry from preliminary astrometry and fits gamma & K1 to RVS.
    rv_b_dr4_outer = rvs_2b[sid_b]["center_of_mass_velocity"]
    e_rv_b_dr4_outer = rvs_2b[sid_b]["center_of_mass_velocity_error"]
    k_b_outer = rvs_2b[sid_b]["semi_amplitude_primary"]
    e_k_b_outer = rvs_2b[sid_b]["semi_amplitude_primary_error"]

    rv_a_scan = rvs_dr4[sid_a]["radial_velocity_scan_angle"]
    e_rv_a_scan = rvs_dr4[sid_a]["radial_velocity_scan_angle_error"]
    rv_b_scan = rvs_dr4[sid_b]["radial_velocity_scan_angle"]
    e_rv_b_scan = rvs_dr4[sid_b]["radial_velocity_scan_angle_error"]

    # Regime 1: v1 Literal Catalog (A all_source_rvs median vs B 9.36 d SB1 gamma)
    r1 = compute_binding_posterior(
        rng,
        rng.normal(rv_a_dr4_single, e_rv_a_dr4_single, N_MC),
        rng.normal(rv_b_dr4_sb1, e_rv_b_dr4_sb1, N_MC),
        dv_tan_draws,
        s_perp_au,
    )

    # Regime 2: Astrometry-conditioned DR4 RVS outer fit for B (681.6 d) vs A all_source_rvs
    r2 = compute_binding_posterior(
        rng,
        rng.normal(rv_a_dr4_single, e_rv_a_dr4_single, N_MC),
        rng.normal(rv_b_dr4_outer, e_rv_b_dr4_outer, N_MC),
        dv_tan_draws,
        s_perp_au,
    )

    # Regime 3: Homogeneous DR4 all_source_rvs single-star RVs (A vs B)
    r3 = compute_binding_posterior(
        rng,
        rng.normal(rv_a_dr4_single, e_rv_a_dr4_single, N_MC),
        rng.normal(rv_b_dr4_single, e_rv_b_dr4_single, N_MC),
        dv_tan_draws,
        s_perp_au,
    )

    # Regime 4: DR4 Scan-angle-detrended RVs
    r4 = compute_binding_posterior(
        rng,
        rng.normal(rv_a_scan, e_rv_a_scan, N_MC),
        rng.normal(rv_b_scan, e_rv_b_scan, N_MC),
        dv_tan_draws,
        s_perp_au,
    )

    # Regime 5a & 5b: Full radial + tangential orbital-reflex marginalization
    k_in_a = rng.uniform(4.74, 7.06, N_MC)
    delta_in_a = rng.normal(0.0, 1.25 * k_in_a / math.sqrt(60.0))
    k_ac_edge = rng.uniform(0.8, 1.5, N_MC)
    sin_i_ac = np.sqrt(1.0 - rng.uniform(0.0, 1.0, N_MC) ** 2)
    phi_ac = rng.uniform(0.0, 2.0 * np.pi, N_MC)
    sinc_half = math.sin(0.54 * math.pi) / (0.54 * math.pi)
    delta_out_a = k_ac_edge * sin_i_ac * sinc_half * np.cos(phi_ac)

    k_out_b = np.clip(rng.normal(k_b_outer, e_k_b_outer, N_MC), 0.5, 6.5)
    delta_out_b_v1 = rng.normal(0.0, 0.35 * k_out_b)

    rv_a_bary_5a = rng.normal(rv_a_dr4_single, e_rv_a_dr4_single, N_MC) - delta_in_a - delta_out_a
    rv_b_bary_5a = rng.normal(rv_b_dr4_sb1, e_rv_b_dr4_sb1, N_MC) - delta_out_b_v1
    r5a = compute_binding_posterior(rng, rv_a_bary_5a, rv_b_bary_5a, dv_tan_bary_draws, s_perp_au)

    rv_a_bary_5b = rng.normal(rv_a_dr4_single, e_rv_a_dr4_single, N_MC) - delta_in_a - delta_out_a
    rv_b_bary_5b = rng.normal(rv_b_dr4_outer, e_rv_b_dr4_outer, N_MC)
    r5b = compute_binding_posterior(rng, rv_a_bary_5b, rv_b_bary_5b, dv_tan_bary_draws, s_perp_au)

    summary = {
        "target": "WDS 21179+2630 AB (Gaia DR4 1847647484240503808 / 1847647479943626752)",
        "seed": SEED,
        "n_mc_trials": N_MC,
        "external_spectroscopic_catalog_receipts_file": "results/wds21179_vizier_rv_receipts.json",
        "external_spectroscopic_catalog_counts": {
            k: v["n_rows"] for k, v in vizier_receipts["catalogs"].items()
        },
        "archival_gaia_rvs": {
            "DR2_gaia_source": {
                "A_kms": [dr2_gs[sid_a]["radial_velocity"], dr2_gs[sid_a]["radial_velocity_error"]],
                "B_kms": [dr2_gs[sid_b]["radial_velocity"], dr2_gs[sid_b]["radial_velocity_error"]],
                "abs_dRV_kms": abs(dr2_gs[sid_a]["radial_velocity"] - dr2_gs[sid_b]["radial_velocity"]),
                "combined_err_kms": math.hypot(dr2_gs[sid_a]["radial_velocity_error"], dr2_gs[sid_b]["radial_velocity_error"]),
            },
            "DR3_gaia_source": {
                "A_kms": [dr3_gs[sid_a]["radial_velocity"], dr3_gs[sid_a]["radial_velocity_error"]],
                "B_kms": [dr3_gs[sid_b]["radial_velocity"], dr3_gs[sid_b]["radial_velocity_error"]],
                "abs_dRV_kms": abs(dr3_gs[sid_a]["radial_velocity"] - dr3_gs[sid_b]["radial_velocity"]),
                "combined_err_kms": math.hypot(dr3_gs[sid_a]["radial_velocity_error"], dr3_gs[sid_b]["radial_velocity_error"]),
            },
            "DR4_all_source_rvs_single": {
                "A_kms": [rv_a_dr4_single, e_rv_a_dr4_single],
                "B_kms": [rv_b_dr4_single, e_rv_b_dr4_single],
                "abs_dRV_kms": abs(rv_a_dr4_single - rv_b_dr4_single),
                "combined_err_kms": math.hypot(e_rv_a_dr4_single, e_rv_b_dr4_single),
                "A_rv_mean": rvs_dr4[sid_a]["rv_mean"],
                "B_rv_mean": rvs_dr4[sid_b]["rv_mean"],
                "A_rv_amplitude_robust": rvs_dr4[sid_a]["rv_amplitude_robust"],
                "B_rv_amplitude_robust": rvs_dr4[sid_b]["rv_amplitude_robust"],
                "A_rv_nb_deblended": rvs_dr4[sid_a]["rv_nb_deblended_transits"],
                "B_rv_nb_deblended": rvs_dr4[sid_b]["rv_nb_deblended_transits"],
            },
            "DR4_rvs_two_body_orbit_B_outer_astrometry_conditioned": {
                "B_gamma_outer_kms": [rv_b_dr4_outer, e_rv_b_dr4_outer],
                "B_period_d": rvs_2b[sid_b]["period"],
                "B_K1_outer_kms": [k_b_outer, e_k_b_outer],
                "B_gamma_K1_corr": rvs_2b[sid_b]["center_of_mass_vel_semi_ampl_corr"],
                "abs_dRV_vs_A_dr4_single_kms": abs(rv_a_dr4_single - rv_b_dr4_outer),
                "combined_err_kms": math.hypot(e_rv_a_dr4_single, e_rv_b_dr4_outer),
                "method_note": "Per ESA Gaia DR4 CU6 documentation, rvs_two_body_orbit inherits orbital period/geometry from preliminary astrometry and fits gamma & K1 to RVS transits; it is not an independent spectroscopic discovery of the 682 d orbit nor a full 3-body triple barycenter.",
            },
            "DR4_scan_angle_detrended": {
                "A_kms": [rv_a_scan, e_rv_a_scan],
                "B_kms": [rv_b_scan, e_rv_b_scan],
                "A_scan_sig": rvs_dr4[sid_a]["scan_angle_signal_significance"],
                "B_scan_sig": rvs_dr4[sid_b]["scan_angle_signal_significance"],
                "abs_dRV_kms": abs(rv_a_scan - rv_b_scan),
                "combined_err_kms": math.hypot(e_rv_a_scan, e_rv_b_scan),
            },
        },
        "astrometry": {
            "dv_tan_median_kms": float(np.median(dv_tan_draws)),
            "dv_tan_std_kms": float(np.std(dv_tan_draws)),
            "dv_tan_bary_marginalized_median_kms": float(np.median(dv_tan_bary_draws)),
            "s_perp_au_median": float(np.median(s_perp_au)),
        },
        "binding_posteriors": {
            "regime_1_v1_literal_A_median_vs_B_9d_SB1": r1,
            "regime_2_DR4_B_682d_rvs_two_body_vs_A_median": r2,
            "regime_3_DR4_homogeneous_all_source_rvs_single": r3,
            "regime_4_DR4_scan_angle_detrended": r4,
            "regime_5a_reflex_marginalized_from_v1_literal": r5a,
            "regime_5b_reflex_marginalized_from_DR4_B_682d_rvs_two_body": r5b,
        },
    }

    with open(OUT_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    print("=== TEST 1 (v2.1): BARYCENTRIC VELOCITY & CONDITIONAL ESCAPE-SPEED FRACTIONS (N=100,000) ===")
    print("VizieR counts:", summary["external_spectroscopic_catalog_counts"])
    print(f"dv_tan = {summary['astrometry']['dv_tan_median_kms']:.3f} km/s (reflex-marginalized med = {summary['astrometry']['dv_tan_bary_marginalized_median_kms']:.3f} km/s)\n")
    for name, r in summary["binding_posteriors"].items():
        m25 = r["by_mass"]["2.5_Msun"]
        mp = r["marginalized_mass_2.35pm0.25"]
        print(
            f"{name}:\n"
            f"  |dRV|_med={r['drv_abs_median_kms']:.2f} km/s | v_3D={r['dv_3d_median_kms']:.2f} [{r['dv_3d_p16_kms']:.2f}, {r['dv_3d_p84_kms']:.2f}] km/s\n"
            f"  At 2.5 M_sun: f_bound(proj)={100*m25['p_bound_proj']:.1f}%, f_bound(3D-deproj)={100*m25['p_bound_deproj_3d']:.1f}%\n"
            f"  Marginalized M=2.35+-0.25: f_bound(proj)={100*mp['p_bound_proj']:.1f}%, f_bound(3D-deproj)={100*mp['p_bound_deproj_3d']:.1f}%\n"
        )


if __name__ == "__main__":
    main()
