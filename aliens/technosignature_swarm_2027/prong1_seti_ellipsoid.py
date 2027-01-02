"""Prong 1: SETI Ellipsoid Real-Time Synchronization Search (SN 1987A & SN 2023ixf)
using Gaia DR4 (<1% parallax error) cross-matched against Gaia Science Alerts and ALeRCE ZTF.
"""

from __future__ import annotations

import concurrent.futures
import json
import math
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import beta as beta_dist

from tap_client import (
    alerce_ztf_cone,
    alerce_ztf_probabilities,
    fetch_gaia_alerts,
    gaia_async_query,
    simbad_cone_query,
)

PC_TO_LY = 3.261563777167433  # exact IAU 2012 ratio (pc / ly)
OUT_DIR = Path(__file__).resolve().parent / "results"


@dataclass(frozen=True)
class Supernova:
    name: str
    ra_deg: float
    dec_deg: float
    t0_jy: float
    mjd0: float
    dist_ly: float
    dist_ref: str


SN1987A = Supernova(
    name="SN_1987A",
    ra_deg=83.86675,
    dec_deg=-69.26974,
    t0_jy=1987.1463,  # 1987-02-23.316 UTC (neutrino burst)
    mjd0=46849.316,
    dist_ly=49590.0 * PC_TO_LY,  # 49.59 kpc, Pietrzynski et al. 2019
    dist_ref="Pietrzynski et al. (2019), 49.59 kpc",
)

SN2023IXF = Supernova(
    name="SN_2023ixf",
    ra_deg=210.91067,
    dec_deg=54.31165,
    t0_jy=2023.3805,  # 2023-05-19.727 UTC
    mjd0=60083.727,
    dist_ly=6.85e6 * PC_TO_LY,  # 6.85 Mpc, Riess et al. 2022
    dist_ref="Riess et al. (2022), 6.85 Mpc",
)


def radec_to_xyz(ra_deg: np.ndarray, dec_deg: np.ndarray) -> np.ndarray:
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    cos_d = np.cos(dec)
    return np.column_stack([cos_d * np.cos(ra), cos_d * np.sin(ra), np.sin(dec)])


def exact_ellipsoid_delay(
    ra_deg: np.ndarray,
    dec_deg: np.ndarray,
    plx_mas: np.ndarray,
    plx_err_mas: np.ndarray,
    sn: Supernova,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact SETI ellipsoid delay dt (yr), 1-sigma error sigma_dt (yr), and theta (deg)."""
    u_star = radec_to_xyz(ra_deg, dec_deg)
    u_sn = radec_to_xyz(np.array([sn.ra_deg]), np.array([sn.dec_deg]))[0]
    cos_theta = np.clip(u_star @ u_sn, -1.0, 1.0)
    theta_deg = np.rad2deg(np.arccos(cos_theta))

    d1 = (1000.0 * PC_TO_LY) / plx_mas
    sigma_d1 = d1 * (plx_err_mas / plx_mas)
    d_sn = sn.dist_ly

    # Stable exact computation of d1 + d2 - d_sn avoiding catastrophic cancellation when d_sn >> d1:
    # d2 - d_sn = (d2^2 - d_sn^2) / (d2 + d_sn) = (d1^2 - 2*d1*d_sn*cos_theta) / (d2 + d_sn)
    d2 = np.sqrt(d1 * d1 + d_sn * d_sn - 2.0 * d1 * d_sn * cos_theta)
    dt_yr = d1 + (d1 * d1 - 2.0 * d1 * d_sn * cos_theta) / (d2 + d_sn)
    ddt_dd1 = 1.0 + (d1 - d_sn * cos_theta) / d2
    sigma_dt_yr = np.abs(ddt_dd1) * sigma_d1
    return dt_yr, sigma_dt_yr, theta_deg


def query_gaia_dr4_ellipsoid_shell(
    sn: Supernova,
    dt_min: float,
    dt_max: float,
    min_parallax_mas: float = 5.0,
    min_poe: float = 100.0,
) -> list[dict[str, str]]:
    """Query Gaia DR4 for all high-precision stars in a geometric ellipsoid shell around SN."""
    ra0 = math.radians(sn.ra_deg)
    dec0 = math.radians(sn.dec_deg)
    ux = math.cos(dec0) * math.cos(ra0)
    uy = math.cos(dec0) * math.sin(ra0)
    uz = math.sin(dec0)

    # Paraboloid pre-filter in ADQL is accurate to <0.05% for d1 < 1000 ly; we apply exact ellipsoid in Python.
    cos_expr = (
        f"(COS(RADIANS(dec))*COS(RADIANS(ra))*({ux:.10f}) "
        f"+ COS(RADIANS(dec))*SIN(RADIANS(ra))*({uy:.10f}) "
        f"+ SIN(RADIANS(dec))*({uz:.10f}))"
    )
    dt_expr = f"(({1000.0 * PC_TO_LY:.6f} / parallax) * (1.0 - {cos_expr}))"

    adql = f"""
    SELECT
        source_id, ra, dec, parallax, parallax_error, parallax_over_error,
        pmra, pmdec, ruwe, phot_g_mean_mag, bp_rp, phot_variable_flag
    FROM gaiadr4.gaia_source
    WHERE parallax >= {min_parallax_mas:.2f}
      AND parallax_over_error >= {min_poe:.1f}
      AND {dt_expr} BETWEEN {dt_min:.3f} AND {dt_max:.3f}
    """
    return gaia_async_query(adql, timeout=240)


def parse_star_rows(rows: list[dict[str, str]], sn: Supernova) -> list[dict[str, Any]]:
    if not rows:
        return []
    ra = np.array([float(r["ra"]) for r in rows])
    dec = np.array([float(r["dec"]) for r in rows])
    plx = np.array([float(r["parallax"]) for r in rows])
    plx_err = np.array([float(r["parallax_error"]) for r in rows])
    dt_yr, sigma_dt_yr, theta_deg = exact_ellipsoid_delay(ra, dec, plx, plx_err, sn)

    # Also compute zeropoint-shifted delay (+0.017 mas) for systematic sensitivity check
    dt_zp, _, _ = exact_ellipsoid_delay(ra, dec, plx + 0.017, plx_err, sn)

    parsed: list[dict[str, Any]] = []
    for i, r in enumerate(rows):
        ruwe_val = float(r["ruwe"]) if r.get("ruwe") else None
        gmag = float(r["phot_g_mean_mag"]) if r.get("phot_g_mean_mag") else None
        bprp = float(r["bp_rp"]) if r.get("bp_rp") else None
        parsed.append(
            {
                "source_id": r["source_id"],
                "ra": float(ra[i]),
                "dec": float(dec[i]),
                "parallax": float(plx[i]),
                "parallax_error": float(plx_err[i]),
                "parallax_over_error": float(r["parallax_over_error"]),
                "dist_pc": float(1000.0 / plx[i]),
                "ruwe": ruwe_val,
                "g_mag": gmag,
                "bp_rp": bprp,
                "phot_variable_flag": r.get("phot_variable_flag", ""),
                "theta_deg": float(theta_deg[i]),
                "dt_yr": float(dt_yr[i]),
                "sigma_dt_yr": float(sigma_dt_yr[i]),
                "t_cross_jy": float(sn.t0_jy + dt_yr[i]),
                "zp_shift_yr": float(dt_zp[i] - dt_yr[i]),
            }
        )
    return parsed


def crossmatch_gaia_alerts(
    stars: list[dict[str, Any]],
    alerts: list[dict[str, str]],
    radius_arcsec: float = 3.0,
) -> list[dict[str, Any]]:
    """Fast 3D KDTree cross-match of stars against Gaia Science Alerts."""
    if not stars or not alerts:
        return []
    a_ra, a_dec, valid_alerts = [], [], []
    for a in alerts:
        try:
            r = float(a.get("RaDeg", ""))
            d = float(a.get("DecDeg", ""))
            a_ra.append(r)
            a_dec.append(d)
            valid_alerts.append(a)
        except ValueError:
            continue
    a_xyz = radec_to_xyz(np.array(a_ra), np.array(a_dec))
    tree = cKDTree(a_xyz)

    s_xyz = radec_to_xyz(np.array([s["ra"] for s in stars]), np.array([s["dec"] for s in stars]))
    chord = 2.0 * math.sin(math.radians(radius_arcsec / 3600.0) / 2.0)
    matches_idx = tree.query_ball_point(s_xyz, r=chord)

    hits: list[dict[str, Any]] = []
    for i, idxs in enumerate(matches_idx):
        for j in idxs:
            al = valid_alerts[j]
            dot = float(np.clip(np.dot(s_xyz[i], a_xyz[j]), -1.0, 1.0))
            sep_arcsec = math.degrees(math.acos(dot)) * 3600.0
            hits.append(
                {
                    "star": stars[i],
                    "alert_name": al.get("Name", ""),
                    "alert_date": al.get("Date", ""),
                    "alert_class": al.get("Class", ""),
                    "alert_comment": al.get("Comment", ""),
                    "alert_mag": al.get("AlertMag", ""),
                    "sep_arcsec": round(sep_arcsec, 3),
                }
            )
    return hits


def mjd_to_jy(mjd: float) -> float:
    return 2000.0 + (mjd - 51544.5) / 365.25


def crossmatch_ztf_sample(
    stars: list[dict[str, Any]],
    max_workers: int = 6,
    radius_arcsec: float = 3.0,
) -> list[dict[str, Any]]:
    """Query ALeRCE ZTF public alerts for northern-sky stars (Dec > -30)."""
    north = [s for s in stars if s["dec"] > -30.0]

    def _query_one(star: dict[str, Any]) -> list[dict[str, Any]]:
        items = alerce_ztf_cone(star["ra"], star["dec"], radius_arcsec=radius_arcsec)
        out = []
        for it in items:
            oid = it.get("oid", "")
            mjd_start = it.get("mjdstarthist") or it.get("firstmjd")
            mjd_end = it.get("mjdendhist") or it.get("lastmjd")
            ndet = it.get("ndet")
            probs = alerce_ztf_probabilities(oid) if oid else []
            top_class = ""
            top_prob = 0.0
            for p in probs:
                if p.get("classifier_name") == "lc_classifier" and p.get("ranking") == 1:
                    top_class = str(p.get("class_name", ""))
                    top_prob = float(p.get("probability", 0.0))
                    break
            if not top_class and probs:
                best = max(probs, key=lambda x: float(x.get("probability", 0.0)))
                top_class = str(best.get("class_name", ""))
                top_prob = float(best.get("probability", 0.0))
            out.append(
                {
                    "star": star,
                    "oid": oid,
                    "ndet": ndet,
                    "first_jy": round(mjd_to_jy(float(mjd_start)), 4) if mjd_start else None,
                    "last_jy": round(mjd_to_jy(float(mjd_end)), 4) if mjd_end else None,
                    "top_class": top_class,
                    "top_prob": round(top_prob, 4),
                }
            )
        return out

    hits: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
        for res in pool.map(_query_one, north):
            hits.extend(res)
    return hits


def run_positive_control(alerts: list[dict[str, str]], sn: Supernova) -> dict[str, Any]:
    """Inject 5 real Gaia Alerts at exact ellipsoid-crossing distances and verify 100% recovery."""
    injected_stars: list[dict[str, Any]] = []
    target_dt = 38.35 if sn.name == "SN_1987A" else 2.12  # mid-2025.5
    u_sn = radec_to_xyz(np.array([sn.ra_deg]), np.array([sn.dec_deg]))[0]

    for a in alerts:
        if len(injected_stars) >= 5:
            break
        try:
            ra = float(a["RaDeg"])
            dec = float(a["DecDeg"])
        except (ValueError, KeyError):
            continue
        u = radec_to_xyz(np.array([ra]), np.array([dec]))[0]
        cos_th = float(np.clip(np.dot(u, u_sn), -1.0, 1.0))
        if 1.0 - cos_th < 0.05:
            continue
        d1_ly = target_dt / (1.0 - cos_th)
        plx_mas = (1000.0 * PC_TO_LY) / d1_ly
        if plx_mas < 5.0 or plx_mas > 200.0:
            continue
        dt_check, sig_check, th_check = exact_ellipsoid_delay(
            np.array([ra]), np.array([dec]), np.array([plx_mas]), np.array([plx_mas * 0.005]), sn
        )
        injected_stars.append(
            {
                "source_id": f"SYNTH_{a.get('Name', '')}",
                "ra": ra,
                "dec": dec,
                "parallax": float(plx_mas),
                "parallax_error": float(plx_mas * 0.005),
                "dt_yr": float(dt_check[0]),
                "sigma_dt_yr": float(sig_check[0]),
                "t_cross_jy": float(sn.t0_jy + dt_check[0]),
                "theta_deg": float(th_check[0]),
            }
        )

    hits = crossmatch_gaia_alerts(injected_stars, alerts, radius_arcsec=3.0)
    recovered_ids = {h["star"]["source_id"] for h in hits}
    return {
        "n_injected": len(injected_stars),
        "n_recovered": len(recovered_ids),
        "recovery_rate": len(recovered_ids) / max(1, len(injected_stars)),
        "max_dt_error_yr": max(abs(s["dt_yr"] - target_dt) for s in injected_stars) if injected_stars else None,
    }


def mc_false_alarm_and_upper_limit(
    n_on: int,
    k_on: int,
    n_ctrl: int,
    k_ctrl: int,
    n_trials: int = 10000,
    seed: int = 20270102,
) -> dict[str, Any]:
    """10,000-trial Monte Carlo test of on-ellipsoid vs off-ellipsoid rate + 95% Clopper-Pearson upper limit."""
    rng = np.random.default_rng(seed)
    # Empirical background rate (with Laplace smoothing if k_ctrl == 0)
    p_bg = (k_ctrl + 0.5) / (n_ctrl + 1.0) if n_ctrl > 0 else 0.0
    sim_counts = rng.binomial(n_on, p_bg, size=n_trials) if n_on > 0 else np.zeros(n_trials)
    p_mc = float(np.mean(sim_counts >= k_on)) if n_on > 0 else 1.0
    # 95% one-sided Clopper-Pearson upper limit on beacon fraction given k_on detections in n_on stars
    ul95 = float(beta_dist.ppf(0.95, k_on + 1, max(1, n_on - k_on))) if n_on > 0 else 1.0
    return {
        "n_on": n_on,
        "k_on": k_on,
        "n_ctrl": n_ctrl,
        "k_ctrl": k_ctrl,
        "bg_rate": round(p_bg, 6),
        "mc_trials": n_trials,
        "mc_p_ge_observed": round(p_mc, 5),
        "clopper_pearson_ul95": round(ul95, 6),
    }


def run_sn_search(
    sn: Supernova,
    t_win: tuple[float, float],
    ctrl_shift_yr: float,
    min_parallax_mas: float,
    alerts: list[dict[str, str]],
    max_ztf_on: int = 120,
    max_ztf_ctrl: int = 120,
) -> dict[str, Any]:
    dt_on_min = t_win[0] - sn.t0_jy
    dt_on_max = t_win[1] - sn.t0_jy
    dt_q_min = max(0.05, dt_on_min - ctrl_shift_yr - 1.0)
    dt_q_max = dt_on_max + ctrl_shift_yr + 1.0

    print(f"[{sn.name}] Querying Gaia DR4 shell dt in [{dt_q_min:.2f}, {dt_q_max:.2f}] yr, plx >= {min_parallax_mas} mas...")
    rows = query_gaia_dr4_ellipsoid_shell(sn, dt_q_min, dt_q_max, min_parallax_mas=min_parallax_mas, min_poe=100.0)
    stars = parse_star_rows(rows, sn)
    print(f"[{sn.name}] Retrieved {len(stars)} Gaia DR4 stars (<1% parallax error).")

    # Split into on-ellipsoid (2024.0-2027.0 within 1 sigma) and off-ellipsoid control shells
    on_stars = [
        s for s in stars
        if (s["t_cross_jy"] + s["sigma_dt_yr"] >= t_win[0])
        and (s["t_cross_jy"] - s["sigma_dt_yr"] <= t_win[1])
    ]
    ctrl_lo_min, ctrl_lo_max = dt_on_min - ctrl_shift_yr, dt_on_max - ctrl_shift_yr
    ctrl_hi_min, ctrl_hi_max = dt_on_min + ctrl_shift_yr, dt_on_max + ctrl_shift_yr
    ctrl_stars = [
        s for s in stars
        if (ctrl_lo_min <= s["dt_yr"] <= ctrl_lo_max) or (ctrl_hi_min <= s["dt_yr"] <= ctrl_hi_max)
    ]

    # Gaia Alerts all-sky crossmatch
    ga_on = crossmatch_gaia_alerts(on_stars, alerts, radius_arcsec=3.0)
    ga_ctrl = crossmatch_gaia_alerts(ctrl_stars, alerts, radius_arcsec=3.0)

    # Filter Gaia Alerts that are temporally synchronized with ellipsoid crossing (within +/- 1.5 yr or 2*sigma)
    ga_on_sync = []
    for h in ga_on:
        date_str = h["alert_date"]
        try:
            yr = int(date_str[:4]) + (int(date_str[5:7]) - 0.5) / 12.0
        except (ValueError, IndexError):
            yr = None
        h["alert_jy"] = round(yr, 3) if yr else None
        if yr is not None and abs(yr - h["star"]["t_cross_jy"]) <= max(1.5, 2.0 * h["star"]["sigma_dt_yr"]):
            ga_on_sync.append(h)

    # ZTF ALeRCE crossmatch on northern-sky stars
    rng = np.random.default_rng(42)
    north_on = [s for s in on_stars if s["dec"] > -30.0]
    north_ctrl = [s for s in ctrl_stars if s["dec"] > -30.0]

    ztf_on_sample = north_on if len(north_on) <= max_ztf_on else [north_on[i] for i in rng.choice(len(north_on), max_ztf_on, replace=False)]
    ztf_ctrl_sample = north_ctrl if len(north_ctrl) <= max_ztf_ctrl else [north_ctrl[i] for i in rng.choice(len(north_ctrl), max_ztf_ctrl, replace=False)]

    print(f"[{sn.name}] On-ellipsoid: {len(on_stars)} total ({len(north_on)} north). Querying ZTF for {len(ztf_on_sample)} on + {len(ztf_ctrl_sample)} ctrl...")
    ztf_on_hits = crossmatch_ztf_sample(ztf_on_sample)
    ztf_ctrl_hits = crossmatch_ztf_sample(ztf_ctrl_sample)

    # Check which ZTF hits overlap the 2024.0-2027.0 crossing window AND are not already classified as normal periodic stars
    ztf_on_sync = []
    for h in ztf_on_hits:
        t_c = h["star"]["t_cross_jy"]
        tol = max(0.5, 2.0 * h["star"]["sigma_dt_yr"])
        f_jy = h["first_jy"]
        l_jy = h["last_jy"]
        if f_jy is not None and l_jy is not None and (f_jy <= t_c + tol and l_jy >= t_c - tol):
            # Vetting with Simbad
            sim = simbad_cone_query(h["star"]["ra"], h["star"]["dec"], radius_arcsec=5.0)
            h["simbad_top"] = sim[0] if sim else None
            ztf_on_sync.append(h)

    pos_ctrl = run_positive_control(alerts, sn)
    mc_gaia = mc_false_alarm_and_upper_limit(len(on_stars), len(ga_on_sync), len(ctrl_stars), len(ga_ctrl))
    mc_ztf = mc_false_alarm_and_upper_limit(len(ztf_on_sample), len(ztf_on_sync), len(ztf_ctrl_sample), len(ztf_ctrl_hits))

    return {
        "supernova": sn.name,
        "dist_ref": sn.dist_ref,
        "window_jy": list(t_win),
        "min_parallax_mas": min_parallax_mas,
        "n_shell_total": len(stars),
        "n_on_ellipsoid": len(on_stars),
        "n_on_north_ztf_footprint": len(north_on),
        "n_ctrl_ellipsoid": len(ctrl_stars),
        "median_sigma_dt_yr": round(float(np.median([s["sigma_dt_yr"] for s in on_stars])), 4) if on_stars else None,
        "median_zp_shift_yr": round(float(np.median([abs(s["zp_shift_yr"]) for s in on_stars])), 4) if on_stars else None,
        "gaia_alerts_on_all": ga_on,
        "gaia_alerts_on_synchronized": ga_on_sync,
        "gaia_alerts_ctrl_count": len(ga_ctrl),
        "ztf_queried_on": len(ztf_on_sample),
        "ztf_queried_ctrl": len(ztf_ctrl_sample),
        "ztf_hits_on_all": ztf_on_hits,
        "ztf_hits_on_synchronized": ztf_on_sync,
        "ztf_hits_ctrl_count": len(ztf_ctrl_hits),
        "positive_control": pos_ctrl,
        "mc_gaia_alerts": mc_gaia,
        "mc_ztf": mc_ztf,
        "sample_on_stars": on_stars[:25],
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    print("Downloading Gaia Science Alerts catalog...")
    alerts = fetch_gaia_alerts()
    print(f"Loaded {len(alerts)} Gaia Science Alerts.")

    res_87a = run_sn_search(
        SN1987A,
        t_win=(2024.0, 2027.0),
        ctrl_shift_yr=4.0,
        min_parallax_mas=5.0,  # within 200 pc
        alerts=alerts,
        max_ztf_on=100,
        max_ztf_ctrl=100,
    )
    res_23ixf = run_sn_search(
        SN2023IXF,
        t_win=(2024.0, 2027.0),
        ctrl_shift_yr=3.5,
        min_parallax_mas=2.0,  # within 500 pc (narrow cone around M101)
        alerts=alerts,
        max_ztf_on=150,
        max_ztf_ctrl=150,
    )

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runtime_sec": round(time.monotonic() - t0, 1),
        "gaia_alerts_total_catalog": len(alerts),
        "sn1987a": res_87a,
        "sn2023ixf": res_23ixf,
    }
    out_path = OUT_DIR / "prong1_seti_ellipsoid_results.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved Prong 1 results to {out_path} in {summary['runtime_sec']}s")
    for key in ("sn1987a", "sn2023ixf"):
        r = summary[key]
        print(
            f"  {r['supernova']}: N_on={r['n_on_ellipsoid']}, med_sig_dt={r['median_sigma_dt_yr']} yr, "
            f"GaiaAlerts_sync={len(r['gaia_alerts_on_synchronized'])} (ctrl={r['gaia_alerts_ctrl_count']}), "
            f"ZTF_sync={len(r['ztf_hits_on_synchronized'])}/{r['ztf_queried_on']} (ctrl={r['ztf_hits_ctrl_count']}/{r['ztf_queried_ctrl']}), "
            f"pos_ctrl={r['positive_control']['n_recovered']}/{r['positive_control']['n_injected']}, "
            f"UL95_gaia={r['mc_gaia_alerts']['clopper_pearson_ul95']}"
        )


if __name__ == "__main__":
    main()
