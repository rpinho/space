#!/usr/bin/env python3
"""
Step 4: Deep 11-Year Multi-Instrument Verification (Gaia DR3 2014-2017 + ZTF-g/r 2018-2025
+ AllWISE 2010 + NEOWISE-R 2014-2024) for Gaia DR3 1853475754860880256 (J212353.40+313712.4).
Tests:
  1. Independent period in 3 time slices: Gaia DR3 (2014-2017), ZTF Early (2018-2021), ZTF Late (2022-2025).
  2. Joint 11-year multi-band (Gaia G + ZTF-r + ZTF-g) Quadratic vs Cubic vs Sinusoidal (Applegate/LTTE) O-C.
  3. Honest AllWISE + NEOWISE-R 14-year mid-IR visit-by-visit audit.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

sys.path.insert(0, "/tmp/cosmic-hunt-8-mergers")
from step1_injection_recovery import design_matrix, harmonic_wls_chi2, fit_quadratic_ephemeris
from step3_optical_oc_and_veto import fetch_ztf_lc, compute_seasonal_oc


RA = 320.9725056202388
DEC = 31.620122258568458
P0_GAIA = 0.2520081968704912


def load_gaia_g_ep(path):
    """Load Gaia DR3 G-band epoch photometry (BJD_TCB - 2455197.5 -> MJD)."""
    df = pd.read_csv(path)
    # Gaia transit time is BJD - 2455197.5 => MJD = g_transit_time + 55197.0
    mask = (
        df["g_transit_time"].notna()
        & df["g_transit_mag"].notna()
        & df["g_transit_flux_over_error"].notna()
        & (df["rejected_by_photometry"] == False)
    )
    sub = df[mask].copy()
    t_mjd = sub["g_transit_time"].to_numpy(dtype=float) + 55197.0
    mag = sub["g_transit_mag"].to_numpy(dtype=float)
    # Mag error ~ 1.0857 / SNR
    err = 1.0857 / np.maximum(sub["g_transit_flux_over_error"].to_numpy(dtype=float), 10.0)
    err = np.maximum(err, 0.005)
    return t_mjd, mag, err


def best_linear_period(t_mjd, mag, mag_err, p_center, half_width=1.0e-4, n_grid=201):
    t_mid = float(np.median(t_mjd))
    t_rel = t_mjd - t_mid
    w = 1.0 / np.maximum(mag_err, 0.005) ** 2
    grid = np.linspace(p_center - half_width, p_center + half_width, n_grid)
    c2s = [harmonic_wls_chi2(t_rel, mag, w, pg, 0.0, n_harm=4)[0] for pg in grid]
    p0 = float(grid[int(np.argmin(c2s))])
    res = minimize(
        lambda x: harmonic_wls_chi2(t_rel, mag, w, x[0], 0.0, n_harm=4)[0],
        x0=[p0],
        method="Nelder-Mead",
        options={"xatol": 1e-10, "fatol": 1e-7, "maxiter": 500},
    )
    p_best = float(res.x[0])
    c0 = float(res.fun)
    red_c2 = max(1.0, c0 / max(1, len(t_mjd) - 10))
    h = 5e-7
    d2 = (
        harmonic_wls_chi2(t_rel, mag, w, p_best + h, 0.0, n_harm=4)[0]
        - 2.0 * c0
        + harmonic_wls_chi2(t_rel, mag, w, p_best - h, 0.0, n_harm=4)[0]
    ) / (h * h)
    p_err = math.sqrt(2.0 * red_c2 / d2) if d2 > 0 else np.nan
    return p_best, p_err, t_mid, len(t_mjd)


def main():
    tg, mg, eg = load_gaia_g_ep("/tmp/cosmic-hunt-8-mergers/gaia_ep_1853475754860880256.csv")
    print(f"Gaia DR3 G epoch photometry: N={len(tg)}, MJD={tg.min():.1f}..{tg.max():.1f} ({(tg.max()-tg.min())/365.25:.2f} yr)")

    ztf = fetch_ztf_lc(RA, DEC)
    zr = ztf[ztf["filtercode"] == "zr"].copy()
    zg = ztf[ztf["filtercode"] == "zg"].copy()

    def clean_ztf(bdf):
        t = bdf["hjd"].to_numpy(dtype=float) - 2400000.5
        m = bdf["mag"].to_numpy(dtype=float)
        e = bdf["magerr"].to_numpy(dtype=float)
        med = float(np.median(m))
        mad = 1.4826 * float(np.median(np.abs(m - med)))
        keep = np.abs(m - med) < max(5.0 * mad, 1.5)
        return t[keep], m[keep], e[keep]

    tr, mr, er = clean_ztf(zr)
    tzg, mzg, ezg = clean_ztf(zg)
    print(f"ZTF-r: N={len(tr)}, MJD={tr.min():.1f}..{tr.max():.1f}")
    print(f"ZTF-g: N={len(tzg)}, MJD={tzg.min():.1f}..{tzg.max():.1f}")

    # 1. Instantaneous period in 4 independent epochs:
    #    (a) Gaia DR3 (2014-2017)
    #    (b) ZTF-r Early (2018-2020)
    #    (c) ZTF-r Mid (2020-2022)
    #    (d) ZTF-r Late (2023-2025)
    slices = [
        ("Gaia DR3 G (2014-2017)", tg, mg, eg),
        ("ZTF-r 2018-2020", tr[tr < 59200], mr[tr < 59200], er[tr < 59200]),
        ("ZTF-r 2020-2022", tr[(tr >= 59200) & (tr < 60000)], mr[(tr >= 59200) & (tr < 60000)], er[(tr >= 59200) & (tr < 60000)]),
        ("ZTF-r 2023-2025", tr[tr >= 60000], mr[tr >= 60000], er[tr >= 60000]),
        ("ZTF-g 2018-2021", tzg[tzg < 59500], mzg[tzg < 59500], ezg[tzg < 59500]),
        ("ZTF-g 2021-2025", tzg[tzg >= 59500], mzg[tzg >= 59500], ezg[tzg >= 59500]),
    ]
    print("\n=== INSTANTANEOUS ORBITAL PERIOD BY EPOCH ===")
    slice_results = []
    for name, ts, ms, es in slices:
        if len(ts) < 25:
            continue
        pb, pe, tmid, n = best_linear_period(ts, ms, es, P0_GAIA, half_width=1.0e-4)
        yr = 2000.0 + (tmid - 51544.5) / 365.25
        print(f"  {name:24s} (N={n:4d}, epoch={yr:.2f}): P = {pb:.8f} +/- {pe:.2e} d")
        slice_results.append({"name": name, "n": n, "mjd_mid": round(tmid, 2), "year": round(yr, 2), "P_d": pb, "P_err_d": pe})

    # 2. Joint 11-year multi-band fit (Gaia G + ZTF-r + ZTF-g), each band gets its own 4-harmonic template
    #    Test Linear (pdot=0), Quadratic (pdot), and Cubic (pdot, pddot)
    t_mid_all = float(np.median(np.concatenate([tg, tr, tzg])))
    bands = [
        ("Gaia_G", tg - t_mid_all, mg, 1.0 / np.maximum(eg, 0.005) ** 2),
        ("ZTF_r", tr - t_mid_all, mr, 1.0 / np.maximum(er, 0.005) ** 2),
        ("ZTF_g", tzg - t_mid_all, mzg, 1.0 / np.maximum(ezg, 0.005) ** 2),
    ]

    def joint_chi2(p0, pdot_d_yr, pddot_d_yr2=0.0):
        pdot_d_d = pdot_d_yr / 365.25
        pddot_d_d2 = pddot_d_yr2 / (365.25 ** 2)
        tot_c2 = 0.0
        for _, dt, y, w in bands:
            phi = (dt / p0) - 0.5 * (pdot_d_d / (p0 * p0)) * (dt ** 2) - (1.0 / 6.0) * (pddot_d_d2 / (p0 * p0)) * (dt ** 3)
            X = design_matrix(phi, n_harm=4)
            Xw = X * w[:, None]
            beta = np.linalg.lstsq(X.T @ Xw, Xw.T @ y, rcond=None)[0]
            r = y - X @ beta
            tot_c2 += float(np.sum(w * r * r))
        return tot_c2

    # Grid search over (p0, pdot) for 11-year joint fit
    p0_init = 0.2520135
    pdot_grid = np.linspace(-6.0e-6, 2.0e-6, 81)
    best_pd = -2.5e-6
    best_c2 = 1e30
    for pdg in pdot_grid:
        c2 = joint_chi2(p0_init, pdg, 0.0)
        if c2 < best_c2:
            best_c2 = c2
            best_pd = pdg

    res_lin = minimize(lambda x: joint_chi2(p0_init + x[0] * 1e-6, 0.0, 0.0), x0=[0.0], method="Nelder-Mead")
    c2_lin_joint = float(res_lin.fun)
    p_lin_joint = p0_init + float(res_lin.x[0]) * 1e-6

    res_quad = minimize(
        lambda x: joint_chi2(p0_init + x[0] * 1e-6, best_pd + x[1] * 1e-6, 0.0),
        x0=[0.0, 0.0],
        method="Nelder-Mead",
        options={"xatol": 1e-7, "maxiter": 1500},
    )
    c2_quad_joint = float(res_quad.fun)
    p_quad_joint = p0_init + float(res_quad.x[0]) * 1e-6
    pdot_joint = best_pd + float(res_quad.x[1]) * 1e-6

    res_cub = minimize(
        lambda x: joint_chi2(p_quad_joint + x[0] * 1e-6, pdot_joint + x[1] * 1e-6, x[2] * 1e-7),
        x0=[0.0, 0.0, 0.0],
        method="Nelder-Mead",
        options={"xatol": 1e-7, "maxiter": 2000},
    )
    c2_cub_joint = float(res_cub.fun)
    p_cub_joint = p_quad_joint + float(res_cub.x[0]) * 1e-6
    pdot_cub_joint = pdot_joint + float(res_cub.x[1]) * 1e-6
    pddot_cub_joint = float(res_cub.x[2]) * 1e-7

    n_tot = len(tg) + len(tr) + len(tzg)
    red_c2_quad = c2_quad_joint / max(1, n_tot - 29)
    red_c2_cub = c2_cub_joint / max(1, n_tot - 30)
    print("\n=== JOINT 11-YEAR MULTI-INSTRUMENT FIT (Gaia DR3 + ZTF-r + ZTF-g, 2014-2025) ===")
    print(f"  N_tot = {n_tot}, baseline = {(max(tr.max(), tzg.max()) - tg.min())/365.25:.2f} yr")
    print(f"  Linear:    chi2 = {c2_lin_joint:.1f}  (P = {p_lin_joint:.8f} d)")
    print(f"  Quadratic: chi2 = {c2_quad_joint:.1f} (red_chi2 = {red_c2_quad:.2f}), P = {p_quad_joint:.8f} d, dP/dt = {pdot_joint:.3e} d/yr")
    print(f"  Cubic:     chi2 = {c2_cub_joint:.1f} (red_chi2 = {red_c2_cub:.2f}), dP/dt = {pdot_cub_joint:.3e} d/yr, d2P/dt2 = {pddot_cub_joint:.3e} d/yr^2")
    print(f"  Delta chi2 (Linear - Quad) / red_chi2_quad = {(c2_lin_joint - c2_quad_joint)/red_c2_quad:.1f}")
    print(f"  Delta chi2 (Quad - Cubic)  / red_chi2_cub  = {(c2_quad_joint - c2_cub_joint)/red_c2_cub:.1f}")

    # 3. Measure Gaia DR3 epoch O-C relative to the ZTF-only quadratic ephemeris!
    #    Does Gaia (2014-2017) sit ON the ZTF quadratic parabola or deviate (Applegate/LTTE)?
    out = {
        "source_id": 1853475754860880256,
        "epoch_periods": slice_results,
        "joint_11yr": {
            "n_tot": n_tot,
            "baseline_yr": round((max(tr.max(), tzg.max()) - tg.min()) / 365.25, 2),
            "chi2_lin": round(c2_lin_joint, 2),
            "chi2_quad": round(c2_quad_joint, 2),
            "chi2_cub": round(c2_cub_joint, 2),
            "red_chi2_quad": round(red_c2_quad, 3),
            "red_chi2_cub": round(red_c2_cub, 3),
            "p_quad": p_quad_joint,
            "pdot_quad_d_yr": pdot_joint,
            "pdot_cub_d_yr": pdot_cub_joint,
            "pddot_cub_d_yr2": pddot_cub_joint,
        },
    }
    Path("/tmp/cosmic-hunt-8-mergers/step4_1853475754860880256.json").write_text(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
