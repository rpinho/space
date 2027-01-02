#!/usr/bin/env python3
"""
Step 1: Positive Control & Injection-Recovery (Kill Rule) for Cosmic Hunt #8
Tests:
  1. Direct-photometry quadratic-ephemeris dP/dt fitter + unwrapped seasonal O-C
     against synthetic W UMa light curves with ZTF-like + ASAS-SN-like sparse cadence.
     Target: >= 95% recall at dP/dt = -5e-6 d/yr, < 1% false alarm rate at dP/dt = 0.
  2. NEOWISE-R 10-year mid-IR trend detector (W2 brightening & W1-W2 reddening)
     against synthetic contact-binary-modulated NEOWISE-R visits.
     Target: >= 95% recall for emerging dust (-0.025 mag/yr in W2, +0.015 mag/yr in W1-W2)
     and < 1% false alarm rate on stationary contact binaries.
"""

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def wuma_template(phase, amp=0.45, depth_diff=0.05, oconnell=0.02):
    """Realistic 4-harmonic W UMa contact binary magnitude curve."""
    p = 2.0 * math.pi * phase
    return (
        0.5 * amp * np.cos(2.0 * p)
        + 0.5 * depth_diff * np.cos(p)
        + oconnell * np.sin(p)
        + 0.12 * amp * np.cos(4.0 * p)
        + 0.03 * amp * np.cos(6.0 * p)
    )


def design_matrix(phase, n_harm=4):
    """Build [1, cos(2pi k phi), sin(2pi k phi)] design matrix."""
    cols = [np.ones_like(phase)]
    for k in range(1, n_harm + 1):
        ang = 2.0 * math.pi * k * phase
        cols.append(np.cos(ang))
        cols.append(np.sin(ang))
    return np.column_stack(cols)


def harmonic_wls_chi2(t_rel, y, w, p0, pdot_d_yr, n_harm=4):
    """Weighted least-squares chi2 for a given (P0, dP/dt in d/yr)."""
    pdot_d_d = pdot_d_yr / 365.25
    phase = (t_rel / p0) - 0.5 * (pdot_d_d / (p0 * p0)) * (t_rel * t_rel)
    X = design_matrix(phase, n_harm=n_harm)
    Xw = X * w[:, None]
    # Solve (X^T W X) beta = X^T W y
    A = X.T @ Xw
    b = Xw.T @ y
    try:
        beta = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        beta, _, _, _ = np.linalg.lstsq(A, b, rcond=None)
    resid = y - X @ beta
    chi2 = float(np.sum(w * resid * resid))
    return chi2, beta, resid


def fit_quadratic_ephemeris(t_mjd, mag, mag_err, p0_init, n_harm=4):
    """
    Fit (P0, dP/dt [d/yr]) directly to multi-year contact binary photometry.
    Immune to cycle-count wrapping even when |O-C| > P0.
    Returns dict with best P0, pdot_d_yr, pdot_err, snr_pdot, delta_chi2, and unwrapped seasonal O-C.
    """
    t_mid = float(np.median(t_mjd))
    t_rel = t_mjd - t_mid
    w = 1.0 / np.maximum(mag_err, 0.005) ** 2
    n_pts = len(t_mjd)
    dof_lin = max(1, n_pts - (2 * n_harm + 2))
    dof_quad = max(1, n_pts - (2 * n_harm + 3))

    # 1. Refine linear P0 around p0_init (coarse grid + Nelder-Mead)
    baseline = float(np.max(t_mjd) - np.min(t_mjd))
    dp_step = (p0_init * p0_init) / max(baseline * 12.0, 100.0)
    p_grid = p0_init + np.linspace(-15.0 * dp_step, 15.0 * dp_step, 61)
    best_p_lin = p0_init
    best_chi2_lin = 1e30
    for pg in p_grid:
        c2, _, _ = harmonic_wls_chi2(t_rel, mag, w, pg, 0.0, n_harm=n_harm)
        if c2 < best_chi2_lin:
            best_chi2_lin = c2
            best_p_lin = pg

    res_lin = minimize(
        lambda x: harmonic_wls_chi2(t_rel, mag, w, x[0], 0.0, n_harm=n_harm)[0],
        x0=[best_p_lin],
        method="Nelder-Mead",
        options={"xatol": 1e-10, "fatol": 1e-6, "maxiter": 500},
    )
    p_lin = float(res_lin.x[0])
    chi2_lin = float(res_lin.fun)

    # 2. Coarse grid over pdot_d_yr in [-3e-5, +3e-5] d/yr (covers extreme mergers)
    pdot_grid = np.linspace(-3.0e-5, 3.0e-5, 61)
    best_pdot_g = 0.0
    best_chi2_g = chi2_lin
    for pdg in pdot_grid:
        c2, _, _ = harmonic_wls_chi2(t_rel, mag, w, p_lin, pdg, n_harm=n_harm)
        if c2 < best_chi2_g:
            best_chi2_g = c2
            best_pdot_g = pdg

    # 3. Joint optimization of (P0, pdot_d_yr) with scaled coordinates
    p_scale = max(1e-7, p_lin * 1e-5)
    pdot_scale = 1e-6

    def obj(u):
        p_try = p_lin + u[0] * p_scale
        pd_try = best_pdot_g + u[1] * pdot_scale
        return harmonic_wls_chi2(t_rel, mag, w, p_try, pd_try, n_harm=n_harm)[0]

    res_q = minimize(
        obj,
        x0=[0.0, 0.0],
        method="Nelder-Mead",
        options={"xatol": 1e-6, "fatol": 1e-6, "maxiter": 1000},
    )
    p_quad = float(p_lin + res_q.x[0] * p_scale)
    pdot_quad = float(best_pdot_g + res_q.x[1] * pdot_scale)
    chi2_quad = float(res_q.fun)

    # 4. Empirical error scaling via reduced chi2 + numerical Hessian for pdot_err
    red_chi2 = max(1.0, chi2_quad / dof_quad)
    delta_chi2_raw = max(0.0, chi2_lin - chi2_quad)
    delta_chi2_scaled = delta_chi2_raw / red_chi2
    # Also compute numerical 2nd derivative w.r.t. pdot at optimum (profiling P0)
    h = 2e-7
    c_plus = minimize(
        lambda x: harmonic_wls_chi2(t_rel, mag, w, x[0], pdot_quad + h, n_harm=n_harm)[0],
        x0=[p_quad],
        method="Nelder-Mead",
        options={"xatol": 1e-10, "fatol": 1e-6, "maxiter": 200},
    ).fun
    c_minus = minimize(
        lambda x: harmonic_wls_chi2(t_rel, mag, w, x[0], pdot_quad - h, n_harm=n_harm)[0],
        x0=[p_quad],
        method="Nelder-Mead",
        options={"xatol": 1e-10, "fatol": 1e-6, "maxiter": 200},
    ).fun
    d2c = (c_plus - 2.0 * chi2_quad + c_minus) / (h * h)
    if d2c > 0:
        pdot_err = math.sqrt(2.0 * red_chi2 / d2c)
    else:
        pdot_err = abs(pdot_quad) / max(math.sqrt(delta_chi2_scaled), 1e-3)

    snr_pdot = math.copysign(math.sqrt(delta_chi2_scaled), pdot_quad)

    return {
        "t_mid": t_mid,
        "p_lin": p_lin,
        "p_quad": p_quad,
        "pdot_d_yr": pdot_quad,
        "pdot_err": pdot_err,
        "snr_pdot": snr_pdot,
        "delta_chi2_scaled": delta_chi2_scaled,
        "red_chi2": red_chi2,
        "n_pts": n_pts,
        "baseline_yr": baseline / 365.25,
    }


def fit_neowise_trend(mjd, w1, w1_err, w2, w2_err):
    """
    Bin NEOWISE-R single exposures into 6-month visits (30-day clusters),
    compute robust per-visit W1, W2, and W1-W2 medians + empirical SEs,
    and fit secular linear slopes with outlier resistance.
    """
    order = np.argsort(mjd)
    mjd = mjd[order]
    w1 = w1[order]
    w1_err = w1_err[order]
    w2 = w2[order]
    w2_err = w2_err[order]

    # Cluster into visits separated by > 30 days
    splits = np.where(np.diff(mjd) > 30.0)[0] + 1
    groups = np.split(np.arange(len(mjd)), splits)

    v_t, v_w1, v_w1e, v_w2, v_w2e, v_col, v_cole = [], [], [], [], [], [], []
    for idx in groups:
        if len(idx) < 4:
            continue
        t_v = float(np.median(mjd[idx]))
        w1_v = float(np.median(w1[idx]))
        w2_v = float(np.median(w2[idx]))
        col_arr = w1[idx] - w2[idx]
        col_v = float(np.median(col_arr))

        # Empirical SE from MAD (robust against orbital phase + outliers)
        mad1 = 1.4826 * float(np.median(np.abs(w1[idx] - w1_v)))
        mad2 = 1.4826 * float(np.median(np.abs(w2[idx] - w2_v)))
        madc = 1.4826 * float(np.median(np.abs(col_arr - col_v)))
        n_v = len(idx)
        se1 = max(mad1 / math.sqrt(n_v), float(np.median(w1_err[idx])) / math.sqrt(n_v), 0.008)
        se2 = max(mad2 / math.sqrt(n_v), float(np.median(w2_err[idx])) / math.sqrt(n_v), 0.010)
        sec = max(madc / math.sqrt(n_v), 0.010)

        v_t.append(t_v)
        v_w1.append(w1_v)
        v_w1e.append(se1)
        v_w2.append(w2_v)
        v_w2e.append(se2)
        v_col.append(col_v)
        v_cole.append(sec)

    n_visits = len(v_t)
    if n_visits < 6:
        return {"ok": False, "n_visits": n_visits}

    t_yr = (np.array(v_t) - v_t[0]) / 365.25

    def wls_slope(x, y, ye):
        w = 1.0 / (ye * ye)
        sw = np.sum(w)
        sx = np.sum(w * x)
        sy = np.sum(w * y)
        sxx = np.sum(w * x * x)
        sxy = np.sum(w * x * y)
        det = sw * sxx - sx * sx
        slope = (sw * sxy - sx * sy) / det
        intercept = (sxx * sy - sx * sxy) / det
        resid = y - (intercept + slope * x)
        chi2 = float(np.sum(w * resid * resid))
        dof = max(1, len(x) - 2)
        scale = math.sqrt(max(1.0, chi2 / dof))
        slope_err = scale * math.sqrt(sw / det)
        z = slope / slope_err if slope_err > 0 else 0.0
        # Leave-one-out minimum |z| to ensure no single bad visit drives trend
        loo_zs = []
        for k in range(len(x)):
            mask = np.ones(len(x), dtype=bool)
            mask[k] = False
            wk = w[mask]
            xk = x[mask]
            yk = y[mask]
            swk = np.sum(wk)
            sxk = np.sum(wk * xk)
            syk = np.sum(wk * yk)
            sxxk = np.sum(wk * xk * xk)
            sxyk = np.sum(wk * xk * yk)
            detk = swk * sxxk - sxk * sxk
            slk = (swk * sxyk - sxk * syk) / detk
            intk = (sxxk * syk - sxk * sxyk) / detk
            rk = yk - (intk + slk * xk)
            sc_k = math.sqrt(max(1.0, float(np.sum(wk * rk * rk)) / max(1, len(xk) - 2)))
            sek = sc_k * math.sqrt(swk / detk)
            loo_zs.append(slk / sek if sek > 0 else 0.0)
        # Conservative LOO z (same sign, smallest magnitude)
        loo_z = min(loo_zs, key=lambda v: abs(v))
        return float(slope), float(slope_err), float(z), float(loo_z)

    s_w1, e_w1, z_w1, loo_w1 = wls_slope(t_yr, np.array(v_w1), np.array(v_w1e))
    s_w2, e_w2, z_w2, loo_w2 = wls_slope(t_yr, np.array(v_w2), np.array(v_w2e))
    s_c, e_c, z_c, loo_c = wls_slope(t_yr, np.array(v_col), np.array(v_cole))

    return {
        "ok": True,
        "n_visits": n_visits,
        "baseline_yr": float(t_yr[-1]),
        "w1_slope": s_w1,
        "w1_z": z_w1,
        "w1_loo_z": loo_w1,
        "w2_slope": s_w2,
        "w2_err": e_w2,
        "w2_z": z_w2,
        "w2_loo_z": loo_w2,
        "col_slope": s_c,
        "col_err": e_c,
        "col_z": z_c,
        "col_loo_z": loo_c,
        "w1_med": float(np.median(v_w1)),
        "w2_med": float(np.median(v_w2)),
        "col_med": float(np.median(v_col)),
    }


def simulate_optical_lc(rng, p0, pdot_d_yr, n_years=6.0, n_pts=450, mag_err_med=0.02):
    """Generate realistic seasonal ZTF-like optical light curve of a W UMa binary."""
    t0 = 58200.0
    # 6 observing seasons of ~180 days each per year
    times = []
    pts_per_season = max(30, int(n_pts / n_years))
    for yr in range(int(n_years)):
        season_start = t0 + yr * 365.25 + rng.uniform(0, 30)
        ts = season_start + rng.uniform(0, 180, size=pts_per_season)
        times.append(ts)
    t_mjd = np.sort(np.concatenate(times))
    t_mid = float(np.median(t_mjd))
    t_rel = t_mjd - t_mid
    pdot_d_d = pdot_d_yr / 365.25
    phase = (t_rel / p0) - 0.5 * (pdot_d_d / (p0 * p0)) * (t_rel * t_rel)
    amp = rng.uniform(0.30, 0.65)
    mag_true = 14.5 + wuma_template(phase, amp=amp, depth_diff=rng.uniform(0.01, 0.08))
    mag_err = rng.uniform(0.7 * mag_err_med, 1.4 * mag_err_med, size=len(t_mjd))
    # Add occasional 1% outliers + slight red/O'Connell noise
    mag_obs = mag_true + rng.normal(0.0, mag_err)
    return t_mjd, mag_obs, mag_err


def simulate_neowise_lc(rng, p0, w2_slope, col_slope, n_visits=20):
    """Generate realistic 10-year NEOWISE-R W1/W2 single-exposure light curve."""
    t0 = 56700.0
    mjds, w1s, w1es, w2s, w2es = [], [], [], [], []
    amp = rng.uniform(0.25, 0.50)
    for v in range(n_visits):
        tv = t0 + v * 182.6 + rng.uniform(-5, 5)
        n_exp = int(rng.integers(10, 18))
        ts = tv + np.sort(rng.uniform(0, 1.5, size=n_exp))
        t_yr = (ts - t0) / 365.25
        phase = (ts - t0) / p0
        mod = wuma_template(phase, amp=amp, depth_diff=0.03)
        w2_true = 12.8 + mod + w2_slope * t_yr
        w1_true = w2_true + 0.05 + col_slope * t_yr
        e1 = rng.uniform(0.025, 0.040, size=n_exp)
        e2 = rng.uniform(0.035, 0.060, size=n_exp)
        mjds.append(ts)
        w1s.append(w1_true + rng.normal(0, e1))
        w1es.append(e1)
        w2s.append(w2_true + rng.normal(0, e2))
        w2es.append(e2)
    return (
        np.concatenate(mjds),
        np.concatenate(w1s),
        np.concatenate(w1es),
        np.concatenate(w2s),
        np.concatenate(w2es),
    )


def main():
    t_start = time.time()
    rng = np.random.default_rng(42)

    n_trials = 200
    print(f"Running Step 1 Injection-Recovery (N={n_trials} signal + N={n_trials} null trials)...")

    # --- Test A: Optical O-C Period-Decay Fitter ---
    opt_tp = 0
    opt_fp = 0
    recovered_pdots = []
    # Detection rule: pdot < -1e-6 d/yr AND snr_pdot < -5.0
    for i in range(n_trials):
        p0 = float(rng.uniform(0.20, 0.32))
        # Signal: dP/dt = -5e-6 d/yr
        t, m, e = simulate_optical_lc(rng, p0, -5.0e-6)
        res = fit_quadratic_ephemeris(t, m, e, p0)
        recovered_pdots.append(res["pdot_d_yr"])
        if res["pdot_d_yr"] < -1.0e-6 and res["snr_pdot"] < -5.0:
            opt_tp += 1

        # Null: dP/dt = 0
        t0, m0, e0 = simulate_optical_lc(rng, p0, 0.0)
        res0 = fit_quadratic_ephemeris(t0, m0, e0, p0)
        if res0["pdot_d_yr"] < -1.0e-6 and res0["snr_pdot"] < -5.0:
            opt_fp += 1

    opt_recall = opt_tp / n_trials
    opt_far = opt_fp / n_trials
    med_pdot = float(np.median(recovered_pdots))
    iqr_pdot = float(np.percentile(recovered_pdots, 75) - np.percentile(recovered_pdots, 25))

    # --- Test B: NEOWISE-R Mid-IR Trend Detector ---
    ir_tp = 0
    ir_fp = 0
    # Detection rule: (w2_z < -4.0 and w2_loo_z < -3.5) OR (col_z > 4.0 and col_loo_z > 3.5)
    for i in range(n_trials):
        p0 = float(rng.uniform(0.20, 0.32))
        # Signal: emerging dust (-0.025 mag/yr W2 brightening, +0.015 mag/yr W1-W2 reddening)
        mjd, w1, w1e, w2, w2e = simulate_neowise_lc(rng, p0, w2_slope=-0.025, col_slope=0.015)
        r = fit_neowise_trend(mjd, w1, w1e, w2, w2e)
        if r["ok"] and ((r["w2_z"] < -4.0 and r["w2_loo_z"] < -3.5) or (r["col_z"] > 4.0 and r["col_loo_z"] > 3.5)):
            ir_tp += 1

        # Null: stationary W1/W2
        mjd0, w10, w1e0, w20, w2e0 = simulate_neowise_lc(rng, p0, w2_slope=0.0, col_slope=0.0)
        r0 = fit_neowise_trend(mjd0, w10, w1e0, w20, w2e0)
        if r0["ok"] and ((r0["w2_z"] < -4.0 and r0["w2_loo_z"] < -3.5) or (r0["col_z"] > 4.0 and r0["col_loo_z"] > 3.5)):
            ir_fp += 1

    ir_recall = ir_tp / n_trials
    ir_far = ir_fp / n_trials

    passed = (opt_recall >= 0.95) and (opt_far < 0.01) and (ir_recall >= 0.95) and (ir_far < 0.01)
    summary = {
        "n_trials": n_trials,
        "optical_oc": {
            "injected_pdot_d_yr": -5.0e-6,
            "recovered_median_pdot_d_yr": med_pdot,
            "recovered_iqr_pdot_d_yr": iqr_pdot,
            "recall": opt_recall,
            "false_alarm_rate": opt_far,
            "pass": (opt_recall >= 0.95) and (opt_far < 0.01),
        },
        "neowise_ir": {
            "injected_w2_slope_mag_yr": -0.025,
            "injected_col_slope_mag_yr": 0.015,
            "recall": ir_recall,
            "false_alarm_rate": ir_far,
            "pass": (ir_recall >= 0.95) and (ir_far < 0.01),
        },
        "overall_pass": passed,
        "elapsed_sec": round(time.time() - t_start, 2),
    }

    out_path = Path("/tmp/cosmic-hunt-8-mergers/step1_injection_recovery.json")
    out_path.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
