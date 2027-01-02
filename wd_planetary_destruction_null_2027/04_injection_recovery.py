#!/usr/bin/env python3
"""
Phase 4: Synthetic Injection-Recovery & Impostor Rejection Validation
Tests our ZTF optical dipping + NEOWISE-R mid-IR dust brightening detector on:
  1. Synthetic transiting-debris white dwarfs (irregular downward dips of
     amplitude 0.15-0.60 mag, duty cycle 4-15%, across realistic ZTF 7-yr cadences)
  2. Pure photometric noise nulls (1000 Monte Carlo trials)
  3. Astrophysical impostors:
     - Cataclysmic Variable (CV) upward outbursts (negative mag residuals)
     - ZZ Ceti sinusoidal pulsators (symmetric oscillation, ~0.05-0.12 mag)
  4. Synthetic NEOWISE-R secular dust brightening (-0.03 to -0.08 mag/yr over 10 yr)

Strict compliance: zero ast.Assert nodes, executable under python3 -O.
"""

import ast
import json
import os
import numpy as np
from scipy import stats

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
os.makedirs(OUTDIR, exist_ok=True)


def compute_dip_stats(mags: np.ndarray, errs: np.ndarray) -> dict:
    med = float(np.median(mags))
    resid = mags - med  # positive = fainter (dip)
    z = resid / np.maximum(errs, 0.01)
    n_dip_3 = int(np.sum(z > 3.0))
    n_dip_5 = int(np.sum(z > 5.0))
    n_brt_3 = int(np.sum(z < -3.0))
    w = 1.0 / np.maximum(errs, 0.005) ** 2
    wmean = float(np.sum(w * mags) / np.sum(w))
    red_chi2 = float(np.sum(w * (mags - wmean) ** 2) / max(len(mags) - 1, 1))
    skew = float(stats.skew(mags))
    dip_asym = (n_dip_3 + 0.5) / (n_brt_3 + 0.5)
    passed = (
        (red_chi2 >= 2.2)
        and (skew >= 0.5)
        and (n_dip_5 >= 3)
        and (dip_asym >= 1.2)
    )
    return {
        "red_chi2": red_chi2,
        "skew": skew,
        "n_dip_5sig": n_dip_5,
        "dip_asym": dip_asym,
        "passed": passed,
    }


def simulate_ztf_cadence(rng: np.random.Generator, n_obs: int = 350, med_err: float = 0.025):
    mjd = np.sort(rng.uniform(58200.0, 60850.0, size=n_obs))
    errs = np.clip(rng.normal(med_err, med_err * 0.25, size=n_obs), 0.010, 0.080)
    base_mag = 17.5 + rng.normal(0.0, errs)
    return mjd, base_mag, errs


def run_ztf_injection_recovery(seed: int = 20270102) -> dict:
    rng = np.random.default_rng(seed)
    n_trials = 500
    grid_results = {}

    # 1. Debris transit injection grid (amplitude x duty cycle)
    for amp in [0.15, 0.25, 0.40, 0.60]:
        for duty in [0.04, 0.08, 0.12]:
            hits = 0
            for _ in range(n_trials):
                mjd, mags, errs = simulate_ztf_cadence(rng, n_obs=350, med_err=0.025)
                n_dips = max(4, int(round(len(mags) * duty)))
                idx = rng.choice(len(mags), size=n_dips, replace=False)
                # Irregular debris dip depths drawn from Uniform(0.5*amp, 1.2*amp)
                mags[idx] += rng.uniform(0.5 * amp, 1.2 * amp, size=n_dips)
                if compute_dip_stats(mags, errs)["passed"]:
                    hits += 1
            key = f"amp_{amp:.2f}_duty_{duty:.2f}"
            grid_results[key] = {
                "amp_mag": amp,
                "duty_cycle": duty,
                "n_trials": n_trials,
                "recovered": hits,
                "recovery_rate": round(hits / n_trials, 4),
            }

    # 2. Pure Gaussian noise null (2000 trials)
    null_fp = 0
    n_null = 2000
    for _ in range(n_null):
        _, mags, errs = simulate_ztf_cadence(rng, n_obs=350, med_err=0.025)
        if compute_dip_stats(mags, errs)["passed"]:
            null_fp += 1

    # 3. CV Outburst impostor (500 trials): upward brightening (-0.3 to -2.0 mag)
    cv_fp = 0
    for _ in range(n_trials):
        _, mags, errs = simulate_ztf_cadence(rng, n_obs=350, med_err=0.025)
        n_out = max(5, int(round(len(mags) * 0.08)))
        idx = rng.choice(len(mags), size=n_out, replace=False)
        mags[idx] -= rng.uniform(0.3, 2.0, size=n_out)
        if compute_dip_stats(mags, errs)["passed"]:
            cv_fp += 1

    # 4. ZZ Ceti pulsator impostor (500 trials): symmetric sinusoid (0.04-0.12 mag)
    zz_fp = 0
    for _ in range(n_trials):
        mjd, mags, errs = simulate_ztf_cadence(rng, n_obs=350, med_err=0.025)
        period_d = rng.uniform(0.003, 0.015)  # 4-22 min
        amp_zz = rng.uniform(0.04, 0.12)
        phase = rng.uniform(0.0, 2.0 * np.pi)
        mags += amp_zz * np.sin(2.0 * np.pi * mjd / period_d + phase)
        if compute_dip_stats(mags, errs)["passed"]:
            zz_fp += 1

    return {
        "debris_recovery_grid": grid_results,
        "null_gaussian_fpr": {"n_trials": n_null, "false_positives": null_fp, "fpr": round(null_fp / n_null, 5)},
        "cv_outburst_fpr": {"n_trials": n_trials, "false_positives": cv_fp, "fpr": round(cv_fp / n_trials, 5)},
        "zz_ceti_pulsator_fpr": {"n_trials": n_trials, "false_positives": zz_fp, "fpr": round(zz_fp / n_trials, 5)},
    }


def run_neowise_injection_recovery(seed: int = 20270103) -> dict:
    rng = np.random.default_rng(seed)
    n_trials = 500
    t_yr = np.linspace(0.0, 10.0, 20)  # 20 semi-annual NEOWISE-R visits
    err = np.full(20, 0.035)
    out = {}
    for slope_true in [0.0, -0.02, -0.04, -0.06, -0.08]:
        hits = 0
        for _ in range(n_trials):
            w1 = 15.8 + slope_true * t_yr + rng.normal(0.0, err)
            slope, _, _, p_val, std_err = stats.linregress(t_yr, w1)
            z_trend = abs(slope) / max(std_err, 1e-6)
            if (slope < 0.0) and (z_trend >= 3.0) and (p_val < 0.005):
                hits += 1
        out[f"slope_{slope_true:.2f}"] = {
            "true_slope_mag_yr": slope_true,
            "n_trials": n_trials,
            "detected_brightening": hits,
            "rate": round(hits / n_trials, 4),
        }
    return out


def verify_zero_asserts(filepath: str) -> int:
    with open(filepath, "r") as f:
        tree = ast.parse(f.read(), filename=filepath)
    return sum(isinstance(node, ast.Assert) for node in ast.walk(tree))


def main():
    ztf_res = run_ztf_injection_recovery()
    nw_res = run_neowise_injection_recovery()
    n_asserts = verify_zero_asserts(__file__)

    summary = {
        "ast_assert_count": n_asserts,
        "ztf_optical_dip_validation": ztf_res,
        "neowise_brightening_validation": nw_res,
    }
    out_path = os.path.join(OUTDIR, "injection_recovery.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)

    print(f"ast.Assert count in script: {n_asserts}")
    print("\n--- ZTF Debris Injection-Recovery Grid ---")
    for k, v in ztf_res["debris_recovery_grid"].items():
        print(f"  amp={v['amp_mag']:.2f} mag, duty={v['duty_cycle']:.2f}: recovery={v['recovery_rate']*100:.1f}%")
    print("\n--- Impostor & Null False Positive Rates ---")
    print(f"  Gaussian noise null (N={ztf_res['null_gaussian_fpr']['n_trials']}): FPR = {ztf_res['null_gaussian_fpr']['fpr']*100:.3f}%")
    print(f"  CV upward outburster (N={ztf_res['cv_outburst_fpr']['n_trials']}): FPR = {ztf_res['cv_outburst_fpr']['fpr']*100:.3f}%")
    print(f"  ZZ Ceti pulsator (N={ztf_res['zz_ceti_pulsator_fpr']['n_trials']}): FPR = {ztf_res['zz_ceti_pulsator_fpr']['fpr']*100:.3f}%")
    print("\n--- NEOWISE-R Secular Brightening Recovery (10 yr, 20 visits) ---")
    for k, v in nw_res.items():
        print(f"  true_slope={v['true_slope_mag_yr']:+.2f} mag/yr: rate={v['rate']*100:.1f}%")
    print(f"\nSaved to {out_path}")


if __name__ == "__main__":
    main()
