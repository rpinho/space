#!/usr/bin/env python3
"""Synthetic injection-recovery and 10,000-trial Gaussian-null Monte Carlo verification.

Pure Python stdlib, zero assertions (`ast.Assert == 0`), runs cleanly under `python3 -O`.
Note:
- ZTF null includes Gaussian noise + 1% single-night seeing/cosmic-ray outliers.
- WISE null is independent Gaussian white noise in W1 only (no W2, no red noise, no outliers).
"""
import json
import math
import os
import random
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import tde_scanner as sc

OUT_DIR = os.environ.get("TDE_OUT_DIR", HERE)


def make_synthetic_ztf_cadence(rng, n_nights=260, mjd_start=58200.0, mjd_end=60850.0, base_mag=18.2, noise=0.055):
    """Generate a realistic ZTF nightly cadence with seasonal gaps and Gaussian + 1% outlier noise."""
    pts = []
    for _ in range(n_nights):
        mjd = rng.uniform(mjd_start, mjd_end)
        phase = (mjd - mjd_start) % 365.25
        if phase > 250.0:
            mjd -= 125.0
        err = rng.uniform(0.03, 0.08)
        mag = base_mag + rng.gauss(0.0, math.sqrt(noise * noise + err * err))
        if rng.random() < 0.01:
            mag -= rng.uniform(0.4, 1.2)
        pts.append({
            "mjd": mjd, "mag": mag, "err": err,
            "band": "zg", "oid": "syn_zg_1",
            "ra": 150.0 + rng.gauss(0, 0.00003), "dec": 30.0 + rng.gauss(0, 0.00003),
        })
    return pts


def inject_tde_flare(pts, t_peak, amp_mag, tau_rise=15.0, tau_decay=45.0):
    out = []
    for p in pts:
        dt = p["mjd"] - t_peak
        if dt < 0:
            delta = amp_mag * math.exp(-0.5 * (dt / tau_rise) ** 2)
        else:
            delta = amp_mag * ((1.0 + dt / tau_decay) ** (-5.0 / 3.0))
        q = dict(p)
        q["mag"] = p["mag"] - delta
        out.append(q)
    return out


def make_synthetic_wise_visits(rng, n_visits=22, base_w1=15.0, noise=0.04):
    """Generate 22 semi-annual AllWISE+NEOWISE-R visits spanning 2010-2024 (W1 Gaussian white noise)."""
    visits = []
    mjds = [55300.0, 55480.0] + [56750.0 + 182.6 * k for k in range(n_visits - 2)]
    for mjd in mjds:
        err = rng.uniform(0.018, 0.035)
        w1 = base_w1 + rng.gauss(0.0, math.sqrt(noise * noise + err * err))
        visits.append({"mjd": mjd, "w1": w1, "w1e": err, "w2": None, "w2e": None, "n_w1": 12, "n_w2": 0})
    return visits


def inject_wise_echo(visits, t_peak, amp_mag, width_days=220.0):
    out = []
    for v in visits:
        dt = v["mjd"] - t_peak
        if dt >= -60.0:
            delta = amp_mag * math.exp(-max(0.0, dt) / width_days) * (1.0 if dt >= 0 else 0.5)
        else:
            delta = 0.0
        q = dict(v)
        q["w1"] = v["w1"] - delta
        out.append(q)
    return out


def run_verification():
    rng = random.Random(20270102)

    inj_results = {}
    for amp in (0.4, 0.6, 0.9, 1.5):
        n_trials = 200
        recovered_both = 0
        for _ in range(n_trials):
            pts = make_synthetic_ztf_cadence(rng)
            t1 = rng.uniform(58450.0, 59100.0)
            t2 = t1 + rng.uniform(700.0, 1400.0)
            pts = inject_tde_flare(pts, t1, amp)
            pts = inject_tde_flare(pts, t2, amp)
            eps, _ = sc.detect_optical_episodes(
                pts, "zg", min_nights=3, min_span_days=5.0, min_peak_z=5.0, min_dmag=0.25
            )
            ok = False
            for i in range(len(eps)):
                for j in range(i + 1, len(eps)):
                    if (eps[j]["mjd_peak"] - eps[i]["mjd_peak"]) >= 547.5:
                        ok = True
                        break
            if ok:
                recovered_both += 1
        inj_results[f"ZTF_amp_{amp:.1f}mag"] = {
            "trials": n_trials,
            "recovered": recovered_both,
            "rate": round(recovered_both / n_trials, 4),
        }

    for amp in (0.35, 0.55, 0.9):
        n_trials = 200
        recovered_both = 0
        for _ in range(n_trials):
            vis = make_synthetic_wise_visits(rng)
            t1 = 57300.0
            t2 = 59400.0
            vis = inject_wise_echo(vis, t1, amp)
            vis = inject_wise_echo(vis, t2, amp)
            eps, _ = sc.detect_wise_episodes(vis, band="w1")
            ok = any(
                (eps[j]["mjd_peak"] - eps[i]["mjd_peak"]) >= 547.5
                for i in range(len(eps)) for j in range(i + 1, len(eps))
            )
            if ok:
                recovered_both += 1
        inj_results[f"WISE_amp_{amp:.2f}mag"] = {
            "trials": n_trials,
            "recovered": recovered_both,
            "rate": round(recovered_both / n_trials, 4),
        }

    n_mc = 10000
    fa_ztf_single = 0
    fa_ztf_repeat = 0
    for _ in range(n_mc):
        pts = make_synthetic_ztf_cadence(rng, n_nights=200)
        eps, _ = sc.detect_optical_episodes(
            pts, "zg", min_nights=3, min_span_days=5.0, min_peak_z=5.0, min_dmag=0.25
        )
        if len(eps) >= 1:
            fa_ztf_single += 1
        if len(eps) >= 2 and any(
            (eps[j]["mjd_peak"] - eps[i]["mjd_peak"]) >= 547.5
            for i in range(len(eps)) for j in range(i + 1, len(eps))
        ):
            fa_ztf_repeat += 1

    fa_wise_single = 0
    fa_wise_repeat = 0
    for _ in range(n_mc):
        vis = make_synthetic_wise_visits(rng)
        eps, _ = sc.detect_wise_episodes(vis, band="w1")
        if len(eps) >= 1:
            fa_wise_single += 1
        if len(eps) >= 2 and any(
            (eps[j]["mjd_peak"] - eps[i]["mjd_peak"]) >= 547.5
            for i in range(len(eps)) for j in range(i + 1, len(eps))
        ):
            fa_wise_repeat += 1

    summary = {
        "injection_recovery": inj_results,
        "mc_false_alarm": {
            "n_trials": n_mc,
            "ztf_null_model": "Gaussian noise + 1% single-night outliers (zg)",
            "wise_null_model": "Independent Gaussian white noise (W1 only; no W2, red noise, or outliers)",
            "ztf_single_flare_fa": fa_ztf_single,
            "ztf_single_flare_far": fa_ztf_single / n_mc,
            "ztf_repeat_flare_fa": fa_ztf_repeat,
            "ztf_repeat_flare_far": fa_ztf_repeat / n_mc,
            "wise_single_flare_fa": fa_wise_single,
            "wise_single_flare_far": fa_wise_single / n_mc,
            "wise_repeat_flare_fa": fa_wise_repeat,
            "wise_repeat_flare_far": fa_wise_repeat / n_mc,
        },
    }
    out_path = os.path.join(OUT_DIR, "verification_mc_inj.json")
    with open(out_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    run_verification()
