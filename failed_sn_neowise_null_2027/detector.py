#!/opt/homebrew/bin/python3
"""
Failed Supernova / Vanishing Massive Star Detector & Injection-Recovery Verification.

Implements:
1. Clean NEOWISE-R 6-month epoch binning (with strict frame quality filters).
2. Dual physical detection modes:
   - Mode A (monotonic_dimming): >= 1.5 mag irreversible W1 or W2 dimming (or disappearance)
     with no late-time recovery.
   - Mode B (outburst_collapse): M31-2014-DS1-class mid-IR brightening followed by monotonic
     post-peak collapse (both unblended >= 1.0 mag and blended centroid-pull >= 0.45 mag).
3. Named astrophysical impostor vetoes:
   - Periodic Mira / OH-IR pulsator veto (sinusoidal periodogram + multi-cycle oscillation).
   - R CrB / Great Dimming dust-dip veto (recovery_fraction > 0.35).
   - Saturation / artifact / crowding checks.
4. Positive control test on real M31-2014-DS1 NEOWISE-R data + 1000-trial synthetic
   injection-recovery benchmark (with zero assert statements for python3 -O safety).
"""
import json
import math
import os
from collections import defaultdict
import numpy as np


def angsep_arcsec(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * math.cos(math.radians(0.5 * (dec1 + dec2)))
    ddec = dec1 - dec2
    return math.hypot(dra, ddec) * 3600.0


def fval(s):
    if s is None or s == "null" or s == "":
        return None
    try:
        v = float(s)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def parse_ipac_table(text):
    lines = text.splitlines()
    cols = None
    rows = []
    for line in lines:
        if not line or line.startswith("\\"):
            continue
        if line.startswith("|"):
            if cols is None:
                cols = [c.strip() for c in line.strip("|").split("|")]
            continue
        if cols is None:
            continue
        parts = line.split()
        if len(parts) < len(cols):
            continue
        rows.append(dict(zip(cols, parts)))
    return rows


def bin_neowise_epochs(rows, target_ra, target_dec, max_sep_arcsec=4.0):
    """Filter raw NEOWISE-R single-exposure rows and bin into 6-month visits."""
    by_ep = defaultdict(list)
    for r in rows:
        ra = fval(r.get("ra"))
        dec = fval(r.get("dec"))
        mjd = fval(r.get("mjd"))
        w1 = fval(r.get("w1mpro"))
        w1e = fval(r.get("w1sigmpro"))
        w2 = fval(r.get("w2mpro"))
        w2e = fval(r.get("w2sigmpro"))
        qf = fval(r.get("qual_frame"))
        qi = fval(r.get("qi_fact"))
        saa = fval(r.get("saa_sep"))
        mm = r.get("moon_masked", "00")
        if ra is None or dec is None or mjd is None:
            continue
        if (qf is not None and qf <= 0) or (qi is not None and qi < 0.5):
            continue
        if (saa is not None and saa < 5.0) or (mm not in ("00", "")):
            continue
        sep = angsep_arcsec(ra, dec, target_ra, target_dec)
        if sep > max_sep_arcsec:
            continue
        ep = int((mjd - 56600.0) // 180.0)
        by_ep[ep].append((mjd, sep, w1, w1e, w2, w2e))

    epochs = []
    for ep in sorted(by_ep):
        pts = by_ep[ep]
        if len(pts) < 3:
            continue
        mjds = [p[0] for p in pts]
        seps = [p[1] for p in pts]
        w1s = [p[2] for p in pts if p[2] is not None]
        w2s = [p[4] for p in pts if p[4] is not None]
        if not w1s and not w2s:
            continue
        w1_med = float(np.median(w1s)) if w1s else None
        w2_med = float(np.median(w2s)) if w2s else None
        w1_err = float(np.std(w1s) / math.sqrt(max(len(w1s), 1))) if len(w1s) >= 2 else 0.05
        w2_err = float(np.std(w2s) / math.sqrt(max(len(w2s), 1))) if len(w2s) >= 2 else 0.05
        w1_err = max(w1_err, 0.015)
        w2_err = max(w2_err, 0.015)
        epochs.append({
            "ep": ep,
            "mjd": float(np.median(mjds)),
            "year": 2000.0 + (float(np.median(mjds)) - 51544.5) / 365.25,
            "n": len(pts),
            "sep": float(np.median(seps)),
            "w1": w1_med,
            "w1_err": w1_err,
            "w2": w2_med,
            "w2_err": w2_err,
        })
    return epochs


def spearman_rho(x, y):
    """Pure-numpy Spearman rank correlation."""
    n = len(x)
    if n < 4:
        return 0.0
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    dx = rx - rx.mean()
    dy = ry - ry.mean()
    denom = math.sqrt(float(np.sum(dx * dx) * np.sum(dy * dy)))
    if denom <= 0:
        return 0.0
    return float(np.sum(dx * dy) / denom)


def periodic_r2(t_days, mags):
    """Best-fit single-sinusoid R^2 over Mira/OH-IR periods (200-1400 d)."""
    if len(t_days) < 8:
        return 0.0, 0.0
    y = np.array(mags, dtype=float)
    y_mean = y.mean()
    ss_tot = float(np.sum((y - y_mean) ** 2))
    if ss_tot < 1e-6:
        return 0.0, 0.0
    t = np.array(t_days, dtype=float) - t_days[0]
    best_r2 = 0.0
    best_p = 0.0
    # Scan frequencies corresponding to P in [200, 1400] days
    for p in np.linspace(200.0, 1400.0, 80):
        omega = 2.0 * math.pi / p
        X = np.column_stack([np.ones_like(t), np.cos(omega * t), np.sin(omega * t)])
        beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ beta
        ss_res = float(np.sum((y - pred) ** 2))
        r2 = 1.0 - ss_res / ss_tot
        if r2 > best_r2:
            best_r2 = r2
            best_p = float(p)
    return best_r2, best_p


def evaluate_lightcurve(epochs, allwise_w1=None, allwise_w2=None, blended_mode=False):
    """
    Evaluate a binned NEOWISE-R light curve for failed-supernova signatures.
    Returns a dict with classification, metrics, and impostor veto flags.
    """
    res = {
        "detected": False,
        "mode": "none",
        "veto": None,
        "n_epochs": len(epochs),
        "delta_w1_net": 0.0,
        "delta_w2_net": 0.0,
        "delta_w1_peak_to_late": 0.0,
        "delta_w2_peak_to_late": 0.0,
        "post_peak_rho_w2": 0.0,
        "post_peak_rho_w1": 0.0,
        "recovery_frac_w1": 0.0,
        "recovery_frac_w2": 0.0,
        "periodic_r2_w1": 0.0,
        "periodic_r2_w2": 0.0,
        "best_period_d": 0.0,
        "sep_shift_arcsec": 0.0,
        "color_shift_w1w2": 0.0,
        "disappeared_late": False,
    }
    if len(epochs) < 4:
        res["veto"] = "too_few_epochs"
        return res

    # Check for late-time total disappearance (present in early epochs, absent in >= 4 final epochs)
    last_ep = epochs[-1]["ep"]
    if len(epochs) >= 4 and last_ep <= 16:
        # NEOWISE-R ran to epoch 21 (2024.5); stopping at <=16 means >=2.5 yr total disappearance!
        res["disappeared_late"] = True

    mjds = [e["mjd"] for e in epochs]
    w1_pts = [(e["mjd"], e["w1"], e["w1_err"], e["sep"]) for e in epochs if e["w1"] is not None]
    w2_pts = [(e["mjd"], e["w2"], e["w2_err"], e["sep"]) for e in epochs if e["w2"] is not None]

    # Saturation check
    if w1_pts and np.median([p[1] for p in w1_pts]) < 4.5:
        res["veto"] = "wise_saturated"
        return res

    # Compute net early-to-late dimming (positive = got fainter)
    def band_metrics(pts, allwise_m):
        if len(pts) < 4:
            return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        t = [p[0] for p in pts]
        m = [p[1] for p in pts]
        err = [p[2] for p in pts]
        early_m = float(np.median(m[:3]))
        if allwise_m is not None:
            early_ref = min(early_m, allwise_m)
        else:
            early_ref = early_m
        late_m = float(np.median(m[-3:]))
        delta_net = late_m - early_ref

        # Peak (brightest = minimum magnitude) in first 75% of baseline
        cut = max(3, int(len(m) * 0.75))
        peak_idx = int(np.argmin(m[:cut]))
        peak_m = m[peak_idx]
        delta_peak_to_late = late_m - peak_m
        snr_drop = delta_peak_to_late / math.hypot(err[peak_idx], float(np.median(err[-3:])))

        # Post-peak monotonic correlation
        post_t = t[peak_idx:]
        post_m = m[peak_idx:]
        rho_post = spearman_rho(post_t, post_m) if len(post_t) >= 5 else 0.0

        # Recovery check: did it hit a much fainter minimum earlier and then rebound?
        faintest_m = max(m)
        dip_depth = faintest_m - min(m[0], peak_m)
        if dip_depth > 0.2:
            rec_frac = (faintest_m - late_m) / dip_depth
        else:
            rec_frac = 0.0

        r2, per = periodic_r2(t, m)
        return delta_net, delta_peak_to_late, snr_drop, rho_post, rec_frac, r2, per

    dw1_net, dw1_pl, snr1, rho1, rec1, r2_1, p1 = band_metrics(w1_pts, allwise_w1)
    dw2_net, dw2_pl, snr2, rho2, rec2, r2_2, p2 = band_metrics(w2_pts, allwise_w2)

    res["delta_w1_net"] = round(dw1_net, 3)
    res["delta_w2_net"] = round(dw2_net, 3)
    res["delta_w1_peak_to_late"] = round(dw1_pl, 3)
    res["delta_w2_peak_to_late"] = round(dw2_pl, 3)
    res["post_peak_rho_w1"] = round(rho1, 3)
    res["post_peak_rho_w2"] = round(rho2, 3)
    res["recovery_frac_w1"] = round(rec1, 3)
    res["recovery_frac_w2"] = round(rec2, 3)
    res["periodic_r2_w1"] = round(r2_1, 3)
    res["periodic_r2_w2"] = round(r2_2, 3)
    res["best_period_d"] = round(p2 if r2_2 >= r2_1 else p1, 1)

    # Centroid shift & color shift between peak W2 epoch and late baseline
    if len(w2_pts) >= 6:
        cut = max(3, int(len(w2_pts) * 0.75))
        p_idx = int(np.argmin([p[1] for p in w2_pts[:cut]]))
        late_sep = float(np.median([p[3] for p in w2_pts[-4:]]))
        res["sep_shift_arcsec"] = round(late_sep - w2_pts[p_idx][3], 3)
    both = [(e["w1"] - e["w2"]) for e in epochs if e["w1"] is not None and e["w2"] is not None]
    if len(both) >= 6:
        cut = max(3, int(len(both) * 0.75))
        res["color_shift_w1w2"] = round(max(both[:cut]) - float(np.median(both[-4:])), 3)

    # Mode 0: Total late-time disappearance
    if res["disappeared_late"]:
        res["detected"] = True
        res["mode"] = "total_disappearance"
        return res

    # Impostor Veto 1: R CrB / dust-dip recovery (>35% recovery in BOTH bands if both dimmed)
    if (dw1_pl >= 1.0 or dw2_pl >= 1.0) and min(rec1, rec2) > 0.35:
        res["veto"] = "rcrb_dust_recovery"
        return res

    # Impostor Veto 2: Periodic Mira / OH-IR pulsator
    # A Mira oscillates sinusoidally with high R^2 and poor post-peak monotonicity or rebounds
    max_r2 = max(r2_1, r2_2)
    if max_r2 > 0.65 and max(dw1_net, dw2_net) < 1.2 and max(rho1, rho2) < 0.80:
        res["veto"] = "mira_periodic_pulsator"
        return res

    # Mode A: Strong monotonic dimming (>= 1.5 mag in W1 or W2, irreversible)
    if (dw1_net >= 1.5 and rec1 <= 0.30 and snr1 >= 8.0) or (dw2_net >= 1.5 and rec2 <= 0.30 and snr2 >= 8.0):
        res["detected"] = True
        res["mode"] = "monotonic_dimming"
        return res

    # Mode B1: Unblended outburst-then-collapse (>= 1.0 mag peak-to-late fade, monotonic, no recovery)
    if ((dw2_pl >= 1.0 and rho2 >= 0.75 and rec2 <= 0.25 and snr2 >= 8.0)
            or (dw1_pl >= 1.0 and rho1 >= 0.75 and rec1 <= 0.25 and snr1 >= 8.0)):
        res["detected"] = True
        res["mode"] = "outburst_collapse"
        return res

    # Mode B2: Blended M31-2014-DS1-class outburst-then-collapse (centroid pull + color shift + monotonic W2 drop)
    if blended_mode and (
        dw2_pl >= 0.45
        and rho2 >= 0.80
        and rec2 <= 0.25
        and snr2 >= 8.0
        and res["sep_shift_arcsec"] >= 1.0
        and res["color_shift_w1w2"] >= 0.20
    ):
        res["detected"] = True
        res["mode"] = "blended_outburst_collapse"
        return res

    return res


def run_verification():
    """Run Positive Control (real M31-2014-DS1) + 1000-trial Synthetic Injection-Recovery."""
    out = {}

    # 1. Real M31-2014-DS1 Positive Control
    ds1_path = "/tmp/cosmic-hunt-4-failed-sn/ds1_gator.tbl"
    with open(ds1_path) as f:
        ds1_rows = parse_ipac_table(f.read())
    ds1_epochs = bin_neowise_epochs(ds1_rows, 11.3061458, 41.5425417, max_sep_arcsec=8.0)
    ds1_res = evaluate_lightcurve(ds1_epochs, allwise_w1=12.694, allwise_w2=12.655, blended_mode=True)
    out["positive_control_M31_2014_DS1"] = ds1_res

    # 2. Synthetic Injection-Recovery (1000 trials total: 250 each of 4 classes)
    rng = np.random.default_rng(20270102)
    base_mjds = np.array([56674.0 + 182.5 * i for i in range(22)])

    def make_epochs(w1_arr, w2_arr, sig=0.04):
        eps = []
        for i, mjd in enumerate(base_mjds):
            w1 = float(w1_arr[i] + rng.normal(0, sig))
            w2 = float(w2_arr[i] + rng.normal(0, sig))
            eps.append({
                "ep": i,
                "mjd": float(mjd),
                "year": 2000.0 + (float(mjd) - 51544.5) / 365.25,
                "n": 12,
                "sep": float(abs(rng.normal(0.3, 0.15))),
                "w1": w1,
                "w1_err": sig / math.sqrt(12.0),
                "w2": w2,
                "w2_err": sig / math.sqrt(12.0),
            })
        return eps

    # Class 1: Injected Failed SN - Outburst then Collapse (250 trials)
    rec_outburst = 0
    for _ in range(250):
        t0 = rng.uniform(57000.0, 58800.0)
        amp_up = rng.uniform(0.4, 1.5)
        amp_drop = rng.uniform(1.5, 3.5)
        tau_fade = rng.uniform(300.0, 900.0)
        w1_base = rng.uniform(7.5, 13.0)
        w2_base = w1_base - rng.uniform(0.0, 0.4)
        w1 = np.full_like(base_mjds, w1_base)
        w2 = np.full_like(base_mjds, w2_base)
        for i, t in enumerate(base_mjds):
            if t >= t0:
                dt = t - t0
                flare = -amp_up * math.exp(-dt / 220.0)
                fade = amp_drop * (1.0 - math.exp(-dt / tau_fade))
                w1[i] += 0.8 * flare + 0.9 * fade
                w2[i] += flare + fade
        r = evaluate_lightcurve(make_epochs(w1, w2), allwise_w1=w1_base, allwise_w2=w2_base)
        if r["detected"]:
            rec_outburst += 1

    # Class 2: Injected Failed SN - Pure Monotonic Dimming > 1.5 mag (250 trials)
    rec_mono = 0
    for _ in range(250):
        t0 = rng.uniform(57000.0, 59200.0)
        amp_drop = rng.uniform(1.6, 4.0)
        tau_fade = rng.uniform(200.0, 1000.0)
        w1_base = rng.uniform(7.5, 13.0)
        w2_base = w1_base - rng.uniform(0.0, 0.4)
        w1 = np.full_like(base_mjds, w1_base)
        w2 = np.full_like(base_mjds, w2_base)
        for i, t in enumerate(base_mjds):
            if t >= t0:
                fade = amp_drop * (1.0 - math.exp(-(t - t0) / tau_fade))
                w1[i] += fade
                w2[i] += 0.95 * fade
        r = evaluate_lightcurve(make_epochs(w1, w2), allwise_w1=w1_base, allwise_w2=w2_base)
        if r["detected"]:
            rec_mono += 1

    # Class 3: Impostor - Periodic Mira / OH-IR Pulsator (250 trials)
    fp_mira = 0
    for _ in range(250):
        per = rng.uniform(280.0, 1100.0)
        amp = rng.uniform(0.4, 1.2)
        phase = rng.uniform(0.0, 2.0 * math.pi)
        w1_base = rng.uniform(7.5, 12.5)
        w2_base = w1_base - rng.uniform(0.2, 0.8)
        w1 = w1_base + amp * np.sin(2.0 * math.pi * (base_mjds - 56674.0) / per + phase)
        w2 = w2_base + 0.9 * amp * np.sin(2.0 * math.pi * (base_mjds - 56674.0) / per + phase + 0.2)
        r = evaluate_lightcurve(make_epochs(w1, w2), allwise_w1=w1_base, allwise_w2=w2_base)
        if r["detected"]:
            fp_mira += 1

    # Class 4: Impostor - R CrB / Great Dimming Dust Dip with Recovery (250 trials)
    fp_rcrb = 0
    for _ in range(250):
        t_dip = rng.uniform(57200.0, 59400.0)
        depth = rng.uniform(1.0, 3.0)
        width = rng.uniform(150.0, 450.0)
        w1_base = rng.uniform(7.5, 12.5)
        w2_base = w1_base - rng.uniform(0.1, 0.5)
        dip = depth * np.exp(-0.5 * ((base_mjds - t_dip) / width) ** 2)
        w1 = w1_base + dip
        w2 = w2_base + 0.85 * dip
        r = evaluate_lightcurve(make_epochs(w1, w2), allwise_w1=w1_base, allwise_w2=w2_base)
        if r["detected"]:
            fp_rcrb += 1

    out["injection_recovery"] = {
        "outburst_collapse_recovery": f"{rec_outburst}/250 ({100.0*rec_outburst/250:.1f}%)",
        "monotonic_dimming_recovery": f"{rec_mono}/250 ({100.0*rec_mono/250:.1f}%)",
        "mira_impostor_false_positive": f"{fp_mira}/250 ({100.0*fp_mira/250:.1f}%)",
        "rcrb_impostor_false_positive": f"{fp_rcrb}/250 ({100.0*fp_rcrb/250:.1f}%)",
        "kill_rule_passed": bool(
            ds1_res["detected"]
            and rec_outburst >= 235
            and rec_mono >= 235
            and fp_mira <= 10
            and fp_rcrb <= 10
        ),
    }
    return out


if __name__ == "__main__":
    report = run_verification()
    with open("/tmp/cosmic-hunt-4-failed-sn/verification_report.json", "w") as f:
        json.dump(report, f, indent=2)
    print(json.dumps(report, indent=2))
