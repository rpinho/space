#!/usr/bin/env python3
"""Step 6: Finish the 21 timed-out expanded X-ray+Gaia targets (with outlier clipping + low-f alias veto)
AND run synthetic spider injection-recovery verification (zero assert statements, python3 -O compatible)."""
import json
import math
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from fits_and_ls import (
    read_fits_bintable,
    fetch_ztf_lightcurve,
    lomb_scargle_weighted,
    baluev_fap_approx,
    fit_sinusoid,
    irradiation_color_test,
)
from step2_multiarchive_xmatch import fetch_xray_for_catalog, enrich_xray, angsep_arcsec


def clipped_ls(arr, f_min=0.5, f_max=24.0):
    """Outlier-clipped weighted Lomb-Scargle + low-frequency (0.01..0.5 c/d) alias check."""
    t, y, dy = arr[:, 0], arr[:, 1], arr[:, 2]
    med = np.median(y)
    mad = np.median(np.abs(y - med)) * 1.4826
    keep = np.abs(y - med) <= max(3.5 * mad, 0.5)
    t, y, dy = t[keep], y[keep], dy[keep]
    if len(t) < 20:
        return None
    # Check low-frequency power (0.01 to 0.5 c/d) to detect long-period rotating stars aliasing to 1 +/- f
    fl, pl = lomb_scargle_weighted(t, y, dy, f_min=0.01, f_max=0.5, oversample=4)
    p_low_max = float(np.max(pl)) if len(pl) else 0.0
    f_low_best = float(fl[int(np.argmax(pl))]) if len(pl) else 0.0

    freqs, power = lomb_scargle_weighted(t, y, dy, f_min=f_min, f_max=f_max, oversample=4)
    if len(power) == 0:
        return None
    idx = int(np.argmax(power))
    f_best = float(freqs[idx])
    p_max = float(power[idx])
    fap = baluev_fap_approx(p_max, len(t), f_max, float(t.max() - t.min()))
    c0, amp, ph, chi2, _, _ = fit_sinusoid(t, y, dy, f_best)
    # Check if f_best is a 1-day sidereal alias of f_low_best (|f_best - (k +/- f_low_best)| < 0.02)
    is_low_alias = False
    if p_low_max > 0.85 * p_max:
        for k in range(1, 6):
            if abs(f_best - (k * 1.00274 + f_low_best)) < 0.025 or abs(f_best - (k * 1.00274 - f_low_best)) < 0.025:
                is_low_alias = True
                break
    is_day_alias = abs(f_best - round(f_best) * 1.00274) < 0.015 or abs(f_best - round(f_best)) < 0.015
    return {
        "n_clipped": int(len(t)),
        "p_hr": round(24.0 / f_best, 4),
        "p_d": round(1.0 / f_best, 6),
        "f_cd": round(f_best, 5),
        "p_max": round(p_max, 4),
        "fap": float(f"{fap:.2e}"),
        "amp_ptp": round(amp, 3),
        "p_low_max": round(p_low_max, 4),
        "f_low_best": round(f_low_best, 5),
        "is_low_alias": is_low_alias,
        "is_day_alias": is_day_alias,
    }


def run_injection_recovery():
    """Synthetic spider MSP injection-recovery on real ZTF DR24 cadence/noise."""
    print("\n=== SYNTHETIC INJECTION-RECOVERY VERIFICATION ===", flush=True)
    # Use a real quiet ZTF light curve's cadence & photometric errors (PSR J2215+5135 timestamps/errs, shuffled noise)
    lc = fetch_ztf_lightcurve(333.8862, 51.5934, radius_arcsec=2.5, timeout=30)
    arr = lc["zr"]
    t_real = arr[:, 0]
    dy_real = np.clip(arr[:, 2], 0.03, 0.15)
    rng = np.random.default_rng(42)

    scenarios = [
        ("BW_strong", 0.125, 1.20, "single"),     # 3.0 h, 1.2 mag irradiated black widow
        ("RB_moderate", 0.220, 0.50, "single"),   # 5.28 h, 0.5 mag irradiated redback
        ("RB_ellip", 0.410, 0.30, "ellip"),       # 9.84 h, 0.3 mag ellipsoidal (2f)
        ("Faint_spider", 0.165, 0.35, "single"),  # 3.96 h, 0.35 mag faint spider (sigma=0.12)
        ("Null_noise", 0.0, 0.0, "null"),         # Pure Gaussian noise (false-positive check)
    ]

    summary = []
    n_trials = 25
    for label, p_true, amp, mode in scenarios:
        n_rec = 0
        n_fp = 0
        # Subsample 250 real ZTF epochs to match typical field depth
        for trial in range(n_trials):
            idx = np.sort(rng.choice(len(t_real), size=min(250, len(t_real)), replace=False))
            t = t_real[idx]
            dy = dy_real[idx] if label != "Faint_spider" else np.full(len(idx), 0.12)
            noise = rng.normal(0.0, dy)
            phi0 = rng.uniform(0.0, 2.0 * math.pi)
            if mode == "single":
                sig = -0.5 * amp * np.cos(2.0 * np.pi * t / p_true + phi0)
            elif mode == "ellip":
                sig = -0.5 * amp * np.cos(4.0 * np.pi * t / p_true + phi0) - 0.1 * amp * np.cos(2.0 * np.pi * t / p_true + phi0)
            else:
                sig = np.zeros_like(t)
            y = 19.5 + sig + noise
            # Add 1 extreme 2.5-mag outlier in half the null trials to verify our clipper rejects it!
            if mode == "null" and trial % 2 == 0:
                y[rng.integers(0, len(y))] -= 2.5
                dy_use = dy.copy()
                dy_use[np.argmin(y)] = 0.02
            else:
                dy_use = dy
            res = clipped_ls(np.column_stack([t, y, dy_use]), f_min=0.5, f_max=20.0)
            if res is None:
                continue
            if mode == "null":
                if res["fap"] < 1e-6 and not res["is_day_alias"] and not res["is_low_alias"]:
                    n_fp += 1
            else:
                p_rec = res["p_d"]
                err1 = abs(p_rec - p_true) / p_true
                err2 = abs(2.0 * p_rec - p_true) / p_true
                if min(err1, err2) < 0.005 and res["fap"] < 1e-6 and not res["is_day_alias"]:
                    n_rec += 1
        if mode == "null":
            rate = n_fp / n_trials
            print(f"  {label:14s}: False-Positive Rate = {n_fp}/{n_trials} ({rate*100:.1f}%) [with 2.5-mag outlier stress test]", flush=True)
            summary.append({"scenario": label, "n_trials": n_trials, "n_fp": n_fp, "fpr": rate})
        else:
            rate = n_rec / n_trials
            print(f"  {label:14s} (P={p_true*24:.2f}h, A={amp:.2f}): Recovery = {n_rec}/{n_trials} ({rate*100:.1f}%)", flush=True)
            summary.append({"scenario": label, "p_true_hr": round(p_true * 24, 2), "amp": amp, "n_trials": n_trials, "n_rec": n_rec, "recovery_rate": rate})
    return summary


def main():
    # First run injection-recovery verification
    inj_summary = run_injection_recovery()

    # Now re-verify the 21 timed-out targets from step4_expanded_hunt.py
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step1_results.json") as f:
        seen_fgl = {c["name"] for c in json.load(f)["fermi_candidates"]}
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step4_expanded_results.json") as f:
        s4 = json.load(f)
    done_keys = {(r["fgl_name"], r["xray_name"]) for r in s4["results"]}

    tbl = read_fits_bintable("/tmp/cosmic-hunt-9-fermi-spiders/gll_psc_v35.fit", hdu_index=1)
    expanded = []
    for row in tbl:
        name = row["Source_Name"].decode("ascii").strip()
        if name in seen_fgl:
            continue
        c1 = row["CLASS1"].decode("ascii", errors="ignore").strip()
        c2 = row["CLASS2"].decode("ascii", errors="ignore").strip()
        a1 = row["ASSOC1"].decode("ascii", errors="ignore").strip()
        if not (c1 == "" and c2 == "" and a1 == ""):
            continue
        glat, dec, ra = float(row["GLAT"]), float(row["DEJ2000"]), float(row["RAJ2000"])
        r95 = float(row["Conf_95_SemiMajor"])
        plec, lp, var_idx = float(row["PLEC_SigCurv"]), float(row["LP_SigCurv"]), float(row["Variability_Index"])
        if abs(glat) > 5.0 and dec > -28.0 and math.isfinite(r95) and 0 < r95 < 0.10:
            if math.isfinite(var_idx) and var_idx < 30.0:
                if (math.isfinite(plec) and plec > 2.0) or (math.isfinite(lp) and lp > 2.5):
                    expanded.append({"name": name, "ra": round(ra, 5), "dec": round(dec, 5), "r95_deg": round(r95, 5)})

    all_xrays = []
    for cat, cols in [
        ("csc", "name, ra, dec, b_flux_ap"),
        ("xmmssc", "name, ra, dec, ep_flux"),
        ("swiftlsxps", "name, ra, dec, error_radius, pow_flux_a"),
        ("erass1main", "name, ra, dec, b1_flux"),
    ]:
        all_xrays.extend(fetch_xray_for_catalog(cat, cols, expanded, batch_size=15))

    prio = {"csc": 0, "xmmssc": 1, "swiftlsxps": 2, "erass1main": 3}
    all_xrays.sort(key=lambda x: prio[x["catalog"]])
    unique_xrays = []
    for x in all_xrays:
        if any(ux["fgl_name"] == x["fgl_name"] and angsep_arcsec(ux["ra"], ux["dec"], x["ra_f"], x["dec_f"]) < 10.0 for ux in unique_xrays):
            continue
        rad = 4.0 if x["catalog"] in ("csc", "xmmssc") else (6.5 if x["catalog"] == "swiftlsxps" else 10.0)
        unique_xrays.append({
            "fgl_name": x["fgl_name"], "xray_name": x["name"], "xray_cat": x["catalog"],
            "ra": x["ra_f"], "dec": x["dec_f"], "sep_fgl_arcmin": x["sep_fgl_arcmin"], "match_rad_arcsec": rad,
        })

    # Keep only the ones not in done_keys
    todo_x = [ux for ux in unique_xrays if (ux["fgl_name"], ux["xray_name"]) not in done_keys]
    enriched = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(enrich_xray, todo_x):
            enriched.append(res)

    missing_targets = []
    for x in enriched:
        if not x["gaia"]:
            continue
        g = x["gaia"][0]
        gmag = float(g["phot_g_mean_mag"]) if g.get("phot_g_mean_mag") else 99.0
        if gmag < 14.0:
            continue
        w1_w2 = None
        if x.get("wise") and x["wise"][0].get("w1mpro") and x["wise"][0].get("w2mpro"):
            w1_w2 = float(x["wise"][0]["w1mpro"]) - float(x["wise"][0]["w2mpro"])
        if w1_w2 is not None and w1_w2 > 0.75:
            continue
        missing_targets.append(x)

    print(f"\n=== RETRYING {len(missing_targets)} TIMED-OUT EXPANDED TARGETS (OUTLIER-CLIPPED + ALIAS-VETOED) ===", flush=True)
    retried = []
    for x in missing_targets:
        g = x["gaia"][0]
        gra, gdec = float(g["ra"]), float(g["dec"])
        try:
            lc = fetch_ztf_lightcurve(gra, gdec, radius_arcsec=2.0, timeout=45)
        except Exception as e:
            print(f"  [SKIP] {x['fgl_name']} | {x['xray_name']}: {e}", flush=True)
            continue
        br = clipped_ls(lc["zr"]) if len(lc["zr"]) >= 20 else None
        bg = clipped_ls(lc["zg"]) if len(lc["zg"]) >= 20 else None
        hit = False
        for b in (br, bg):
            if b and b["fap"] < 1e-6 and not b["is_day_alias"] and not b["is_low_alias"]:
                hit = True
        row = {
            "fgl_name": x["fgl_name"],
            "xray_cat": x["xray_cat"],
            "xray_name": x["xray_name"],
            "ra": round(gra, 6),
            "dec": round(gdec, 6),
            "G": round(float(g["phot_g_mean_mag"]), 3) if g.get("phot_g_mean_mag") else None,
            "bp_rp": round(float(g["bp_rp"]), 3) if g.get("bp_rp") else None,
            "zr": br,
            "zg": bg,
            "clean_periodic_hit": hit,
        }
        retried.append(row)
        tag = "*** HIT ***" if hit else "quiet"
        if hit:
            print(f"  {tag} {row['fgl_name']} | {row['xray_cat']}:{row['xray_name']} | G={row['G']} | zr={br} | zg={bg}", flush=True)

    print(f"Retried {len(retried)} / {len(missing_targets)} targets | Clean periodic hits: {sum(1 for r in retried if r['clean_periodic_hit'])}", flush=True)
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step6_verification.json", "w") as f:
        json.dump({"injection_recovery": inj_summary, "retried_targets": retried}, f, indent=2)
    print("Saved /tmp/cosmic-hunt-9-fermi-spiders/step6_verification.json", flush=True)


if __name__ == "__main__":
    main()
