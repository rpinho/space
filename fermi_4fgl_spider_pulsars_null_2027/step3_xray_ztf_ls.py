#!/usr/bin/env python3
"""Step 3A: Pull ZTF DR24 light curves & run Lomb-Scargle + irradiation color test on all 23 X-ray + Gaia DR3 counterparts."""
import json
import math
import numpy as np
from concurrent.futures import ThreadPoolExecutor, as_completed
from fits_and_ls import (
    fetch_ztf_lightcurve,
    lomb_scargle_weighted,
    baluev_fap_approx,
    fit_sinusoid,
    irradiation_color_test,
)


def analyze_one(x):
    g = x["gaia"][0]
    gra = float(g["ra"])
    gdec = float(g["dec"])
    gmag = float(g["phot_g_mean_mag"]) if g.get("phot_g_mean_mag") else None
    bprp = float(g["bp_rp"]) if g.get("bp_rp") else None
    plx = float(g["parallax"]) if g.get("parallax") else None
    plx_err = float(g["parallax_error"]) if g.get("parallax_error") else None
    pm = float(g["pm"]) if g.get("pm") else None

    w1_w2 = None
    if x.get("wise"):
        w = x["wise"][0]
        if w.get("w1mpro") and w.get("w2mpro"):
            w1_w2 = round(float(w["w1mpro"]) - float(w["w2mpro"]), 3)

    lc = fetch_ztf_lightcurve(gra, gdec, radius_arcsec=2.0, timeout=30)
    ng, nr = len(lc["zg"]), len(lc["zr"])
    res = {
        "fgl_name": x["fgl_name"],
        "xray_cat": x["xray_cat"],
        "xray_name": x["xray_name"],
        "also_in": x.get("also_in", []),
        "sep_fgl_arcmin": x["sep_fgl_arcmin"],
        "gaia_id": g["source_id"],
        "gaia_sep_arcsec": g["sep_arcsec"],
        "ra": round(gra, 6),
        "dec": round(gdec, 6),
        "G": round(gmag, 3) if gmag is not None else None,
        "bp_rp": round(bprp, 3) if bprp is not None else None,
        "parallax": round(plx, 3) if plx is not None else None,
        "parallax_snr": round(plx / plx_err, 2) if (plx is not None and plx_err and plx_err > 0) else None,
        "pm": round(pm, 2) if pm is not None else None,
        "w1_w2": w1_w2,
        "n_zg": ng,
        "n_zr": nr,
        "bands": {},
        "color_test": None,
        "flag": "NO_ZTF",
    }

    best_f = None
    best_pmax = 0.0
    for band in ("zr", "zg"):
        arr = lc[band]
        if len(arr) < 20:
            continue
        # Search P = 1.0 h to 48 h -> f = 0.5 to 24.0 c/d (avoiding 1-day aliases checked later)
        freqs, power = lomb_scargle_weighted(arr[:, 0], arr[:, 1], arr[:, 2], f_min=0.5, f_max=24.0, oversample=4)
        if len(power) == 0:
            continue
        idx = int(np.argmax(power))
        f_best = float(freqs[idx])
        p_max = float(power[idx])
        fap = baluev_fap_approx(p_max, len(arr), 24.0, float(arr[:, 0].max() - arr[:, 0].min()))
        c0, amp, ph, chi2, _, _ = fit_sinusoid(arr[:, 0], arr[:, 1], arr[:, 2], f_best)
        rms = float(np.std(arr[:, 1]))
        res["bands"][band] = {
            "p_d": round(1.0 / f_best, 6),
            "p_hr": round(24.0 / f_best, 4),
            "f_cd": round(f_best, 5),
            "p_max": round(p_max, 4),
            "fap": float(f"{fap:.2e}"),
            "amp_ptp": round(amp, 3),
            "rms": round(rms, 3),
            "mean_mag": round(c0, 3),
            "chi2_red": round(chi2, 2),
        }
        if p_max > best_pmax:
            best_pmax = p_max
            best_f = f_best

    if best_f is not None:
        res["color_test"] = irradiation_color_test(lc["zg"], lc["zr"], best_f)
        # Check if strong periodic signal
        b_r = res["bands"].get("zr")
        b_g = res["bands"].get("zg")
        min_fap = min([b["fap"] for b in res["bands"].values()])
        max_amp = max([b["amp_ptp"] for b in res["bands"].values()])
        # Check if close to 1-day sidereal alias (f near integer 1, 2, 3...)
        is_alias = abs(best_f - round(best_f)) < 0.015
        if min_fap < 1e-6 and not is_alias:
            res["flag"] = "PERIODIC_CANDIDATE"
        elif min_fap < 1e-4 and not is_alias:
            res["flag"] = "WEAK_PERIODIC"
        elif max_amp > 0.3:
            res["flag"] = "APERIODIC_VAR"
        else:
            res["flag"] = "QUIET"
    return res


def main():
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step2_xmatch.json") as f:
        s2 = json.load(f)
    targets = s2["xray_with_gaia"]
    print(f"Analyzing ZTF DR24 light curves for {len(targets)} X-ray + Gaia DR3 counterparts...", flush=True)

    results = []
    with ThreadPoolExecutor(max_workers=5) as ex:
        futs = [ex.submit(analyze_one, x) for x in targets]
        for fut in as_completed(futs):
            try:
                r = fut.result()
                results.append(r)
            except Exception as e:
                print(f"  [ERR] {e}", flush=True)

    results.sort(key=lambda r: (
        0 if r["flag"] == "PERIODIC_CANDIDATE" else (1 if r["flag"] == "WEAK_PERIODIC" else 2),
        -max([b["p_max"] for b in r["bands"].values()] or [0.0])
    ))

    print("\n=== STEP 3A RESULTS: X-RAY + GAIA DR3 + ZTF DR24 LOMB-SCARGLE ===")
    for r in results:
        br = r["bands"].get("zr")
        bg = r["bands"].get("zg")
        btxt = ""
        if br:
            btxt += f"r:P={br['p_hr']:.3f}h(Pow={br['p_max']:.3f},FAP={br['fap']:.1e},A={br['amp_ptp']:.2f}) "
        if bg:
            btxt += f"g:P={bg['p_hr']:.3f}h(Pow={bg['p_max']:.3f},FAP={bg['fap']:.1e},A={bg['amp_ptp']:.2f})"
        ct = r["color_test"]
        ctxt = f"Bluer@Max={ct['bluer_at_max']}(dgr={ct['delta_gr_faint_minus_bright']})" if ct else "no-color"
        print(
            f"[{r['flag']:18s}] {r['fgl_name']} | {r['xray_cat']}:{r['xray_name']} | "
            f"G={r['G']} BP-RP={r['bp_rp']} W1-W2={r['w1_w2']} | {btxt} | {ctxt}"
        )

    with open("/tmp/cosmic-hunt-9-fermi-spiders/step3a_xray_ztf.json", "w") as f:
        json.dump(results, f, indent=2)
    print("\nSaved /tmp/cosmic-hunt-9-fermi-spiders/step3a_xray_ztf.json")


if __name__ == "__main__":
    main()
