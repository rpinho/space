#!/usr/bin/env python3
"""Step 1: Positive Controls (Kill Rule) + Fermi 4FGL-DR4 Unassociated Pulsar-Like Sample."""
import json
import math
import numpy as np
from fits_and_ls import (
    read_fits_bintable,
    fetch_ztf_lightcurve,
    lomb_scargle_weighted,
    baluev_fap_approx,
    fit_sinusoid,
    irradiation_color_test,
)

POSITIVE_CONTROLS = [
    {"name": "PSR J2215+5135", "ra": 333.8862, "dec": 51.5934, "p_true_d": 0.1725021, "type": "Redback"},
    {"name": "PSR J2339-0533", "ra": 354.9114, "dec": -5.5515, "p_true_d": 0.1930984, "type": "Redback"},
    {"name": "PSR J1048+2339", "ra": 162.1809, "dec": 23.6648, "p_true_d": 0.2505190, "type": "Redback"},
]


def run_positive_controls():
    print("=== STEP 1A: POSITIVE CONTROLS (KILL RULE) ===")
    results = []
    for pc in POSITIVE_CONTROLS:
        lc = fetch_ztf_lightcurve(pc["ra"], pc["dec"], radius_arcsec=2.5)
        ng, nr = len(lc["zg"]), len(lc["zr"])
        # Use zr (typically deepest/most epochs) and zg
        best = {}
        for band in ("zr", "zg"):
            arr = lc[band]
            if len(arr) < 20:
                best[band] = None
                continue
            freqs, power = lomb_scargle_weighted(arr[:, 0], arr[:, 1], arr[:, 2], f_min=0.5, f_max=20.0, oversample=4)
            idx = int(np.argmax(power))
            f_best = float(freqs[idx])
            p_best = 1.0 / f_best
            p_max = float(power[idx])
            fap = baluev_fap_approx(p_max, len(arr), 20.0, float(arr[:, 0].max() - arr[:, 0].min()))
            c0, amp, ph, chi2, _, _ = fit_sinusoid(arr[:, 0], arr[:, 1], arr[:, 2], f_best)
            best[band] = {
                "n": len(arr),
                "p_rec_d": round(p_best, 6),
                "p_max": round(p_max, 4),
                "fap": fap,
                "amp_ptp": round(amp, 3),
                "mean_mag": round(c0, 3),
            }
        # Evaluate color test at zr best freq (or true freq if harmonic)
        f_use = 1.0 / best["zr"]["p_rec_d"] if best.get("zr") else 1.0 / pc["p_true_d"]
        color = irradiation_color_test(lc["zg"], lc["zr"], f_use)
        # Check recovery within 0.2% of true period OR half-period (ellipsoidal 2f)
        p_rec = best["zr"]["p_rec_d"] if best.get("zr") else 0.0
        err1 = abs(p_rec - pc["p_true_d"]) / pc["p_true_d"]
        err2 = abs(2.0 * p_rec - pc["p_true_d"]) / pc["p_true_d"]
        recovered = min(err1, err2) < 0.002 and best["zr"]["fap"] < 1e-10
        row = {
            "name": pc["name"],
            "p_true_d": pc["p_true_d"],
            "recovered": recovered,
            "harmonic": "2f" if err2 < err1 else "1f",
            "best": best,
            "color_test": color,
        }
        results.append(row)
        print(
            f"  {pc['name']}: N_g={ng}, N_r={nr} | P_true={pc['p_true_d']:.6f} d | "
            f"P_rec(r)={p_rec:.6f} d ({row['harmonic']}) | Power={best['zr']['p_max']:.4f} | "
            f"Amp_r={best['zr']['amp_ptp']:.2f} mag | Bluer@Max={color['bluer_at_max'] if color else None} "
            f"(d(g-r)={color['delta_gr_faint_minus_bright'] if color else None}) | PASS={recovered}"
        )
    return results


def filter_4fgl_dr4():
    print("\n=== STEP 1B: FILTERING FERMI-LAT 4FGL-DR4 (gll_psc_v35.fit) ===")
    tbl = read_fits_bintable("/tmp/cosmic-hunt-9-fermi-spiders/gll_psc_v35.fit", hdu_index=1)
    print(f"Total 4FGL-DR4 sources: {len(tbl)}")
    cols = tbl.dtype.names
    # Verify exact column names
    needed = [
        "Source_Name", "RAJ2000", "DEJ2000", "GLON", "GLAT",
        "Conf_95_SemiMajor", "Conf_95_SemiMinor", "Conf_95_PosAng",
        "PLEC_SigCurv", "LP_SigCurv", "Variability_Index",
        "CLASS1", "CLASS2", "ASSOC1", "Signif_Avg", "Energy_Flux100",
    ]
    missing = [c for c in needed if c not in cols]
    if missing:
        print("Missing columns:", missing)
        print("Available:", [c for c in cols if any(k in c.lower() for k in ("curv", "class", "var", "conf", "assoc"))])

    candidates = []
    for row in tbl:
        c1 = row["CLASS1"].decode("ascii", errors="ignore").strip()
        c2 = row["CLASS2"].decode("ascii", errors="ignore").strip()
        a1 = row["ASSOC1"].decode("ascii", errors="ignore").strip()
        glat = float(row["GLAT"])
        dec = float(row["DEJ2000"])
        ra = float(row["RAJ2000"])
        r95 = float(row["Conf_95_SemiMajor"])
        r95_min = float(row["Conf_95_SemiMinor"])
        plec_curv = float(row["PLEC_SigCurv"])
        lp_curv = float(row["LP_SigCurv"])
        var_idx = float(row["Variability_Index"])
        sig = float(row["Signif_Avg"])
        eflux = float(row["Energy_Flux100"])

        if c1 == "" and c2 == "" and a1 == "":
            if abs(glat) > 10.0 and dec > -28.0:
                if math.isfinite(r95) and r95 < 0.08 and r95 > 0:
                    if math.isfinite(plec_curv) and plec_curv > 3.0:
                        if math.isfinite(var_idx) and var_idx < 25.0:
                            candidates.append({
                                "name": row["Source_Name"].decode("ascii").strip(),
                                "ra": round(ra, 5),
                                "dec": round(dec, 5),
                                "glon": round(float(row["GLON"]), 4),
                                "glat": round(glat, 4),
                                "r95_deg": round(r95, 5),
                                "r95_arcmin": round(r95 * 60.0, 2),
                                "r95_min_arcmin": round(r95_min * 60.0, 2),
                                "posang": round(float(row["Conf_95_PosAng"]), 1),
                                "plec_sigcurv": round(plec_curv, 2),
                                "lp_sigcurv": round(lp_curv, 2),
                                "var_idx": round(var_idx, 2),
                                "signif_avg": round(sig, 2),
                                "eflux100": float(f"{eflux:.3e}"),
                            })

    candidates.sort(key=lambda x: (-x["plec_sigcurv"], x["r95_arcmin"]))
    print(f"Qualifying unassociated high-lat curved non-var ZTF-sky 4FGL-DR4 sources: {len(candidates)}")
    for c in candidates[:15]:
        print(
            f"  {c['name']} | RA={c['ra']:.4f} Dec={c['dec']:+.4f} b={c['glat']:+.1f} | "
            f"r95={c['r95_arcmin']:.2f}' | PLEC_Curv={c['plec_sigcurv']:.2f} | Var={c['var_idx']:.1f} | Sig={c['signif_avg']:.1f}"
        )
    return candidates


if __name__ == "__main__":
    pc_res = run_positive_controls()
    cands = filter_4fgl_dr4()
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step1_results.json", "w") as f:
        json.dump({"positive_controls": pc_res, "fermi_candidates": cands}, f, indent=2)
    print("\nSaved /tmp/cosmic-hunt-9-fermi-spiders/step1_results.json")
