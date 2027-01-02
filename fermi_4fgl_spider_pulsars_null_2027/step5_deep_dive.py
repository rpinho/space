#!/usr/bin/env python3
"""Deep-dive vetting of top candidate 4FGL J0653.8-1330 (1eRASS J065349.1-132933) and secondary hits."""
import json
import math
import urllib.parse
import urllib.request
import numpy as np
from fits_and_ls import (
    read_fits_bintable,
    fetch_ztf_lightcurve,
    lomb_scargle_weighted,
    baluev_fap_approx,
    fit_sinusoid,
    irradiation_color_test,
)


def inspect_candidate(fgl_name, ra, dec, label):
    print(f"\n============================================================")
    print(f"DEEP DIVE: {fgl_name} | {label} | RA={ra:.6f}, Dec={dec:+.6f}")
    print(f"============================================================")

    # 1. Exact 4FGL-DR4 properties + exact ellipse containment
    tbl = read_fits_bintable("/tmp/cosmic-hunt-9-fermi-spiders/gll_psc_v35.fit", hdu_index=1)
    fgl_row = None
    for row in tbl:
        if row["Source_Name"].decode("ascii").strip() == fgl_name:
            fgl_row = row
            break
    if fgl_row is not None:
        fra, fdec = float(fgl_row["RAJ2000"]), float(fgl_row["DEJ2000"])
        a95 = float(fgl_row["Conf_95_SemiMajor"])
        b95 = float(fgl_row["Conf_95_SemiMinor"])
        pa = math.radians(float(fgl_row["Conf_95_PosAng"]))
        # Tangent-plane offset in deg (East = +dRA*cos(dec), North = +dDec)
        dx = (ra - fra) * math.cos(math.radians(fdec))
        dy = dec - fdec
        # Position angle measured East of North
        u = dy * math.cos(pa) + dx * math.sin(pa)
        v = -dy * math.sin(pa) + dx * math.cos(pa)
        ell_r = math.sqrt((u / a95) ** 2 + (v / b95) ** 2)
        sep_arcmin = math.hypot(dx, dy) * 60.0
        print(
            f"  4FGL-DR4: RA={fra:.5f} Dec={fdec:+.5f} | GLAT={float(fgl_row['GLAT']):+.2f} | "
            f"95% ellipse={a95*60:.2f}' x {b95*60:.2f}' (PA={float(fgl_row['Conf_95_PosAng']):.1f} deg)"
        )
        print(
            f"  Offset: {sep_arcmin:.2f}' | Normalized ellipse radius r/r95 = {ell_r:.3f} "
            f"({'INSIDE 95% ELLIPSE' if ell_r <= 1.0 else 'OUTSIDE 95% ELLIPSE'})"
        )
        print(
            f"  Gamma: Sig={float(fgl_row['Signif_Avg']):.2f} | PLEC_SigCurv={float(fgl_row['PLEC_SigCurv']):.2f} | "
            f"LP_SigCurv={float(fgl_row['LP_SigCurv']):.2f} | VarIdx={float(fgl_row['Variability_Index']):.2f} | "
            f"EFlux100={float(fgl_row['Energy_Flux100']):.3e} erg/cm2/s"
        )

    # 2. Fetch ZTF light curve (both 2.0" and check nearby 5" for blending)
    lc = fetch_ztf_lightcurve(ra, dec, radius_arcsec=2.0, timeout=45)
    for band in ("zr", "zg", "zi"):
        arr = lc[band]
        if len(arr) == 0:
            print(f"  ZTF {band}: 0 epochs")
            continue
        t, y, dy = arr[:, 0], arr[:, 1], arr[:, 2]
        print(
            f"  ZTF {band}: N={len(arr)} | MJD {t.min():.1f}..{t.max():.1f} (span={t.max()-t.min():.1f} d) | "
            f"mag min={y.min():.3f}, med={np.median(y):.3f}, max={y.max():.3f}, p95-p05={np.percentile(y,95)-np.percentile(y,5):.3f} | "
            f"med_err={np.median(dy):.3f}"
        )
        if len(arr) >= 15:
            freqs, power = lomb_scargle_weighted(t, y, dy, f_min=0.3, f_max=24.0, oversample=6)
            # Top 5 distinct peaks
            order = np.argsort(power)[::-1]
            peaks = []
            for idx in order:
                f = float(freqs[idx])
                if all(abs(f - pf) > 0.05 for pf, _, _ in peaks):
                    fap = baluev_fap_approx(float(power[idx]), len(arr), 24.0, float(t.max() - t.min()))
                    peaks.append((f, float(power[idx]), fap))
                    if len(peaks) >= 5:
                        break
            print(f"    Top 5 LS peaks ({band}):")
            for f, pw, fap in peaks:
                c0, amp, ph, chi2, _, _ = fit_sinusoid(t, y, dy, f)
                print(
                    f"      P={24.0/f:.4f} h ({1.0/f:.6f} d, f={f:.5f} c/d) | Pow={pw:.4f} | "
                    f"FAP={fap:.2e} | Amp_ptp={amp:.3f} | chi2_red={chi2:.2f}"
                )

            # Robustness check on top peak: 3-sigma outlier-clipped + split-half temporal stability!
            f_top = peaks[0][0]
            med_y = np.median(y)
            mad = np.median(np.abs(y - med_y)) * 1.4826
            keep = np.abs(y - med_y) < max(3.5 * mad, 0.5)
            if np.sum(keep) >= 15:
                fc, pc = lomb_scargle_weighted(t[keep], y[keep], dy[keep], f_min=f_top - 0.1, f_max=f_top + 0.1, oversample=8)
                ic = int(np.argmax(pc))
                fap_c = baluev_fap_approx(float(pc[ic]), int(np.sum(keep)), 24.0, float(t[keep].max() - t[keep].min()))
                print(f"    Clipped ({np.sum(keep)}/{len(arr)} pts) near top peak: P={24.0/fc[ic]:.4f} h | Pow={pc[ic]:.4f} | FAP={fap_c:.2e}")

            # Split-half check (first half of MJD vs second half of MJD)
            t_mid = 0.5 * (t.min() + t.max())
            m1, m2 = t <= t_mid, t > t_mid
            if np.sum(m1) >= 12 and np.sum(m2) >= 12:
                _, a1, ph1, _, _, _ = fit_sinusoid(t[m1], y[m1], dy[m1], f_top)
                _, a2, ph2, _, _, _ = fit_sinusoid(t[m2], y[m2], dy[m2], f_top)
                dph = abs(((ph1 - ph2 + 0.5) % 1.0) - 0.5)
                print(f"    Split-half stability: H1(n={np.sum(m1)}) Amp={a1:.3f} ph={ph1:.3f} | H2(n={np.sum(m2)}) Amp={a2:.3f} ph={ph2:.3f} | d_phase={dph:.3f} cyc")

            # Phase-binned light curve (8 bins)
            phases = (t * f_top) % 1.0
            print(f"    Phase-binned light curve ({band}, P={24.0/f_top:.4f} h):")
            for b in range(8):
                lo, hi = b / 8.0, (b + 1) / 8.0
                mb = (phases >= lo) & (phases < hi)
                if np.sum(mb) > 0:
                    print(f"      phi=[{lo:.3f},{hi:.3f}): n={np.sum(mb):3d} | med={np.median(y[mb]):.3f} +/- {np.std(y[mb])/math.sqrt(np.sum(mb)):.3f}")
                else:
                    print(f"      phi=[{lo:.3f},{hi:.3f}): n=  0")

            # Also check 2*P (ellipsoidal double-peaked test: compare uneven minima!)
            f_half = f_top / 2.0
            phases2 = (t * f_half) % 1.0
            print(f"    Ellipsoidal 2*P check (P={24.0/f_half:.4f} h): checking minima at phi~0 vs phi~0.5")
            for b in range(4):
                lo, hi = b / 4.0, (b + 1) / 4.0
                mb = (phases2 >= lo) & (phases2 < hi)
                if np.sum(mb) > 0:
                    print(f"      phi2=[{lo:.2f},{hi:.2f}): n={np.sum(mb):3d} | med={np.median(y[mb]):.3f}")

    # 3. Check SIMBAD / VSX / nearby Gaia stars
    simbad_url = (
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync?"
        + urllib.parse.urlencode({
            "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
            "QUERY": f"SELECT main_id, otype, ra, dec FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, 0.01))=1"
        })
    )
    try:
        txt = urllib.request.urlopen(simbad_url, timeout=12).read().decode()
        print("  SIMBAD within 36\":", txt.strip().splitlines()[:5])
    except Exception as e:
        print(f"  SIMBAD lookup skipped: {e}")


if __name__ == "__main__":
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step4_expanded_results.json") as f:
        s4 = json.load(f)["results"]
    by_fgl = {r["fgl_name"]: r for r in s4}
    for fname in ("4FGL J0653.8-1330", "4FGL J2358.7+5646", "4FGL J2221.6+6349c"):
        r = by_fgl.get(fname)
        if r:
            inspect_candidate(fname, r["ra"], r["dec"], f"{r['xray_cat']}:{r['xray_name']} (G={r['G']}, sep={r['gaia_sep_arcsec']}\")")
