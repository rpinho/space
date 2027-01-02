#!/usr/bin/env python3
"""
Cosmic Hunt #3: Full-Sky Boyajian-Class Zero-IR-Excess Dipper & Exoring Hunt.
Uses server-side filtered ASAS-SN Variable Stars DB (687k stars) sliced by
variable_type and V-mag, cross-filtered on Gaia EDR3/DR3 Main Sequence + AllWISE
Zero-IR-Excess, then vetted with ZTF DR24 multi-band light curves, centroid/PSF
artifact vetoes, and Lomb-Scargle periodicity vetoes.
"""
import csv
import io
import json
import math
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

VTYPES = ["VAR", "YSO", "GCAS", "EA", "L", "RCB"]
VMAG_BINS = [(12.0, 13.5), (13.5, 14.5), (14.5, 15.5), (15.5, 16.5)]

def flt(row, k):
    v = row.get(k, "")
    if v in ("", None, "nan", "NaN", "None"):
        return None
    try:
        x = float(v)
        return x if math.isfinite(x) else None
    except Exception:
        return None

def ms_mg(bprp):
    """Empirical Gaia main-sequence ridge M_G(BP-RP) (Pecaut & Mamajek)."""
    pts = [(0.3, 1.8), (0.5, 3.0), (0.82, 4.6), (1.15, 6.2), (1.65, 8.0), (2.2, 9.8), (2.8, 11.5)]
    if bprp <= pts[0][0]:
        return pts[0][1]
    if bprp >= pts[-1][0]:
        return pts[-1][1]
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        if x0 <= bprp <= x1:
            return y0 + (y1 - y0) * (bprp - x0) / (x1 - x0)
    return 5.0

def fetch_asassn_slice(vtype, vmin, vmax):
    params = [
        ("variable_type[]", vtype),
        ("vmag_min", f"{vmin:.1f}"),
        ("vmag_max", f"{vmax:.1f}"),
        ("amplitude_min", "0.10"),
        ("amplitude_max", "3.5"),
        ("parallax_over_err_min", "10"),
        ("asassn_discov_only", "true"),
        ("show_non_periodic", "true"),
        ("show_without_class", "true"),
        ("sort_by", "amplitude"),
        ("sort_order", "desc"),
    ]
    url = "https://asas-sn.osu.edu/variables.csv?" + urllib.parse.urlencode(params)
    try:
        with urllib.request.urlopen(url, timeout=25) as r:
            txt = r.read().decode("utf-8", errors="replace")
        return list(csv.DictReader(io.StringIO(txt)))
    except Exception as e:
        return []

def download_all_slices():
    all_rows = {}
    tasks = [(vt, vmin, vmax) for vt in VTYPES for (vmin, vmax) in VMAG_BINS]
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_asassn_slice, vt, v0, v1): (vt, v0, v1) for vt, v0, v1 in tasks}
        for fut in as_completed(futs):
            vt, v0, v1 = futs[fut]
            rows = fut.result()
            for row in rows:
                sid = row.get("source_id", "")
                if sid and sid not in all_rows:
                    all_rows[sid] = row
            if rows:
                print(f"  [ASAS-SN] {vt:4s} V=[{v0:.1f},{v1:.1f}]: {len(rows):4d} rows")
    return all_rows

def filter_ms_zero_ir(all_rows):
    cands = []
    funnel = {
        "total": 0, "no_other_name": 0, "ztf_footprint": 0,
        "amp_period": 0, "wise_zero_ir": 0, "gaia_ms": 0
    }
    for sid, r in all_rows.items():
        funnel["total"] += 1
        if (r.get("other_names") or "").strip() != "":
            continue
        funnel["no_other_name"] += 1

        ra = flt(r, "raj2000")
        dec = flt(r, "dej2000")
        vmag = flt(r, "mean_vmag")
        amp = flt(r, "amplitude")
        per = flt(r, "period")
        if None in (ra, dec, vmag, amp):
            continue
        if not (dec > -28.0 and 12.0 <= vmag <= 16.5):
            continue
        funnel["ztf_footprint"] += 1

        if amp < 0.10:
            continue
        # Keep aperiodic (None) or long-period (> 15d)
        if per is not None and per < 15.0:
            continue
        funnel["amp_period"] += 1

        # AllWISE Zero-IR-Excess
        w1, ew1 = flt(r, "w1_mag"), flt(r, "e_w1_mag")
        w2, ew2 = flt(r, "w2_mag"), flt(r, "e_w2_mag")
        w3, ew3 = flt(r, "w3_mag"), flt(r, "e_w3_mag")
        w4, ew4 = flt(r, "w4_mag"), flt(r, "e_w4_mag")
        if None in (w1, w2, ew1, ew2):
            continue
        if ew1 > 0.08 or ew2 > 0.08:
            continue
        w1_w2 = w1 - w2
        if not (-0.15 <= w1_w2 <= 0.20):
            continue
        w1_w3 = (w1 - w3) if w3 is not None else None
        w1_w4 = (w1 - w4) if (w4 is not None and ew4 is not None and ew4 < 0.35) else None
        if ew3 is not None and ew3 < 0.35:
            if w1_w3 is None or not (-0.35 <= w1_w3 < 0.30):
                continue
            w3_status = "DETECTED_ZERO_IR"
        else:
            if w1_w3 is not None and w1_w3 > 1.0:
                continue
            w3_status = "UPPER_LIMIT_NON_DET"
        if w1_w4 is not None and w1_w4 >= 0.50:
            continue
        funnel["wise_zero_ir"] += 1

        # Gaia Main Sequence + RUWE
        plx = flt(r, "parallax")
        plx_snr = flt(r, "parallax_over_error")
        gmag = flt(r, "phot_g_mean_mag")
        bprp = flt(r, "bp_rp")
        ruwe = flt(r, "ruwe")
        if None in (plx, plx_snr, gmag, bprp):
            continue
        if plx <= 0.2 or plx_snr < 10.0:
            continue
        if ruwe is not None and ruwe > 1.4:
            continue
        if not (0.3 <= bprp <= 2.5):
            continue
        mg = gmag + 5.0 * math.log10(plx) - 10.0
        dmg = mg - ms_mg(bprp)
        if not (-1.2 <= dmg <= 1.5):
            continue
        funnel["gaia_ms"] += 1

        cands.append({
            "source_id": sid,
            "asassn_name": r["asassn_name"],
            "vtype": r["variable_type"],
            "ra": ra, "dec": dec, "b_gal": flt(r, "b"),
            "mean_vmag": vmag, "amplitude": amp, "period": per,
            "edr3_id": r.get("edr3_source_id", ""),
            "tic_id": r.get("tic_id", ""),
            "gmag": gmag, "bp_rp": bprp, "parallax": plx, "plx_snr": plx_snr,
            "M_G": round(mg, 2), "dM_G_MS": round(dmg, 2), "ruwe": ruwe,
            "w1": w1, "w2": w2, "w3": w3, "w4": w4,
            "w1_w2": round(w1_w2, 3),
            "w1_w3": round(w1_w3, 3) if w1_w3 is not None else None,
            "w1_w4": round(w1_w4, 3) if w1_w4 is not None else None,
            "ew3": ew3, "ew4": ew4, "w3_status": w3_status,
        })
    return cands, funnel

def fast_ls_period(t, y, pmin=0.25, pmax=150.0, nfreq=30000):
    if len(t) < 25:
        return None, 0.0
    y0 = y - np.mean(y)
    var = np.var(y0)
    if var < 1e-9:
        return None, 0.0
    freqs = np.linspace(1.0 / pmax, 1.0 / pmin, nfreq)
    best_p, best_pow = None, 0.0
    for fchunk in np.array_split(freqs, 30):
        ang = 2.0 * np.pi * np.outer(fchunk, t)
        c = np.cos(ang)
        s = np.sin(ang)
        xc = c @ y0
        xs = s @ y0
        cc = np.sum(c * c, axis=1) + 1e-12
        ss = np.sum(s * s, axis=1) + 1e-12
        pw = (xc * xc / cc + xs * xs / ss) / (len(t) * var)
        idx = int(np.argmax(pw))
        if pw[idx] > best_pow:
            best_pow = float(pw[idx])
            best_p = float(1.0 / fchunk[idx])
    return best_p, best_pow

def safe_corr(a, b):
    if len(a) < 10 or np.std(a) < 1e-9 or np.std(b) < 1e-9:
        return 0.0
    return float(np.corrcoef(a, b)[0, 1])

def analyze_ztf(cand):
    ra, dec = cand["ra"], cand["dec"]
    # Tight 2.5 arcsec cone (0.0007 deg) to avoid neighboring star blends!
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.0007&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
    cand["dipper_score"] = 0.0
    cand["veto_reasons"] = []
    try:
        with urllib.request.urlopen(url, timeout=25) as r:
            txt = r.read().decode("utf-8", errors="replace")
    except Exception as e:
        cand["ztf_error"] = str(e)
        return cand

    rows = [r for r in csv.DictReader(io.StringIO(txt)) if int(r.get("catflags", 0)) == 0]
    # Pick the single primary OID per filter (largest N)
    by_filt_oid = {}
    for r in rows:
        key = (r["filtercode"], r["oid"])
        by_filt_oid.setdefault(key, []).append(r)

    ztf_stats = {}
    score = 0.0
    cosd = math.cos(math.radians(dec))

    for fc in ["zg", "zr"]:
        cands_oid = [(len(v), oid, v) for (f0, oid), v in by_filt_oid.items() if f0 == fc]
        if not cands_oid:
            continue
        cands_oid.sort(reverse=True)
        _, best_oid, pts = cands_oid[0]
        if len(pts) < 40:
            continue
        pts.sort(key=lambda r: float(r["mjd"]))
        t = np.array([float(r["mjd"]) for r in pts])
        m = np.array([float(r["mag"]) for r in pts])
        ras = np.array([float(r["ra"]) for r in pts])
        decs = np.array([float(r["dec"]) for r in pts])
        chi = np.array([float(r["chi"]) for r in pts])
        lim = np.array([float(r["limitmag"]) for r in pts])

        med = float(np.median(m))
        mad = float(np.median(np.abs(m - med)))
        std = float(np.std(m))
        skew = float(np.mean(((m - np.mean(m)) / (std + 1e-9)) ** 3))
        max_dip = float(np.max(m) - med)
        max_br = float(med - np.min(m))
        thr = max(0.06, 5.0 * 1.4826 * mad)
        dip_mask = m > med + thr
        br_mask = m < med - thr
        base_mask = np.abs(m - med) < max(0.03, 2.0 * 1.4826 * mad)
        n_dip = int(np.sum(dip_mask))
        n_br = int(np.sum(br_mask))

        # Centroid shift & PSF artifact correlations
        c_ra = safe_corr(m, ras)
        c_dec = safe_corr(m, decs)
        c_chi = safe_corr(m, chi)
        c_lim = safe_corr(m, lim)
        cent_shift = 0.0
        if n_dip >= 2 and np.sum(base_mask) >= 10:
            dra = (np.median(ras[dip_mask]) - np.median(ras[base_mask])) * cosd * 3600.0
            ddec = (np.median(decs[dip_mask]) - np.median(decs[base_mask])) * 3600.0
            cent_shift = float(math.hypot(dra, ddec))

        dip_t = t[dip_mask]
        n_consec = int(np.sum(np.diff(dip_t) < 5.0)) if len(dip_t) >= 2 else 0
        # Distinct episodes (gap > 10d)
        n_ep, max_ep_dur = 0, 0.0
        if len(dip_t) > 0:
            es, ee = dip_t[0], dip_t[0]
            n_ep = 1
            for dt in dip_t[1:]:
                if dt - ee > 10.0:
                    max_ep_dur = max(max_ep_dur, float(ee - es))
                    es = dt
                    n_ep += 1
                ee = dt
            max_ep_dur = max(max_ep_dur, float(ee - es))

        best_p, best_pow = None, 0.0
        if skew > 1.0 and n_dip >= 4 and max_dip >= 0.07:
            best_p, best_pow = fast_ls_period(t, m)

        vetoes = []
        if abs(c_ra) > 0.45 or abs(c_dec) > 0.45 or cent_shift > 0.15:
            vetoes.append(f"{fc}:CENTROID_BLEND(shift={cent_shift:.2f}\",cRA={c_ra:+.2f},cDec={c_dec:+.2f})")
        if abs(c_chi) > 0.45 or abs(c_lim) > 0.45:
            vetoes.append(f"{fc}:PSF_ARTIFACT(cChi={c_chi:+.2f},cLim={c_lim:+.2f})")
        if best_pow > 0.18:
            vetoes.append(f"{fc}:PERIODIC_EB(P={best_p:.4f}d,pow={best_pow:.2f})")

        ztf_stats[fc] = {
            "oid": best_oid, "N": len(pts), "med": round(med, 3), "MAD": round(mad, 4),
            "std": round(std, 4), "skew": round(skew, 2),
            "max_dip": round(max_dip, 3), "max_br": round(max_br, 3),
            "n_dip5": n_dip, "n_br5": n_br, "n_consec": n_consec,
            "n_ep": n_ep, "max_ep_dur": round(max_ep_dur, 2),
            "cent_shift_arcsec": round(cent_shift, 3),
            "corr_ra": round(c_ra, 3), "corr_dec": round(c_dec, 3),
            "corr_chi": round(c_chi, 3), "corr_lim": round(c_lim, 3),
            "ls_period": round(best_p, 5) if best_p else None,
            "ls_power": round(best_pow, 4),
        }
        cand["veto_reasons"].extend(vetoes)
        if not vetoes and skew > 1.2 and n_dip >= 4 and n_br <= 2 and max_dip >= 0.07:
            score += skew * min(max_dip, 1.0) * (1.0 + 0.2 * min(n_consec, 10))

    cand["ztf"] = ztf_stats
    cand["dipper_score"] = round(score, 3)
    return cand

def main():
    t0 = time.time()
    print("Phase 1: Downloading server-filtered ASAS-SN slices...")
    all_rows = download_all_slices()
    print(f"Total unique ASAS-SN rows downloaded: {len(all_rows)}")

    cands, funnel = filter_ms_zero_ir(all_rows)
    print(f"Funnel: {funnel}")
    print(f"Phase 2: Fetching & vetting ZTF DR24 light curves for {len(cands)} MS zero-IR candidates...")

    results = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(analyze_ztf, c) for c in cands]
        done = 0
        for fut in as_completed(futs):
            results.append(fut.result())
            done += 1
            if done % 25 == 0 or done == len(cands):
                print(f"  ZTF vetted {done}/{len(cands)} ({time.time()-t0:.1f}s)")

    results.sort(key=lambda x: x.get("dipper_score", 0.0), reverse=True)
    with open("/tmp/cosmic-hunt-3-dippers/deep_hunt_results.json", "w") as f:
        json.dump({"funnel": funnel, "n_vetted": len(results), "results": results}, f, indent=2)

    clean = [r for r in results if r["dipper_score"] > 0]
    print(f"\n=== DONE in {time.time()-t0:.1f}s | Clean unvetoed dipper candidates (score > 0): {len(clean)} ===")
    for r in clean[:20]:
        z = r.get("ztf", {})
        zg, zr = z.get("zg", {}), z.get("zr", {})
        print(
            f"  score={r['dipper_score']:5.2f} | {r['asassn_name']} ({r['vtype']:4s}) "
            f"V={r['mean_vmag']:.2f} M_G={r['M_G']} (dMS={r['dM_G_MS']:+.2f}) BP-RP={r['bp_rp']:.2f} "
            f"RUWE={r['ruwe']} W1-W2={r['w1_w2']:+.2f} W1-W3={r['w1_w3']}({r['w3_status'][:3]}) | "
            f"zg: sk={zg.get('skew')} dp={zg.get('max_dip')} n={zg.get('n_dip5')}/{zg.get('n_br5')} cs={zg.get('cent_shift_arcsec')} P={zg.get('ls_period')}({zg.get('ls_power')}) | "
            f"zr: sk={zr.get('skew')} dp={zr.get('max_dip')} n={zr.get('n_dip5')}/{zr.get('n_br5')} cs={zr.get('cent_shift_arcsec')} P={zr.get('ls_period')}({zr.get('ls_power')})"
        )

if __name__ == "__main__":
    main()
