#!/usr/bin/env python3
"""
Cosmic Hunt #3: Boyajian-Class Zero-IR-Excess Anomalous Dippers & Exoring/Exomoon Hunt.
Mines ASAS-SN (VAR, YSO, GCAS, EA, RCB, L, ROT, SR) + Gaia EDR3/DR3 + AllWISE,
then downloads full ZTF DR24 multi-band (zg, zr, zi) light curves via IRSA and
applies strict skewness, dip-depth, aperiodicity (Lomb-Scargle), and multi-band vetoes.
"""
import csv
import io
import json
import math
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

VTYPES = ["VAR", "YSO", "GCAS", "EA", "RCB", "L", "ROT", "SR"]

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

def download_asassn():
    all_rows = {}
    for vt in VTYPES:
        url = f"https://asas-sn.osu.edu/variables.csv?variable_type={vt}"
        try:
            with urllib.request.urlopen(url, timeout=25) as r:
                txt = r.read().decode("utf-8", errors="replace")
            rows = list(csv.DictReader(io.StringIO(txt)))
            print(f"[ASAS-SN] {vt:4s}: {len(rows)} rows")
            for row in rows:
                sid = row.get("source_id", "")
                if sid and sid not in all_rows:
                    all_rows[sid] = row
        except Exception as e:
            print(f"[ASAS-SN] {vt:4s} FAILED: {e}")
    return all_rows

def filter_candidates(all_rows):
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
        if not (dec > -28.0 and 12.0 <= vmag <= 16.8):
            continue
        funnel["ztf_footprint"] += 1

        if amp < 0.08:
            continue
        if per is not None and per < 15.0:
            continue
        funnel["amp_period"] += 1

        # AllWISE Zero-IR-Excess:
        # Case 1: Real W3 detection (ew3 < 0.35) -> strict W1-W3 < 0.30
        # Case 2: W3 upper limit (ew3 is None, i.e. too dust-free to detect at 12um!)
        #         -> strict photospheric W1-W2 in [-0.15, +0.20] and W1-W3_lim < 1.0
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
            # Real W3 detection
            if w1_w3 is None or not (-0.35 <= w1_w3 < 0.30):
                continue
            w3_status = "DETECTED_ZERO_IR"
        else:
            # W3 upper limit (non-detection) -> only allow if W1-W3_lim < 1.2 (rules out strong warm dust)
            if w1_w3 is not None and w1_w3 > 1.2:
                continue
            w3_status = "UPPER_LIMIT_NON_DET"
        if w1_w4 is not None and w1_w4 >= 0.50:
            continue
        funnel["wise_zero_ir"] += 1

        # Gaia Main-Sequence + RUWE
        plx = flt(r, "parallax")
        plx_snr = flt(r, "parallax_over_error")
        gmag = flt(r, "phot_g_mean_mag")
        bprp = flt(r, "bp_rp")
        ruwe = flt(r, "ruwe")
        if None in (plx, plx_snr, gmag, bprp):
            continue
        if plx <= 0.15 or plx_snr < 8.0:
            continue
        if ruwe is not None and ruwe > 1.4:
            continue
        if not (0.3 <= bprp <= 2.6):
            continue
        mg = gmag + 5.0 * math.log10(plx) - 10.0
        dmg = mg - ms_mg(bprp)
        if not (-1.5 <= dmg <= 1.5):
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

def fast_ls_period(t, y, pmin=0.25, pmax=100.0, nfreq=25000):
    if len(t) < 20:
        return None, 0.0
    y0 = y - np.mean(y)
    var = np.var(y0)
    if var < 1e-9:
        return None, 0.0
    freqs = np.linspace(1.0 / pmax, 1.0 / pmin, nfreq)
    best_p, best_pow = None, 0.0
    for fchunk in np.array_split(freqs, 25):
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

def analyze_ztf(cand):
    ra, dec = cand["ra"], cand["dec"]
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.0014&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
    try:
        with urllib.request.urlopen(url, timeout=25) as r:
            txt = r.read().decode("utf-8", errors="replace")
    except Exception as e:
        cand["ztf_error"] = str(e)
        return cand

    rows = [r for r in csv.DictReader(io.StringIO(txt)) if int(r.get("catflags", 0)) == 0]
    by_filt = {}
    for r in rows:
        fc = r["filtercode"]
        by_filt.setdefault(fc, []).append((float(r["mjd"]), float(r["mag"]), float(r["magerr"]), float(r["sharp"]), float(r["chi"])))

    ztf_stats = {}
    dipper_score = 0.0
    for fc in ["zg", "zr", "zi"]:
        pts = by_filt.get(fc, [])
        if len(pts) < 30:
            continue
        pts.sort()
        t = np.array([p[0] for p in pts])
        m = np.array([p[1] for p in pts])
        med = float(np.median(m))
        mad = float(np.median(np.abs(m - med)))
        std = float(np.std(m))
        skew = float(np.mean(((m - np.mean(m)) / (std + 1e-9)) ** 3))
        max_dip = float(np.max(m) - med)
        max_br = float(med - np.min(m))
        thr = max(0.06, 5.0 * 1.4826 * mad)
        dip_mask = m > med + thr
        br_mask = m < med - thr
        n_dip = int(np.sum(dip_mask))
        n_br = int(np.sum(br_mask))
        # Consecutive dip points (within 3 days of another dip point)
        dip_t = t[dip_mask]
        n_consec_dip = 0
        if len(dip_t) >= 2:
            diffs = np.diff(dip_t)
            n_consec_dip = int(np.sum(diffs < 3.0))
        # Distinct dip episodes (gap > 5 days)
        n_ep = 0
        max_ep_dur = 0.0
        if len(dip_t) > 0:
            ep_start = dip_t[0]
            ep_end = dip_t[0]
            n_ep = 1
            for dt in dip_t[1:]:
                if dt - ep_end > 5.0:
                    max_ep_dur = max(max_ep_dur, float(ep_end - ep_start))
                    ep_start = dt
                    n_ep += 1
                ep_end = dt
            max_ep_dur = max(max_ep_dur, float(ep_end - ep_start))

        # Only run LS if it actually looks like a dipper!
        best_p, best_pow = None, 0.0
        if skew > 0.8 and n_dip >= 3 and max_dip >= 0.06:
            best_p, best_pow = fast_ls_period(t, m)

        ztf_stats[fc] = {
            "N": len(pts), "med": round(med, 3), "MAD": round(mad, 4),
            "std": round(std, 4), "skew": round(skew, 2),
            "max_dip": round(max_dip, 3), "max_br": round(max_br, 3),
            "n_dip5": n_dip, "n_br5": n_br, "n_consec_dip": n_consec_dip,
            "n_ep": n_ep, "max_ep_dur": round(max_ep_dur, 2),
            "ls_period": round(best_p, 5) if best_p else None,
            "ls_power": round(best_pow, 4),
        }
        if fc in ("zg", "zr") and skew > 1.0 and n_dip >= 3 and n_br <= 2 and max_dip >= 0.07:
            # Penalize strongly periodic EBs (ls_power > 0.20)
            aper_bonus = 1.0 if best_pow < 0.15 else 0.1
            dipper_score += skew * min(max_dip, 1.0) * aper_bonus

    cand["ztf"] = ztf_stats
    cand["dipper_score"] = round(dipper_score, 3)
    return cand

def main():
    t0 = time.time()
    all_rows = download_asassn()
    cands, funnel = filter_candidates(all_rows)
    print(f"\nFunnel: {funnel}")
    print(f"Fetching ZTF DR24 light curves for {len(cands)} MS zero-IR candidates...")

    results = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(analyze_ztf, c) for c in cands]
        for fut in as_completed(futs):
            results.append(fut.result())

    results.sort(key=lambda x: x.get("dipper_score", 0.0), reverse=True)
    with open("/tmp/cosmic-hunt-3-dippers/asassn_ztf_vetted.json", "w") as f:
        json.dump(results, f, indent=2)

    print(f"\nDone in {time.time()-t0:.1f}s. Top 15 dipper-scored candidates:")
    for r in results[:15]:
        z = r.get("ztf", {})
        zg = z.get("zg", {})
        zr = z.get("zr", {})
        print(
            f"  score={r['dipper_score']:5.2f} | {r['asassn_name']} ({r['vtype']:4s}) "
            f"V={r['mean_vmag']:.2f} M_G={r['M_G']} BP-RP={r['bp_rp']:.2f} "
            f"W1-W2={r['w1_w2']:+.2f} W1-W3={r['w1_w3']} ({r['w3_status'][:6]}) | "
            f"zg: skew={zg.get('skew')} dip={zg.get('max_dip')} n={zg.get('n_dip5')}/{zg.get('n_br5')} P={zg.get('ls_period')}({zg.get('ls_power')}) | "
            f"zr: skew={zr.get('skew')} dip={zr.get('max_dip')} n={zr.get('n_dip5')}/{zr.get('n_br5')} P={zr.get('ls_period')}({zr.get('ls_power')})"
        )

if __name__ == "__main__":
    main()
