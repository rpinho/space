#!/usr/bin/env python3
"""
Step 2 & 3 of Cosmic Hunt #3:
1. Deep-inspect J224050.05+481456.2 (and J172904.09+304154.5).
2. Re-query ZTF DR24 with 6.5" cone (isolating single primary OID) for the 110 stars that missed the 2.5" cone.
3. Sweep bright ASAS-SN VAR/YSO/GCAS/EA (V=8.5..12.0) with REAL W3 detection (W1-W3 < 0.30) + Gaia MS for TESS vetting!
"""
import csv, io, json, math, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

# Import helpers from deep_hunt
import sys
sys.path.insert(0, "/tmp/cosmic-hunt-3-dippers")
from deep_hunt import flt, ms_mg, fast_ls_period, safe_corr

def analyze_ztf_wide(cand, radius_deg=0.0018):
    ra, dec = cand["ra"], cand["dec"]
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+{radius_deg}&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
    cand["dipper_score"] = 0.0
    cand["veto_reasons"] = []
    try:
        with urllib.request.urlopen(url, timeout=25) as r:
            txt = r.read().decode("utf-8", errors="replace")
    except Exception as e:
        cand["ztf_error"] = str(e)
        return cand

    rows = [r for r in csv.DictReader(io.StringIO(txt)) if int(r.get("catflags", 0)) == 0]
    by_filt_oid = {}
    for r in rows:
        key = (r["filtercode"], r["oid"])
        by_filt_oid.setdefault(key, []).append(r)

    ztf_stats = {}
    score = 0.0
    cosd = math.cos(math.radians(dec))

    for fc in ["zg", "zr"]:
        # Pick OID whose median mag is closest to expected Gaia/V mag and has N>=40
        cands_oid = []
        for (f0, oid), v in by_filt_oid.items():
            if f0 != fc or len(v) < 40:
                continue
            med_m = float(np.median([float(r["mag"]) for r in v]))
            med_ra = float(np.median([float(r["ra"]) for r in v]))
            med_dec = float(np.median([float(r["dec"]) for r in v]))
            sep = math.hypot((med_ra - ra) * cosd, med_dec - dec) * 3600.0
            mag_diff = abs(med_m - cand["gmag"])
            if mag_diff < 2.0:
                cands_oid.append((sep, -len(v), oid, v))
        if not cands_oid:
            continue
        cands_oid.sort()
        sep_arcsec, _, best_oid, pts = cands_oid[0]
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
        best_p, best_pow = None, 0.0
        if skew > 1.0 and n_dip >= 4 and max_dip >= 0.07:
            best_p, best_pow = fast_ls_period(t, m)

        vetoes = []
        if abs(c_ra) > 0.45 or abs(c_dec) > 0.45 or cent_shift > 0.15:
            vetoes.append(f"{fc}:CENTROID_BLEND(shift={cent_shift:.2f}\",cRA={c_ra:+.2f},cDec={c_dec:+.2f})")
        if abs(c_chi) > 0.55 or abs(c_lim) > 0.45:
            vetoes.append(f"{fc}:PSF_ARTIFACT(cChi={c_chi:+.2f},cLim={c_lim:+.2f})")
        if best_pow > 0.18:
            vetoes.append(f"{fc}:PERIODIC_EB(P={best_p:.4f}d,pow={best_pow:.2f})")

        ztf_stats[fc] = {
            "oid": best_oid, "sep": round(sep_arcsec, 2), "N": len(pts),
            "med": round(med, 3), "MAD": round(mad, 4), "std": round(std, 4),
            "skew": round(skew, 2), "max_dip": round(max_dip, 3), "max_br": round(max_br, 3),
            "n_dip5": n_dip, "n_br5": n_br, "n_consec": n_consec,
            "cent_shift_arcsec": round(cent_shift, 3),
            "corr_ra": round(c_ra, 3), "corr_dec": round(c_dec, 3),
            "corr_chi": round(c_chi, 3), "corr_lim": round(c_lim, 3),
            "ls_period": round(best_p, 5) if best_p else None,
            "ls_power": round(best_pow, 4),
        }
        cand["veto_reasons"].extend(vetoes)
        if not vetoes and skew > 1.0 and n_dip >= 4 and n_br <= 2 and max_dip >= 0.07:
            score += skew * min(max_dip, 1.0) * (1.0 + 0.2 * min(n_consec, 10))

    cand["ztf"] = ztf_stats
    cand["dipper_score"] = round(score, 3)
    return cand

def main():
    t0 = time.time()
    with open("/tmp/cosmic-hunt-3-dippers/deep_hunt_results.json") as f:
        d = json.load(f)
    missing = [r for r in d["results"] if not r.get("ztf")]
    print(f"=== Recovering {len(missing)} stars that missed the 2.5\" ZTF cone ===")
    recovered = []
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(analyze_ztf_wide, c) for c in missing]
        for fut in as_completed(futs):
            recovered.append(fut.result())

    n_got = sum(1 for r in recovered if r.get("ztf"))
    clean = [r for r in recovered if r["dipper_score"] > 0]
    print(f"Recovered ZTF LCs: {n_got}/{len(missing)} | Clean unvetoed dippers: {len(clean)} ({time.time()-t0:.1f}s)")
    recovered.sort(key=lambda x: x.get("dipper_score", 0.0), reverse=True)
    with open("/tmp/cosmic-hunt-3-dippers/recovered_ztf.json", "w") as f:
        json.dump(recovered, f, indent=2)
    for r in recovered[:10]:
        z = r.get("ztf", {})
        if not z: continue
        zg, zr = z.get("zg", {}), z.get("zr", {})
        print(
            f"  score={r['dipper_score']:5.2f} | {r['asassn_name']} ({r['vtype']:4s}) V={r['mean_vmag']:.2f} M_G={r['M_G']} BP-RP={r['bp_rp']:.2f} "
            f"W1-W2={r['w1_w2']:+.2f} W1-W3={r['w1_w3']} | "
            f"zg: sk={zg.get('skew')} dp={zg.get('max_dip')} n={zg.get('n_dip5')}/{zg.get('n_br5')} cs={zg.get('cent_shift_arcsec')} P={zg.get('ls_period')}({zg.get('ls_power')}) | "
            f"zr: sk={zr.get('skew')} dp={zr.get('max_dip')} n={zr.get('n_dip5')}/{zr.get('n_br5')} cs={zr.get('cent_shift_arcsec')} P={zr.get('ls_period')}({zr.get('ls_power')}) | veto={r['veto_reasons']}"
        )

    # Now sweep BRIGHT ASAS-SN (V=8.5..12.0) for TESS + real W3 zero-IR-excess MS stars!
    print("\n=== Sweeping BRIGHT ASAS-SN (V=8.5..12.0) for TESS MS Zero-IR-Excess Dippers ===")
    bright_rows = {}
    for vt in ["VAR", "YSO", "GCAS", "EA", "L", "RCB"]:
        params = [
            ("variable_type[]", vt),
            ("vmag_min", "8.5"), ("vmag_max", "12.0"),
            ("amplitude_min", "0.06"), ("amplitude_max", "3.5"),
            ("parallax_over_err_min", "10"),
            ("asassn_discov_only", "true"),
            ("show_non_periodic", "true"),
            ("show_without_class", "true"),
            ("sort_by", "amplitude"), ("sort_order", "desc"),
        ]
        url = "https://asas-sn.osu.edu/variables.csv?" + urllib.parse.urlencode(params)
        try:
            with urllib.request.urlopen(url, timeout=25) as r:
                rows = list(csv.DictReader(io.StringIO(r.read().decode("utf-8", errors="replace"))))
            print(f"  [BRIGHT {vt:4s}]: {len(rows)} rows")
            for row in rows:
                sid = row.get("source_id", "")
                if sid and sid not in bright_rows:
                    bright_rows[sid] = row
        except Exception as e:
            print(f"  [BRIGHT {vt:4s}] ERR: {e}")

    bright_ms = []
    for sid, r in bright_rows.items():
        if (r.get("other_names") or "").strip() != "":
            continue
        amp = flt(r, "amplitude"); per = flt(r, "period")
        if amp is None or amp < 0.06: continue
        if per is not None and per < 15.0: continue
        w1, ew1 = flt(r, "w1_mag"), flt(r, "e_w1_mag")
        w2, ew2 = flt(r, "w2_mag"), flt(r, "e_w2_mag")
        w3, ew3 = flt(r, "w3_mag"), flt(r, "e_w3_mag")
        w4, ew4 = flt(r, "w4_mag"), flt(r, "e_w4_mag")
        if None in (w1, w2, w3, ew1, ew2, ew3): continue
        if ew1 > 0.06 or ew2 > 0.06 or ew3 > 0.30: continue
        if not (-0.15 <= (w1 - w2) <= 0.20): continue
        if not (-0.35 <= (w1 - w3) < 0.30): continue
        if w4 is not None and ew4 is not None and ew4 < 0.35 and (w1 - w4) >= 0.50: continue
        plx, plx_snr = flt(r, "parallax"), flt(r, "parallax_over_error")
        gmag, bprp, ruwe = flt(r, "phot_g_mean_mag"), flt(r, "bp_rp"), flt(r, "ruwe")
        if None in (plx, plx_snr, gmag, bprp): continue
        if plx <= 0.2 or plx_snr < 10.0: continue
        if ruwe is not None and ruwe > 1.4: continue
        if not (0.3 <= bprp <= 2.5): continue
        mg = gmag + 5.0 * math.log10(plx) - 10.0
        dmg = mg - ms_mg(bprp)
        if not (-1.2 <= dmg <= 1.5): continue
        bright_ms.append({
            "source_id": sid, "asassn_name": r["asassn_name"], "vtype": r["variable_type"],
            "ra": flt(r, "raj2000"), "dec": flt(r, "dej2000"), "mean_vmag": flt(r, "mean_vmag"),
            "amplitude": amp, "period": per, "edr3_id": r.get("edr3_source_id", ""),
            "tic_id": r.get("tic_id", ""), "gmag": gmag, "bp_rp": bprp, "parallax": plx,
            "M_G": round(mg, 2), "dM_G_MS": round(dmg, 2), "ruwe": ruwe,
            "w1_w2": round(w1 - w2, 3), "w1_w3": round(w1 - w3, 3),
            "w1_w4": round(w1 - w4, 3) if (w4 is not None and ew4 is not None and ew4 < 0.35) else None,
        })
    print(f"\nBRIGHT (V=8.5..12.0) MS Zero-IR-Excess (REAL W3) survivors: {len(bright_ms)}")
    with open("/tmp/cosmic-hunt-3-dippers/bright_tess_ms_zero_ir.json", "w") as f:
        json.dump(bright_ms, f, indent=2)
    for b in bright_ms[:25]:
        print(f"  {b['asassn_name']} ({b['vtype']:4s}) TIC={b['tic_id']:14s} V={b['mean_vmag']:.2f} amp={b['amplitude']:.2f} P={b['period']} M_G={b['M_G']} (dMS={b['dM_G_MS']:+.2f}) BP-RP={b['bp_rp']:.2f} W1-W3={b['w1_w3']:+.2f} W1-W4={b['w1_w4']} RUWE={b['ruwe']}")

if __name__ == "__main__":
    main()
