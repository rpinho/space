#!/usr/bin/env python3
"""
Cosmic Hunt #3 - Wave 2:
Expands ASAS-SN VAR / YSO / GCAS / RCB sweep to include stars with asassn_discov_only=false
(catching stars that only have generic HD/TYC/2MASS/TIC IDs or were not flagged as ASAS-SN-only),
applies strict Zero-IR-Excess + Gaia MS/Subgiant CMD + RUWE < 1.5, then vets with BOTH:
  - ZTF DR24 multi-band light curves (Dec > -28, V >= 12.0) with centroid/chi/LS vetoes
  - MAST TESS SPOC/QLP FITS light curves (V < 13.0) with centroid/LS vetoes.
"""
import csv, io, json, math, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import sys
sys.path.insert(0, "/tmp/cosmic-hunt-3-dippers")
from deep_hunt import flt, ms_mg, fast_ls_period, safe_corr
from vet_bright_tess import inspect_tess_star

# Load previously vetted source_ids so we don't duplicate work
prev_ids = set()
for fn in ["/tmp/cosmic-hunt-3-dippers/deep_hunt_results.json", "/tmp/cosmic-hunt-3-dippers/bright_tess_vetted.json"]:
    try:
        with open(fn) as f:
            obj = json.load(f)
        items = obj["results"] if isinstance(obj, dict) else obj
        for it in items:
            prev_ids.add(it["source_id"])
    except Exception:
        pass

def fetch_slice(vtype, vmin, vmax):
    params = [
        ("variable_type[]", vtype),
        ("vmag_min", f"{vmin:.1f}"),
        ("vmag_max", f"{vmax:.1f}"),
        ("amplitude_min", "0.10"),
        ("amplitude_max", "4.0"),
        ("parallax_over_err_min", "10"),
        ("asassn_discov_only", "false"),
        ("show_non_periodic", "true"),
        ("show_without_class", "true"),
        ("sort_by", "amplitude"),
        ("sort_order", "desc"),
    ]
    url = "https://asas-sn.osu.edu/variables.csv?" + urllib.parse.urlencode(params)
    try:
        with urllib.request.urlopen(url, timeout=25) as r:
            return list(csv.DictReader(io.StringIO(r.read().decode("utf-8", errors="replace"))))
    except Exception:
        return []

def is_known_variable_name(other_names):
    s = (other_names or "").strip()
    if not s:
        return False
    # Exclude obvious known variable catalogs (OGLE, GCVS/constellation V*, CSS, LINEAR, CVSO, ASAS, NSVS, CRTS, ZTF, ATLAS, Gaia DR2/DR3 var)
    known_var_prefixes = ("OGLE", "V*", "CSS", "SSS", "MLS", "LINEAR", "CVSO", "ASAS ", "NSVS", "CRTS", "ZTF", "ATO", "ROTSE", "MACHO", "EROS", "HAT-", "WASP-", "KELT-", "KIC ", "EPIC ", "V0", "V1", "V2", "V3", "V4", "V5", "V6", "V7", "V8", "V9")
    for p in known_var_prefixes:
        if p in s:
            return True
    # Also exclude standard GCVS names like "RW Aur", "UX Ori", "CQ Tau" (two tokens, first is 2 caps)
    toks = s.split()
    if len(toks) == 2 and len(toks[0]) == 2 and toks[0].isalpha() and toks[0].isupper():
        return True
    return False

def analyze_ztf_one(cand):
    ra, dec = cand["ra"], cand["dec"]
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.0014&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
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
        by_filt_oid.setdefault((r["filtercode"], r["oid"]), []).append(r)

    ztf_stats = {}
    score = 0.0
    cosd = math.cos(math.radians(dec))
    for fc in ["zg", "zr"]:
        cands_oid = []
        for (f0, oid), v in by_filt_oid.items():
            if f0 != fc or len(v) < 40: continue
            med_m = float(np.median([float(r["mag"]) for r in v]))
            med_ra = float(np.median([float(r["ra"]) for r in v]))
            med_dec = float(np.median([float(r["dec"]) for r in v]))
            sep = math.hypot((med_ra - ra) * cosd, med_dec - dec) * 3600.0
            if abs(med_m - cand["gmag"]) < 2.0:
                cands_oid.append((sep, -len(v), oid, v))
        if not cands_oid: continue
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
        c_ra, c_dec, c_chi, c_lim = safe_corr(m, ras), safe_corr(m, decs), safe_corr(m, chi), safe_corr(m, lim)
        cent_shift = 0.0
        if n_dip >= 2 and np.sum(base_mask) >= 10:
            dra = (np.median(ras[dip_mask]) - np.median(ras[base_mask])) * cosd * 3600.0
            ddec = (np.median(decs[dip_mask]) - np.median(decs[base_mask])) * 3600.0
            cent_shift = float(math.hypot(dra, ddec))
        dip_t = t[dip_mask]
        n_consec = int(np.sum(np.diff(dip_t) < 5.0)) if len(dip_t) >= 2 else 0
        best_p, best_pow = fast_ls_period(t, m) if (skew > 1.0 and n_dip >= 4 and max_dip >= 0.07) else (None, 0.0)
        vetoes = []
        if abs(c_ra) > 0.45 or abs(c_dec) > 0.45 or cent_shift > 0.15:
            vetoes.append(f"{fc}:CENTROID_BLEND")
        if abs(c_chi) > 0.50 or abs(c_lim) > 0.45:
            vetoes.append(f"{fc}:PSF_ARTIFACT")
        if best_pow > 0.18:
            vetoes.append(f"{fc}:PERIODIC_EB(P={best_p:.4f}d)")
        ztf_stats[fc] = {
            "oid": best_oid, "N": len(pts), "med": round(med, 3), "MAD": round(mad, 4),
            "skew": round(skew, 2), "max_dip": round(max_dip, 3), "max_br": round(max_br, 3),
            "n_dip5": n_dip, "n_br5": n_br, "n_consec": n_consec,
            "cent_shift": round(cent_shift, 3), "cChi": round(c_chi, 3),
            "ls_P": round(best_p, 4) if best_p else None, "ls_pow": round(best_pow, 3),
        }
        cand["veto_reasons"].extend(vetoes)
        if not vetoes and skew > 1.0 and n_dip >= 4 and n_br <= 2 and max_dip >= 0.07:
            score += skew * min(max_dip, 1.0) * (1.0 + 0.2 * min(n_consec, 10))
    cand["ztf"] = ztf_stats
    cand["dipper_score"] = round(score, 3)
    return cand

def main():
    t0 = time.time()
    tasks = [(vt, v0, v1) for vt in ["VAR", "YSO", "GCAS", "RCB"] for (v0, v1) in [(9.0, 12.0), (12.0, 14.0), (14.0, 16.0)]]
    all_rows = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_slice, vt, v0, v1): (vt, v0, v1) for vt, v0, v1 in tasks}
        for fut in as_completed(futs):
            for row in fut.result():
                sid = row.get("source_id", "")
                if sid and sid not in all_rows and sid not in prev_ids:
                    all_rows[sid] = row
    print(f"Wave 2 new unique ASAS-SN rows (excluding {len(prev_ids)} already vetted): {len(all_rows)}")

    ztf_cands, tess_cands = [], []
    for sid, r in all_rows.items():
        if is_known_variable_name(r.get("other_names", "")):
            continue
        ra, dec = flt(r, "raj2000"), flt(r, "dej2000")
        vmag, amp, per = flt(r, "mean_vmag"), flt(r, "amplitude"), flt(r, "period")
        if None in (ra, dec, vmag, amp) or amp < 0.10: continue
        if per is not None and per < 20.0: continue
        w1, ew1 = flt(r, "w1_mag"), flt(r, "e_w1_mag")
        w2, ew2 = flt(r, "w2_mag"), flt(r, "e_w2_mag")
        w3, ew3 = flt(r, "w3_mag"), flt(r, "e_w3_mag")
        w4, ew4 = flt(r, "w4_mag"), flt(r, "e_w4_mag")
        if None in (w1, w2, ew1, ew2) or ew1 > 0.08 or ew2 > 0.08: continue
        w1_w2 = w1 - w2
        if not (-0.15 <= w1_w2 <= 0.20): continue
        w1_w3 = (w1 - w3) if w3 is not None else None
        w1_w4 = (w1 - w4) if (w4 is not None and ew4 is not None and ew4 < 0.35) else None
        if ew3 is not None and ew3 < 0.35:
            if w1_w3 is None or not (-0.35 <= w1_w3 < 0.30): continue
            w3_st = "DETECTED"
        else:
            if w1_w3 is not None and w1_w3 > 1.0: continue
            w3_st = "UPPER_LIM"
        if w1_w4 is not None and w1_w4 >= 0.50: continue
        plx, plx_snr = flt(r, "parallax"), flt(r, "parallax_over_error")
        gmag, bprp, ruwe = flt(r, "phot_g_mean_mag"), flt(r, "bp_rp"), flt(r, "ruwe")
        if None in (plx, plx_snr, gmag, bprp) or plx <= 0.2 or plx_snr < 10.0: continue
        if ruwe is not None and ruwe > 1.5: continue
        if not (0.3 <= bprp <= 2.5): continue
        mg = gmag + 5.0 * math.log10(plx) - 10.0
        dmg = mg - ms_mg(bprp)
        if not (-1.8 <= dmg <= 1.5): continue

        c = {
            "source_id": sid, "asassn_name": r["asassn_name"], "other_names": r.get("other_names", ""),
            "vtype": r["variable_type"], "ra": ra, "dec": dec, "mean_vmag": vmag, "amplitude": amp,
            "period": per, "edr3_id": r.get("edr3_source_id", ""), "tic_id": r.get("tic_id", ""),
            "gmag": gmag, "bp_rp": bprp, "parallax": plx, "M_G": round(mg, 2), "dM_G_MS": round(dmg, 2),
            "ruwe": ruwe, "w1_w2": round(w1_w2, 3),
            "w1_w3": round(w1_w3, 3) if w1_w3 is not None else None,
            "w1_w4": round(w1_w4, 3) if w1_w4 is not None else None, "w3_status": w3_st,
        }
        if vmag < 12.8 and c["tic_id"]:
            tess_cands.append(c)
        if dec > -28.0 and vmag >= 12.0:
            ztf_cands.append(c)

    print(f"Wave 2 MS zero-IR candidates: {len(tess_cands)} for TESS, {len(ztf_cands)} for ZTF")

    tess_out = []
    if tess_cands:
        with ThreadPoolExecutor(max_workers=6) as ex:
            for fut in as_completed([ex.submit(inspect_tess_star, c) for c in tess_cands[:40]]):
                tess_out.append(fut.result())

    ztf_out = []
    if ztf_cands:
        with ThreadPoolExecutor(max_workers=8) as ex:
            for fut in as_completed([ex.submit(analyze_ztf_one, c) for c in ztf_cands[:60]]):
                ztf_out.append(fut.result())

    with open("/tmp/cosmic-hunt-3-dippers/wave2_results.json", "w") as f:
        json.dump({"tess": tess_out, "ztf": ztf_out}, f, indent=2)

    print(f"\n=== Wave 2 TESS ({len(tess_out)}) top dippers (dip >= 3%, sk > 1) ===")
    for c in tess_out:
        secs = (c.get("tess") or {}).get("sectors") or []
        if not secs: continue
        s = max(secs, key=lambda x: x["max_dip_pct"])
        if s["max_dip_pct"] >= 3.0 and s["skew"] > 1.0:
            print(f"  {c['asassn_name']} ({c['other_names']}) {c['tic_id']} V={c['mean_vmag']:.2f} M_G={c['M_G']} W1-W3={c['w1_w3']} | TESS({s['prov']}): dip={s['max_dip_pct']:.2f}% br={s['max_br_pct']:.2f}% sk={s['skew']:+.2f} n={s['n_dip']}/{s['n_br']} centR={s['cent_corr']:.2f} P={s['ls_P']}({s['ls_pow']:.2f})")

    print(f"\n=== Wave 2 ZTF ({len(ztf_out)}) clean unvetoed dippers (score > 0) ===")
    ztf_out.sort(key=lambda x: x.get("dipper_score", 0.0), reverse=True)
    for r in [x for x in ztf_out if x.get("dipper_score", 0.0) > 0][:15]:
        zg, zr = r.get("ztf", {}).get("zg", {}), r.get("ztf", {}).get("zr", {})
        print(f"  score={r['dipper_score']:5.2f} | {r['asassn_name']} ({r['other_names']}) V={r['mean_vmag']:.2f} M_G={r['M_G']} W1-W3={r['w1_w3']} | zg: sk={zg.get('skew')} dp={zg.get('max_dip')} n={zg.get('n_dip5')}/{zg.get('n_br5')} P={zg.get('ls_P')}({zg.get('ls_pow')}) | zr: sk={zr.get('skew')} dp={zr.get('max_dip')} n={zr.get('n_dip5')}/{zr.get('n_br5')} P={zr.get('ls_P')}({zr.get('ls_pow')})")
    print(f"Wave 2 done in {time.time()-t0:.1f}s")

if __name__ == "__main__":
    main()
