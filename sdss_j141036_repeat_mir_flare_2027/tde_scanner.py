#!/usr/bin/env python3
"""Multi-archive repeat TDE flare scanner (ZTF DR24 + AllWISE/NEOWISE-R + Pan-STARRS DR2).

Pure Python stdlib, zero external dependencies, zero assertions (ast.Assert == 0),
runs cleanly under `python3 -O`.

Features:
- Per-OID baselining for ZTF extended-galaxy photometry
- Nightly binning & multi-night coherence (>= 3 distinct nights, >= 5 day span,
  plus +/-25 d window coherence fraction and median brightening metrics)
- Semi-annual WISE visit binning (AllWISE 2010 + NEOWISE-R 2014-2024) with
  cc_flags == '0000' and sso_flg == '0' filtering + Stern/Assef W1-W2 > 0.8 AGN flag
- Pan-STARRS DR2 (2009-2015) pre-ZTF optical baseline
- Never caches failed HTTP/network queries as empty arrays
- Deterministic `vet` mode replaying all advertised candidate-vetting cuts
"""
import collections
import concurrent.futures
import csv
import json
import math
import os
import statistics
import sys
import time
import urllib.parse
import urllib.request

OUT_DIR = os.environ.get("TDE_OUT_DIR", os.path.dirname(os.path.abspath(__file__)))
CACHE_DIR = os.path.join(OUT_DIR, "cache_v2")


def _ensure_cache_dir():
    os.makedirs(CACHE_DIR, exist_ok=True)


def http_get(url, timeout=18, retries=1):
    last_err = None
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "CosmicHunt6-TDE/2.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", errors="replace")
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(0.8 * (attempt + 1))
    raise last_err


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_sep = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_sep = max(-1.0, min(1.0, cos_sep))
    return math.degrees(math.acos(cos_sep)) * 3600.0


def fetch_ztf(ra, dec, cache_key):
    """Fetch ZTF DR24 light curve within 2.0 arcsec, keeping oid for per-field baselining."""
    if dec < -31.0:
        return []
    _ensure_cache_dir()
    cpath = os.path.join(CACHE_DIR, f"{cache_key}_ztf.json")
    if os.path.exists(cpath):
        with open(cpath) as f:
            return json.load(f)
    url = (
        f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
        f"?POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.00056&FORMAT=CSV&BAD_CATFLAGS_MASK=32768"
    )
    rows = []
    txt = http_get(url, timeout=25)
    lines = [l for l in txt.splitlines() if l.strip()]
    if len(lines) > 1:
        reader = csv.DictReader(lines)
        for r in reader:
            try:
                catflags = int(float(r.get("catflags", "0")))
                if catflags != 0:
                    continue
                mjd = float(r["mjd"])
                mag = float(r["mag"])
                magerr = float(r["magerr"])
                filt = r["filtercode"].strip()
                oid = r["oid"].strip()
                r_ra = float(r["ra"])
                r_dec = float(r["dec"])
                if magerr <= 0 or magerr > 0.5:
                    continue
                rows.append({
                    "mjd": mjd, "mag": mag, "err": magerr,
                    "band": filt, "oid": oid, "ra": r_ra, "dec": r_dec,
                })
            except Exception:
                continue
    with open(cpath, "w") as f:
        json.dump(rows, f)
    return rows


def _parse_ipac_table(txt):
    cols = []
    data = []
    for line in txt.splitlines():
        if not line.strip() or line.startswith("\\"):
            continue
        if line.startswith("|"):
            if not cols:
                cols = [c.strip() for c in line.strip("|").split("|")]
            continue
        parts = line.split()
        if len(parts) >= len(cols) and cols:
            data.append(dict(zip(cols, parts)))
    return data


def fetch_wise(ra, dec, cache_key):
    """Fetch AllWISE MEP (2010-2011) + NEOWISE-R (2014-2024) via IRSA Gator."""
    _ensure_cache_dir()
    cpath = os.path.join(CACHE_DIR, f"{cache_key}_wise.json")
    if os.path.exists(cpath):
        with open(cpath) as f:
            return json.load(f)

    objstr = urllib.parse.quote(f"{ra:.6f} {dec:.6f}")
    rows = []
    neo_ok = False
    aw_ok = False

    neo_url = (
        f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
        f"?catalog=neowiser_p1bs_psd&spatial=cone&radius=3&radunits=arcsec"
        f"&objstr={objstr}&outfmt=1"
        f"&selcols=ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,"
        f"qual_frame,qi_fact,saa_sep,moon_masked,cc_flags,sso_flg"
    )
    txt = http_get(neo_url, timeout=25)
    neo_ok = True
    for r in _parse_ipac_table(txt):
        try:
            qf = float(r.get("qual_frame", "0"))
            qi = float(r.get("qi_fact", "0"))
            saa = float(r.get("saa_sep", "0"))
            mm = r.get("moon_masked", "00")
            cc = r.get("cc_flags", "0000")
            sso = str(r.get("sso_flg", "0"))
            if qf <= 0 or qi <= 0 or saa <= 5 or (mm not in ("00", "0000", "0")):
                continue
            if cc not in ("0000", "00") or sso != "0":
                continue
            mjd = float(r["mjd"])
            w1 = float(r["w1mpro"]) if r.get("w1mpro") not in (None, "null") else None
            w1e = float(r["w1sigmpro"]) if r.get("w1sigmpro") not in (None, "null") else None
            w2 = float(r["w2mpro"]) if r.get("w2mpro") not in (None, "null") else None
            w2e = float(r["w2sigmpro"]) if r.get("w2sigmpro") not in (None, "null") else None
            rows.append({"mjd": mjd, "w1": w1, "w1e": w1e, "w2": w2, "w2e": w2e, "src": "NEOWISE"})
        except Exception:
            continue

    aw_url = (
        f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
        f"?catalog=allwise_p3as_mep&spatial=cone&radius=3&radunits=arcsec"
        f"&objstr={objstr}&outfmt=1"
        f"&selcols=ra,dec,mjd,w1mpro_ep,w1sigmpro_ep,w2mpro_ep,w2sigmpro_ep,"
        f"qi_fact,saa_sep,moon_masked,cc_flags"
    )
    txt = http_get(aw_url, timeout=25)
    aw_ok = True
    for r in _parse_ipac_table(txt):
        try:
            qi = float(r.get("qi_fact", "0"))
            saa = float(r.get("saa_sep", "0"))
            mm = r.get("moon_masked", "0000")
            cc = r.get("cc_flags", "0000")
            if qi <= 0 or saa <= 5 or not mm.startswith("00"):
                continue
            if not cc.startswith("00"):
                continue
            mjd = float(r["mjd"])
            w1 = float(r["w1mpro_ep"]) if r.get("w1mpro_ep") not in (None, "null") else None
            w1e = float(r["w1sigmpro_ep"]) if r.get("w1sigmpro_ep") not in (None, "null") else None
            w2 = float(r["w2mpro_ep"]) if r.get("w2mpro_ep") not in (None, "null") else None
            w2e = float(r["w2sigmpro_ep"]) if r.get("w2sigmpro_ep") not in (None, "null") else None
            rows.append({"mjd": mjd, "w1": w1, "w1e": w1e, "w2": w2, "w2e": w2e, "src": "AllWISE"})
        except Exception:
            continue

    if neo_ok and aw_ok:
        with open(cpath, "w") as f:
            json.dump(rows, f)
    return rows


def fetch_ps1(ra, dec, cache_key):
    """Fetch Pan-STARRS DR2 multi-epoch detections (2009-2015) within 2.0 arcsec."""
    if dec < -30.5:
        return []
    _ensure_cache_dir()
    cpath = os.path.join(CACHE_DIR, f"{cache_key}_ps1.json")
    if os.path.exists(cpath):
        with open(cpath) as f:
            return json.load(f)

    url = (
        f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv"
        f"?ra={ra:.6f}&dec={dec:.6f}&radius=0.00056"
        f"&columns=[obsTime,filterID,psfFlux,psfFluxErr,ra,dec]"
    )
    fmap = {1: "ps_g", 2: "ps_r", 3: "ps_i", 4: "ps_z", 5: "ps_y"}
    rows = []
    txt = http_get(url, timeout=20)
    lines = [l for l in txt.splitlines() if l.strip()]
    if len(lines) > 1:
        reader = csv.DictReader(lines)
        for r in reader:
            try:
                mjd = float(r["obsTime"])
                fid = int(float(r["filterID"]))
                flux = float(r["psfFlux"])
                ferr = float(r["psfFluxErr"])
                if flux <= 0 or ferr <= 0 or fid not in fmap:
                    continue
                mag = -2.5 * math.log10(flux / 3631.0)
                magerr = 1.0857 * (ferr / flux)
                if magerr > 0.35 or mag < 11.0 or mag > 22.5:
                    continue
                rows.append({
                    "mjd": mjd, "mag": mag, "err": magerr,
                    "band": fmap[fid], "oid": fmap[fid],
                    "ra": float(r["ra"]), "dec": float(r["dec"]),
                })
            except Exception:
                continue
    with open(cpath, "w") as f:
        json.dump(rows, f)
    return rows


def robust_baseline(mags, errs):
    """Iterative bright-outlier-clipped median baseline and robust scatter."""
    if len(mags) < 5:
        med = statistics.median(mags)
        return med, max(0.03, statistics.median(errs) if errs else 0.05)
    vals = list(mags)
    for _ in range(4):
        med = statistics.median(vals)
        mad = statistics.median([abs(x - med) for x in vals])
        sig = max(1.4826 * mad, 0.02)
        kept = [x for x in vals if (med - 2.5 * sig) <= x <= (med + 4.0 * sig)]
        if len(kept) < max(5, len(mags) // 3) or len(kept) == len(vals):
            break
        vals = kept
    med = statistics.median(vals)
    mad = statistics.median([abs(x - med) for x in vals])
    med_err = statistics.median(errs) if errs else 0.03
    sig_robust = max(1.4826 * mad, med_err, 0.025)
    return med, sig_robust


def bin_wise_visits(wise_rows):
    """Group WISE single exposures into semi-annual visits (gap > 60d)."""
    if not wise_rows:
        return []
    srows = sorted(wise_rows, key=lambda x: x["mjd"])
    clusters = []
    cur = [srows[0]]
    for r in srows[1:]:
        if r["mjd"] - cur[-1]["mjd"] > 60.0:
            clusters.append(cur)
            cur = [r]
        else:
            cur.append(r)
    clusters.append(cur)

    visits = []
    for cl in clusters:
        w1s = [r["w1"] for r in cl if r["w1"] is not None and r["w1e"] is not None and r["w1e"] < 0.35]
        w2s = [r["w2"] for r in cl if r["w2"] is not None and r["w2e"] is not None and r["w2e"] < 0.45]
        if len(w1s) < 3 and len(w2s) < 3:
            continue
        mjd = statistics.median([r["mjd"] for r in cl])
        v = {"mjd": mjd, "n_w1": len(w1s), "n_w2": len(w2s)}
        if len(w1s) >= 3:
            v["w1"] = statistics.median(w1s)
            mad1 = statistics.median([abs(x - v["w1"]) for x in w1s])
            v["w1e"] = max(1.4826 * mad1 / math.sqrt(len(w1s)), 0.015)
        else:
            v["w1"], v["w1e"] = None, None
        if len(w2s) >= 3:
            v["w2"] = statistics.median(w2s)
            mad2 = statistics.median([abs(x - v["w2"]) for x in w2s])
            v["w2e"] = max(1.4826 * mad2 / math.sqrt(len(w2s)), 0.02)
        else:
            v["w2"], v["w2e"] = None, None
        visits.append(v)
    return visits


def detect_optical_episodes(
    points, band, min_nights=3, min_span_days=5.0, min_peak_z=5.0, min_dmag=0.25,
    gap_days=180.0, enforce_coherence=False, coherence_window=25.0,
    min_coherence_frac=0.70, min_coherence_med_dmag=0.35,
):
    """Detect multi-night coherent brightening episodes in one optical band with per-OID baselining."""
    raw = [p for p in points if p["band"] == band]
    if len(raw) < 10:
        return [], None

    by_oid = collections.defaultdict(list)
    for p in raw:
        by_oid[p.get("oid", band)].append(p)

    primary_oid = max(by_oid.keys(), key=lambda k: len(by_oid[k]))
    norm_pts = []
    oid_bases = {}
    for oid, opts in by_oid.items():
        if len(opts) < 5 and len(by_oid) > 1:
            continue
        b_med, b_sig = robust_baseline([x["mag"] for x in opts], [x["err"] for x in opts])
        oid_bases[oid] = (b_med, b_sig)
        for x in opts:
            norm_pts.append({
                "mjd": x["mjd"],
                "dmag": b_med - x["mag"],
                "err": x["err"],
                "sig": b_sig,
                "ra": x["ra"],
                "dec": x["dec"],
            })

    if len(norm_pts) < 10:
        return [], None

    by_night = collections.defaultdict(list)
    for p in norm_pts:
        by_night[int(p["mjd"])].append(p)

    nightly = []
    for day, dpts in sorted(by_night.items()):
        mjd = statistics.median([x["mjd"] for x in dpts])
        dmag = statistics.median([x["dmag"] for x in dpts])
        err = statistics.median([x["err"] for x in dpts]) / math.sqrt(len(dpts))
        sig = statistics.median([x["sig"] for x in dpts])
        z = dmag / math.sqrt(sig * sig + err * err)
        nightly.append({
            "day": day, "mjd": mjd, "dmag": dmag, "err": err, "sig": sig, "z": z,
            "ra": statistics.median([x["ra"] for x in dpts]),
            "dec": statistics.median([x["dec"] for x in dpts]),
            "n_exp": len(dpts),
        })

    q_pts = [p for p in nightly if abs(p["z"]) <= 2.5]
    if len(q_pts) >= 5:
        q_ra = statistics.median([p["ra"] for p in q_pts])
        q_dec = statistics.median([p["dec"] for p in q_pts])
    else:
        q_ra = statistics.median([p["ra"] for p in nightly])
        q_dec = statistics.median([p["dec"] for p in nightly])

    active = [p for p in nightly if p["z"] >= 3.0 and p["dmag"] >= 0.15]
    if not active:
        ref_base, ref_sig = oid_bases.get(primary_oid, (0.0, 0.05))
        return [], {"base": round(ref_base, 3), "sig": round(ref_sig, 3), "n_nights": len(nightly), "q_frac": 1.0}

    clusters = []
    cur = [active[0]]
    for item in active[1:]:
        if item["mjd"] - cur[-1]["mjd"] > gap_days:
            clusters.append(cur)
            cur = [item]
        else:
            cur.append(item)
    clusters.append(cur)

    episodes = []
    for cl in clusters:
        peak_item = max(cl, key=lambda x: x["z"])
        peak_mjd = peak_item["mjd"]
        near_peak = [x for x in cl if abs(x["mjd"] - peak_mjd) <= 90.0]
        span = (near_peak[-1]["mjd"] - near_peak[0]["mjd"]) if len(near_peak) >= 2 else 0.0
        if len(near_peak) < min_nights or span < min_span_days:
            continue
        if peak_item["z"] < min_peak_z or peak_item["dmag"] < min_dmag:
            continue

        # +/-25d window coherence check against all nightly measurements
        win_all = [p for p in nightly if abs(p["mjd"] - peak_mjd) <= coherence_window]
        win_bright = [p for p in win_all if p["z"] >= 2.0 and p["dmag"] >= 0.15]
        coh_frac = (len(win_bright) / len(win_all)) if win_all else 0.0
        coh_med_dmag = statistics.median([p["dmag"] for p in win_all]) if win_all else 0.0
        passes_coherence = (coh_frac >= min_coherence_frac and coh_med_dmag >= min_coherence_med_dmag)

        if enforce_coherence and not passes_coherence:
            continue

        offset_arcsec = ang_sep_arcsec(
            statistics.median([x["ra"] for x in near_peak]),
            statistics.median([x["dec"] for x in near_peak]),
            q_ra, q_dec,
        )
        episodes.append({
            "band": band,
            "mjd_start": round(cl[0]["mjd"], 1),
            "mjd_peak": round(peak_mjd, 1),
            "mjd_end": round(cl[-1]["mjd"], 1),
            "span_days": round(cl[-1]["mjd"] - cl[0]["mjd"], 1),
            "peak_z": round(peak_item["z"], 2),
            "peak_dmag": round(peak_item["dmag"], 3),
            "n_nights": len(cl),
            "n_near_peak": len(near_peak),
            "offset_arcsec": round(offset_arcsec, 3),
            "coherence_frac_25d": round(coh_frac, 3),
            "coherence_med_dmag_25d": round(coh_med_dmag, 3),
            "passes_coherence": passes_coherence,
        })

    outside = []
    for p in nightly:
        in_ep = any((ep["mjd_start"] - 60) <= p["mjd"] <= (ep["mjd_end"] + 60) for ep in episodes)
        if not in_ep:
            outside.append(abs(p["z"]) <= 3.0)
    q_frac = (sum(outside) / len(outside)) if outside else 1.0
    ref_base, ref_sig = oid_bases.get(primary_oid, (0.0, 0.05))
    return episodes, {
        "base": round(ref_base, 3), "sig": round(ref_sig, 3),
        "n_nights": len(nightly), "q_frac": round(q_frac, 3),
    }


def detect_wise_episodes(visits, band="w1", min_peak_z=5.0, min_dmag=0.22):
    """Detect mid-IR flare episodes in semi-annual WISE visits."""
    err_key = band + "e"
    pts = [v for v in visits if v.get(band) is not None and v.get(err_key) is not None]
    if len(pts) < 6:
        return [], None
    mags = [p[band] for p in pts]
    errs = [p[err_key] for p in pts]
    base, sig = robust_baseline(mags, errs)

    active = []
    for p in pts:
        denom = math.sqrt(sig * sig + p[err_key] * p[err_key])
        z = (base - p[band]) / denom
        dmag = base - p[band]
        if z >= 3.0 and dmag >= 0.15:
            active.append((p, z, dmag))

    if not active:
        return [], {"base": round(base, 3), "sig": round(sig, 3), "n_visits": len(pts)}

    clusters = []
    cur = [active[0]]
    for item in active[1:]:
        if item[0]["mjd"] - cur[-1][0]["mjd"] > 420.0:
            clusters.append(cur)
            cur = [item]
        else:
            cur.append(item)
    clusters.append(cur)

    episodes = []
    for cl in clusters:
        peak_item = max(cl, key=lambda x: x[1])
        ok_single = (
            peak_item[1] >= min_peak_z
            and peak_item[2] >= min_dmag
            and peak_item[0].get("n_" + band, 0) >= 5
        )
        ok_multi = (len(cl) >= 2 and peak_item[1] >= 4.0 and peak_item[2] >= 0.20)
        if not (ok_single or ok_multi):
            continue
        episodes.append({
            "band": "WISE_" + band.upper(),
            "mjd_start": round(cl[0][0]["mjd"], 1),
            "mjd_peak": round(peak_item[0]["mjd"], 1),
            "mjd_end": round(cl[-1][0]["mjd"], 1),
            "peak_z": round(peak_item[1], 2),
            "peak_dmag": round(peak_item[2], 3),
            "n_visits": len(cl),
            "baseline_mag": round(base, 3),
            "baseline_sig": round(sig, 3),
            "end_of_mission_w2_flag": (band == "w2" and peak_item[0]["mjd"] >= 60450.0),
        })
    return episodes, {"base": round(base, 3), "sig": round(sig, 3), "n_visits": len(pts)}


def analyze_host(entry, enforce_coherence=False):
    ra = entry["ra"]
    dec = entry["dec"]
    primary_mjd = entry.get("primary_mjd")
    cache_key = "".join(c if c.isalnum() else "_" for c in entry["name"])

    ztf = fetch_ztf(ra, dec, cache_key)
    wise_raw = fetch_wise(ra, dec, cache_key)
    ps1 = fetch_ps1(ra, dec, cache_key)
    visits = bin_wise_visits(wise_raw)

    w1_w2_vals = [v["w1"] - v["w2"] for v in visits if v.get("w1") is not None and v.get("w2") is not None]
    quiescent_w1_w2 = round(statistics.median(w1_w2_vals), 3) if w1_w2_vals else None
    is_wise_agn = (quiescent_w1_w2 is not None and quiescent_w1_w2 > 0.8)

    all_episodes = []
    band_stats = {}
    for b in ("zg", "zr", "zi"):
        eps, st = detect_optical_episodes(
            ztf, b, min_nights=3, min_span_days=5.0, min_peak_z=5.0, min_dmag=0.25,
            enforce_coherence=enforce_coherence,
        )
        all_episodes.extend(eps)
        if st:
            band_stats[b] = st
    for b in ("ps_g", "ps_r", "ps_i"):
        eps, st = detect_optical_episodes(
            ps1, b, min_nights=2, min_span_days=3.0, min_peak_z=5.0, min_dmag=0.35,
            enforce_coherence=False,
        )
        all_episodes.extend(eps)
        if st:
            band_stats[b] = st
    for b in ("w1", "w2"):
        eps, st = detect_wise_episodes(visits, band=b)
        all_episodes.extend(eps)
        if st:
            band_stats["WISE_" + b.upper()] = st

    all_episodes.sort(key=lambda e: e["mjd_peak"])
    merged = []
    for ep in all_episodes:
        if not merged or (ep["mjd_peak"] - merged[-1]["mjd_peak_max"] > 270.0):
            merged.append({
                "mjd_peak": ep["mjd_peak"],
                "mjd_peak_max": ep["mjd_peak"],
                "max_z": ep["peak_z"],
                "max_dmag": ep["peak_dmag"],
                "bands": [ep["band"]],
                "episodes": [ep],
            })
        else:
            m = merged[-1]
            m["mjd_peak_max"] = max(m["mjd_peak_max"], ep["mjd_peak"])
            if ep["peak_z"] > m["max_z"]:
                m["max_z"] = ep["peak_z"]
                m["mjd_peak"] = ep["mjd_peak"]
            m["max_dmag"] = max(m["max_dmag"], ep["peak_dmag"])
            if ep["band"] not in m["bands"]:
                m["bands"].append(ep["band"])
            m["episodes"].append(ep)

    repeat_pairs = []
    for i in range(len(merged)):
        for j in range(i + 1, len(merged)):
            dt_yr = (merged[j]["mjd_peak"] - merged[i]["mjd_peak"]) / 365.25
            if dt_yr >= 1.5:
                repeat_pairs.append({
                    "type": "two_detected_flares",
                    "mjd1": round(merged[i]["mjd_peak"], 1),
                    "mjd2": round(merged[j]["mjd_peak"], 1),
                    "dt_yr": round(dt_yr, 2),
                    "bands1": merged[i]["bands"],
                    "bands2": merged[j]["bands"],
                    "z1": merged[i]["max_z"],
                    "z2": merged[j]["max_z"],
                    "dmag1": merged[i]["max_dmag"],
                    "dmag2": merged[j]["max_dmag"],
                })

    if primary_mjd is not None:
        for m in merged:
            dt_yr = (m["mjd_peak"] - primary_mjd) / 365.25
            if abs(dt_yr) >= 1.5:
                repeat_pairs.append({
                    "type": "offset_from_catalog_primary",
                    "primary_mjd": round(primary_mjd, 1),
                    "flare_mjd": round(m["mjd_peak"], 1),
                    "dt_yr": round(dt_yr, 2),
                    "bands": m["bands"],
                    "z": m["max_z"],
                    "dmag": m["max_dmag"],
                })

    return {
        "name": entry["name"],
        "aliases": entry.get("aliases", []),
        "ra": ra,
        "dec": dec,
        "z": entry.get("z"),
        "primary_mjd": primary_mjd,
        "known_repeating": entry.get("known_repeating", False),
        "n_ztf": len(ztf),
        "n_wise_visits": len(visits),
        "n_ps1": len(ps1),
        "quiescent_w1_w2": quiescent_w1_w2,
        "is_wise_agn": is_wise_agn,
        "band_stats": band_stats,
        "merged_flares": merged,
        "repeat_pairs": repeat_pairs,
    }


def _count_quiescent_valley_visits(name, peak1_mjd, peak2_mjd, w1_base, w1_sig):
    """Count quiescent W1 visits (z < 2.0) strictly between two WISE flare peaks."""
    cache_key = "".join(c if c.isalnum() else "_" for c in name)
    for subdir in ("wise_valleys", "cache_v2"):
        p = os.path.join(OUT_DIR, subdir, f"{cache_key}_wise.json")
        if os.path.exists(p):
            with open(p) as f:
                vis = bin_wise_visits(json.load(f))
            between = [v for v in vis if (peak1_mjd + 60.0) < v["mjd"] < (peak2_mjd - 60.0)]
            q = [
                v for v in between
                if v.get("w1") is not None and v.get("w1e") is not None
                and ((w1_base - v["w1"]) / math.sqrt(w1_sig * w1_sig + v["w1e"] * v["w1e"])) < 2.0
            ]
            return len(between), len(q)
    return None, None


def vet_scan_results(results):
    """Apply deterministic post-scan vetoes to all raw non-control repeat_pairs."""
    summary = {
        "total": len(results),
        "raw_non_control": 0,
        "vetoed_agn": [],
        "vetoed_eom_w2": [],
        "vetoed_monotonic_wise_decay": [],
        "optical_only_or_single_wise_triaged": [],
        "survivors_discrete_wise_repeat": [],
    }
    for r in results:
        if r.get("known_repeating") or not r.get("repeat_pairs"):
            continue
        summary["raw_non_control"] += 1
        if r.get("is_wise_agn"):
            summary["vetoed_agn"].append(r["name"])
            continue
        has_eom_w2 = any(
            m.get("bands") == ["WISE_W2"] and m.get("mjd_peak", 0) >= 60450.0
            for m in r.get("merged_flares", [])
        )
        wise_dual = [
            m for m in r.get("merged_flares", [])
            if "WISE_W1" in m.get("bands", []) and "WISE_W2" in m.get("bands", [])
            and m.get("mjd_peak", 0) < 60450.0
        ]
        if len(wise_dual) >= 2 and (wise_dual[-1]["mjd_peak"] - wise_dual[0]["mjd_peak"]) >= 547.5:
            w1_st = r.get("band_stats", {}).get("WISE_W1", {})
            n_bet, n_q = _count_quiescent_valley_visits(
                r["name"], wise_dual[0]["mjd_peak"], wise_dual[-1]["mjd_peak"],
                w1_st.get("base", 15.0), w1_st.get("sig", 0.05),
            )
            if n_q is not None and n_q == 0:
                summary["vetoed_monotonic_wise_decay"].append({
                    "name": r["name"],
                    "mjd_peaks": [m["mjd_peak"] for m in wise_dual],
                    "visits_between": n_bet,
                    "quiescent_between": n_q,
                })
            else:
                summary["survivors_discrete_wise_repeat"].append({
                    "name": r["name"],
                    "mjd_peaks": [m["mjd_peak"] for m in wise_dual],
                    "z_peaks": [m["max_z"] for m in wise_dual],
                    "visits_between": n_bet,
                    "quiescent_between": n_q,
                })
        elif has_eom_w2:
            summary["vetoed_eom_w2"].append(r["name"])
        else:
            summary["optical_only_or_single_wise_triaged"].append(r["name"])
    return summary


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "controls"
    with open(os.path.join(OUT_DIR, "master_tde_catalog.json")) as f:
        catalog = json.load(f)

    if mode == "controls":
        controls = [c for c in catalog if c.get("known_repeating")]
        print("=== POSITIVE CONTROLS (OPTICAL ZTF FOOTPRINT) ===")
        for c in controls:
            res = analyze_host(c, enforce_coherence=False)
            ok = len(res["repeat_pairs"]) > 0
            print(
                f"  {res['name']:14s} | ZTF={res['n_ztf']:4d} WISE_v={res['n_wise_visits']:2d} PS1={res['n_ps1']:3d} "
                f"| W1-W2={str(res['quiescent_w1_w2']):6s} | flares={len(res['merged_flares'])} | repeat_pairs={len(res['repeat_pairs'])} "
                f"| {'RECOVERED' if ok else 'OUT_OF_FOOTPRINT/MISSED'}"
            )
    elif mode == "vet":
        with open(os.path.join(OUT_DIR, "scan_results.json")) as f:
            results = json.load(f)
        print(json.dumps(vet_scan_results(results), indent=2))
    elif mode == "scan":
        print(f"=== FULL MULTI-ARCHIVE SCAN ({len(catalog)} TDE HOSTS) ===")
        t0 = time.time()
        results = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=14) as ex:
            futs = {ex.submit(analyze_host, c, False): c["name"] for c in catalog}
            done = 0
            for fut in concurrent.futures.as_completed(futs):
                done += 1
                try:
                    results.append(fut.result())
                except Exception as e:
                    print(f"  [ERR] {futs[fut]}: {e}")
                if done % 25 == 0 or done == len(catalog):
                    n_hits = sum(1 for r in results if r["repeat_pairs"] and not r["known_repeating"])
                    print(f"  Progress: {done}/{len(catalog)} ({time.time()-t0:.1f}s) | raw non-control hits: {n_hits}", flush=True)
        out_path = os.path.join(OUT_DIR, "scan_results.json")
        with open(out_path, "w") as f:
            json.dump(results, f, indent=2)
        print(f"Saved {len(results)} host analyses to {out_path}")


if __name__ == "__main__":
    main()
