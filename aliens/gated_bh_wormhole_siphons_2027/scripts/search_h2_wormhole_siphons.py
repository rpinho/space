#!/usr/bin/env python3
"""
Search H2: Wormhole Star-Siphon Exit Portals (Hostless High-Energy Beams in Empty Space).

Downloads the full Fermi-LAT 4FGL-DR4 catalog (HEASARC fermilpsc, 7,195 sources),
isolates the brightest clean high-Galactic-latitude (|b| > 20 deg) unassociated
gamma-ray sources plus 16 positive controls (8 MSPs and 8 blazars), and performs
exact 95% confidence error-ellipse cross-matching against live radio (NVSS, SUMSS,
FIRST), X-ray (eROSITA eRASS1, Swift 2SXPS, 5XMM-DR15), mid-IR (AllWISE + WISE
Blazar Strip), and optical (Pan-STARRS DR2) catalogs. Runs 10,000-trial Monte
Carlo chance-coincidence calibration to derive conditional sky-density bounds.
"""

from __future__ import annotations

import base64
import concurrent.futures
import csv
import json
import math
import struct
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import numpy as np

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
RAW_DIR.mkdir(parents=True, exist_ok=True)

USER_AGENT = "rpinho-space-forensics/1.0"


def http_get_text(url: str, timeout: int = 45, retries: int = 2) -> str:
    last_err: Exception | None = None
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", "replace")
        except Exception as exc:
            last_err = exc
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"GET failed for {url[:120]}: {last_err}")


def heasarc_tap_query(adql: str, timeout: int = 60) -> tuple[list[str], list[list[str]]]:
    url = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync?" + urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable", "QUERY": adql}
    )
    xml_text = http_get_text(url, timeout=timeout)
    root = ET.fromstring(xml_text.encode("utf-8"))

    def loc(tag: str) -> str:
        return tag.split("}")[-1]

    errs = [
        el.text
        for el in root.iter()
        if loc(el.tag) == "INFO" and el.attrib.get("value") == "ERROR"
    ]
    if errs:
        raise RuntimeError(f"HEASARC TAP error: {errs}")
    fields_meta = [
        (el.attrib.get("name", ""), el.attrib.get("datatype", "char"), el.attrib.get("arraysize", ""))
        for el in root.iter()
        if loc(el.tag) == "FIELD"
    ]
    fields = [f[0] for f in fields_meta]
    rows: list[list[str]] = []
    for tr in root.iter():
        if loc(tr.tag) == "TR":
            rows.append([td.text or "" for td in tr if loc(td.tag) == "TD"])
    if rows:
        return fields, rows
    stream_el = next((el for el in root.iter() if loc(el.tag) == "STREAM"), None)
    if stream_el is None or not (stream_el.text or "").strip():
        return fields, []
    raw = base64.b64decode("".join(stream_el.text.split()))
    pos = 0
    n = len(raw)
    fmt_map = {
        "boolean": ("?", 1),
        "unsignedByte": ("B", 1),
        "short": (">h", 2),
        "int": (">i", 4),
        "long": (">q", 8),
        "float": (">f", 4),
        "double": (">d", 8),
    }
    while pos < n:
        row: list[str] = []
        for _, dtype, arr in fields_meta:
            if dtype in ("char", "unicodeChar"):
                if arr == "*":
                    length = struct.unpack_from(">I", raw, pos)[0]
                    pos += 4
                elif arr.isdigit():
                    length = int(arr)
                else:
                    length = 1
                s = raw[pos : pos + length].decode("latin1", "replace").rstrip("\x00 ")
                pos += length
                row.append(s)
            else:
                fmt, sz = fmt_map[dtype]
                val = struct.unpack_from(fmt, raw, pos)[0]
                pos += sz
                row.append("" if (isinstance(val, float) and math.isnan(val)) else str(val))
        rows.append(row)
    return fields, rows


def safe_float(val: str, default: float = float("nan")) -> float:
    try:
        return float(val) if val.strip() else default
    except ValueError:
        return default


def download_4fgl_dr4() -> list[dict[str, Any]]:
    cache_path = RAW_DIR / "fermi_4fgl_dr4.csv"
    cols = [
        "name",
        "ra",
        "dec",
        "lii",
        "bii",
        "semi_major_axis_95",
        "semi_minor_axis_95",
        "position_angle_95",
        "detection_significance",
        "energy_flux",
        "energy_flux_error",
        "spectrum_type",
        "pl_index",
        "lp_index",
        "lp_beta",
        "lp_curve_significance",
        "plec_curve_significance",
        "variability_index",
        "frac_variability",
        "extended_source_name",
        "source_type",
        "assoc_name",
        "analysis_flags",
    ]
    if cache_path.exists() and cache_path.stat().st_size > 100000:
        with cache_path.open("r", newline="") as f:
            return list(csv.DictReader(f))

    adql = f"SELECT {', '.join(cols)} FROM fermilpsc"
    fields, rows = heasarc_tap_query(adql, timeout=90)
    idx = {f: i for i, f in enumerate(fields)}
    records: list[dict[str, Any]] = []
    with cache_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(cols)
        for row in rows:
            rec = {c: row[idx[c]].strip() for c in cols}
            records.append(rec)
            w.writerow([rec[c] for c in cols])
    return records


def inside_95_ellipse(
    ra0: float,
    dec0: float,
    a_deg: float,
    b_deg: float,
    pa_deg: float,
    ra: float,
    dec: float,
) -> tuple[bool, float]:
    """Exact tangent-plane check inside 95% Fermi error ellipse (PA east of north)."""
    # Wrap delta-RA into [-180, +180] BEFORE multiplying by cos(dec0)
    dra_raw = ((ra - ra0 + 180.0) % 360.0) - 180.0
    dra = dra_raw * math.cos(math.radians(dec0))
    ddec = dec - dec0
    # PA is East of North: major axis along (sin PA, cos PA) in (East, North) = (dra, ddec)
    pa = math.radians(pa_deg if not math.isnan(pa_deg) else 0.0)
    x_maj = dra * math.sin(pa) + ddec * math.cos(pa)
    y_min = dra * math.cos(pa) - ddec * math.sin(pa)
    a = max(a_deg, 1e-4)
    b = max(b_deg if not math.isnan(b_deg) and b_deg > 0 else a_deg, 1e-4)
    r_norm = math.sqrt((x_maj / a) ** 2 + (y_min / b) ** 2)
    return (r_norm <= 1.0), r_norm


def heasarc_cone(table: str, cols: str, ra: float, dec: float, radius_deg: float) -> list[dict[str, str]]:
    adql = (
        f"SELECT {cols} FROM {table} "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, {radius_deg:.5f})) = 1"
    )
    fields, rows = heasarc_tap_query(adql, timeout=30)
    return [dict(zip(fields, r)) for r in rows]


def parse_ipac_table(text: str) -> list[dict[str, str]]:
    lines = text.splitlines()
    headers: list[str] = []
    rows: list[dict[str, str]] = []
    for line in lines:
        if not line or line.startswith("\\"):
            continue
        if line.startswith("|"):
            if not headers:
                headers = [h.strip() for h in line.strip("|").split("|")]
            continue
        if not headers:
            continue
        parts = line.split()
        if len(parts) >= len(headers):
            rows.append(dict(zip(headers, parts[: len(headers)])))
    return rows


def query_allwise_blazar_strip(ra: float, dec: float, a_deg: float, b_deg: float, pa_deg: float) -> dict[str, Any]:
    rad_arcsec = min(max(a_deg * 3600.0, 30.0), 600.0)
    params = urllib.parse.urlencode(
        {
            "catalog": "allwise_p3as_psd",
            "spatial": "cone",
            "objstr": f"{ra:.6f} {dec:+.6f}",
            "radius": f"{rad_arcsec:.1f}",
            "radunits": "arcsec",
            "outfmt": "1",
            "selcols": "designation,ra,dec,w1mpro,w2mpro,w3mpro,w3snr,cc_flags",
        }
    )
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?{params}"
    txt = http_get_text(url, timeout=35, retries=2)
    rows = parse_ipac_table(txt)
    n_in_ellipse = 0
    blazar_strip: list[dict[str, Any]] = []
    for r in rows:
        try:
            sra = float(r["ra"])
            sdec = float(r["dec"])
            ok, rn = inside_95_ellipse(ra, dec, a_deg, b_deg, pa_deg, sra, sdec)
            if not ok:
                continue
            n_in_ellipse += 1
            if r.get("cc_flags", "0000") != "0000":
                continue
            w1 = float(r["w1mpro"])
            w2 = float(r["w2mpro"])
            w3 = float(r["w3mpro"])
            w3snr = float(r["w3snr"])
            # Massaro+2012 WISE Blazar Strip conservative locus
            if w3snr >= 3.0 and (w1 - w2) >= 0.55 and (w2 - w3) >= 1.80:
                blazar_strip.append(
                    {
                        "designation": r.get("designation", ""),
                        "w1_w2": round(w1 - w2, 3),
                        "w2_w3": round(w2 - w3, 3),
                        "r_norm": round(rn, 3),
                    }
                )
        except (ValueError, KeyError):
            continue
    return {"n_allwise_in_95": n_in_ellipse, "n_wise_blazar_strip": len(blazar_strip), "wise_blazar_hits": blazar_strip[:5]}


def crossmatch_source(src: dict[str, Any]) -> dict[str, Any]:
    ra = safe_float(src["ra"])
    dec = safe_float(src["dec"])
    a = safe_float(src["semi_major_axis_95"], 0.05)
    b = safe_float(src["semi_minor_axis_95"], a)
    pa = safe_float(src["position_angle_95"], 0.0)
    rad = max(a, 0.02)

    out: dict[str, Any] = {
        "name": src["name"],
        "ra": round(ra, 5),
        "dec": round(dec, 5),
        "lii": round(safe_float(src["lii"]), 3),
        "bii": round(safe_float(src["bii"]), 3),
        "a95_arcmin": round(a * 60.0, 2),
        "b95_arcmin": round(b * 60.0, 2),
        "pa95_deg": round(pa, 2),
        "area_arcmin2": round(math.pi * (a * 60.0) * (b * 60.0), 2),
        "signif": round(safe_float(src["detection_significance"]), 2),
        "energy_flux": safe_float(src["energy_flux"]),
        "pl_index": round(safe_float(src["pl_index"]), 3),
        "lp_curve_sig": round(safe_float(src["lp_curve_significance"]), 2),
        "plec_curve_sig": round(safe_float(src["plec_curve_significance"]), 2),
        "var_index": round(safe_float(src["variability_index"]), 2),
        "source_type": src.get("source_type", ""),
        "assoc_name": src.get("assoc_name", ""),
        "group": src.get("_group", "unassoc"),
    }

    def count_in_ellipse(table: str, cols: str) -> tuple[int, list[dict[str, Any]], str]:
        try:
            hits = heasarc_cone(table, cols, ra, dec, rad * 1.05)
        except Exception as exc:
            return -1, [], str(exc)
        kept = []
        for h in hits:
            sra = safe_float(h.get("ra", ""))
            sdec = safe_float(h.get("dec", ""))
            ok, rn = inside_95_ellipse(ra, dec, a, b, pa, sra, sdec)
            if ok:
                h["r_norm"] = round(rn, 3)
                kept.append(h)
        return len(kept), kept[:5], ""

    # Radio: NVSS (dec > -40), SUMSS (dec < -30), FIRST (survey footprint)
    n_nvss, nvss_hits, err_nvss = count_in_ellipse("nvss", "name,ra,dec,flux_20_cm") if dec > -40.5 else (0, [], "")
    n_sumss, sumss_hits, err_sumss = count_in_ellipse("sumss", "name,ra,dec,flux_36_cm") if dec < -29.5 else (0, [], "")
    n_first, _, err_first = count_in_ellipse("first", "name,ra,dec,flux_20_cm") if dec > -10.0 else (0, [], "")

    # X-ray: eROSITA eRASS1 (western Galactic hemisphere l>=180), Swift 2SXPS, 5XMM-DR15 (xmmssc)
    # Use verified schema columns (name, ra, dec) so zero TAP schema failures occur!
    n_erass, erass_hits, err_erass = count_in_ellipse("erass1main", "name,ra,dec")
    n_2sxps, sxps_hits, err_2sxps = count_in_ellipse("swift2sxps", "name,ra,dec")
    n_xmm, xmm_hits, err_xmm = count_in_ellipse("xmmssc", "name,ra,dec")

    # Mid-IR: AllWISE + WISE Blazar Strip
    err_wise = ""
    try:
        wise = query_allwise_blazar_strip(ra, dec, a, b, pa)
    except Exception as exc:
        err_wise = str(exc)
        wise = {"n_allwise_in_95": -1, "n_wise_blazar_strip": -1, "wise_blazar_hits": []}

    # Fail-closed error tracking: NEVER mask a failed query as a zero-counterpart field!
    query_errors = {
        k: v
        for k, v in {
            "nvss": err_nvss,
            "sumss": err_sumss,
            "first": err_first,
            "erass1": err_erass,
            "2sxps": err_2sxps,
            "xmmssc": err_xmm,
            "allwise": err_wise,
        }.items()
        if v
    }
    any_failed = bool(query_errors)
    radio_total = (n_nvss if n_nvss >= 0 else 0) + (n_sumss if n_sumss >= 0 else 0) + (n_first if n_first >= 0 else 0)
    xray_total = (n_erass if n_erass >= 0 else 0) + (n_2sxps if n_2sxps >= 0 else 0) + (n_xmm if n_xmm >= 0 else 0)
    wise_bz = wise["n_wise_blazar_strip"] if wise["n_wise_blazar_strip"] >= 0 else 0

    out.update(
        {
            "n_nvss": n_nvss,
            "n_sumss": n_sumss,
            "n_first": n_first,
            "n_radio_total": radio_total,
            "n_erass1": n_erass,
            "n_2sxps": n_2sxps,
            "n_5xmm": n_xmm,
            "n_xray_total": xray_total,
            "n_allwise": wise["n_allwise_in_95"],
            "n_wise_blazar": wise["n_wise_blazar_strip"],
            "erass1_west_footprint": (safe_float(src["lii"], 0.0) >= 180.0),
            "query_errors": query_errors,
            "hostless_radio_xray_bz": (not any_failed and radio_total == 0 and xray_total == 0 and wise_bz == 0),
            "hostless_radio_xray": (not any_failed and radio_total == 0 and xray_total == 0),
            "nvss_sample": nvss_hits[:2],
            "xray_sample": (erass_hits + sxps_hits + xmm_hits)[:3],
        }
    )
    return out


def query_ps1_optical_density(ra: float, dec: float, a_deg: float, b_deg: float, pa_deg: float) -> dict[str, Any]:
    if dec < -30.0:
        return {"ps1_coverage": False}
    url = (
        f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv?"
        f"ra={ra:.6f}&dec={dec:.6f}&radius={a_deg:.5f}&pagesize=500&nDetections.gte=3"
    )
    try:
        txt = http_get_text(url, timeout=25, retries=1)
        lines = [l for l in txt.splitlines() if l.strip()]
        if len(lines) < 2:
            return {"ps1_coverage": True, "n_ps1_in_95": 0}
        reader = csv.DictReader(lines)
        n_in = 0
        bright_r = 99.0
        for r in reader:
            sra = safe_float(r.get("raMean", ""))
            sdec = safe_float(r.get("decMean", ""))
            ok, _ = inside_95_ellipse(ra, dec, a_deg, b_deg, pa_deg, sra, sdec)
            if ok:
                n_in += 1
                rmag = safe_float(r.get("rMeanPSFMag", ""), 99.0)
                if 5.0 < rmag < bright_r:
                    bright_r = rmag
        return {
            "ps1_coverage": True,
            "n_ps1_in_95": n_in,
            "brightest_r_mag": round(bright_r, 2) if bright_r < 90.0 else None,
        }
    except Exception as exc:
        return {"ps1_coverage": True, "ps1_error": str(exc)}


def run_h2_mc_calibration(
    unassoc_results: list[dict[str, Any]],
    n_trials: int = 10000,
    seed: int = 20270102,
) -> dict[str, Any]:
    """
    10,000-trial MC chance-coincidence calibration using empirical high-latitude
    background sky densities measured at offset control fields (0.75 deg shifted).
    """
    # Measure empirical background densities on 24 offset positions from our sample
    offset_targets = []
    for s in unassoc_results[:24]:
        # Shift by +0.75 deg in Dec (or -0.75 if near pole)
        new_dec = s["dec"] + (0.75 if s["dec"] < 80.0 else -0.75)
        offset_targets.append(
            {
                "name": f"BG_{s['name']}",
                "ra": str(s["ra"]),
                "dec": str(new_dec),
                "lii": str(s["lii"]),
                "bii": str(s["bii"]),
                "semi_major_axis_95": str(s["a95_arcmin"] / 60.0),
                "semi_minor_axis_95": str(s["b95_arcmin"] / 60.0),
                "position_angle_95": str(s.get("pa95_deg", 0.0)),
                "detection_significance": "0",
                "energy_flux": "0",
                "pl_index": "0",
                "lp_curve_significance": "0",
                "plec_curve_significance": "0",
                "variability_index": "0",
                "_group": "bg_offset",
            }
        )

    bg_res = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(crossmatch_source, t) for t in offset_targets]
        for fut in concurrent.futures.as_completed(futs):
            bg_res.append(fut.result())

    total_area_deg2 = sum(r["area_arcmin2"] / 3600.0 for r in bg_res)
    tot_radio = sum(max(r["n_radio_total"], 0) for r in bg_res)
    tot_xray = sum(max(r["n_xray_total"], 0) for r in bg_res)
    tot_bz = sum(max(r["n_wise_blazar"], 0) for r in bg_res)

    sigma_radio = tot_radio / max(total_area_deg2, 1e-4)  # per deg^2
    sigma_xray = tot_xray / max(total_area_deg2, 1e-4)
    sigma_bz = tot_bz / max(total_area_deg2, 1e-4)

    # 10,000-trial MC drawing from exact 95% ellipse area distribution of top-60 sample
    rng = np.random.default_rng(seed)
    areas_deg2 = np.array([r["area_arcmin2"] / 3600.0 for r in unassoc_results], dtype=float)
    sampled_areas = rng.choice(areas_deg2, size=n_trials, replace=True)

    c_radio = rng.poisson(sigma_radio * sampled_areas)
    c_xray = rng.poisson(sigma_xray * sampled_areas)
    c_bz = rng.poisson(sigma_bz * sampled_areas)

    # Completeness = probability a TRUE empty-space portal has ZERO chance coincidences
    eps_hostless_all3 = float(np.mean((c_radio == 0) & (c_xray == 0) & (c_bz == 0)))
    eps_hostless_rx = float(np.mean((c_radio == 0) & (c_xray == 0)))

    # Expected number of chance-empty ellipses if ALL 60 were random background fields
    n_sample = len(unassoc_results)
    # High-latitude sky solid angle |b| > 20 deg: 4*pi*(1 - sin(20 deg)) steradians
    omega_sr = 4.0 * math.pi * (1.0 - math.sin(math.radians(20.0)))

    return {
        "n_bg_offset_fields": len(bg_res),
        "bg_total_area_deg2": round(total_area_deg2, 4),
        "bg_counts": {"radio": tot_radio, "xray": tot_xray, "wise_blazar_strip": tot_bz},
        "empirical_density_per_deg2": {
            "radio": round(sigma_radio, 2),
            "xray": round(sigma_xray, 2),
            "wise_blazar_strip": round(sigma_bz, 2),
        },
        "n_mc_trials": n_trials,
        "portal_completeness_zero_chance_all3": round(eps_hostless_all3, 4),
        "portal_completeness_zero_chance_rx": round(eps_hostless_rx, 4),
        "expected_chance_empty_in_sample_all3": round(n_sample * eps_hostless_all3, 2),
        "high_lat_solid_angle_sr": round(omega_sr, 4),
    }


def main() -> None:
    print("[H2] Downloading full Fermi-LAT 4FGL-DR4 catalog from HEASARC...")
    all_4fgl = download_4fgl_dr4()
    print(f"[H2] Total 4FGL-DR4 sources: {len(all_4fgl)}")

    high_lat = [r for r in all_4fgl if abs(safe_float(r["bii"], 0.0)) > 20.0]
    unassoc_all = [
        r
        for r in high_lat
        if not r["source_type"].strip() and not r["assoc_name"].strip()
    ]
    unassoc_clean = [
        r
        for r in unassoc_all
        if not r["extended_source_name"].strip()
        and (r["analysis_flags"].strip() in ("", "0"))
        and safe_float(r["semi_major_axis_95"], 99.0) <= 0.15
    ]
    unassoc_clean.sort(key=lambda r: safe_float(r["energy_flux"], 0.0), reverse=True)
    print(
        f"[H2] |b|>20 deg: {len(high_lat)} total | {len(unassoc_all)} unassociated | "
        f"{len(unassoc_clean)} clean (Flags=0, point-like, a95<=9')"
    )

    # Select top 60 brightest clean high-lat unassociated sources
    top_unassoc = [{**r, "_group": "unassoc"} for r in unassoc_clean[:60]]

    # Positive controls: 8 known high-lat MSPs (including spider pulsars J1311-3430, J2339-0533)
    # + 8 known high-lat blazars (BLL / FSRQ)
    msps = [
        r for r in high_lat
        if r["source_type"].strip().upper() == "MSP" and safe_float(r["semi_major_axis_95"], 99.0) <= 0.12
    ]
    msps.sort(key=lambda r: safe_float(r["energy_flux"], 0.0), reverse=True)
    # Ensure famous formerly-unassociated spider MSPs are included if present
    spider_names = {"4FGL J1311.7-3430", "4FGL J2339.6-0533"}
    ctrl_msps = [r for r in msps if r["name"] in spider_names]
    for r in msps:
        if len(ctrl_msps) >= 8:
            break
        if r["name"] not in {x["name"] for x in ctrl_msps}:
            ctrl_msps.append(r)

    blazars = [
        r for r in high_lat
        if r["source_type"].strip().upper() in ("BLL", "FSRQ")
        and safe_float(r["semi_major_axis_95"], 99.0) <= 0.08
    ]
    blazars.sort(key=lambda r: safe_float(r["energy_flux"], 0.0), reverse=True)
    ctrl_blazars = blazars[:8]

    controls = [{**r, "_group": "ctrl_msp"} for r in ctrl_msps] + [
        {**r, "_group": "ctrl_blazar"} for r in ctrl_blazars
    ]
    print(f"[H2] Cross-matching {len(top_unassoc)} brightest unassociated + {len(controls)} positive controls...")

    all_xm: list[dict[str, Any]] = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        futs = [ex.submit(crossmatch_source, s) for s in (top_unassoc + controls)]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            all_xm.append(fut.result())
            if idx % 20 == 0 or idx == len(top_unassoc) + len(controls):
                print(f"  MW cross-match progress: {idx}/{len(top_unassoc) + len(controls)}")

    unassoc_xm = sorted(
        [r for r in all_xm if r["group"] == "unassoc"],
        key=lambda r: r["energy_flux"],
        reverse=True,
    )
    ctrl_msp_xm = [r for r in all_xm if r["group"] == "ctrl_msp"]
    ctrl_bz_xm = [r for r in all_xm if r["group"] == "ctrl_blazar"]

    # Optical Pan-STARRS DR2 check on completely hostless survivors (0 radio, 0 X-ray, 0 WISE blazar)
    hostless = [r for r in unassoc_xm if r["hostless_radio_xray_bz"]]
    print(f"[H2] Hostless survivors (0 Radio, 0 X-ray, 0 WISE-Blazar): {len(hostless)}/{len(unassoc_xm)}")
    for h in hostless[:15]:
        h["ps1"] = query_ps1_optical_density(
            h["ra"], h["dec"], h["a95_arcmin"] / 60.0, h["b95_arcmin"] / 60.0, h.get("pa95_deg", 0.0)
        )

    print("[H2] Running 10,000-trial MC chance-coincidence calibration...")
    mc = run_h2_mc_calibration(unassoc_xm, n_trials=10000)

    # Classify hostless survivors by gamma-ray spectral curvature & variability
    for h in hostless:
        curv = max(h["lp_curve_sig"], h["plec_curve_sig"])
        var = h["var_index"]
        if curv >= 3.0 and var < 27.7:
            h["gamma_class_hint"] = "MSP-like (curved, steady)"
        elif var >= 27.7:
            h["gamma_class_hint"] = "Variable/Blazar-like"
        else:
            h["gamma_class_hint"] = "Unclassified steady power-law"

    # Compute tightest all-sky upper limit for truly steady power-law hostless portals
    # vs all hostless sources above F_gamma > 5e-12 erg/cm^2/s
    n_steady_pl_hostless = sum(1 for h in hostless if h["gamma_class_hint"] == "Unclassified steady power-law")

    out = {
        "catalog_counts": {
            "total_4fgl_dr4": len(all_4fgl),
            "high_lat_abs_b_gt_20": len(high_lat),
            "high_lat_unassociated_all": len(unassoc_all),
            "high_lat_unassociated_clean": len(unassoc_clean),
            "top_analyzed": len(unassoc_xm),
            "hostless_zero_radio_xray_wisebz": len(hostless),
            "hostless_steady_powerlaw": n_steady_pl_hostless,
        },
        "positive_controls": {
            "blazars_tested": len(ctrl_bz_xm),
            "blazars_with_mw_counterpart": sum(1 for r in ctrl_bz_xm if not r["hostless_radio_xray_bz"]),
            "msps_tested": len(ctrl_msp_xm),
            "msps_with_mw_counterpart": sum(1 for r in ctrl_msp_xm if not r["hostless_radio_xray_bz"]),
            "blazar_details": ctrl_bz_xm,
            "msp_details": ctrl_msp_xm,
        },
        "mc_calibration": mc,
        "hostless_survivors": hostless,
        "all_top60_unassociated": unassoc_xm,
    }
    out_path = RAW_DIR / "h2_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"[H2] Saved complete results to {out_path}")

    print("\n--- H2 POSITIVE CONTROLS ---")
    print(
        f"  Blazars recovered by MW: {out['positive_controls']['blazars_with_mw_counterpart']}/{len(ctrl_bz_xm)} | "
        f"MSPs recovered by MW: {out['positive_controls']['msps_with_mw_counterpart']}/{len(ctrl_msp_xm)}"
    )
    print("\n--- H2 TOP HOSTLESS SURVIVORS (0 Radio, 0 X-ray, 0 WISE-Blazar) ---")
    for h in hostless[:15]:
        print(
            f"  {h['name']:18s} b={h['bii']:+6.1f} F_E={h['energy_flux']:.2e} sig={h['signif']:5.1f} "
            f"a95={h['a95_arcmin']:4.1f}' PL={h['pl_index']:.2f} curv={max(h['lp_curve_sig'], h['plec_curve_sig']):4.1f} "
            f"var={h['var_index']:5.1f} -> {h['gamma_class_hint']}"
        )


if __name__ == "__main__":
    main()
