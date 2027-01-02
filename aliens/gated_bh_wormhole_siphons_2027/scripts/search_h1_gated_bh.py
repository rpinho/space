#!/usr/bin/env python3
"""
Search H1: Gated / Cloaked Black Holes (Extreme Super-Viscous AGN Shutoffs).

Queries live HEASARC Milliquas v8, 10-year IRSA NEOWISE-R (2014-2024), and
IRSA ZTF DR23/24 optical light curves to hunt for extreme, persistent,
monotonic AGN shutoffs where both optical and mid-IR torus emission plummet
simultaneously (ruling out dust obscuration). Evaluates Shakura-Sunyaev
viscous timescales and runs 10,000-trial Monte Carlo DRW null + synthetic
gated-BH injection-recovery calibration.
"""

from __future__ import annotations

import base64
import concurrent.futures
import csv
import json
import math
import os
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

# Positive controls (well-studied changing-look / shutoff AGNs, exact J2000 coords)
POSITIVE_CONTROLS = [
    {"name": "1ES 1927+654", "ra": 291.83142, "dec": 65.56506, "redshift": 0.019422, "rmag": 14.8, "broad_type": "CTRL_CLAGN"},
    {"name": "Mrk 1018", "ra": 31.56662, "dec": -0.29144, "redshift": 0.04244, "rmag": 14.2, "broad_type": "CTRL_CLAGN"},
    {"name": "SDSS J0159+0033", "ra": 29.99062, "dec": 0.56144, "redshift": 0.312, "rmag": 18.8, "broad_type": "CTRL_CLAGN"},
    {"name": "NGC 2617", "ra": 128.91162, "dec": -4.08822, "redshift": 0.01421, "rmag": 13.8, "broad_type": "CTRL_CLAGN"},
]


def http_get_text(url: str, timeout: int = 35, retries: int = 2) -> str:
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


def fetch_milliquas_sample(limit: int = 500) -> list[dict[str, Any]]:
    cache_path = RAW_DIR / "h1_milliquas_bright.csv"
    if cache_path.exists() and cache_path.stat().st_size > 1000:
        with cache_path.open("r", newline="") as f:
            rows = list(csv.DictReader(f))
        out = []
        for r in rows:
            out.append(
                {
                    "name": r["name"],
                    "ra": float(r["ra"]),
                    "dec": float(r["dec"]),
                    "redshift": float(r["redshift"]),
                    "rmag": float(r["rmag"]),
                    "broad_type": r["broad_type"],
                    "xray_name": r.get("xray_name", ""),
                    "radio_name": r.get("radio_name", ""),
                }
            )
        return out

    adql = (
        f"SELECT TOP {limit} name, ra, dec, broad_type, rmag, bmag, redshift, xray_name, radio_name "
        "FROM milliquas "
        "WHERE (broad_type LIKE 'Q%' OR broad_type LIKE 'A%') "
        "AND rmag > 13.0 AND rmag < 16.5 "
        "AND redshift > 0.02 AND redshift < 0.60 "
        "AND dec > -28.0 "
        "AND ABS(bii) > 15.0 "
        "ORDER BY rmag ASC"
    )
    fields, rows = heasarc_tap_query(adql, timeout=60)
    idx = {f: i for i, f in enumerate(fields)}
    sample: list[dict[str, Any]] = []
    with cache_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "ra", "dec", "broad_type", "rmag", "bmag", "redshift", "xray_name", "radio_name"])
        for row in rows:
            rec = {
                "name": row[idx["name"]].strip(),
                "ra": float(row[idx["ra"]]),
                "dec": float(row[idx["dec"]]),
                "broad_type": row[idx["broad_type"]].strip(),
                "rmag": float(row[idx["rmag"]]),
                "bmag": row[idx["bmag"]].strip(),
                "redshift": float(row[idx["redshift"]]),
                "xray_name": row[idx["xray_name"]].strip(),
                "radio_name": row[idx["radio_name"]].strip(),
            }
            sample.append(rec)
            w.writerow(
                [
                    rec["name"],
                    rec["ra"],
                    rec["dec"],
                    rec["broad_type"],
                    rec["rmag"],
                    rec["bmag"],
                    rec["redshift"],
                    rec["xray_name"],
                    rec["radio_name"],
                ]
            )
    return sample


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


def spearman_corr(x: np.ndarray, y: np.ndarray) -> float:
    if len(x) < 4:
        return 0.0
    rx = np.argsort(np.argsort(x)).astype(float)
    ry = np.argsort(np.argsort(y)).astype(float)
    rx -= rx.mean()
    ry -= ry.mean()
    denom = float(np.sqrt(np.sum(rx * rx) * np.sum(ry * ry)))
    if denom <= 0.0:
        return 0.0
    return float(np.sum(rx * ry) / denom)


def fetch_neowise_metrics(target: dict[str, Any]) -> dict[str, Any]:
    ra = target["ra"]
    dec = target["dec"]
    params = urllib.parse.urlencode(
        {
            "catalog": "neowiser_p1bs_psd",
            "spatial": "cone",
            "objstr": f"{ra:.6f} {dec:+.6f}",
            "radius": "3.0",
            "radunits": "arcsec",
            "outfmt": "1",
            "selcols": "mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked",
        }
    )
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?{params}"
    try:
        txt = http_get_text(url, timeout=18, retries=1)
    except Exception as exc:
        return {**target, "status": f"fetch_error: {exc}"}

    raw_rows = parse_ipac_table(txt)
    pts: list[tuple[float, float, float, float, float]] = []
    for r in raw_rows:
        try:
            qf = float(r.get("qual_frame", "0"))
            qi = float(r.get("qi_fact", "0"))
            saa = float(r.get("saa_sep", "0"))
            moon = r.get("moon_masked", "00")
            if qf <= 0 or qi < 1.0 or saa < 5.0 or moon != "00":
                continue
            mjd = float(r["mjd"])
            w1 = float(r["w1mpro"])
            w1e = float(r["w1sigmpro"])
            w2 = float(r["w2mpro"])
            w2e = float(r["w2sigmpro"])
            if w1e > 0.25 or w2e > 0.35:
                continue
            pts.append((mjd, w1, w1e, w2, w2e))
        except (ValueError, KeyError):
            continue

    if len(pts) < 20:
        return {**target, "status": "too_few_exposures", "n_exp": len(pts)}

    pts.sort(key=lambda t: t[0])
    # Group into semi-annual epochs (gap > 60 days)
    epochs: list[list[tuple[float, float, float, float, float]]] = []
    cur: list[tuple[float, float, float, float, float]] = [pts[0]]
    for p in pts[1:]:
        if p[0] - cur[-1][0] > 60.0:
            epochs.append(cur)
            cur = [p]
        else:
            cur.append(p)
    epochs.append(cur)

    ep_mjd = []
    ep_w1 = []
    ep_w2 = []
    ep_n = []
    for ep in epochs:
        if len(ep) < 3:
            continue
        arr = np.array(ep, dtype=float)
        ep_mjd.append(float(np.median(arr[:, 0])))
        ep_w1.append(float(np.median(arr[:, 1])))
        ep_w2.append(float(np.median(arr[:, 3])))
        ep_n.append(len(ep))

    if len(ep_mjd) < 12:
        return {**target, "status": "too_few_epochs", "n_epochs": len(ep_mjd)}

    mjd_a = np.array(ep_mjd)
    w1_a = np.array(ep_w1)
    w2_a = np.array(ep_w2)
    col_a = w1_a - w2_a
    baseline_yr = float((mjd_a[-1] - mjd_a[0]) / 365.25)
    if baseline_yr < 7.0:
        return {**target, "status": "short_baseline", "baseline_yr": round(baseline_yr, 2)}

    # Persistent shutoff metrics: last 3 epochs minus first 3 epochs
    w1_early = float(np.median(w1_a[:3]))
    w1_late = float(np.median(w1_a[-3:]))
    w2_early = float(np.median(w2_a[:3]))
    w2_late = float(np.median(w2_a[-3:]))
    col_early = float(np.median(col_a[:3]))
    col_late = float(np.median(col_a[-3:]))

    d_w1_persist = w1_late - w1_early
    d_w2_persist = w2_late - w2_early
    d_col = col_late - col_early

    # Peak-to-trough drop (brightest epoch before faintest epoch)
    best_drop = -99.0
    best_dt_yr = 1.0
    best_i, best_j = 0, len(w1_a) - 1
    for i in range(len(w1_a) - 1):
        for j in range(i + 1, len(w1_a)):
            drop = float(w1_a[j] - w1_a[i])
            if drop > best_drop:
                best_drop = drop
                best_dt_yr = max((mjd_a[j] - mjd_a[i]) / 365.25, 0.25)
                best_i, best_j = i, j

    # Check if it stays dark after peak-to-trough minimum (rebound fraction)
    rebound_mag = float(w1_a[best_j] - float(np.min(w1_a[best_j:]))) if best_j < len(w1_a) else 0.0
    rho_w1 = spearman_corr(mjd_a, w1_a)
    rho_w2 = spearman_corr(mjd_a, w2_a)

    # Rest-frame e-folding decay timescale during steepest drop
    z = max(float(target["redshift"]), 0.001)
    dt_rest_yr = best_dt_yr / (1.0 + z)
    tau_efold_yr = dt_rest_yr / (0.921034 * max(best_drop, 0.05))

    return {
        **target,
        "status": "ok",
        "n_exp": len(pts),
        "n_epochs": len(ep_mjd),
        "baseline_yr": round(baseline_yr, 2),
        "w1_early": round(w1_early, 3),
        "w1_late": round(w1_late, 3),
        "w2_early": round(w2_early, 3),
        "w2_late": round(w2_late, 3),
        "col_early": round(col_early, 3),
        "col_late": round(col_late, 3),
        "d_w1_persist": round(d_w1_persist, 3),
        "d_w2_persist": round(d_w2_persist, 3),
        "d_col": round(d_col, 3),
        "d_w1_peak_drop": round(best_drop, 3),
        "drop_dt_yr": round(best_dt_yr, 2),
        "rebound_mag": round(rebound_mag, 3),
        "rho_w1": round(rho_w1, 3),
        "rho_w2": round(rho_w2, 3),
        "tau_efold_yr": round(tau_efold_yr, 2),
        "epochs_mjd": [round(v, 1) for v in ep_mjd],
        "epochs_w1": [round(v, 3) for v in ep_w1],
        "epochs_w2": [round(v, 3) for v in ep_w2],
    }


def fetch_ztf_lightcurve(target: dict[str, Any]) -> dict[str, Any]:
    ra = target["ra"]
    dec = target["dec"]
    url = (
        "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
        f"POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.000833&FORMAT=CSV&BAD_CATFLAGS_MASK=32768"
    )
    try:
        txt = http_get_text(url, timeout=35, retries=2)
    except Exception as exc:
        return {"name": target["name"], "ztf_status": f"error: {exc}"}

    lines = [l for l in txt.splitlines() if l.strip()]
    if len(lines) < 5:
        return {"name": target["name"], "ztf_status": "no_data", "n_pts": 0}

    reader = csv.DictReader(lines)
    bands: dict[str, list[tuple[float, float]]] = {"zg": [], "zr": []}
    for r in reader:
        fc = r.get("filtercode", "").strip()
        if fc not in bands:
            continue
        try:
            mjd = float(r["mjd"])
            mag = float(r["mag"])
            err = float(r["magerr"])
            if err < 0.25 and 10.0 < mag < 22.5:
                bands[fc].append((mjd, mag))
        except (ValueError, KeyError):
            continue

    summary: dict[str, Any] = {"name": target["name"], "ztf_status": "ok"}
    for b in ("zg", "zr"):
        pts = sorted(bands[b], key=lambda t: t[0])
        summary[f"n_{b}"] = len(pts)
        if len(pts) >= 20:
            arr = np.array(pts, dtype=float)
            mjd = arr[:, 0]
            mag = arr[:, 1]
            span_yr = float((mjd[-1] - mjd[0]) / 365.25)
            # First 20% vs last 20% of time series
            k = max(5, len(pts) // 5)
            early = float(np.median(mag[:k]))
            late = float(np.median(mag[-k:]))
            p10 = float(np.percentile(mag, 10))
            p90 = float(np.percentile(mag, 90))
            summary[f"{b}_span_yr"] = round(span_yr, 2)
            summary[f"{b}_early"] = round(early, 3)
            summary[f"{b}_late"] = round(late, 3)
            summary[f"d_{b}_persist"] = round(late - early, 3)
            summary[f"{b}_amp_p90_p10"] = round(p90 - p10, 3)
            summary[f"{b}_rho"] = round(spearman_corr(mjd, mag), 3)
    return summary


def luminosity_distance_cm(z: float, h0: float = 70.0, om: float = 0.3) -> float:
    # Numerical integral for flat LCDM
    c_km_s = 299792.458
    n = 200
    zs = np.linspace(0.0, z, n + 1)
    ez = np.sqrt(om * (1.0 + zs) ** 3 + (1.0 - om))
    dc_mpc = (c_km_s / h0) * float(np.trapezoid(1.0 / ez, zs))
    dl_mpc = dc_mpc * (1.0 + z)
    return dl_mpc * 3.085677581e24


def shakura_sunyaev_physics(rec: dict[str, Any]) -> dict[str, Any]:
    """Compute bolometric luminosity, fiducial M_BH, t_visc, t_th, and t_torus."""
    z = float(rec["redshift"])
    w1_peak = float(min(rec["epochs_w1"]))
    # Vega zero-point for WISE W1 (3.35 um): F_nu0 = 309.540 Jy = 3.0954e-21 erg/s/cm^2/Hz
    f_nu = 3.0954e-21 * 10.0 ** (-0.4 * w1_peak)
    nu_w1 = 2.99792458e10 / 3.35e-4  # Hz
    dl = luminosity_distance_cm(z)
    # Spectral relation: nu_em * L_nu_em = 4 * pi * D_L^2 * nu_obs * F_nu_obs (no extra 1+z factor)
    nu_l_nu = 4.0 * math.pi * (dl ** 2) * nu_w1 * f_nu
    # Richards+2006 / Runnoe+2012 MIR bolometric correction ~ 8x
    l_bol = 8.0 * nu_l_nu
    # Fiducial M_BH at Eddington ratio lambda_Edd = 0.05 (L_Edd = 1.26e38 * M/Msun)
    mbh_fid = l_bol / (0.05 * 1.26e38)
    mbh_low = l_bol / (0.30 * 1.26e38)
    mbh_high = l_bol / (0.01 * 1.26e38)

    # Shakura-Sunyaev viscous timescale at R = 100 R_g, alpha = 0.1, H/R = 0.01
    # t_visc = (1 / (alpha * Omega_K)) * (H/R)^(-2)
    # At 100 R_g: Omega_K = c / (R_g * 100^(3/2)) = c / (1000 * R_g)
    # R_g = G M / c^2 = 1.477e5 cm * (M / Msun)
    # 1 / Omega_K = 1000 * G M / c^3 = 4.925e-3 s * (M / Msun)
    # t_th = (alpha * Omega_K)^(-1) = 4.925e-2 s * (M / Msun) = 1.56e-9 yr * (M/Msun)
    # For M = 1e8 Msun: t_th = 0.156 yr, t_visc (H/R=0.01) = 1,560 yr!
    def t_visc_yr(mbh: float, r_rg: float = 100.0, alpha: float = 0.1, h_over_r: float = 0.01) -> float:
        rg_over_c = 4.92549e-6 * mbh  # seconds
        inv_omega = rg_over_c * (r_rg ** 1.5)
        t_sec = (inv_omega / alpha) * (h_over_r ** -2)
        return t_sec / 3.15576e7

    tv_fid = t_visc_yr(mbh_fid)
    tv_low = t_visc_yr(mbh_low)
    tv_high = t_visc_yr(mbh_high)
    t_th_fid = tv_fid * (0.01 ** 2)
    # Dust sublimation radius R_sub ~ 0.4 pc * (L_bol / 1e45)^0.5 -> light crossing in yr
    t_torus_yr = 1.30 * math.sqrt(max(l_bol, 1e41) / 1e45)
    tau_obs = float(rec["tau_efold_yr"])
    return {
        "log10_Lbol": round(math.log10(max(l_bol, 1e38)), 2),
        "log10_MBH_fid": round(math.log10(max(mbh_fid, 1e5)), 2),
        "log10_MBH_range": [round(math.log10(max(mbh_low, 1e5)), 2), round(math.log10(max(mbh_high, 1e5)), 2)],
        "t_visc_fid_yr": round(tv_fid, 1),
        "t_visc_range_yr": [round(tv_low, 1), round(tv_high, 1)],
        "t_th_fid_yr": round(t_th_fid, 3),
        "t_torus_yr": round(t_torus_yr, 2),
        "super_viscous_ratio": round(tv_fid / max(tau_obs, 0.05), 1),
    }


def run_h1_mc_calibration(n_trials: int = 10000, seed: int = 20270102) -> dict[str, Any]:
    """
    10,000-trial MC:
    1) Null DRW (damped random walk) AGN mid-IR light curves at 21-epoch NEOWISE cadence.
    2) Synthetic 'Gated BH' step-function shutoffs convolved with torus light echo.
    """
    rng = np.random.default_rng(seed)
    n_ep = 21
    t_yr = np.linspace(0.0, 10.0, n_ep)
    dt_days = 182.625

    # Null DRW parameters (MacLeod+2010 / Kozlowski+2016 MIR AGN: tau=400d, sigma=0.15 mag;
    # also test aggressive high-amplitude DRW sigma=0.22 mag) with correlated W1+W2 two-band test
    null_results = {}
    for label, tau_d, sig in [("standard_drw_sig015", 400.0, 0.15), ("high_amp_drw_sig022", 500.0, 0.22)]:
        phi = math.exp(-dt_days / tau_d)
        innov_std = sig * math.sqrt(1.0 - phi * phi)
        x = np.zeros((n_trials, n_ep), dtype=float)
        x[:, 0] = rng.normal(0.0, sig, size=n_trials)
        for k in range(1, n_ep):
            x[:, k] = phi * x[:, k - 1] + rng.normal(0.0, innov_std, size=n_trials)
        # Two-band correlated MIR observations (W1 and W2 share accretion-driven torus variability + band noise)
        obs_w1 = x + rng.normal(0.0, 0.025, size=(n_trials, n_ep))
        obs_w2 = x + rng.normal(0.0, 0.035, size=(n_trials, n_ep))
        d_w1 = np.median(obs_w1[:, -3:], axis=1) - np.median(obs_w1[:, :3], axis=1)
        d_w2 = np.median(obs_w2[:, -3:], axis=1) - np.median(obs_w2[:, :3], axis=1)
        # Vectorized Spearman rho against monotonic time
        ranks = np.argsort(np.argsort(obs_w1, axis=1), axis=1).astype(float)
        t_rank = np.arange(n_ep, dtype=float)
        t_rank -= t_rank.mean()
        r_centered = ranks - ranks.mean(axis=1, keepdims=True)
        rho = np.sum(r_centered * t_rank, axis=1) / np.sqrt(
            np.sum(r_centered ** 2, axis=1) * np.sum(t_rank ** 2)
        )
        fp_05 = int(np.sum((d_w1 >= 0.50) & (d_w2 >= 0.50) & (rho >= 0.65)))
        fp_08 = int(np.sum((d_w1 >= 0.80) & (d_w2 >= 0.80) & (rho >= 0.70)))
        fp_10 = int(np.sum((d_w1 >= 1.00) & (d_w2 >= 1.00) & (rho >= 0.75)))
        null_results[label] = {
            "n_trials": n_trials,
            "fp_both_ge_050_rho_065": fp_05,
            "rate_050": round(fp_05 / n_trials, 5),
            "fp_both_ge_080_rho_070": fp_08,
            "rate_080": round(fp_08 / n_trials, 5),
            "fp_both_ge_100_rho_075": fp_10,
            "rate_100": round(fp_10 / n_trials, 5),
        }

    # Injection-recovery of synthetic "Gated Black Holes" (correlated two-band W1 + W2):
    # Instantaneous accretion shutoff at random t_gate in [1.5, 8.5] yr,
    # convolved with torus light-echo decay tau_torus in [0.3, 1.5] yr,
    # plus host galaxy floor f_host in [0.05, 0.25] of initial flux.
    t_gate = rng.uniform(1.5, 8.5, size=n_trials)
    tau_torus = rng.uniform(0.3, 1.5, size=n_trials)
    f_host = rng.uniform(0.05, 0.25, size=n_trials)
    dt = np.maximum(t_yr[None, :] - t_gate[:, None], 0.0)
    flux_w1 = np.where(
        t_yr[None, :] < t_gate[:, None],
        1.0,
        f_host[:, None] + (1.0 - f_host[:, None]) * np.exp(-dt / tau_torus[:, None]),
    )
    # W2 has slightly lower stellar host contamination (~0.6x W1 host fraction) and slightly longer torus echo
    f_host_w2 = 0.6 * f_host
    flux_w2 = np.where(
        t_yr[None, :] < t_gate[:, None],
        1.0,
        f_host_w2[:, None] + (1.0 - f_host_w2[:, None]) * np.exp(-dt / (1.15 * tau_torus[:, None])),
    )
    mag_w1 = -2.5 * np.log10(flux_w1) + rng.normal(0.0, 0.03, size=(n_trials, n_ep))
    mag_w2 = -2.5 * np.log10(flux_w2) + rng.normal(0.0, 0.04, size=(n_trials, n_ep))
    d_w1 = np.median(mag_w1[:, -3:], axis=1) - np.median(mag_w1[:, :3], axis=1)
    d_w2 = np.median(mag_w2[:, -3:], axis=1) - np.median(mag_w2[:, :3], axis=1)
    ranks = np.argsort(np.argsort(mag_w1, axis=1), axis=1).astype(float)
    t_rank = np.arange(n_ep, dtype=float)
    t_rank -= t_rank.mean()
    r_centered = ranks - ranks.mean(axis=1, keepdims=True)
    rho = np.sum(r_centered * t_rank, axis=1) / np.sqrt(
        np.sum(r_centered ** 2, axis=1) * np.sum(t_rank ** 2)
    )
    rec_05 = float(np.mean((d_w1 >= 0.50) & (d_w2 >= 0.50) & (rho >= 0.65)))
    rec_08 = float(np.mean((d_w1 >= 0.80) & (d_w2 >= 0.80) & (rho >= 0.70)))
    rec_10 = float(np.mean((d_w1 >= 1.00) & (d_w2 >= 1.00) & (rho >= 0.75)))

    return {
        "null_drw": null_results,
        "injection_recovery_gated_bh": {
            "n_trials": n_trials,
            "recovery_both_ge_050_rho_065": round(rec_05, 4),
            "recovery_both_ge_080_rho_070": round(rec_08, 4),
            "recovery_both_ge_100_rho_075": round(rec_10, 4),
        },
    }


def main() -> None:
    print("[H1] Fetching bright Milliquas v8 AGN/QSO parent sample...")
    sample = fetch_milliquas_sample(limit=250)[:250]
    print(f"[H1] Loaded {len(sample)} Milliquas targets + {len(POSITIVE_CONTROLS)} positive controls.")

    all_targets = list(POSITIVE_CONTROLS) + sample
    neowise_cache = RAW_DIR / "h1_neowise_summary.json"
    if neowise_cache.exists() and neowise_cache.stat().st_size > 10000:
        results = json.loads(neowise_cache.read_text())
        print(f"[H1] Loaded cached NEOWISE-R summary ({len(results)} records).")
    else:
        print(f"[H1] Querying 10-year IRSA NEOWISE-R for {len(all_targets)} targets (8 workers)...")
        results = []
        with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(fetch_neowise_metrics, t) for t in all_targets]
            for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
                results.append(fut.result())
                if idx % 25 == 0 or idx == len(all_targets):
                    print(f"  NEOWISE progress: {idx}/{len(all_targets)}", flush=True)
        neowise_cache.write_text(json.dumps(results, indent=2))

    ok = [r for r in results if r.get("status") == "ok"]
    ctrls = [r for r in ok if r.get("broad_type") == "CTRL_CLAGN"]
    survey = [r for r in ok if r.get("broad_type") != "CTRL_CLAGN"]
    print(f"[H1] Clean >=12-epoch NEOWISE-R light curves: {len(survey)} survey AGNs, {len(ctrls)} controls.")

    # Identify extreme persistent monotonic mid-IR shutoffs
    candidates = [
        r
        for r in survey
        if r["d_w1_persist"] >= 0.45 and r["d_w2_persist"] >= 0.45 and r["rho_w1"] >= 0.55
    ]
    candidates.sort(key=lambda r: r["d_w1_persist"], reverse=True)
    print(f"[H1] Persistent mid-IR shutoff candidates (dW1>=0.45, dW2>=0.45, rho>=0.55): {len(candidates)}")

    # Query ZTF optical light curves for top 35 candidates + all positive controls
    ztf_targets = ctrls + candidates[:35]
    print(f"[H1] Querying IRSA ZTF DR23/24 optical light curves for {len(ztf_targets)} targets...")
    ztf_map: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(fetch_ztf_lightcurve, t): t["name"] for t in ztf_targets}
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            ztf_map[res["name"]] = res

    enriched_controls = []
    for c in ctrls:
        enriched_controls.append({**c, "ztf": ztf_map.get(c["name"], {}), "physics": shakura_sunyaev_physics(c)})

    enriched_candidates = []
    for c in candidates[:35]:
        enriched_candidates.append({**c, "ztf": ztf_map.get(c["name"], {}), "physics": shakura_sunyaev_physics(c)})

    print("[H1] Running 10,000-trial Monte Carlo DRW null + Gated-BH injection-recovery...")
    mc = run_h1_mc_calibration(n_trials=10000)

    # Tier counts
    n_tier1 = sum(1 for r in survey if r["d_w1_persist"] >= 0.50 and r["d_w2_persist"] >= 0.50 and r["rho_w1"] >= 0.65)
    n_tier2 = sum(1 for r in survey if r["d_w1_persist"] >= 0.80 and r["d_w2_persist"] >= 0.80 and r["rho_w1"] >= 0.70)
    n_tier3 = sum(1 for r in survey if r["d_w1_persist"] >= 1.00 and r["d_w2_persist"] >= 1.00 and r["rho_w1"] >= 0.75)

    out = {
        "n_queried_survey": len(sample),
        "n_clean_survey": len(survey),
        "n_controls_ok": len(ctrls),
        "tier_counts": {
            "dW1_dW2_ge_050_rho_065": n_tier1,
            "dW1_dW2_ge_080_rho_070": n_tier2,
            "dW1_dW2_ge_100_rho_075": n_tier3,
        },
        "mc_calibration": mc,
        "positive_controls": enriched_controls,
        "top_candidates": enriched_candidates,
    }
    out_path = RAW_DIR / "h1_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"[H1] Saved complete results to {out_path}")
    print("\n--- H1 POSITIVE CONTROLS ---")
    for c in enriched_controls:
        p = c["physics"]
        z = c["ztf"]
        print(
            f"  {c['name']:18s} z={c['redshift']:.4f} dW1={c['d_w1_persist']:+.2f} "
            f"peakDrop={c['d_w1_peak_drop']:.2f} dCol={c['d_col']:+.2f} rho={c['rho_w1']:+.2f} "
            f"ZTF_dr={z.get('d_zr_persist', 'NA')} t_visc={p['t_visc_fid_yr']:.0f}yr S_visc={p['super_viscous_ratio']:.0f}x"
        )
    print("\n--- H1 TOP 15 PERSISTENT SHUTOFF CANDIDATES ---")
    for c in enriched_candidates[:15]:
        p = c["physics"]
        z = c["ztf"]
        print(
            f"  {c['name']:24s} z={c['redshift']:.3f} r={c['rmag']:.1f} dW1={c['d_w1_persist']:+.2f} "
            f"dW2={c['d_w2_persist']:+.2f} dCol={c['d_col']:+.2f} rho={c['rho_w1']:+.2f} "
            f"ZTF_dg={z.get('d_zg_persist', 'NA')} ZTF_dr={z.get('d_zr_persist', 'NA')} "
            f"t_visc={p['t_visc_fid_yr']:.0f}yr S_visc={p['super_viscous_ratio']:.0f}x"
        )


if __name__ == "__main__":
    main()
