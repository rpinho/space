"""Phase 2 (Track B): Wave 4 Detached Prsa EB Circumbinary Hunt (SAP_FLUX + DET_FLUX).

Sweeps 550 fresh detached Prsa et al. (2022) eclipsing binaries (strictly excluding
Waves 1-3 EBs, ExoFOP TOI/CTOI, and NEA confirmed planets) using our TOI-1338 b-calibrated
long-baseline SAP_FLUX + DET_FLUX detrender, 0.55 d orbit-edge masking, adaptive BLS,
aperiodic circumbinary boxcar scan, automated triage, and ALL-sector escalation.
"""
import io
import json
import os
import re
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")

REPO_DIR = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get("W4_DATA_ROOT", REPO_DIR / "data"))
CAT_DIR = DATA_ROOT / "catalogs"
LC_DIR = DATA_ROOT / "cb_eb"
ESC_DIR = DATA_ROOT / "escalated"
RES_DIR = REPO_DIR / "results"
for d in (CAT_DIR, LC_DIR, ESC_DIR, RES_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=48, pool_maxsize=48)
SESSION.mount("https://", ADAPTER)


def download_qlp_lc(job):
    tic, sec = job
    out = LC_DIR / f"{tic}_s{sec:04d}.npz"
    if out.exists() and out.stat().st_size > 1000:
        return (tic, sec, "cached")
    t16 = f"{int(tic):016d}"
    url = (
        f"https://mast.stsci.edu/api/v0.1/Download/file/?uri="
        f"mast:HLSP/qlp/s{sec:04d}/{t16[:4]}/{t16[4:8]}/{t16[8:12]}/{t16[12:16]}/"
        f"hlsp_qlp_tess_ffi_s{sec:04d}-{t16}_tess_v01_llc.fits"
    )
    for _ in range(2):
        try:
            r = SESSION.get(url, timeout=30)
            if r.status_code == 200 and len(r.content) > 4000:
                with fits.open(io.BytesIO(r.content)) as hdul:
                    d = hdul[1].data
                    cols = hdul[1].columns.names
                    t = np.array(d["TIME"], dtype=np.float64)
                    q = np.array(d["QUALITY"], dtype=np.int32)
                    sap = np.array(d["SAP_FLUX"], dtype=np.float64) if "SAP_FLUX" in cols else np.full_like(t, np.nan)
                    fcol = "DET_FLUX" if "DET_FLUX" in cols else ("KSPSAP_FLUX" if "KSPSAP_FLUX" in cols else "SAP_FLUX")
                    det = np.array(d[fcol], dtype=np.float64)
                    fsml = np.array(d["SAP_FLUX_SML"], dtype=np.float64) if "SAP_FLUX_SML" in cols else (
                        np.array(d["DET_FLUX_SML"], dtype=np.float64) if "DET_FLUX_SML" in cols else (
                            np.array(d["KSPSAP_FLUX_SML"], dtype=np.float64) if "KSPSAP_FLUX_SML" in cols else np.full_like(t, np.nan)
                        )
                    )
                    flag = np.array(d["SAP_FLUX_LAG"], dtype=np.float64) if "SAP_FLUX_LAG" in cols else (
                        np.array(d["DET_FLUX_LAG"], dtype=np.float64) if "DET_FLUX_LAG" in cols else (
                            np.array(d["KSPSAP_FLUX_LAG"], dtype=np.float64) if "KSPSAP_FLUX_LAG" in cols else np.full_like(t, np.nan)
                        )
                    )
                    np.savez_compressed(out, t=t, sap=sap, det=det, fsml=fsml, flag=flag, q=q)
                    return (tic, sec, "ok")
            elif r.status_code == 404:
                return (tic, sec, "404")
        except Exception:
            pass
    return (tic, sec, "fail")


def robust_cb_detrend(t, f, window_d=2.5, n_iter=3):
    order = np.argsort(t)
    t, f = t[order], f[order]
    f_out = np.full_like(f, np.nan)
    gaps = np.where(np.diff(t) > 0.5)[0] + 1
    for idx in np.split(np.arange(len(t)), gaps):
        if len(idx) < 20:
            continue
        ts, fs = t[idx], f[idx]
        med0 = np.nanmedian(fs)
        if not np.isfinite(med0) or med0 <= 0:
            continue
        fn = fs / med0
        dt = np.nanmedian(np.diff(ts))
        if not np.isfinite(dt) or dt <= 0:
            continue
        win = max(15, int(round(window_d / dt)))
        if win % 2 == 0:
            win += 1
        win = min(win, max(15, (len(ts) // 2) * 2 - 1))
        good = np.ones(len(ts), dtype=bool)
        base = np.ones(len(ts), dtype=float)
        for _ in range(n_iter):
            if good.sum() < 10:
                break
            fn_interp = np.interp(ts, ts[good], fn[good])
            base = median_filter(fn_interp, size=win, mode="nearest")
            resid = fn / base - 1.0
            mad = 1.4826 * np.nanmedian(np.abs(resid[good]))
            if mad <= 0:
                break
            good = (resid > -2.5 * mad) & (resid < 4.0 * mad)
        f_out[idx] = fn / base
    return t, f_out


def mask_orbit_edges(t, pad_d=0.55):
    gaps = np.where(np.diff(t) > 0.3)[0]
    edges = np.concatenate([[t[0], t[-1]], t[gaps], t[gaps + 1]])
    dist = np.min(np.abs(t[:, None] - edges[None, :]), axis=1)
    return dist >= pad_d


def is_broad_harmonic(p, p_bin):
    if p <= 0 or p_bin <= 0:
        return False
    for num in (1, 2, 3, 4, 5, 6):
        for den in (1, 2, 3, 4):
            ratio = (num / den) * p_bin
            if abs(p - ratio) / ratio < 0.075:
                return True
    return False


def boxcar_scan(t, f, sign=1.0, durations_h=(3.0, 5.0, 7.5, 10.5)):
    f_use = 1.0 + sign * (f - 1.0)
    mad = 1.4826 * np.nanmedian(np.abs(f_use - 1.0))
    if not np.isfinite(mad) or mad <= 0:
        return None
    best = None
    gaps = np.where(np.diff(t) > 0.5)[0] + 1
    for idx in np.split(np.arange(len(t)), gaps):
        if len(idx) < 35:
            continue
        ts, fs = t[idx], f_use[idx]
        if ts[-1] - ts[0] < 1.5:
            continue
        grid = np.arange(ts[0] + 0.55, ts[-1] - 0.55, 0.04)
        for dur_h in durations_h:
            half_d = (dur_h / 24.0) / 2.0
            for tc in grid:
                in_m = np.abs(ts - tc) <= half_d
                left_m = (ts >= tc - 3.5 * half_d) & (ts < tc - 1.5 * half_d)
                right_m = (ts > tc + 1.5 * half_d) & (ts <= tc + 3.5 * half_d)
                n_in = int(in_m.sum())
                if n_in < 5 or left_m.sum() < 5 or right_m.sum() < 5:
                    continue
                if np.max(np.diff(ts[in_m])) > max(0.08, half_d):
                    continue
                l_med = float(np.nanmedian(fs[left_m]))
                r_med = float(np.nanmedian(fs[right_m]))
                if abs(l_med - r_med) > max(3.0 * mad, 0.002):
                    continue
                oot_med = 0.5 * (l_med + r_med)
                in_med = float(np.nanmedian(fs[in_m]))
                depth = oot_med - in_med
                if depth <= 0:
                    continue
                oot_pts = np.concatenate([fs[left_m], fs[right_m]])
                local_mad = 1.4826 * float(np.nanmedian(np.abs(oot_pts - oot_med)))
                sig = max(local_mad, mad)
                snr = float(depth / (sig / np.sqrt(n_in)))
                if best is None or snr > best["snr"]:
                    best = dict(snr=snr, t0=float(tc), dur_h=float(dur_h), depth_ppm=float(depth * 1e6), n_in=n_in)
    return best


def analyze_eb(row_dict):
    tic = int(row_dict["tic"])
    p_bin = float(row_dict["period"])
    t0_bin = float(row_dict["bjd0"])
    if t0_bin > 2450000:
        t0_bin -= 2457000.0
    w_prim = float(row_dict["prim_width_pf"]) if pd.notna(row_dict["prim_width_pf"]) else 0.04
    w_sec = float(row_dict["sec_width_pf"]) if pd.notna(row_dict["sec_width_pf"]) else 0.04
    pos_sec = float(row_dict["sec_pos_pf"]) if pd.notna(row_dict["sec_pos_pf"]) else 0.5
    if not np.isfinite(pos_sec) or pos_sec >= 0.98 or pos_sec <= 0.02:
        pos_sec = 0.5

    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    if not files:
        return dict(tic=tic, status="no_data"), None

    ts, saps, dets, smls, lags = [], [], [], [], []
    n_sec = 0
    for fp in files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0) & np.isfinite(z["det"]) & (z["det"] > 0)
        if m.sum() < 100:
            continue
        n_sec += 1
        ts.append(z["t"][m])
        saps.append(z["sap"][m] / np.nanmedian(z["sap"][m]))
        dets.append(z["det"][m] / np.nanmedian(z["det"][m]))
        sm, lg = z["fsml"][m], z["flag"][m]
        smls.append(sm / np.nanmedian(sm) if np.isfinite(sm).sum() > 30 else np.full(m.sum(), np.nan))
        lags.append(lg / np.nanmedian(lg) if np.isfinite(lg).sum() > 30 else np.full(m.sum(), np.nan))
    if not ts:
        return dict(tic=tic, status="no_good_pts"), None

    t = np.concatenate(ts)
    sap = np.concatenate(saps)
    det = np.concatenate(dets)
    order = np.argsort(t)
    t, sap, det = t[order], sap[order], det[order]

    # Automatic phase-template masking of primary, secondary, and deviating binary phase bins
    phase = ((t - t0_bin) % p_bin) / p_bin
    nbins = 300
    bidx = np.clip((phase * nbins).astype(int), 0, nbins - 1)
    bmed = np.ones(nbins)
    for b in range(nbins):
        pts = sap[bidx == b]
        if len(pts) >= 3:
            bmed[b] = np.nanmedian(pts)
    oot_base = np.nanmedian(bmed)
    oot_mad = 1.4826 * np.nanmedian(np.abs(bmed - oot_base))
    bin_ecl = np.abs(bmed - oot_base) > max(3.5 * oot_mad, 0.002)
    bin_ecl_dil = bin_ecl.copy()
    for shift in (-3, -2, -1, 1, 2, 3):
        bin_ecl_dil |= np.roll(bin_ecl, shift)

    d_prim = np.minimum(phase, 1.0 - phase)
    d_sec = np.minimum(np.abs(phase - pos_sec), 1.0 - np.abs(phase - pos_sec))
    pad_p = max(0.035, min(0.15, 1.8 * w_prim))
    pad_s = max(0.035, min(0.15, 1.8 * w_sec))
    in_ecl = (d_prim <= pad_p) | (d_sec <= pad_s) | bin_ecl_dil[bidx]
    keep = ~in_ecl
    if keep.sum() < 250:
        return dict(tic=tic, p_bin=round(p_bin, 4), n_sec=n_sec, status="too_much_masked"), None

    t_ooe = t[keep]
    td_sap, f_sap = robust_cb_detrend(t_ooe, sap[keep], window_d=2.5, n_iter=3)
    td_det, f_det = robust_cb_detrend(t_ooe, det[keep], window_d=2.5, n_iter=3)
    ok = np.isfinite(f_sap) & np.isfinite(f_det)
    if ok.sum() < 250:
        return dict(tic=tic, p_bin=round(p_bin, 4), n_sec=n_sec, status="detrend_fail"), None
    t_c, fs_c, fd_c = td_sap[ok], f_sap[ok], f_det[ok]
    edge_ok = mask_orbit_edges(t_c, pad_d=0.55)
    if edge_ok.sum() < 220:
        return dict(tic=tic, p_bin=round(p_bin, 4), n_sec=n_sec, status="edge_masked_out"), None
    t_c, fs_c, fd_c = t_c[edge_ok], fs_c[edge_ok], fd_c[edge_ok]

    mad_sap = float(1.4826 * np.nanmedian(np.abs(fs_c - 1.0)))
    mad_det = float(1.4826 * np.nanmedian(np.abs(fd_c - 1.0)))
    if mad_sap > 0.015 or mad_sap <= 0:
        return dict(tic=tic, p_bin=round(p_bin, 4), n_sec=n_sec, mad_sap_ppm=round(mad_sap * 1e6, 1), status="noisy"), None

    mono_sap = boxcar_scan(t_c, fs_c, sign=1.0)
    mono_sap_inv = boxcar_scan(t_c, fs_c, sign=-1.0)
    mono_det = boxcar_scan(t_c, fd_c, sign=1.0)

    baseline = float(np.ptp(t_c))
    max_p = min(28.0, baseline / 2.2)
    bls_best = dict(snr=0.0, period=0.0, t0=0.0, dur_h=0.0, depth_ppm=0.0, inv_snr=0.0)
    if max_p > 1.5:
        m_hi = fs_c < 1.0 + 5.0 * mad_sap
        if m_hi.sum() >= 200:
            bls = BoxLeastSquares(t_c[m_hi], fs_c[m_hi], np.full(m_hi.sum(), mad_sap))
            durs = [0.08, 0.15, 0.25, 0.35]
            periods = bls.autoperiod(durs, minimum_period=1.0, maximum_period=max_p, frequency_factor=1.5)
            if len(periods) > 35000:
                periods = periods[np.linspace(0, len(periods) - 1, 35000).astype(int)]
            res = bls.power(periods, durs, objective="snr")
            non_harm = np.array([not is_broad_harmonic(p, p_bin) for p in res.period])
            if np.any(non_harm):
                idx = np.where(non_harm)[0]
                best_i = idx[int(np.argmax(res.power[idx]))]
                p_best = float(res.period[best_i])
                snr_best = float(res.power[best_i])
                t0_best = float(res.transit_time[best_i])
                dur_best = float(res.duration[best_i])
                dep_best = float(res.depth[best_i] * 1e6)
                bls_inv = BoxLeastSquares(t_c[m_hi], 2.0 - fs_c[m_hi], np.full(m_hi.sum(), mad_sap))
                res_inv = bls_inv.power(periods[::4], durs, objective="snr")
                inv_snr = float(np.max(res_inv.power))
                bls_best = dict(
                    snr=round(snr_best, 2), period=round(p_best, 6), t0=round(t0_best, 4),
                    dur_h=round(dur_best * 24.0, 2), depth_ppm=round(dep_best, 1), inv_snr=round(inv_snr, 2),
                )

    m_snr = round(mono_sap["snr"], 2) if mono_sap else 0.0
    m_inv = round(mono_sap_inv["snr"], 2) if mono_sap_inv else 0.0
    m_dep = round(mono_sap["depth_ppm"], 1) if mono_sap else 0.0
    m_t0 = round(mono_sap["t0"], 4) if mono_sap else 0.0
    m_dur = mono_sap["dur_h"] if mono_sap else 0.0
    d_snr = round(mono_det["snr"], 2) if mono_det else 0.0

    summary = dict(
        tic=tic, Tmag=round(float(row_dict["Tmag"]), 3), p_bin=round(p_bin, 4),
        n_sec=n_sec, mad_sap_ppm=round(mad_sap * 1e6, 1), mad_det_ppm=round(mad_det * 1e6, 1),
        mono_sap_snr=m_snr, mono_sap_inv_snr=m_inv, mono_sap_depth_ppm=m_dep,
        mono_sap_t0=m_t0, mono_sap_dur_h=m_dur, mono_det_snr=d_snr,
        bls_sap_snr=bls_best["snr"], bls_sap_inv_snr=bls_best["inv_snr"],
        bls_sap_p=bls_best["period"], bls_sap_t0=bls_best["t0"],
        bls_sap_dur_h=bls_best["dur_h"], bls_sap_depth_ppm=bls_best["depth_ppm"],
        status="ok",
    )

    cand = None
    if (m_snr >= 11.0 and m_snr >= m_inv + 3.0 and 500 <= m_dep <= 40000):
        cand = dict(summary, trigger="mono_sap")
    elif (bls_best["snr"] >= 8.5 and bls_best["snr"] >= bls_best["inv_snr"] + 2.5 and 500 <= bls_best["depth_ppm"] <= 40000):
        cand = dict(summary, trigger="bls_sap")
    return summary, cand


def triage_cb_candidates(cands, eb_df):
    eb_idx = eb_df.set_index("tic")
    kept, rejected = [], []
    for c in sorted(cands, key=lambda x: max(x["mono_sap_snr"], x["bls_sap_snr"]), reverse=True):
        tic = int(c["tic"])
        row = eb_idx.loc[tic]
        if c["Tmag"] < 6.0:
            rejected.append((tic, "saturated_Tmag<6"))
            continue
        if c["mad_sap_ppm"] > 2500:
            rejected.append((tic, f"noisy_OOT({c['mad_sap_ppm']}ppm)"))
            continue
        if c["trigger"] == "bls_sap":
            if is_broad_harmonic(c["bls_sap_p"], c["p_bin"]):
                rejected.append((tic, f"binary_harmonic(P={c['bls_sap_p']} vs Pbin={c['p_bin']})"))
                continue
            if c["bls_sap_snr"] < 1.5 * c["bls_sap_inv_snr"]:
                rejected.append((tic, f"weak_vs_inv({c['bls_sap_snr']} vs {c['bls_sap_inv_snr']})"))
                continue
            t0_dip, dur_h, p_dip = c["bls_sap_t0"], c["bls_sap_dur_h"], c["bls_sap_p"]
        else:
            if c["mono_sap_snr"] < 1.5 * c["mono_sap_inv_snr"]:
                rejected.append((tic, f"weak_mono_vs_inv({c['mono_sap_snr']} vs {c['mono_sap_inv_snr']})"))
                continue
            t0_dip, dur_h, p_dip = c["mono_sap_t0"], c["mono_sap_dur_h"], 0.0

        # Check event cleanliness against raw EB light curves
        files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
        ts, saps, smls, lags = [], [], [], []
        for fp in files:
            z = np.load(fp)
            m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0)
            if m.sum() < 100:
                continue
            ts.append(z["t"][m])
            saps.append(z["sap"][m] / np.nanmedian(z["sap"][m]))
            sm, lg = z["fsml"][m], z["flag"][m]
            smls.append(sm / np.nanmedian(sm) if np.isfinite(sm).sum() > 30 else np.full(m.sum(), np.nan))
            lags.append(lg / np.nanmedian(lg) if np.isfinite(lg).sum() > 30 else np.full(m.sum(), np.nan))
        t = np.concatenate(ts)
        sap = np.concatenate(saps)
        sml = np.concatenate(smls)
        lag = np.concatenate(lags)

        t0_bin = float(row["bjd0"])
        if t0_bin > 2450000:
            t0_bin -= 2457000.0
        p_bin = float(c["p_bin"])
        ph_dip = ((t0_dip - t0_bin) % p_bin) / p_bin
        if min(ph_dip, 1.0 - ph_dip) < 0.07:
            rejected.append((tic, f"near_primary_phase({ph_dip:.3f})"))
            continue

        ph_all = ((t - t0_bin) % p_bin) / p_bin
        d_same = np.minimum(np.abs(ph_all - ph_dip), 1.0 - np.abs(ph_all - ph_dip))
        other_orbits = (d_same < 0.025) & (np.abs(t - t0_dip) > 0.5 * p_bin)
        if other_orbits.sum() >= 10:
            other_med = float(np.nanmedian(sap[other_orbits]))
            if 1.0 - other_med > 0.002:
                rejected.append((tic, f"unmasked_eccentric_secondary({(1-other_med)*1e6:.0f}ppm)"))
                continue

        half_d = max(0.05, (dur_h / 24.0) / 2.0)
        in_m = np.abs(t - t0_dip) <= half_d
        oot_m = (np.abs(t - t0_dip) > 1.5 * half_d) & (np.abs(t - t0_dip) <= 4.0 * half_d)
        if in_m.sum() < 4 or oot_m.sum() < 10:
            rejected.append((tic, "sparse_event"))
            continue
        d_sap = float((np.nanmedian(sap[oot_m]) - np.nanmedian(sap[in_m])) * 1e6)
        d_sml = float((np.nanmedian(sml[oot_m]) - np.nanmedian(sml[in_m])) * 1e6) if np.isfinite(sml[in_m]).sum() >= 3 else np.nan
        d_lag = float((np.nanmedian(lag[oot_m]) - np.nanmedian(lag[in_m])) * 1e6) if np.isfinite(lag[in_m]).sum() >= 3 else np.nan

        if np.isfinite(d_sml) and np.isfinite(d_lag) and d_sml > 100 and d_lag > 100:
            ratio = d_lag / d_sml
            if ratio > 2.2 or ratio < 0.35:
                rejected.append((tic, f"aperture_blend(lag/sml={ratio:.2f})"))
                continue
        elif np.isfinite(d_lag) and d_sap > 0 and d_lag > 2.5 * d_sap:
            rejected.append((tic, f"aperture_blend(lag={d_lag:.0f}>>sap={d_sap:.0f})"))
            continue

        # arXiv check
        arxiv_hits = 0
        try:
            q_str = f'all:"TIC {int(tic)}"'
            r = SESSION.get(f"http://export.arxiv.org/api/query?search_query={requests.utils.quote(q_str)}&max_results=3", timeout=15)
            if r.status_code == 200:
                arxiv_hits = len(re.findall(r"<entry>", r.text))
        except Exception:
            pass
        if arxiv_hits > 0:
            rejected.append((tic, f"already_on_arxiv({arxiv_hits}_hits)"))
            continue

        kept.append(dict(
            c,
            t0_dip=t0_dip,
            dur_h_dip=dur_h,
            p_dip=p_dip,
            d_sap_check=round(d_sap, 1),
            d_sml_check=round(d_sml, 1) if np.isfinite(d_sml) else None,
            d_lag_check=round(d_lag, 1) if np.isfinite(d_lag) else None,
            ph_dip=round(ph_dip, 3),
        ))
    return kept, rejected


def query_qlp_sectors_eb(tic):
    payload = {
        "service": "Mast.Caom.Filtered",
        "format": "json",
        "params": {
            "columns": "obs_id",
            "filters": [
                {"paramName": "provenance_name", "values": ["QLP"]},
                {"paramName": "target_name", "values": [str(int(tic))]},
            ],
        },
    }
    try:
        r = SESSION.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=25)
        if r.status_code == 200:
            rows = r.json().get("data", [])
            return sorted(set(int(m.group(1)) for row in rows for m in [re.search(r"s(\d{4})", row.get("obs_id", ""))] if m))
    except Exception:
        pass
    return []


def main():
    eb = pd.read_csv(CAT_DIR / "w4_cb_eb_targets.csv")
    sec_cache = CAT_DIR / "w4_cb_eb_mast_sectors.json"
    if sec_cache.exists():
        sec_map = json.loads(sec_cache.read_text())
    else:
        print(f"Querying MAST QLP sectors for {len(eb)} fresh detached EBs (16 threads)...")
        tics = [int(t) for t in eb["tic"].tolist()]
        with ThreadPoolExecutor(max_workers=16) as ex:
            secs_list = list(ex.map(query_qlp_sectors_eb, tics))
        sec_map = {str(t): s for t, s in zip(tics, secs_list)}
        sec_cache.write_text(json.dumps(sec_map))

    jobs = []
    for _, row in eb.iterrows():
        tic = int(row["tic"])
        secs = sec_map.get(str(tic), [])
        if not secs:
            secs = [int(x.strip()) for x in str(row["sectors"]).split(",") if x.strip().isdigit()]
        secs_sorted = sorted(secs, key=lambda s: (0 if s >= 27 else 1, -s))[:4]
        for s in secs_sorted:
            jobs.append((tic, s))
    print(f"Downloading up to {len(jobs):,} QLP light curves (SAP+DET) across {len(eb)} fresh detached Prsa EBs...")
    ok_cnt = 0
    with ThreadPoolExecutor(max_workers=32) as ex:
        for tic, sec, st in ex.map(download_qlp_lc, jobs):
            if st in ("ok", "cached"):
                ok_cnt += 1
    print(f"Downloaded/cached {ok_cnt:,} / {len(jobs):,} EB light curves.")

    rows_dicts = eb.to_dict(orient="records")
    summaries, cands = [], []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for summ, cand in ex.map(analyze_eb, rows_dicts):
            summaries.append(summ)
            if cand is not None:
                cands.append(cand)

    sdf = pd.DataFrame(summaries)
    sdf.to_csv(RES_DIR / "w4_cb_eb_sweep.csv", index=False)
    (RES_DIR / "w4_cb_eb_candidates.json").write_text(json.dumps(cands, indent=2))
    usable = int((sdf["status"] == "ok").sum())
    print(f"\n=== Track B Sweep Done: {len(sdf)} EBs swept, {usable} usable, {len(cands)} raw SAP/DET CB crossings ===")

    kept, rejected = triage_cb_candidates(cands, eb)
    (RES_DIR / "w4_cb_eb_triage_survivors.json").write_text(json.dumps(kept, indent=2))
    (RES_DIR / "w4_cb_eb_triage_rejected.json").write_text(json.dumps(rejected, indent=2))
    print(f"=== Track B Triage Done: {len(kept)} clean CB survivors, {len(rejected)} rejected ===")
    for k in kept[:15]:
        print(f"  CB SURVIVOR TIC {k['tic']} ({k['trigger']}): Tmag={k['Tmag']}, P_bin={k['p_bin']}d, "
              f"t0={k['t0_dip']}, P_dip={k['p_dip']}d, dur={k['dur_h_dip']}h, d_sap={k['d_sap_check']}ppm")


if __name__ == "__main__":
    main()
