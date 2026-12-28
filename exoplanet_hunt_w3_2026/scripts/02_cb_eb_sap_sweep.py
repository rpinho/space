"""Phase 2: Wave 3 Detached EB Circumbinary Hunt (SAP_FLUX + DET_FLUX Dual Search).
Sweeps 300 fresh detached Prsa et al. (2022) eclipsing binaries (excluding all 400 Wave-2 EBs
and all ExoFOP TOI/CTOI/NEA TICs) using our TOI-1338 b-calibrated SAP_FLUX + DET_FLUX
long-baseline detrender, adaptive BLS, and aperiodic circumbinary boxcar scan.
"""
import io
import json
import os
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

ROOT = Path(__file__).resolve().parent.parent
W2_CAT = Path(os.environ.get("W2_CAT_DIR", ROOT / "data" / "catalogs"))
CAT = ROOT / "data" / "catalogs"
LC_DIR = ROOT / "data" / "cb_eb"
RES_DIR = ROOT / "results"
for d in (CAT, LC_DIR, RES_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=48, pool_maxsize=48)
SESSION.mount("https://", ADAPTER)


def load_excluded_tics():
    excl = set()
    for fname, cols in [
        ("exofop_toi.csv", ["TIC ID", "tic_id", "TIC"]),
        ("exofop_ctoi.csv", ["TIC ID", "tic_id", "TIC"]),
    ]:
        df = pd.read_csv(W2_CAT / fname, low_memory=False)
        for col in cols:
            if col in df.columns:
                excl.update(pd.to_numeric(df[col], errors="coerce").dropna().astype(int).tolist())
                break
    nea = pd.read_csv(W2_CAT / "nea_transiting.csv", low_memory=False)
    if "tic_id" in nea.columns:
        vals = nea["tic_id"].astype(str).str.replace("TIC ", "", regex=False)
        excl.update(pd.to_numeric(vals, errors="coerce").dropna().astype(int).tolist())
    # Exclude ALL 400 Wave 2 EBs
    for fn in ("niche_b_targets.csv", "niche_b2_targets.csv"):
        p = W2_CAT / fn
        if p.exists():
            df = pd.read_csv(p)
            excl.update(pd.to_numeric(df["tic"], errors="coerce").dropna().astype(int).tolist())
    return excl


def build_fresh_eb_pool(n_targets=300):
    excl = load_excluded_tics()
    eb = pd.read_csv(W2_CAT / "tess_eb_cat.csv", low_memory=False)
    eb["tic"] = pd.to_numeric(eb["tess_id"], errors="coerce")
    eb = eb.dropna(subset=["tic", "period", "bjd0", "Tmag", "morph_coeff"])
    eb["tic"] = eb["tic"].astype(int)
    eb = eb[~eb["tic"].isin(excl)].copy()
    # Well-detached, bright, clean eclipsing binaries
    eb = eb[
        (eb["morph_coeff"] < 0.45)
        & (eb["period"] >= 1.5)
        & (eb["period"] <= 35.0)
        & (eb["Tmag"] < 12.2)
        & (eb["prim_width_pf"].fillna(0.04) < 0.085)
    ].drop_duplicates("tic").copy()

    def parse_secs(s):
        if pd.isna(s):
            return []
        return [int(x.strip()) for x in str(s).split(",") if x.strip().isdigit()]

    eb["sec_list"] = eb["sectors"].apply(parse_secs)
    eb["n_sec_cat"] = eb["sec_list"].apply(len)
    eb = eb[eb["n_sec_cat"] >= 2].sort_values(["n_sec_cat", "Tmag"], ascending=[False, True]).head(n_targets).reset_index(drop=True)
    eb.drop(columns=["sec_list"]).to_csv(CAT / "w3_cb_eb_targets.csv", index=False)
    print(f"Built fresh detached EB pool: {len(eb)} targets (Tmag {eb['Tmag'].min():.2f}-{eb['Tmag'].max():.2f}, excluded {len(excl):,} TICs)")
    return eb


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


def is_harmonic(p, p_bin, tol=0.04):
    for k in (1, 2, 3, 4, 5, 6):
        if abs(p - k * p_bin) / (k * p_bin) < tol or abs(p - p_bin / k) / (p_bin / k) < tol:
            return True
    return False


def boxcar_scan(t, f, sign=1.0, durations_h=(3.0, 5.0, 7.5, 10.5)):
    """sign=+1 searches for dips; sign=-1 searches inverted (positive flares/artifacts)."""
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
        # Avoid segment edges (0.4 d margin to avoid TESS orbit/momentum dump ramps)
        if ts[-1] - ts[0] < 1.5:
            continue
        grid = np.arange(ts[0] + 0.4, ts[-1] - 0.4, 0.04)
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
                # Reject step discontinuities between left and right OOT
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
    sml = np.concatenate(smls)
    lag = np.concatenate(lags)
    order = np.argsort(t)
    t, sap, det, sml, lag = t[order], sap[order], det[order], sml[order], lag[order]

    # Automatic phase-template masking of primary, secondary, and any deviating binary phase bins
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
    mad_sap = float(1.4826 * np.nanmedian(np.abs(fs_c - 1.0)))
    mad_det = float(1.4826 * np.nanmedian(np.abs(fd_c - 1.0)))
    if mad_sap > 0.015:
        return dict(tic=tic, p_bin=round(p_bin, 4), n_sec=n_sec, mad_sap_ppm=round(mad_sap * 1e6, 1), status="noisy"), None

    # 1. Aperiodic circumbinary scan in SAP_FLUX (and DET_FLUX)
    mono_sap = boxcar_scan(t_c, fs_c, sign=1.0)
    mono_sap_inv = boxcar_scan(t_c, fs_c, sign=-1.0)
    mono_det = boxcar_scan(t_c, fd_c, sign=1.0)

    # 2. Periodic Adaptive BLS in SAP_FLUX (excluding binary harmonics)
    baseline = float(np.ptp(t_c))
    max_p = min(28.0, baseline / 2.2)
    bls_best = dict(snr=0.0, period=0.0, t0=0.0, dur_h=0.0, depth_ppm=0.0, inv_snr=0.0)
    if max_p > 1.5:
        m_hi = fs_c < 1.0 + 5.0 * mad_sap
        if m_hi.sum() >= 200:
            bls = BoxLeastSquares(t_c[m_hi], fs_c[m_hi], np.full(m_hi.sum(), mad_sap))
            durs = [0.08, 0.15, 0.25, 0.35]
            periods = bls.autoperiod(durs, minimum_period=1.0, maximum_period=max_p, frequency_factor=1.5)
            # Cap grid at 40,000 points for speed while keeping adaptive density
            if len(periods) > 40000:
                periods = periods[np.linspace(0, len(periods) - 1, 40000).astype(int)]
            res = bls.power(periods, durs, objective="snr")
            # Mask binary harmonics
            non_harm = np.array([not is_harmonic(p, p_bin) for p in res.period])
            if np.any(non_harm):
                idx = np.where(non_harm)[0]
                best_i = idx[int(np.argmax(res.power[idx]))]
                p_best = float(res.period[best_i])
                snr_best = float(res.power[best_i])
                t0_best = float(res.transit_time[best_i])
                dur_best = float(res.duration[best_i])
                dep_best = float(res.depth[best_i] * 1e6)
                # Inverted control at top non-harmonic periods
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
    # Candidate trigger: either clean aperiodic SAP dip or clean periodic non-harmonic SAP BLS
    if (m_snr >= 11.0 and m_snr >= m_inv + 3.0 and 500 <= m_dep <= 40000):
        cand = dict(summary, trigger="mono_sap")
    elif (bls_best["snr"] >= 8.5 and bls_best["snr"] >= bls_best["inv_snr"] + 2.5 and 500 <= bls_best["depth_ppm"] <= 40000):
        cand = dict(summary, trigger="bls_sap")
    return summary, cand


def main():
    eb = build_fresh_eb_pool(300)
    jobs = []
    for _, row in eb.iterrows():
        tic = int(row["tic"])
        secs = [int(x.strip()) for x in str(row["sectors"]).split(",") if x.strip().isdigit()]
        # Prefer higher-cadence Year 3+ sectors (>=27), then Year 1, up to 4 sectors per EB
        secs_sorted = sorted(secs, key=lambda s: (0 if s >= 27 else 1, -s))[:4]
        for s in secs_sorted:
            jobs.append((tic, s))
    print(f"Downloading up to {len(jobs)} QLP light curves (SAP+DET) across {len(eb)} fresh detached EBs...")
    ok_cnt = 0
    with ThreadPoolExecutor(max_workers=32) as ex:
        for tic, sec, st in ex.map(download_qlp_lc, jobs):
            if st in ("ok", "cached"):
                ok_cnt += 1
    print(f"Downloaded/cached {ok_cnt} / {len(jobs)} EB light curves.")

    rows_dicts = eb.to_dict(orient="records")
    summaries, cands = [], []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for summ, cand in ex.map(analyze_eb, rows_dicts):
            summaries.append(summ)
            if cand is not None:
                cands.append(cand)

    sdf = pd.DataFrame(summaries)
    sdf.to_csv(RES_DIR / "w3_cb_eb_sweep.csv", index=False)
    (RES_DIR / "w3_cb_eb_candidates.json").write_text(json.dumps(cands, indent=2))
    usable = (sdf["status"] == "ok").sum()
    print(f"\n=== Phase 2 Complete: {len(sdf)} EBs swept, {usable} usable, {len(cands)} SAP/DET CB candidates ===")
    for c in sorted(cands, key=lambda x: max(x["mono_sap_snr"], x["bls_sap_snr"]), reverse=True)[:15]:
        print(f"  TIC {c['tic']} ({c['trigger']}): Tmag={c['Tmag']}, P_bin={c['p_bin']}d | "
              f"mono_SAP SNR={c['mono_sap_snr']} (inv={c['mono_sap_inv_snr']}, d={c['mono_sap_depth_ppm']}ppm, t0={c['mono_sap_t0']}) | "
              f"BLS_SAP SNR={c['bls_sap_snr']} (inv={c['bls_sap_inv_snr']}, P={c['bls_sap_p']}d)")


if __name__ == "__main__":
    main()
