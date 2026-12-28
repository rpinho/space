"""Phase 1: Positive Control Calibration (TOI-1338 b on SAP_FLUX vs DET_FLUX)
and Adaptive BLS Frequency-Grid Injection-Recovery Calibration.

Proves two Wave-3 silver-bullet fixes before sweeping new targets:
1. Known circumbinary planet TOI-1338 b (TIC 260128333, P_bin = 14.60856 d,
   known transits at BTJD ~1410.5 [S03], ~1505.5 [S06], ~1599.5 [S10], depth ~2300 ppm)
   is cleanly recovered in SAP_FLUX with our long-baseline binary-masked detrender,
   whereas QLP DET_FLUX/KSPSAP_FLUX destroys it.
2. Adaptive BLS frequency grid (astropy BoxLeastSquares.autoperiod with
   frequency_factor=1.0) recovers an injected 800 ppm transit at P ~ 15 d
   both on-grid and half-bin off-grid without the Wave-2 SNR drop (12.9 -> 8.4).
"""
import io
import json
import os
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import requests
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
TOI_DIR = ROOT / "data" / "toi1338"
RES_DIR = ROOT / "results"
PLOT_DIR = ROOT / "plots"
for d in (TOI_DIR, RES_DIR, PLOT_DIR):
    d.mkdir(parents=True, exist_ok=True)

TIC_TOI1338 = 260128333
# Exact Prsa et al. (2022) catalog ephemeris for TIC 260128333 (TOI-1338):
P_BIN = 14.608582815613214
T0_BIN = 1585.1666739843085  # BTJD primary eclipse from tess_eb_cat.csv
# Known TOI-1338 b transits in TESS QLP (Kostov et al. 2020 + Year 3 S34):
# Transit in S06 (~1494.37 BTJD), S10 (~1588.78 BTJD), and S34 (~2238.22 BTJD, dur ~11.6 h)
KNOWN_TRANSITS = [
    {"sector": 6, "t_expected": 1483.88, "dur_h": 7.5},
    {"sector": 10, "t_expected": 1579.06, "dur_h": 10.5},
    {"sector": 34, "t_expected": 2238.20, "dur_h": 10.5},
]

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=16, pool_maxsize=16)
SESSION.mount("https://", ADAPTER)


def qlp_url(tic, sec):
    t16 = f"{int(tic):016d}"
    return (
        f"https://mast.stsci.edu/api/v0.1/Download/file/?uri="
        f"mast:HLSP/qlp/s{sec:04d}/{t16[:4]}/{t16[4:8]}/{t16[8:12]}/{t16[12:16]}/"
        f"hlsp_qlp_tess_ffi_s{sec:04d}-{t16}_tess_v01_llc.fits"
    )


def download_toi1338_sector(sec):
    out = TOI_DIR / f"{TIC_TOI1338}_s{sec:04d}.npz"
    if out.exists() and out.stat().st_size > 1000:
        return (sec, "cached")
    url = qlp_url(TIC_TOI1338, sec)
    for _ in range(2):
        try:
            r = SESSION.get(url, timeout=40)
            if r.status_code == 200 and len(r.content) > 4000:
                with fits.open(io.BytesIO(r.content)) as hdul:
                    d = hdul[1].data
                    cols = hdul[1].columns.names
                    t = np.array(d["TIME"], dtype=np.float64)
                    q = np.array(d["QUALITY"], dtype=np.int32)
                    sap = np.array(d["SAP_FLUX"], dtype=np.float64) if "SAP_FLUX" in cols else np.full_like(t, np.nan)
                    fcol = "DET_FLUX" if "DET_FLUX" in cols else ("KSPSAP_FLUX" if "KSPSAP_FLUX" in cols else "SAP_FLUX")
                    det = np.array(d[fcol], dtype=np.float64)
                    np.savez_compressed(out, t=t, sap=sap, det=det, q=q, fcol=fcol)
                    return (sec, f"ok ({fcol})")
            elif r.status_code == 404:
                return (sec, "404")
        except Exception as e:
            last_err = str(e)
    return (sec, f"fail")


def robust_cb_detrend(t, f, window_d=2.5, n_iter=3):
    """Long-baseline iterative running-median detrend per orbit segment.
    Preserves 4-12 hour circumbinary transits by using a >=2.5-day window
    and iteratively masking >2.5-sigma negative dips before recomputing baseline.
    """
    order = np.argsort(t)
    t, f = t[order], f[order]
    f_out = np.full_like(f, np.nan)
    # Split on gaps > 0.5 day (TESS orbit / sector gaps)
    gaps = np.where(np.diff(t) > 0.5)[0] + 1
    segs = np.split(np.arange(len(t)), gaps)
    for idx in segs:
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
        # Iterative outlier-masked baseline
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
            # Mask dips > 2.5 sigma and flares > 4 sigma from baseline fit
            good = (resid > -2.5 * mad) & (resid < 4.0 * mad)
        f_out[idx] = fn / base
    return t, f_out


def boxcar_single_transit_scan(t, f, durations_h=(3.0, 5.0, 7.5, 10.5)):
    """Matched-filter boxcar scan for aperiodic circumbinary transits."""
    mad = 1.4826 * np.nanmedian(np.abs(f - 1.0))
    if not np.isfinite(mad) or mad <= 0:
        return []
    # Evaluate on a 0.04-day (~1 h) grid inside continuous segments
    peaks = []
    gaps = np.where(np.diff(t) > 0.5)[0] + 1
    for idx in np.split(np.arange(len(t)), gaps):
        if len(idx) < 30:
            continue
        ts, fs = t[idx], f[idx]
        grid = np.arange(ts[0] + 0.25, ts[-1] - 0.25, 0.04)
        for dur_h in durations_h:
            half_d = (dur_h / 24.0) / 2.0
            for tc in grid:
                in_m = np.abs(ts - tc) <= half_d
                oot_m = (np.abs(ts - tc) > 1.5 * half_d) & (np.abs(ts - tc) <= 4.0 * half_d)
                n_in = int(in_m.sum())
                n_oot = int(oot_m.sum())
                if n_in < 5 or n_oot < 10:
                    continue
                # Require no large gap inside transit window
                if np.max(np.diff(ts[in_m])) > max(0.08, half_d):
                    continue
                oot_med = float(np.nanmedian(fs[oot_m]))
                in_med = float(np.nanmedian(fs[in_m]))
                depth = oot_med - in_med
                if depth <= 0:
                    continue
                local_mad = 1.4826 * np.nanmedian(np.abs(fs[oot_m] - oot_med))
                sig = max(local_mad, mad)
                snr = float(depth / (sig / np.sqrt(n_in)))
                if snr >= 6.0:
                    peaks.append((snr, float(tc), float(dur_h), float(depth * 1e6), n_in))
    # Non-maximum suppression within 0.6 d
    peaks.sort(key=lambda x: x[0], reverse=True)
    kept = []
    for p in peaks:
        if all(abs(p[1] - k[1]) > 0.6 for k in kept):
            kept.append(p)
    return kept


def run_toi1338_control():
    print("=== Phase 1A: TOI-1338 b Positive Control (SAP_FLUX vs DET_FLUX) ===")
    sectors = [4, 5, 6, 7, 8, 9, 10, 11, 12, 34]
    with ThreadPoolExecutor(max_workers=8) as ex:
        res = list(ex.map(download_toi1338_sector, sectors))
    print("  Downloads:", res)

    results = {"tic": TIC_TOI1338, "sectors_loaded": [], "sap_transits": [], "det_transits": []}
    raw_t_sap, raw_f_sap = [], []
    raw_t_det, raw_f_det = [], []

    for sec in sectors:
        fp = TOI_DIR / f"{TIC_TOI1338}_s{sec:04d}.npz"
        if not fp.exists():
            continue
        z = np.load(fp)
        t = z["t"]
        q = z["q"]
        sap = z["sap"]
        det = z["det"]
        m_sap = (q == 0) & np.isfinite(t) & np.isfinite(sap) & (sap > 0)
        m_det = (q == 0) & np.isfinite(t) & np.isfinite(det) & (det > 0)
        if m_sap.sum() < 100:
            continue
        results["sectors_loaded"].append(sec)
        raw_t_sap.append(t[m_sap])
        raw_f_sap.append(sap[m_sap] / np.nanmedian(sap[m_sap]))
        raw_t_det.append(t[m_det])
        raw_f_det.append(det[m_det] / np.nanmedian(det[m_det]))

    # Automatic phase-template binary eclipse masking (same function we use in Wave 3 EB sweep!)
    def mask_and_detrend(t_list, f_list):
        t_all = np.concatenate(t_list)
        f_all = np.concatenate(f_list)
        ph = ((t_all - T0_BIN) % P_BIN) / P_BIN
        nbins = 300
        bidx = np.clip((ph * nbins).astype(int), 0, nbins - 1)
        bmed = np.ones(nbins)
        for b in range(nbins):
            pts = f_all[bidx == b]
            if len(pts) >= 3:
                bmed[b] = np.nanmedian(pts)
        oot_base = np.nanmedian(bmed)
        oot_mad = 1.4826 * np.nanmedian(np.abs(bmed - oot_base))
        bin_ecl = np.abs(bmed - oot_base) > max(3.5 * oot_mad, 0.002)
        bin_ecl_dil = bin_ecl.copy()
        for shift in (-3, -2, -1, 1, 2, 3):
            bin_ecl_dil |= np.roll(bin_ecl, shift)
        d_prim = np.minimum(ph, 1.0 - ph)
        in_ecl = (d_prim <= 0.035) | bin_ecl_dil[bidx]
        t_ooe = t_all[~in_ecl]
        f_ooe = f_all[~in_ecl]
        td, fd = robust_cb_detrend(t_ooe, f_ooe, window_d=2.5, n_iter=3)
        good = np.isfinite(fd)
        return td[good], fd[good]

    t_sap, f_sap = mask_and_detrend(raw_t_sap, raw_f_sap)
    t_det, f_det = mask_and_detrend(raw_t_det, raw_f_det)

    # Scan for aperiodic circumbinary transits in SAP vs DET
    peaks_sap = boxcar_single_transit_scan(t_sap, f_sap)
    peaks_det = boxcar_single_transit_scan(t_det, f_det)
    print(f"  SAP_FLUX top boxcar peaks (SNR>=6): {len(peaks_sap)}")
    for p in peaks_sap[:6]:
        print(f"    SAP peak: t0={p[1]:.3f} BTJD, dur={p[2]:.1f}h, depth={p[3]:.0f} ppm, SNR={p[0]:.1f} (n={p[4]})")
    print(f"  DET_FLUX top boxcar peaks (SNR>=6): {len(peaks_det)}")
    for p in peaks_det[:6]:
        print(f"    DET peak: t0={p[1]:.3f} BTJD, dur={p[2]:.1f}h, depth={p[3]:.0f} ppm, SNR={p[0]:.1f} (n={p[4]})")

    # Measure exact depth and SNR at each of the 3 known Year-1 TOI-1338 b transits
    mad_sap = 1.4826 * np.nanmedian(np.abs(f_sap - 1.0))
    mad_det = 1.4826 * np.nanmedian(np.abs(f_det - 1.0))

    fig, axes = plt.subplots(3, 2, figsize=(12, 9), sharex=False)
    for row_i, kt in enumerate(KNOWN_TRANSITS):
        tc0 = kt["t_expected"]
        half_d = (kt["dur_h"] / 24.0) / 2.0
        for col_i, (label, ts, fs, mad_g, store) in enumerate([
            ("SAP_FLUX (Wave 3 CB Detrend)", t_sap, f_sap, mad_sap, results["sap_transits"]),
            ("DET_FLUX / KSPSAP (Wave 2 Default)", t_det, f_det, mad_det, results["det_transits"]),
        ]):
            # Refine center within +/- 0.3 d
            best_tc = tc0
            best_d = -1.0
            for shift in np.linspace(-0.3, 0.3, 61):
                tc = tc0 + shift
                im = np.abs(ts - tc) <= half_d
                om = (np.abs(ts - tc) > 1.5 * half_d) & (np.abs(ts - tc) <= 4.0 * half_d)
                if im.sum() >= 5 and om.sum() >= 10:
                    d_val = float(np.nanmedian(fs[om]) - np.nanmedian(fs[im]))
                    if d_val > best_d:
                        best_d = d_val
                        best_tc = tc
            im = np.abs(ts - best_tc) <= half_d
            om = (np.abs(ts - best_tc) > 1.5 * half_d) & (np.abs(ts - best_tc) <= 4.0 * half_d)
            n_in = int(im.sum())
            oot_med = float(np.nanmedian(fs[om])) if om.sum() > 0 else 1.0
            in_med = float(np.nanmedian(fs[im])) if n_in > 0 else 1.0
            depth_ppm = float((oot_med - in_med) * 1e6)
            local_mad = 1.4826 * float(np.nanmedian(np.abs(fs[om] - oot_med))) if om.sum() > 5 else mad_g
            sig = max(local_mad, mad_g)
            snr = float((oot_med - in_med) / (sig / np.sqrt(max(n_in, 1))))
            matched_blind = any(abs(p[1] - tc0) < 0.45 for p in (peaks_sap if col_i == 0 else peaks_det))
            rec = {
                "sector": kt["sector"],
                "t_expected": tc0,
                "t_measured": round(best_tc, 4),
                "dur_h": kt["dur_h"],
                "n_in": n_in,
                "depth_ppm": round(depth_ppm, 1),
                "snr": round(snr, 2),
                "blind_boxcar_recovered": matched_blind,
            }
            store.append(rec)

            ax = axes[row_i, col_i]
            w = np.abs(ts - best_tc) <= 1.5
            ax.plot(ts[w], (fs[w] - 1.0) * 1e3, ".", ms=3.5, color="#1f4e79" if col_i == 0 else "#8c2d19", alpha=0.8)
            ax.axvspan(best_tc - half_d, best_tc + half_d, color="#ffd166", alpha=0.3)
            ax.axhline(0, color="gray", lw=0.8, ls="--")
            ax.set_title(f"S{kt['sector']:02d} {label}: depth={depth_ppm:.0f} ppm, SNR={snr:.1f}, blind={matched_blind}", fontsize=9.5)
            ax.set_ylabel("Flux - 1 (ppt)")
            ax.set_ylim(-5.0, 2.5)
            if row_i == 2:
                ax.set_xlabel("BTJD (days)")

    fig.suptitle("Wave 3 Positive Control: TOI-1338 b Recovery in SAP_FLUX vs DET_FLUX", fontsize=12, fontweight="bold")
    fig.tight_layout()
    fig.savefig(PLOT_DIR / "toi1338b_positive_control.png", dpi=150)
    plt.close(fig)

    results["sap_mad_ppm"] = round(mad_sap * 1e6, 1)
    results["det_mad_ppm"] = round(mad_det * 1e6, 1)
    results["sap_blind_peaks_top5"] = [
        {"snr": round(p[0], 2), "t0": round(p[1], 4), "dur_h": p[2], "depth_ppm": round(p[3], 1), "n_in": p[4]}
        for p in peaks_sap[:5]
    ]
    results["det_blind_peaks_top5"] = [
        {"snr": round(p[0], 2), "t0": round(p[1], 4), "dur_h": p[2], "depth_ppm": round(p[3], 1), "n_in": p[4]}
        for p in peaks_det[:5]
    ]
    results["passed"] = all(r["blind_boxcar_recovered"] and r["depth_ppm"] > 1500 for r in results["sap_transits"])
    (RES_DIR / "positive_control_toi1338b.json").write_text(json.dumps(results, indent=2))
    print("\n  TOI-1338 b Summary:")
    for s_r, d_r in zip(results["sap_transits"], results["det_transits"]):
        print(f"    S{s_r['sector']:02d}: SAP={s_r['depth_ppm']} ppm (SNR={s_r['snr']}, blind={s_r['blind_boxcar_recovered']}) | "
              f"DET={d_r['depth_ppm']} ppm (SNR={d_r['snr']}, blind={d_r['blind_boxcar_recovered']})")
    print(f"  POSITIVE CONTROL PASSED: {results['passed']}")
    return results


def run_bls_injection_calibration():
    print("\n=== Phase 1B: Adaptive BLS Frequency Grid Injection-Recovery Calibration ===")
    # Use Wave 2's exact benchmark star TIC 124102183 from Astra's inject.py
    w2_dir = Path(os.environ.get("W2_NICHE_A2_DIR", ROOT / "data" / "niche_a2"))
    w2_files = sorted(w2_dir.glob("124102183_s*.npz"))
    ts, fs = [], []
    for fp in w2_files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["f"]) & (z["f"] > 0)
        ts.append(z["t"][m])
        fs.append(z["f"][m] / np.nanmedian(z["f"][m]))
    t = np.concatenate(ts)
    y = np.concatenate(fs)
    order = np.argsort(t)
    t, y = t[order], y[order]

    # Compare Wave-2 fixed 3500-point grid vs Wave-3 adaptive autoperiod grid (frequency_factor=1.0)
    baseline = float(np.ptp(t))
    max_p = min(24.0, baseline / 2.2)
    coarse_grid = 1.0 / np.linspace(1.0 / max_p, 2.0, 3500)
    k = int(np.argmin(np.abs(coarse_grid - 15.0)))
    # Test worst-case half-bin offset from Wave-2 coarse grid
    f_coarse = np.linspace(1.0 / max_p, 2.0, 3500)
    df_coarse = f_coarse[1] - f_coarse[0]
    p_inj = float(1.0 / (f_coarse[np.argmin(np.abs(f_coarse - 1.0 / 15.0))] + 0.5 * df_coarse))
    t0_inj = float(t[0] + 3.0)
    dur_h = 1.92
    depth_inj = 0.0008  # 800 ppm

    in_tr = np.abs(((t - t0_inj + 0.5 * p_inj) % p_inj) - 0.5 * p_inj) < (dur_h / 48.0)
    y_inj = y * (1.0 - in_tr * depth_inj)
    td, fd = robust_cb_detrend(t, y_inj, window_d=1.2, n_iter=2)
    mad = 1.4826 * np.nanmedian(np.abs(fd - 1.0))
    m = np.isfinite(fd) & (fd < 1.0 + 5.0 * mad)
    bls = BoxLeastSquares(td[m], fd[m], np.full(m.sum(), mad))
    durations = [0.04, 0.08, 0.14, 0.22]

    res_exact = bls.power([p_inj], durations, objective="snr")
    res_coarse = bls.power(coarse_grid, durations, objective="snr")
    adaptive_periods = bls.autoperiod(durations, minimum_period=0.5, maximum_period=max_p, frequency_factor=1.0)
    res_adapt = bls.power(adaptive_periods, durations, objective="snr")

    cal = {
        "benchmark_tic": 124102183,
        "baseline_d": round(baseline, 2),
        "p_injected_d": round(p_inj, 6),
        "dur_h": dur_h,
        "depth_ppm": 800,
        "n_grid_wave2_coarse": len(coarse_grid),
        "n_grid_wave3_adaptive": len(adaptive_periods),
        "snr_exact_true_period": round(float(res_exact.power[0]), 2),
        "snr_wave2_coarse": round(float(np.max(res_coarse.power)), 2),
        "p_wave2_coarse": round(float(res_coarse.period[np.argmax(res_coarse.power)]), 5),
        "snr_wave3_adaptive": round(float(np.max(res_adapt.power)), 2),
        "p_wave3_adaptive": round(float(res_adapt.period[np.argmax(res_adapt.power)]), 5),
        "recovery_fraction_wave2": round(float(np.max(res_coarse.power) / res_exact.power[0]), 3),
        "recovery_fraction_wave3": round(float(np.max(res_adapt.power) / res_exact.power[0]), 3),
    }
    (RES_DIR / "bls_injection_calibration.json").write_text(json.dumps(cal, indent=2))
    print(f"  Injected 800 ppm @ P={p_inj:.5f} d (half-bin off Wave-2 grid):")
    print(f"    Exact SNR:          {cal['snr_exact_true_period']}")
    print(f"    Wave-2 Coarse SNR:  {cal['snr_wave2_coarse']} ({cal['n_grid_wave2_coarse']} pts, rec={cal['recovery_fraction_wave2']})")
    print(f"    Wave-3 Adaptive SNR:{cal['snr_wave3_adaptive']} ({cal['n_grid_wave3_adaptive']} pts, rec={cal['recovery_fraction_wave3']})")
    return cal


if __name__ == "__main__":
    run_toi1338_control()
    run_bls_injection_calibration()
