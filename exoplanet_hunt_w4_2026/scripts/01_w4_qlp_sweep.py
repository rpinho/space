"""Phase 1 (Track A): Wave 4 Deep Multi-Sector QLP FFI Bright Quiet Dwarf Sweep.

Sweeps 1,600+ fresh bright quiet QLP FFI dwarfs (Tmag < 11.5, RUWE < 1.2, strictly
excluding Waves 1-3, ExoFOP TOI/CTOI, NEA, Prsa EBs, and SPOC 2-min) using:
  - 0.55 d TESS orbit-edge masking from the initial pass
  - Dual DET_FLUX + SAP_FLUX Adaptive BLS (autoperiod, P = 0.5-18 d)
  - Positive-event consistency + inverted-flux control
  - Automatic SNR >= 7.5 multi-sector escalation across ALL historical TESS sectors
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
LC_DIR = DATA_ROOT / "qlp_fresh"
ESC_DIR = DATA_ROOT / "escalated"
RES_DIR = REPO_DIR / "results"
for d in (CAT_DIR, LC_DIR, ESC_DIR, RES_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=64, pool_maxsize=64)
SESSION.mount("https://", ADAPTER)


def download_qlp_to(job):
    tic, sec, out_dir = job
    out = Path(out_dir) / f"{tic}_s{sec:04d}.npz"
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
                    fsml = np.array(d["DET_FLUX_SML"], dtype=np.float64) if "DET_FLUX_SML" in cols else (
                        np.array(d["KSPSAP_FLUX_SML"], dtype=np.float64) if "KSPSAP_FLUX_SML" in cols else np.full_like(t, np.nan)
                    )
                    flag = np.array(d["DET_FLUX_LAG"], dtype=np.float64) if "DET_FLUX_LAG" in cols else (
                        np.array(d["KSPSAP_FLUX_LAG"], dtype=np.float64) if "KSPSAP_FLUX_LAG" in cols else np.full_like(t, np.nan)
                    )
                    np.savez_compressed(out, t=t, sap=sap, det=det, fsml=fsml, flag=flag, q=q)
                    return (tic, sec, "ok")
            elif r.status_code == 404:
                return (tic, sec, "404")
        except Exception:
            pass
    return (tic, sec, "fail")


def robust_detrend(t, f, window_d=1.2, n_iter=2):
    order = np.argsort(t)
    t, f = t[order], f[order]
    f_out = np.full_like(f, np.nan)
    gaps = np.where(np.diff(t) > 0.5)[0] + 1
    for idx in np.split(np.arange(len(t)), gaps):
        if len(idx) < 25:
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
            if good.sum() < 15:
                break
            fn_i = np.interp(ts, ts[good], fn[good])
            base = median_filter(fn_i, size=win, mode="nearest")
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


def run_bls_channel(t, f, max_p=18.0):
    td, fd = robust_detrend(t, f, window_d=1.2, n_iter=2)
    ok = np.isfinite(fd)
    if ok.sum() < 300:
        return None
    td, fd = td[ok], fd[ok]
    keep = mask_orbit_edges(td, pad_d=0.55)
    if keep.sum() < 250:
        return None
    td, fd = td[keep], fd[keep]
    mad = float(1.4826 * np.nanmedian(np.abs(fd - 1.0)))
    if mad > 0.008 or mad <= 0:
        return None
    m_hi = fd < 1.0 + 5.0 * mad
    t_b, f_b = td[m_hi], fd[m_hi]
    baseline = float(np.ptp(t_b))
    p_hi = min(max_p, baseline / 2.2)
    if p_hi < 1.0:
        return None
    durs = [0.04, 0.08, 0.14, 0.22]
    bls = BoxLeastSquares(t_b, f_b, np.full(len(t_b), mad))
    periods = bls.autoperiod(durs, minimum_period=0.5, maximum_period=p_hi, frequency_factor=1.5)
    if len(periods) > 45000:
        periods = periods[np.linspace(0, len(periods) - 1, 45000).astype(int)]
    res = bls.power(periods, durs, objective="snr")
    bi = int(np.argmax(res.power))
    snr = float(res.power[bi])
    p_best = float(res.period[bi])
    t0_best = float(res.transit_time[bi])
    dur_d = float(res.duration[bi])
    depth_ppm = float(res.depth[bi] * 1e6)

    bls_inv = BoxLeastSquares(t_b, 2.0 - f_b, np.full(len(t_b), mad))
    inv_snr = float(np.max(bls_inv.power(periods[::4], durs, objective="snr").power))

    ev = np.rint((t_b - t0_best) / p_best).astype(int)
    pos_ev, tot_ev = 0, 0
    ev_deps = []
    for k in np.unique(ev):
        tc = t0_best + k * p_best
        im = np.abs(t_b - tc) <= 0.45 * dur_d
        om = (np.abs(t_b - tc) > 0.8 * dur_d) & (np.abs(t_b - tc) < 2.5 * dur_d)
        if im.sum() >= 3 and om.sum() >= 10:
            tot_ev += 1
            d_k = float((np.nanmedian(f_b[om]) - np.nanmedian(f_b[im])) * 1e6)
            ev_deps.append(d_k)
            if d_k > 0:
                pos_ev += 1

    med_ev = float(np.median(ev_deps)) if ev_deps else 0.0
    max_ev = float(np.max(ev_deps)) if ev_deps else 0.0
    return dict(
        mad_ppm=round(mad * 1e6, 1),
        snr=round(snr, 2),
        inv_snr=round(inv_snr, 2),
        period=round(p_best, 6),
        t0=round(t0_best, 4),
        dur_h=round(dur_d * 24.0, 2),
        depth_ppm=round(depth_ppm, 1),
        pos_ev=pos_ev,
        tot_ev=tot_ev,
        med_ev_ppm=round(med_ev, 1),
        max_ev_ppm=round(max_ev, 1),
    )


def analyze_qlp_star(row_dict):
    tic = int(row_dict["tic"])
    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    if not files:
        return dict(tic=tic, status="no_data"), None
    ts_d, dets, ts_s, saps = [], [], [], []
    for fp in files:
        z = np.load(fp)
        md = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["det"]) & (z["det"] > 0)
        if md.sum() >= 150:
            ts_d.append(z["t"][md])
            dets.append(z["det"][md] / np.nanmedian(z["det"][md]))
        ms = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0)
        if ms.sum() >= 150:
            ts_s.append(z["t"][ms])
            saps.append(z["sap"][ms] / np.nanmedian(z["sap"][ms]))
    if not ts_d:
        return dict(tic=tic, status="no_good_pts"), None

    res_det = run_bls_channel(np.concatenate(ts_d), np.concatenate(dets), max_p=18.0)
    res_sap = run_bls_channel(np.concatenate(ts_s), np.concatenate(saps), max_p=18.0) if ts_s else None

    if res_det is None and res_sap is None:
        return dict(tic=tic, n_sec=len(ts_d), status="noisy_or_fail"), None

    # Pick primary trigger channel (prefer DET_FLUX if strong, else SAP_FLUX if SAP finds a cleaner signal)
    best_ch = "det"
    best = res_det
    if best is None or (res_sap is not None and res_sap["snr"] > best["snr"] + 1.5 and res_sap["snr"] >= 1.25 * res_sap["inv_snr"]):
        best_ch = "sap"
        best = res_sap

    summ = dict(
        tic=tic,
        Tmag=round(float(row_dict["Tmag"]), 3),
        rad=round(float(row_dict["rad"]), 3),
        Teff=round(float(row_dict["Teff"]), 0),
        ruwe=round(float(row_dict["ruwe"]), 3),
        gaia_dr3_id=str(row_dict.get("gaia_dr3_id", "")),
        ra=round(float(row_dict["ra"]), 6),
        dec=round(float(row_dict["dec"]), 6),
        n_sec=len(ts_d),
        channel=best_ch,
        mad_ppm=best["mad_ppm"],
        bls_snr=best["snr"],
        inv_snr=best["inv_snr"],
        period=best["period"],
        t0=best["t0"],
        dur_h=best["dur_h"],
        depth_ppm=best["depth_ppm"],
        pos_ev=f"{best['pos_ev']}/{best['tot_ev']}",
        med_ev_ppm=best["med_ev_ppm"],
        max_ev_ppm=best["max_ev_ppm"],
        det_snr=res_det["snr"] if res_det else 0.0,
        sap_snr=res_sap["snr"] if res_sap else 0.0,
        status="ok",
    )

    esc = None
    # Wave 4 Escalation Trigger: SNR >= 7.5, beats inverted control, non-outlier dominated, >= 3 transits
    if (
        best["snr"] >= 7.5
        and best["snr"] >= best["inv_snr"] * 1.15
        and 200 <= best["depth_ppm"] <= 40000
        and best["tot_ev"] >= 3
        and best["pos_ev"] >= 0.65 * best["tot_ev"]
        and best["med_ev_ppm"] >= 150.0
    ):
        esc = summ.copy()
    return summ, esc


def query_all_qlp_sectors_mast(tic):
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
    for _ in range(2):
        try:
            r = SESSION.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=30)
            if r.status_code == 200:
                rows = r.json().get("data", [])
                return sorted(set(int(m.group(1)) for row in rows for m in [re.search(r"s(\d{4})", row.get("obs_id", ""))] if m))
        except Exception:
            pass
    return []


def escalate_borderline(esc_list):
    print(f"\n=== Escalating {len(esc_list)} borderline (SNR >= 7.5) QLP targets to ALL historical TESS sectors ===")
    survivors = []
    all_esc_results = []
    for idx_c, c in enumerate(sorted(esc_list, key=lambda x: x["bls_snr"], reverse=True), 1):
        tic = int(c["tic"])
        secs = query_all_qlp_sectors_mast(tic)
        if not secs:
            continue
        jobs = [(tic, s, str(ESC_DIR)) for s in secs]
        with ThreadPoolExecutor(max_workers=12) as ex:
            list(ex.map(download_qlp_to, jobs))

        files = sorted(ESC_DIR.glob(f"{tic}_s*.npz"))
        ts_all, fs_all, ts_sap, fs_sap, sec_nums = [], [], [], [], []
        ts_hist, fs_hist = [], []
        for fp in files:
            m_sec = re.search(r"_s(\d{4})\.npz$", fp.name)
            snum = int(m_sec.group(1)) if m_sec else 0
            z = np.load(fp)
            m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["det"]) & (z["det"] > 0)
            if m.sum() < 100:
                continue
            td, fd = robust_detrend(z["t"][m], z["det"][m], window_d=1.2, n_iter=2)
            ok = np.isfinite(fd)
            if ok.sum() < 80:
                continue
            td, fd = td[ok], fd[ok]
            keep = mask_orbit_edges(td, pad_d=0.55)
            if keep.sum() < 60:
                continue
            sec_nums.append(snum)
            ts_all.append(td[keep])
            fs_all.append(fd[keep])
            if snum < 101:
                ts_hist.append(td[keep])
                fs_hist.append(fd[keep])
            ms = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0)
            if ms.sum() >= 100:
                ts2, fs2 = robust_detrend(z["t"][ms], z["sap"][ms], window_d=1.2, n_iter=2)
                ok2 = np.isfinite(fs2)
                if ok2.sum() >= 80:
                    ts2, fs2 = ts2[ok2], fs2[ok2]
                    k2 = mask_orbit_edges(ts2, pad_d=0.55)
                    if k2.sum() >= 60:
                        ts_sap.append(ts2[k2])
                        fs_sap.append(fs2[k2])

        if len(sec_nums) < 2:
            continue
        t_all = np.concatenate(ts_all)
        f_all = np.concatenate(fs_all)
        order = np.argsort(t_all)
        t_all, f_all = t_all[order], f_all[order]
        mad = float(1.4826 * np.nanmedian(np.abs(f_all - 1.0)))
        if mad <= 0:
            continue
        m_hi = f_all < 1.0 + 5.0 * mad
        t_b, f_b = t_all[m_hi], f_all[m_hi]

        p0 = float(c["period"])
        bls = BoxLeastSquares(t_b, f_b, np.full(len(t_b), mad))
        durs = [0.04, 0.08, 0.14, 0.22]
        p_grid = np.concatenate([
            np.linspace(max(0.45, p0 * 0.96), p0 * 1.04, 12000),
            np.linspace(max(0.45, 0.5 * p0 * 0.97), 0.5 * p0 * 1.03, 4000),
            np.linspace(2.0 * p0 * 0.97, 2.0 * p0 * 1.03, 4000),
        ])
        res = bls.power(p_grid, durs, objective="snr")
        bi = int(np.argmax(res.power))
        joint_snr = float(res.power[bi])
        p_ref = float(res.period[bi])
        t0_ref = float(res.transit_time[bi])
        dur_ref = float(res.duration[bi])
        dep_ref = float(res.depth[bi] * 1e6)

        hist_snr = 0.0
        if ts_hist:
            th = np.concatenate(ts_hist)
            fh = np.concatenate(fs_hist)
            mad_h = float(1.4826 * np.nanmedian(np.abs(fh - 1.0)))
            mh = fh < 1.0 + 5.0 * mad_h
            if mh.sum() > 80 and mad_h > 0:
                bh = BoxLeastSquares(th[mh], fh[mh], np.full(mh.sum(), mad_h))
                rh = bh.power([p_ref], [dur_ref], objective="snr")
                hist_snr = float(rh.power[0])

        ph = ((t_b - t0_ref + 0.5 * p_ref) % p_ref) - 0.5 * p_ref
        ev = np.rint((t_b - t0_ref) / p_ref).astype(int)
        in_m = np.abs(ph) < 0.45 * dur_ref
        oot_m = (np.abs(ph) > 0.8 * dur_ref) & (np.abs(ph) < 2.5 * dur_ref)
        oot_med = float(np.nanmedian(f_b[oot_m])) if oot_m.sum() > 20 else 1.0

        # Individual event depth consistency (guards against single-outlier artifacts)
        pos_ev, tot_ev, ev_deps = 0, 0, []
        for k in np.unique(ev[in_m]):
            mk = (ev == k) & in_m
            mo = (ev == k) & oot_m
            if mk.sum() >= 2 and mo.sum() >= 5:
                tot_ev += 1
                dk = float((np.nanmedian(f_b[mo]) - np.nanmedian(f_b[mk])) * 1e6)
                ev_deps.append(dk)
                if dk > 0:
                    pos_ev += 1
        med_ev_all = float(np.median(ev_deps)) if ev_deps else 0.0
        max_ev_all = float(np.max(ev_deps)) if ev_deps else 0.0

        # SAP_FLUX depth at refined ephemeris
        sap_dep_ppm = np.nan
        if ts_sap:
            tsa = np.concatenate(ts_sap)
            fsa = np.concatenate(fs_sap)
            phs = ((tsa - t0_ref + 0.5 * p_ref) % p_ref) - 0.5 * p_ref
            ins = np.abs(phs) < 0.45 * dur_ref
            oots = (np.abs(phs) > 0.8 * dur_ref) & (np.abs(phs) < 2.5 * dur_ref)
            if ins.sum() >= 5 and oots.sum() >= 20:
                sap_dep_ppm = float((np.nanmedian(fsa[oots]) - np.nanmedian(fsa[ins])) * 1e6)

        odd_m = in_m & (ev % 2 != 0)
        even_m = in_m & (ev % 2 == 0)
        d_odd = float((oot_med - np.nanmedian(f_b[odd_m])) * 1e6) if odd_m.sum() >= 5 else np.nan
        d_even = float((oot_med - np.nanmedian(f_b[even_m])) * 1e6) if even_m.sum() >= 5 else np.nan
        se_odd = float(mad * 1e6 / np.sqrt(max(odd_m.sum(), 1)))
        se_even = float(mad * 1e6 / np.sqrt(max(even_m.sum(), 1)))
        oe_sigma = float(abs(d_odd - d_even) / np.hypot(se_odd, se_even)) if np.isfinite(d_odd) and np.isfinite(d_even) else 99.0

        sec_ph = ((t_b - (t0_ref + 0.5 * p_ref) + 0.5 * p_ref) % p_ref) - 0.5 * p_ref
        sec_in = np.abs(sec_ph) < 0.45 * dur_ref
        d_sec = float((oot_med - np.nanmedian(f_b[sec_in])) * 1e6) if sec_in.sum() >= 5 else 0.0
        se_sec = float(mad * 1e6 / np.sqrt(max(sec_in.sum(), 1)))
        sec_sigma = float(d_sec / se_sec) if se_sec > 0 else 0.0

        rec = dict(
            c,
            all_sectors=sec_nums,
            n_all_sectors=len(sec_nums),
            n_hist_sectors=len(ts_hist),
            joint_snr=round(joint_snr, 2),
            hist_snr=round(hist_snr, 2),
            refined_period=round(p_ref, 7),
            refined_t0=round(t0_ref, 5),
            refined_dur_h=round(dur_ref * 24.0, 2),
            refined_depth_ppm=round(dep_ref, 1),
            sap_depth_ppm=round(sap_dep_ppm, 1) if np.isfinite(sap_dep_ppm) else None,
            all_pos_ev=f"{pos_ev}/{tot_ev}",
            med_ev_all_ppm=round(med_ev_all, 1),
            max_ev_all_ppm=round(max_ev_all, 1),
            oe_sigma=round(oe_sigma, 2),
            sec_depth_ppm=round(d_sec, 1),
            sec_sigma=round(sec_sigma, 2),
        )
        all_esc_results.append(rec)
        print(
            f"  [{idx_c}/{len(esc_list)}] TIC {tic}: {len(sec_nums)} secs ({len(ts_hist)} hist) | "
            f"2-sec SNR={c['bls_snr']} -> Joint={rec['joint_snr']} (Hist={rec['hist_snr']}), "
            f"P={rec['refined_period']}d, dep={rec['refined_depth_ppm']}ppm (SAP={rec['sap_depth_ppm']}), "
            f"med_ev={rec['med_ev_all_ppm']}ppm, pos={rec['all_pos_ev']}, OE={rec['oe_sigma']}sig, Sec={rec['sec_sigma']}sig"
        )
        if (
            joint_snr >= 10.0
            and (len(ts_hist) == 0 or hist_snr >= 4.5)
            and oe_sigma < 3.5
            and sec_sigma < 3.5
            and tot_ev >= 4
            and pos_ev >= 0.65 * tot_ev
            and med_ev_all >= 180.0
            and (rec["sap_depth_ppm"] is None or rec["sap_depth_ppm"] > 100.0)
        ):
            survivors.append(rec)
    (RES_DIR / "w4_qlp_escalated_all.json").write_text(json.dumps(all_esc_results, indent=2))
    return survivors


def main():
    pool = pd.read_csv(CAT_DIR / "w4_qlp_fresh_targets.csv")
    jobs = []
    for _, r in pool.iterrows():
        for s in str(r["sectors"]).split(","):
            jobs.append((int(r["tic"]), int(s), str(LC_DIR)))
    print(f"Downloading {len(jobs):,} fresh QLP dual-sector light curves across {len(pool):,} RUWE<1.2 bright dwarfs...")
    ok_cnt = 0
    with ThreadPoolExecutor(max_workers=32) as ex:
        for tic, sec, st in ex.map(download_qlp_to, jobs):
            if st in ("ok", "cached"):
                ok_cnt += 1
    print(f"Downloaded/cached {ok_cnt:,} / {len(jobs):,} QLP light curves.")

    rows = pool.to_dict(orient="records")
    summaries, escalated_in = [], []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for summ, esc in ex.map(analyze_qlp_star, rows):
            summaries.append(summ)
            if esc is not None:
                escalated_in.append(esc)

    sdf = pd.DataFrame(summaries)
    sdf.to_csv(RES_DIR / "w4_qlp_fresh_sweep.csv", index=False)
    (RES_DIR / "w4_qlp_borderline_escalated.json").write_text(json.dumps(escalated_in, indent=2))
    usable = int((sdf["status"] == "ok").sum())
    print(f"\n2-sector Adaptive BLS done: {len(sdf):,} swept, {usable:,} usable, {len(escalated_in)} triggered SNR>=7.5 escalation.")

    survivors = escalate_borderline(escalated_in)
    (RES_DIR / "w4_qlp_multisector_survivors.json").write_text(json.dumps(survivors, indent=2))
    print(f"\n=== Track A Complete: {len(survivors)} multi-sector QLP survivors ===")


if __name__ == "__main__":
    main()
