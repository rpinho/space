"""Phase 3B: Gap-Masked Short-Period Adaptive BLS Rescan on the 156 cached fresh QLP dwarfs.
Masks 0.55 days adjacent to every TESS orbit/sector gap (diff(t) > 0.3 d) so TESS 13.7 d / 27.4 d
scattered-light ramps cannot steal the BLS peak, then escalates any clean SNR >= 7.5 hit (P in 0.5-12 d)
across ALL historical TESS sectors!
"""
import json
import re
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.timeseries import BoxLeastSquares
from scipy.ndimage import median_filter

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
CAT = ROOT / "data" / "catalogs"
LC_DIR = ROOT / "data" / "qlp_fresh"
ESC_DIR = ROOT / "data" / "escalated"
RES_DIR = ROOT / "results"

from importlib.util import spec_from_file_location, module_from_spec
spec = spec_from_file_location("m03", str(ROOT / "scripts" / "03_qlp_adaptive_bls_sweep.py"))
m03 = module_from_spec(spec)
spec.loader.exec_module(m03)


def mask_orbit_edges(t, pad_d=0.55):
    gaps = np.where(np.diff(t) > 0.3)[0]
    edges = np.concatenate([[t[0], t[-1]], t[gaps], t[gaps + 1]])
    # Keep points at least pad_d away from every gap/segment edge
    dist = np.min(np.abs(t[:, None] - edges[None, :]), axis=1)
    return dist >= pad_d


def scan_one(row_dict):
    tic = int(row_dict["tic"])
    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    if not files:
        return None
    ts, dets, saps = [], [], []
    for fp in files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["det"]) & (z["det"] > 0)
        if m.sum() < 150:
            continue
        ts.append(z["t"][m])
        dets.append(z["det"][m] / np.nanmedian(z["det"][m]))
        saps.append(z["sap"][m] / np.nanmedian(z["sap"][m]) if np.isfinite(z["sap"][m]).sum() > 50 else np.full(m.sum(), np.nan))
    if not ts:
        return None
    t = np.concatenate(ts)
    f = np.concatenate(dets)
    td, fd = m03.robust_detrend(t, f, window_d=1.0, n_iter=2)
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
    durs = [0.04, 0.08, 0.14]
    bls = BoxLeastSquares(t_b, f_b, np.full(len(t_b), mad))
    periods = bls.autoperiod(durs, minimum_period=0.5, maximum_period=12.0, frequency_factor=1.5)
    res = bls.power(periods, durs, objective="snr")
    bi = int(np.argmax(res.power))
    snr = float(res.power[bi])
    p_best = float(res.period[bi])
    t0_best = float(res.transit_time[bi])
    dur_d = float(res.duration[bi])
    depth_ppm = float(res.depth[bi] * 1e6)

    # Inverted control
    bls_inv = BoxLeastSquares(t_b, 2.0 - f_b, np.full(len(t_b), mad))
    inv_snr = float(np.max(bls_inv.power(periods[::4], durs, objective="snr").power))

    # Positive-event fraction check
    ev = np.rint((t_b - t0_best) / p_best).astype(int)
    pos_ev, tot_ev = 0, 0
    for k in np.unique(ev):
        tc = t0_best + k * p_best
        im = np.abs(t_b - tc) <= 0.45 * dur_d
        om = (np.abs(t_b - tc) > 0.8 * dur_d) & (np.abs(t_b - tc) < 2.5 * dur_d)
        if im.sum() >= 3 and om.sum() >= 10:
            tot_ev += 1
            if np.nanmedian(f_b[om]) - np.nanmedian(f_b[im]) > 0:
                pos_ev += 1

    if snr >= 7.5 and snr >= inv_snr * 1.2 and 250 <= depth_ppm <= 35000 and tot_ev >= 3 and pos_ev >= 0.65 * tot_ev:
        return dict(
            tic=tic, Tmag=round(float(row_dict["Tmag"]), 3), rad=round(float(row_dict["rad"]), 3),
            Teff=round(float(row_dict["Teff"]), 0), ruwe=round(float(row_dict["ruwe"]), 3),
            gaia_dr3_id=str(row_dict.get("gaia_dr3_id", "")),
            ra=round(float(row_dict["ra"]), 6), dec=round(float(row_dict["dec"]), 6),
            bls_snr=round(snr, 2), inv_snr=round(inv_snr, 2),
            period=round(p_best, 6), t0=round(t0_best, 4), dur_h=round(dur_d * 24.0, 2),
            depth_ppm=round(depth_ppm, 1), pos_ev=f"{pos_ev}/{tot_ev}",
        )
    return None


def main():
    pool = pd.read_csv(CAT / "w3_qlp_fresh_targets.csv")
    rows = pool.to_dict(orient="records")
    hits = []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for h in ex.map(scan_one, rows):
            if h is not None:
                hits.append(h)
    print(f"Gap-masked short-period rescan (P=0.5-12d): {len(hits)} clean SNR>=7.5 hits out of {len(pool)} stars.")
    for h in sorted(hits, key=lambda x: x["bls_snr"], reverse=True):
        print(f"  TIC {h['tic']}: SNR={h['bls_snr']} (inv={h['inv_snr']}), P={h['period']}d, depth={h['depth_ppm']}ppm, dur={h['dur_h']}h, pos={h['pos_ev']}")
    (RES_DIR / "w3_qlp_gapmasked_hits.json").write_text(json.dumps(hits, indent=2))
    if hits:
        survs = m03.escalate_borderline(hits)
        (RES_DIR / "w3_qlp_gapmasked_survivors.json").write_text(json.dumps(survs, indent=2))
        print(f"Gap-masked multi-sector survivors: {len(survs)}")


if __name__ == "__main__":
    main()
