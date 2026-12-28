"""Phase 3: Wave 4 Deep Multi-Sector Vetting, Independent Raw-Pixel Multi-Aperture
Extraction, Background-Corrected STScI TESS PRF Difference-Image Centroiding,
Gaia DR3 42" Neighbor Dilution & NEB Budget, Odd/Even & Secondary-Eclipse Checks,
Physical Duration Check, and Live Prior-Art Check (ExoFOP TOI/CTOI/TCE, NEA, arXiv).
"""
import argparse
import io
import json
import os
import re
import warnings
import zipfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates, median_filter
from scipy.optimize import least_squares
from scipy.stats import trim_mean

warnings.filterwarnings("ignore")

REPO_DIR = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get("W4_DATA_ROOT", REPO_DIR / "data"))
W2_CAT = Path(os.environ.get("W2_CAT_DIR", REPO_DIR / "data" / "catalogs"))
CAT_DIR = DATA_ROOT / "catalogs"
TPF_DIR = DATA_ROOT / "tpf"
ESC_DIR = DATA_ROOT / "escalated"
RES_DIR = REPO_DIR / "results"
PLOT_DIR = REPO_DIR / "plots"
for d in (TPF_DIR, ESC_DIR, RES_DIR, PLOT_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=16, pool_maxsize=16)
SESSION.mount("https://", ADAPTER)


def query_all_qlp_sectors(tic):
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


def download_qlp_sector(tic, sec):
    out = ESC_DIR / f"{tic}_s{sec:04d}.npz"
    if out.exists() and out.stat().st_size > 1000:
        z = np.load(out, allow_pickle=True)
        if "meta" in z:
            return out
    t16 = f"{int(tic):016d}"
    url = (
        f"https://mast.stsci.edu/api/v0.1/Download/file/?uri="
        f"mast:HLSP/qlp/s{sec:04d}/{t16[:4]}/{t16[4:8]}/{t16[8:12]}/{t16[12:16]}/"
        f"hlsp_qlp_tess_ffi_s{sec:04d}-{t16}_tess_v01_llc.fits"
    )
    for _ in range(2):
        try:
            r = SESSION.get(url, timeout=35)
            if r.status_code == 200 and len(r.content) > 4000:
                with fits.open(io.BytesIO(r.content)) as hdul:
                    hdr = hdul[0].header
                    d = hdul[1].data
                    cols = hdul[1].columns.names
                    t = np.array(d["TIME"], dtype=np.float64)
                    q = np.array(d["QUALITY"], dtype=np.int32)
                    sap = np.array(d["SAP_FLUX"], dtype=np.float64) if "SAP_FLUX" in cols else np.full_like(t, np.nan)
                    fcol = "DET_FLUX" if "DET_FLUX" in cols else ("KSPSAP_FLUX" if "KSPSAP_FLUX" in cols else "SAP_FLUX")
                    det = np.array(d[fcol], dtype=np.float64)
                    meta = {
                        "Tmag": float(hdr.get("TESSMAG", np.nan)),
                        "rad": float(hdr.get("RADIUS", np.nan)),
                        "mass": float(hdr.get("MASS", np.nan)),
                        "Teff": float(hdr.get("TEFF", np.nan)),
                        "logg": float(hdr.get("LOGG", np.nan)),
                        "ra": float(hdr.get("RA_OBJ", np.nan)),
                        "dec": float(hdr.get("DEC_OBJ", np.nan)),
                    }
                    np.savez_compressed(out, t=t, sap=sap, det=det, q=q, meta=json.dumps(meta))
                    return out
        except Exception:
            pass
    return out if out.exists() else None


def robust_detrend(t, f, window_d=1.2, n_iter=2):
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


def fit_constrained_trapezoid(dt_d, flux, depth0, dur0_d):
    m = np.abs(dt_d) < max(0.18, 2.5 * dur0_d)
    x = dt_d[m]
    y = flux[m]
    if len(x) < 15:
        return dict(dt0_d=0.0, depth_ppm=round(depth0 * 1e6, 1), t14_h=round(dur0_d * 24.0, 3), t23_h=np.nan, t23_over_t14=np.nan)

    def trap_model(u):
        dt0, dep, t14, frac = u
        t23 = frac * t14
        ax = np.abs(x - dt0)
        half14 = 0.5 * t14
        half23 = 0.5 * t23
        mod = np.ones_like(x)
        in_flat = ax <= half23
        mod[in_flat] = 1.0 - dep
        in_ing = (ax > half23) & (ax < half14)
        if np.any(in_ing):
            slope_w = max(half14 - half23, 1e-6)
            mod[in_ing] = 1.0 - dep * (half14 - ax[in_ing]) / slope_w
        return mod

    p0 = [0.0, max(1e-4, depth0), max(0.02, dur0_d), 0.7]
    lb = [-0.5 * dur0_d, 1e-5, 0.01, 0.0]
    ub = [0.5 * dur0_d, 0.2, min(0.8, 3.0 * dur0_d), 0.98]
    res = least_squares(lambda u: y - trap_model(u), p0, bounds=(lb, ub), loss="soft_l1", f_scale=0.001)
    dt0, dep, t14, frac = res.x
    return dict(
        dt0_d=round(float(dt0), 6),
        depth_ppm=round(float(dep * 1e6), 1),
        t14_h=round(float(t14 * 24.0), 3),
        t23_h=round(float(frac * t14 * 24.0), 3),
        t23_over_t14=round(float(frac), 3),
    )


def query_gaia_42arcsec(ra, dec):
    p = {"service": "Mast.Catalogs.GaiaDR3.Cone", "format": "json", "params": {"ra": ra, "dec": dec, "radius": 0.0117}}
    r = SESSION.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(p)}, timeout=25)
    r.raise_for_status()
    data = r.json().get("data", [])
    sources = []
    for row in data:
        sid = row.get("source_id")
        sra = row.get("ra")
        sdec = row.get("dec")
        if sra is None or sdec is None:
            continue
        gmag = row.get("phot_g_mean_mag")
        bprp = row.get("bp_rp")
        ruwe = row.get("ruwe")
        plx = row.get("parallax")
        dE = (float(sra) - ra) * np.cos(np.radians(dec)) * 3600.0
        dN = (float(sdec) - dec) * 3600.0
        sep = float(np.hypot(dE, dN))
        pa = (np.degrees(np.arctan2(dE, dN)) + 360.0) % 360.0
        vmag = np.nan
        if gmag is not None and bprp is not None and np.isfinite(float(gmag)) and np.isfinite(float(bprp)):
            c = float(bprp)
            vmag = float(gmag) + 0.02704 - 0.01424 * c + 0.2156 * (c ** 2) - 0.01426 * (c ** 3)
        sources.append(dict(
            source_id=str(sid), ra=round(float(sra), 6), dec=round(float(sdec), 6),
            sep_arcsec=round(sep, 2), pa_deg=round(float(pa), 1),
            dE_arcsec=round(float(dE), 2), dN_arcsec=round(float(dN), 2),
            Gmag=round(float(gmag), 3) if gmag is not None else np.nan,
            bp_rp=round(float(bprp), 3) if bprp is not None else np.nan,
            Vmag_est=round(float(vmag), 3) if np.isfinite(vmag) else np.nan,
            ruwe=round(float(ruwe), 3) if ruwe is not None else np.nan,
            parallax_mas=round(float(plx), 3) if plx is not None else np.nan,
        ))
    sources.sort(key=lambda x: x["sep_arcsec"])
    return sources


def download_tesscut(tic, ra, dec, sector):
    out = TPF_DIR / f"tpf_{tic}_s{sector:04d}.fits"
    if out.exists() and out.stat().st_size > 10000:
        return out
    url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={ra:.6f}&dec={dec:.6f}&y=11&x=11&sector={sector}"
    for _ in range(2):
        try:
            r = SESSION.get(url, timeout=60)
            if r.status_code == 200 and len(r.content) > 5000:
                with zipfile.ZipFile(io.BytesIO(r.content)) as zf:
                    fits_names = [n for n in zf.namelist() if n.endswith(".fits")]
                    if fits_names:
                        out.write_bytes(zf.read(fits_names[0]))
                        return out
        except Exception:
            pass
    return None


def get_stsci_prf(cam, ccd, col, row):
    base = f"https://archive.stsci.edu/missions/tess/models/prf_fitsfiles/start_s0004/cam{cam}_ccd{ccd}/"
    cache = TPF_DIR / f"prf_index_cam{cam}_ccd{ccd}.html"
    if not cache.exists() or cache.stat().st_size < 500:
        r = SESSION.get(base, timeout=20)
        r.raise_for_status()
        cache.write_text(r.text)
    files = re.findall(r'href="(.*?-row([0-9]+)-col([0-9]+)\.fits)"', cache.read_text())
    cols_u = sorted(set(int(f[2]) for f in files))
    rows_u = sorted(set(int(f[1]) for f in files))

    def interp_weights(v, grid):
        lo = max([g for g in grid if g <= v], default=grid[0])
        hi = min([g for g in grid if g > v], default=grid[-1])
        if lo == hi:
            return {lo: 1.0}
        return {lo: (hi - v) / (hi - lo), hi: (v - lo) / (hi - lo)}

    wx = interp_weights(col, cols_u)
    wy = interp_weights(row, rows_u)
    ps = 0.0
    for fname, r_str, c_str in files:
        ri, ci = int(r_str), int(c_str)
        if ci in wx and ri in wy:
            p_local = TPF_DIR / fname
            if not p_local.exists():
                rr = SESSION.get(base + fname, timeout=25)
                rr.raise_for_status()
                p_local.write_bytes(rr.content)
            ps = ps + fits.getdata(p_local) * wx[ci] * wy[ri]
    return ps


def extract_raw_pixel_apertures(tpf_paths, ra, dec, period, t0, dur_h):
    """Independent raw-pixel circular aperture extraction (1.5, 1.8, 2.2, 3.0 px)
    with per-cadence rim background subtraction and background-transit correlation check.
    """
    radii = (1.5, 1.8, 2.2, 3.0)
    ap_times = {r: [] for r in radii}
    ap_fluxes = {r: [] for r in radii}
    bg_times, bg_vals = [], []

    for fp in sorted(tpf_paths):
        try:
            with fits.open(fp) as hd:
                d = hd[1].data
                t = np.array(d["TIME"], dtype=np.float64)
                q = np.array(d["QUALITY"], dtype=np.int32)
                y = np.array(d["FLUX"], dtype=np.float64)
                w = WCS(hd[2].header)
                tx, ty = map(float, w.world_to_pixel_values(ra, dec))
        except Exception:
            continue
        good = np.isfinite(t) & (q == 0) & np.all(np.isfinite(y), axis=(1, 2))
        t, y = t[good], y[good]
        if len(t) < 50:
            continue
        ny, nx = y.shape[1:]
        yy, xx = np.indices((ny, nx))
        rr = np.hypot(xx - tx, yy - ty)
        rim = (xx == 0) | (yy == 0) | (xx == nx - 1) | (yy == ny - 1)
        bg = np.median(y[:, rim], axis=1)
        y_sub = y - bg[:, None, None]

        bg_med = float(np.nanmedian(bg))
        if np.isfinite(bg_med) and abs(bg_med) > 0:
            bg_times.append(t)
            bg_vals.append(bg - bg_med)

        for rad_px in radii:
            ap = rr <= rad_px
            if ap.sum() < 4:
                continue
            fl = np.sum(y_sub[:, ap], axis=1)
            pos = np.isfinite(fl) & (fl > 0)
            if pos.sum() < 50:
                continue
            td, fd = robust_detrend(t[pos], fl[pos], window_d=1.2, n_iter=2)
            ok = np.isfinite(fd)
            if ok.sum() >= 40:
                ap_times[rad_px].append(td[ok])
                ap_fluxes[rad_px].append(fd[ok])

    dur_d = dur_h / 24.0
    results = {}
    for rad_px in radii:
        if not ap_times[rad_px]:
            continue
        tt = np.concatenate(ap_times[rad_px])
        ff = np.concatenate(ap_fluxes[rad_px])
        mad = float(1.4826 * np.nanmedian(np.abs(ff - 1.0)))
        if period and period > 0:
            dt = ((tt - t0 + 0.5 * period) % period) - 0.5 * period
            ev = np.rint((tt - t0) / period).astype(int)
        else:
            dt = tt - t0
            ev = np.zeros(len(tt), dtype=int)
        in_m = np.abs(dt) <= 0.45 * dur_d
        oot_m = (np.abs(dt) > 0.8 * dur_d) & (np.abs(dt) < 2.5 * dur_d)
        if in_m.sum() < 5 or oot_m.sum() < 15:
            continue
        oot_med = float(np.nanmedian(ff[oot_m]))
        dep_ppm = float((oot_med - np.nanmedian(ff[in_m])) * 1e6)
        se_ppm = float(mad * 1e6 / np.sqrt(max(in_m.sum(), 1)))
        snr = float(dep_ppm / se_ppm) if se_ppm > 0 else 0.0
        pos_ev, tot_ev = 0, 0
        for k in np.unique(ev[in_m]):
            mk = (ev == k) & in_m
            mo = (ev == k) & oot_m
            if mk.sum() >= 2 and mo.sum() >= 4:
                tot_ev += 1
                if np.nanmedian(ff[mo]) - np.nanmedian(ff[mk]) > 0:
                    pos_ev += 1
        results[f"r_{rad_px:.1f}px"] = {
            "depth_ppm": round(dep_ppm, 1),
            "se_ppm": round(se_ppm, 1),
            "snr": round(snr, 2),
            "mad_ppm": round(mad * 1e6, 1),
            "positive_transits": f"{pos_ev}/{tot_ev}",
        }

    # Check rim background shift during transit vs OOT
    bg_check = {}
    if bg_times:
        tb = np.concatenate(bg_times)
        bv = np.concatenate(bg_vals)
        dt_b = ((tb - t0 + 0.5 * period) % period) - 0.5 * period if (period and period > 0) else (tb - t0)
        in_b = np.abs(dt_b) <= 0.45 * dur_d
        oot_b = (np.abs(dt_b) > 0.8 * dur_d) & (np.abs(dt_b) < 2.5 * dur_d)
        if in_b.sum() >= 5 and oot_b.sum() >= 15:
            bg_mad = float(1.4826 * np.nanmedian(np.abs(bv[oot_b] - np.nanmedian(bv[oot_b]))))
            bg_shift = float(np.nanmedian(bv[in_b]) - np.nanmedian(bv[oot_b]))
            bg_sig = float(bg_shift / (bg_mad / np.sqrt(max(in_b.sum(), 1)))) if bg_mad > 0 else 0.0
            bg_check = {
                "rim_bg_in_minus_oot_e_s_px": round(bg_shift, 2),
                "rim_bg_mad_e_s_px": round(bg_mad, 2),
                "rim_bg_shift_sigma": round(bg_sig, 2),
            }

    ratio_30_15 = None
    if "r_1.5px" in results and "r_3.0px" in results and results["r_1.5px"]["depth_ppm"] > 50:
        ratio_30_15 = round(results["r_3.0px"]["depth_ppm"] / results["r_1.5px"]["depth_ppm"], 2)

    return {
        "apertures": results,
        "depth_ratio_3p0_over_1p5": ratio_30_15,
        "background_check": bg_check,
    }


def prf_fit_tpf(fp, ra, dec, period, t0, dur_h):
    try:
        with fits.open(fp) as hd:
            d = hd[1].data
            t = np.array(d["TIME"], dtype=np.float64)
            q = np.array(d["QUALITY"], dtype=np.int32)
            y = np.array(d["FLUX"], dtype=np.float64)
            w = WCS(hd[2].header)
            tx, ty = map(float, w.world_to_pixel_values(ra, dec))
            cam = int(hd[0].header["CAMERA"])
            ccd = int(hd[0].header["CCD"])
            crv_x = float(hd[1].header["1CRV4P"])
            crv_y = float(hd[1].header["2CRV4P"])
            prf = get_stsci_prf(cam, ccd, crv_x + tx, crv_y + ty)
    except Exception as e:
        return {"file": fp.name, "error": str(e)}

    good = np.isfinite(t) & (q == 0) & np.all(np.isfinite(y), axis=(1, 2))
    t, y = t[good], y[good]
    if len(t) < 50:
        return {"file": fp.name, "error": "too_few_cadences"}

    ny, nx = y.shape[1:]
    yy, xx = np.indices((ny, nx))
    rr = np.hypot(xx - tx, yy - ty)
    rim = (xx == 0) | (yy == 0) | (xx == nx - 1) | (yy == ny - 1)
    y = y - np.median(y[:, rim], axis=1)[:, None, None]

    if period and period > 0:
        x = (((t - t0 + 0.5 * period) % period) - 0.5 * period) * 24.0 / dur_h
        ev = np.rint((t - t0) / period)
        diff = []
        for k in np.unique(ev):
            m = ev == k
            s_l = m & (x > -2.0) & (x < -0.75)
            s_r = m & (x > 0.75) & (x < 2.0)
            s_in = m & (x > -0.45) & (x < 0.45)
            if min(s_l.sum(), s_r.sum(), s_in.sum()) < 2:
                continue
            a = trim_mean(y[s_l], 0.1, axis=0)
            b = trim_mean(y[s_r], 0.1, axis=0)
            c = trim_mean(y[s_in], 0.1, axis=0)
            diff.append(0.5 * (a + b) - c)
    else:
        x = (t - t0) * 24.0 / dur_h
        s_l = (x > -2.5) & (x < -0.8)
        s_r = (x > 0.8) & (x < 2.5)
        s_in = (x > -0.45) & (x < 0.45)
        if min(s_l.sum(), s_r.sum(), s_in.sum()) < 2:
            return {"file": fp.name, "error": "no_transit_in_tpf"}
        diff = [0.5 * (trim_mean(y[s_l], 0.1, axis=0) + trim_mean(y[s_r], 0.1, axis=0)) - trim_mean(y[s_in], 0.1, axis=0)]

    if not diff:
        return {"file": fp.name, "error": "no_clean_events"}
    diff_arr = np.array(diff)
    diff_im = trim_mean(diff_arr, 0.2, axis=0) if len(diff_arr) >= 5 else np.median(diff_arr, axis=0)
    oot_im = np.median(y, axis=0)
    mask = rr < 2.45

    def fit_pos(im):
        z = im[mask]
        def fun(u):
            a, b = u
            pr = map_coordinates(prf, [58.0 + 9.0 * (yy[mask] - b), 58.0 + 9.0 * (xx[mask] - a)], order=1)
            A = np.column_stack([np.ones_like(pr), pr])
            return z - A @ np.linalg.lstsq(A, z, rcond=None)[0]
        res = least_squares(fun, [tx, ty], bounds=([tx - 1.5, ty - 1.5], [tx + 1.5, ty + 1.5]))
        ra_f, dec_f = w.pixel_to_world_values(*res.x)
        return np.array([(ra_f - ra) * np.cos(np.radians(dec)), dec_f - dec]) * 3600.0

    oot_en = fit_pos(oot_im)
    dip_en = fit_pos(diff_im)
    delta_en = dip_en - oot_en
    return {
        "file": fp.name,
        "n_events": len(diff),
        "oot_E_arcsec": round(float(oot_en[0]), 2),
        "oot_N_arcsec": round(float(oot_en[1]), 2),
        "dip_E_arcsec": round(float(dip_en[0]), 2),
        "dip_N_arcsec": round(float(dip_en[1]), 2),
        "delta_E_arcsec": round(float(delta_en[0]), 2),
        "delta_N_arcsec": round(float(delta_en[1]), 2),
    }


def check_prior_art(tic):
    exofop_toi = False
    exofop_ctoi = False
    nea_hit = False
    prsa_eb = False
    for fn, col in [("exofop_toi.csv", "TIC ID"), ("exofop_ctoi.csv", "TIC ID")]:
        df = pd.read_csv(W2_CAT / fn, low_memory=False)
        if col in df.columns and int(tic) in set(pd.to_numeric(df[col], errors="coerce").dropna().astype(int)):
            if "ctoi" in fn:
                exofop_ctoi = True
            else:
                exofop_toi = True
    nea = pd.read_csv(W2_CAT / "nea_transiting.csv", low_memory=False)
    if "tic_id" in nea.columns:
        tset = set(pd.to_numeric(nea["tic_id"].astype(str).str.replace("TIC ", "", regex=False), errors="coerce").dropna().astype(int))
        nea_hit = int(tic) in tset
    eb = pd.read_csv(W2_CAT / "tess_eb_cat.csv", low_memory=False)
    prsa_eb = int(tic) in set(pd.to_numeric(eb["tess_id"], errors="coerce").dropna().astype(int))

    exofop_tce = False
    exofop_notes = ""
    try:
        r = SESSION.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={int(tic)}", timeout=20)
        if r.status_code == 200:
            txt = r.text
            if re.search(r"Sector\s*\d+\s*-\s*\d+.*TCE", txt, re.I) or re.search(r"TCE\s*1\b", txt, re.I):
                exofop_tce = True
            m_toi = re.search(r"TOI\s*(\d+\.\d+)", txt)
            if m_toi:
                exofop_toi = True
                exofop_notes += f"ExoFOP live TOI {m_toi.group(1)}; "
            m_ctoi = re.search(r"CTOI\s*(\d+\.\d+)", txt)
            if m_ctoi:
                exofop_ctoi = True
                exofop_notes += f"ExoFOP live CTOI {m_ctoi.group(1)}; "
    except Exception:
        pass

    # MAST SPOC DVT / TCE product check
    mast_tce = False
    try:
        p = {
            "service": "Mast.Caom.Filtered",
            "format": "json",
            "params": {
                "columns": "obs_id",
                "filters": [
                    {"paramName": "provenance_name", "values": ["SPOC"]},
                    {"paramName": "target_name", "values": [str(int(tic))]},
                ],
            },
        }
        r = SESSION.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(p)}, timeout=20)
        if r.status_code == 200:
            obs = [row.get("obs_id", "") for row in r.json().get("data", [])]
            if any("dvt" in o.lower() or "tce" in o.lower() for o in obs):
                mast_tce = True
    except Exception:
        pass

    arxiv_hits = 0
    try:
        q_str = f'all:"TIC {int(tic)}" OR all:"TIC+{int(tic)}"'
        r = SESSION.get(f"http://export.arxiv.org/api/query?search_query={requests.utils.quote(q_str)}&max_results=5", timeout=20)
        if r.status_code == 200:
            arxiv_hits = len(re.findall(r"<entry>", r.text))
    except Exception:
        pass

    return dict(
        exofop_toi=exofop_toi,
        exofop_ctoi=exofop_ctoi,
        exofop_tce=exofop_tce or mast_tce,
        nea_confirmed=nea_hit,
        prsa_eb=prsa_eb,
        arxiv_hits=arxiv_hits,
        notes=exofop_notes.strip(),
    )


def vet_candidate(tic, period, t0, dur_h, mode="periodic", max_tpf_sectors=6):
    print(f"\n=== Wave 4 Deep Vetting TIC {tic} (mode={mode}, P={period}, T0={t0}, dur={dur_h}h) ===")
    prior = check_prior_art(tic)
    if prior["exofop_toi"] or prior["exofop_ctoi"] or prior["exofop_tce"] or prior["nea_confirmed"] or prior["arxiv_hits"] > 0:
        print(f"  [PRIOR ART HIT] TIC {tic}: {prior}")

    secs = query_all_qlp_sectors(tic)
    print(f"  MAST QLP sectors: {secs}")
    if not secs:
        return None
    with ThreadPoolExecutor(max_workers=10) as ex:
        paths = list(ex.map(lambda s: download_qlp_sector(tic, s), secs))
    paths = [p for p in paths if p is not None]

    meta = {}
    ts_det, fs_det, ts_sap, fs_sap, loaded_secs = [], [], [], [], []
    for p in sorted(paths):
        z = np.load(p, allow_pickle=True)
        if "meta" in z and not meta:
            meta = json.loads(str(z["meta"]))
        m_sec = re.search(r"_s(\d{4})\.npz$", p.name)
        snum = int(m_sec.group(1)) if m_sec else 0
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["det"]) & (z["det"] > 0)
        if m.sum() < 80:
            continue
        td, fd = robust_detrend(z["t"][m], z["det"][m], window_d=2.5 if mode == "cb" else 1.2, n_iter=3 if mode == "cb" else 2)
        ok = np.isfinite(fd)
        if ok.sum() >= 60:
            loaded_secs.append(snum)
            ts_det.append(td[ok])
            fs_det.append(fd[ok])
        ms = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0)
        if ms.sum() >= 80:
            ts2, fs2 = robust_detrend(z["t"][ms], z["sap"][ms], window_d=2.5 if mode == "cb" else 1.2, n_iter=3 if mode == "cb" else 2)
            ok2 = np.isfinite(fs2)
            if ok2.sum() >= 60:
                ts_sap.append(ts2[ok2])
                fs_sap.append(fs2[ok2])

    if not meta:
        cat_csv = CAT_DIR / "w4_qlp_fresh_targets.csv"
        if cat_csv.exists():
            cdf = pd.read_csv(cat_csv)
            hit = cdf[cdf["tic"] == int(tic)]
            if len(hit):
                r0 = hit.iloc[0]
                meta = {
                    "Tmag": float(r0["Tmag"]), "rad": float(r0["rad"]), "mass": float(r0["mass"]),
                    "Teff": float(r0["Teff"]), "logg": float(r0["logg"]),
                    "ra": float(r0["ra"]), "dec": float(r0["dec"]),
                }

    t_det = np.concatenate(ts_det)
    f_det = np.concatenate(fs_det)
    t_sap = np.concatenate(ts_sap)
    f_sap = np.concatenate(fs_sap)
    mad_det = float(1.4826 * np.nanmedian(np.abs(f_det - 1.0)))
    mad_sap = float(1.4826 * np.nanmedian(np.abs(f_sap - 1.0)))

    if mode == "periodic" and period > 0:
        dt_d = ((t_det - t0 + 0.5 * period) % period) - 0.5 * period
        trap = fit_constrained_trapezoid(dt_d, f_det, 0.001, dur_h / 24.0)
        t0_ref = t0 + trap["dt0_d"]
        dt_d = ((t_det - t0_ref + 0.5 * period) % period) - 0.5 * period
        dt_sap = ((t_sap - t0_ref + 0.5 * period) % period) - 0.5 * period
        dur_ref_d = trap["t14_h"] / 24.0

        ev = np.rint((t_det - t0_ref) / period).astype(int)
        in_m = np.abs(dt_d) <= 0.45 * dur_ref_d
        oot_m = (np.abs(dt_d) > 0.8 * dur_ref_d) & (np.abs(dt_d) < 2.5 * dur_ref_d)
        oot_med = float(np.nanmedian(f_det[oot_m]))
        dep_det = float((oot_med - np.nanmedian(f_det[in_m])) * 1e6)
        snr_det = float((oot_med - np.nanmedian(f_det[in_m])) / (mad_det / np.sqrt(max(in_m.sum(), 1))))

        in_sap = np.abs(dt_sap) <= 0.45 * dur_ref_d
        oot_sap = (np.abs(dt_sap) > 0.8 * dur_ref_d) & (np.abs(dt_sap) < 2.5 * dur_ref_d)
        dep_sap = float((np.nanmedian(f_sap[oot_sap]) - np.nanmedian(f_sap[in_sap])) * 1e6) if in_sap.sum() > 5 else np.nan

        odd_m = in_m & (ev % 2 != 0)
        even_m = in_m & (ev % 2 == 0)
        d_odd = float((oot_med - np.nanmedian(f_det[odd_m])) * 1e6) if odd_m.sum() >= 5 else np.nan
        d_even = float((oot_med - np.nanmedian(f_det[even_m])) * 1e6) if even_m.sum() >= 5 else np.nan
        oe_sig = float(abs(d_odd - d_even) / np.hypot(mad_det * 1e6 / np.sqrt(max(odd_m.sum(), 1)), mad_det * 1e6 / np.sqrt(max(even_m.sum(), 1))))

        sec_dt = ((t_det - (t0_ref + 0.5 * period) + 0.5 * period) % period) - 0.5 * period
        sec_in = np.abs(sec_dt) <= 0.45 * dur_ref_d
        d_sec = float((oot_med - np.nanmedian(f_det[sec_in])) * 1e6) if sec_in.sum() >= 5 else 0.0
        sec_sig = float(d_sec / (mad_det * 1e6 / np.sqrt(max(sec_in.sum(), 1))))

        pos_ev, tot_ev = 0, 0
        for k in np.unique(ev[in_m]):
            mk = (ev == k) & in_m
            mo = (ev == k) & oot_m
            if mk.sum() >= 2 and mo.sum() >= 4:
                tot_ev += 1
                if np.nanmedian(f_det[mo]) - np.nanmedian(f_det[mk]) > 0:
                    pos_ev += 1
    else:
        t0_ref = t0
        dt_d = t_sap - t0_ref
        trap = fit_constrained_trapezoid(dt_d, f_sap, 0.002, dur_h / 24.0)
        t0_ref = t0_ref + trap["dt0_d"]
        dt_d = t_sap - t0_ref
        dur_ref_d = trap["t14_h"] / 24.0
        in_m = np.abs(dt_d) <= 0.45 * dur_ref_d
        oot_m = (np.abs(dt_d) > 0.8 * dur_ref_d) & (np.abs(dt_d) < 3.0 * dur_ref_d)
        oot_med = float(np.nanmedian(f_sap[oot_m]))
        dep_sap = float((oot_med - np.nanmedian(f_sap[in_m])) * 1e6)
        snr_det = float((oot_med - np.nanmedian(f_sap[in_m])) / (mad_sap / np.sqrt(max(in_m.sum(), 1))))
        in_d = np.abs(t_det - t0_ref) <= 0.45 * dur_ref_d
        oot_d = (np.abs(t_det - t0_ref) > 0.8 * dur_ref_d) & (np.abs(t_det - t0_ref) < 3.0 * dur_ref_d)
        dep_det = float((np.nanmedian(f_det[oot_d]) - np.nanmedian(f_det[in_d])) * 1e6) if in_d.sum() >= 3 else np.nan
        d_odd, d_even, oe_sig, d_sec, sec_sig, pos_ev, tot_ev = np.nan, np.nan, np.nan, np.nan, np.nan, 1, 1

    # Physical circular max transit duration T_circ_max = (P / pi) * (R* / a)
    r_star = meta.get("rad", np.nan)
    m_star = meta.get("mass", np.nan)
    t_circ_max_h = np.nan
    t14_over_tcirc = np.nan
    if mode == "periodic" and period > 0 and np.isfinite(r_star) and np.isfinite(m_star) and r_star > 0 and m_star > 0:
        a_rsun = 4.208 * (m_star ** (1.0 / 3.0)) * (period ** (2.0 / 3.0))
        t_circ_max_h = (period * 24.0 / np.pi) * (r_star / a_rsun)
        t14_over_tcirc = trap["t14_h"] / t_circ_max_h if t_circ_max_h > 0 else np.nan

    gaia_sources = query_gaia_42arcsec(meta["ra"], meta["dec"])
    target_g = gaia_sources[0] if gaia_sources else {}
    g0 = target_g.get("Gmag", np.nan)
    depth_use_ppm = trap["depth_ppm"] if np.isfinite(trap["depth_ppm"]) else dep_det
    total_flux_ratio = 0.0
    for s in gaia_sources:
        dg = s["Gmag"] - g0 if np.isfinite(s["Gmag"]) and np.isfinite(g0) else np.nan
        fr = float(10.0 ** (-0.4 * dg)) if np.isfinite(dg) else 0.0
        s["_dg"] = dg
        s["_fr"] = fr
        total_flux_ratio += fr
    neighbors_42 = []
    target_sid = target_g.get("source_id", "")
    for s in gaia_sources:
        dg = s.pop("_dg")
        fr = s.pop("_fr")
        s_out = dict(s, delta_G=round(float(dg), 3) if np.isfinite(dg) else np.nan, flux_ratio=round(fr, 5))
        if s["source_id"] != target_sid and s["sep_arcsec"] > 0.5:
            req_pct = float((depth_use_ppm * 1e-6) * (total_flux_ratio / fr) * 100.0) if fr > 0 else 999.0
            s_out["req_neb_depth_pct"] = round(req_pct, 2)
            s_out["neb_viable"] = req_pct <= 100.0
            neighbors_42.append(s_out)

    dilution_factor = round(float(total_flux_ratio), 4) if total_flux_ratio > 0 else 1.0
    rp_undil = round(float(r_star * 109.076 * np.sqrt(max(depth_use_ppm, 0) * 1e-6)), 2) if np.isfinite(r_star) else np.nan
    rp_dil = round(float(rp_undil * np.sqrt(dilution_factor)), 2) if np.isfinite(rp_undil) else np.nan

    tpf_secs = sorted(loaded_secs, reverse=True)[:max_tpf_sectors]
    tpf_paths = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        for p in ex.map(lambda s: download_tesscut(tic, meta["ra"], meta["dec"], s), tpf_secs):
            if p is not None:
                tpf_paths.append(p)

    # Independent raw-pixel multi-aperture extraction
    raw_pix = extract_raw_pixel_apertures(tpf_paths, meta["ra"], meta["dec"], period if mode == "periodic" else 0.0, t0_ref, trap["t14_h"])

    # Background-corrected STScI PRF photocenter fit
    prf_rows = [prf_fit_tpf(fp, meta["ra"], meta["dec"], period if mode == "periodic" else 0.0, t0_ref, trap["t14_h"]) for fp in sorted(tpf_paths)]
    valid_prf = [r for r in prf_rows if "delta_E_arcsec" in r]
    prf_summary = {}
    if valid_prf:
        dE = np.array([r["delta_E_arcsec"] for r in valid_prf])
        dN = np.array([r["delta_N_arcsec"] for r in valid_prf])
        dipE = np.array([r["dip_E_arcsec"] for r in valid_prf])
        dipN = np.array([r["dip_N_arcsec"] for r in valid_prf])
        n_p = len(valid_prf)
        prf_summary = {
            "n_sectors_fit": n_p,
            "mean_delta_E_arcsec": round(float(np.mean(dE)), 2),
            "sem_delta_E_arcsec": round(float(np.std(dE, ddof=1) / np.sqrt(n_p)), 2) if n_p > 1 else np.nan,
            "mean_delta_N_arcsec": round(float(np.mean(dN)), 2),
            "sem_delta_N_arcsec": round(float(np.std(dN, ddof=1) / np.sqrt(n_p)), 2) if n_p > 1 else np.nan,
            "mean_dip_E_arcsec": round(float(np.mean(dipE)), 2),
            "mean_dip_N_arcsec": round(float(np.mean(dipN)), 2),
            "offset_arcsec": round(float(np.hypot(np.mean(dE), np.mean(dN))), 2),
        }

    # Diagnostic Plot
    fig, axes = plt.subplots(1, 3, figsize=(14.2, 4.4))
    ax = axes[0]
    w_p = np.abs(dt_d) < max(0.15, 2.2 * dur_ref_d)
    y_use = f_det if mode == "periodic" else f_sap
    ax.plot(dt_d[w_p] * 24.0, (y_use[w_p] - 1.0) * 1e6, ".", ms=2, color="#9ecae1", alpha=0.5)
    bins = np.linspace(-max(3.5, 2.0 * trap["t14_h"]), max(3.5, 2.0 * trap["t14_h"]), 35)
    bc, bm = [], []
    for b0, b1 in zip(bins[:-1], bins[1:]):
        mb = (dt_d * 24.0 >= b0) & (dt_d * 24.0 < b1)
        if mb.sum() >= 3:
            bc.append(0.5 * (b0 + b1))
            bm.append((np.nanmedian(y_use[mb]) - 1.0) * 1e6)
    ax.plot(bc, bm, "o-", ms=4, color="#08306b", lw=1.4, label="Binned median")
    ax.axhline(0, color="gray", ls="--", lw=0.8)
    ax.set_xlabel("Time from mid-transit (hours)")
    ax.set_ylabel("Flux - 1 (ppm)")
    ax.set_title(f"TIC {tic} ({len(loaded_secs)} secs)\nDepth={trap['depth_ppm']} ppm, T14={trap['t14_h']}h, T23/T14={trap['t23_over_t14']}", fontsize=9.5)

    ax = axes[1]
    ax.plot(0, 0, "*", ms=12, color="#d95f02", label=f"Target (G={target_g.get('Gmag', '?')})")
    for nb in neighbors_42:
        if nb["sep_arcsec"] <= 20.0:
            ax.plot(nb["dE_arcsec"], nb["dN_arcsec"], "s", ms=6 if nb["delta_G"] < 5.0 else 3.5, color="#7570b3" if nb["neb_viable"] else "#bdbdbd", alpha=0.85 if nb["delta_G"] < 5.0 else 0.4)
            if nb["delta_G"] < 5.0:
                ax.annotate(f"dG={nb['delta_G']:.1f}\n({nb['sep_arcsec']}\")", (nb["dE_arcsec"], nb["dN_arcsec"]), fontsize=7.5, xytext=(4, 3), textcoords="offset points")
    if valid_prf:
        ax.scatter([r["dip_E_arcsec"] for r in valid_prf], [r["dip_N_arcsec"] for r in valid_prf], c="#1b9e77", s=35, label="Sector PRF dip pos")
        ax.plot(prf_summary["mean_dip_E_arcsec"], prf_summary["mean_dip_N_arcsec"], "X", ms=10, color="#006837", label="Mean PRF dip")
    ax.set_xlim(18, -18)
    ax.set_ylim(-18, 18)
    ax.axhline(0, color="gray", lw=0.5, ls=":")
    ax.axvline(0, color="gray", lw=0.5, ls=":")
    ax.set_xlabel("Delta East (arcsec)")
    ax.set_ylabel("Delta North (arcsec)")
    ax.set_title("Background-Corrected PRF Dip Position & Gaia DR3", fontsize=9.5)
    ax.legend(fontsize=7, loc="lower left")

    ax = axes[2]
    ax.axis("off")
    r18 = raw_pix["apertures"].get("r_1.8px", {})
    txt = (
        f"TIC {tic} (Wave 4)\n"
        f"Gaia DR3: {target_g.get('source_id', 'N/A')}\n"
        f"RA/Dec: {meta.get('ra', 0):.5f}, {meta.get('dec', 0):.5f}\n"
        f"Tmag: {meta.get('Tmag', np.nan):.3f} | Vmag: {target_g.get('Vmag_est', np.nan):.3f}\n"
        f"Teff: {meta.get('Teff', np.nan):.0f} K | R*: {r_star:.3f} Rsun | RUWE: {target_g.get('ruwe', np.nan)}\n"
        f"P: {period:.7f} d | T0: {t0_ref:.5f} BTJD\n"
        f"Depth(DET/SAP): {dep_det:.0f} / {dep_sap:.0f} ppm\n"
        f"RawPix(1.8px): {r18.get('depth_ppm', 'N/A')} +/- {r18.get('se_ppm', 'N/A')} ppm\n"
        f"T14 / Tcirc_max: {trap['t14_h']}h / {round(t_circ_max_h, 2) if np.isfinite(t_circ_max_h) else 'N/A'}h\n"
        f"Rp (undil/dil): {rp_undil} / {rp_dil} R_earth\n"
        f"SNR: {snr_det:.1f} | Pos transits: {pos_ev}/{tot_ev}\n"
        f"Odd/Even: {oe_sig:.2f} sig | Sec: {sec_sig:.2f} sig\n"
        f"Dilution (42\"): {dilution_factor} ({sum(1 for n in neighbors_42 if n['neb_viable'])} NEB viable)\n"
        f"PRF offset: {prf_summary.get('offset_arcsec', 'N/A')}\" ({prf_summary.get('n_sectors_fit', 0)} secs)\n"
        f"ExoFOP TOI/CTOI/TCE: {prior['exofop_toi']}/{prior['exofop_ctoi']}/{prior['exofop_tce']}"
    )
    ax.text(0.02, 0.97, txt, va="top", family="monospace", fontsize=8.1)
    fig.text(0.992, 0.015, "@rpinho_sci", ha="right", va="bottom", fontsize=8, color="#666666", alpha=0.65)
    fig.tight_layout()
    fig.savefig(PLOT_DIR / f"vet_TIC{tic}.png", dpi=150)
    plt.close(fig)

    dossier = {
        "tic": int(tic),
        "mode": mode,
        "gaia_dr3_id": target_g.get("source_id", ""),
        "ra": round(float(meta.get("ra", np.nan)), 6),
        "dec": round(float(meta.get("dec", np.nan)), 6),
        "Tmag": round(float(meta.get("Tmag", np.nan)), 3),
        "Gmag": target_g.get("Gmag", np.nan),
        "Vmag_est": target_g.get("Vmag_est", np.nan),
        "Teff_K": round(float(meta.get("Teff", np.nan)), 1),
        "logg": round(float(meta.get("logg", np.nan)), 3),
        "R_star_Rsun": round(float(r_star), 3) if np.isfinite(r_star) else np.nan,
        "M_star_Msun": round(float(m_star), 3) if np.isfinite(m_star) else np.nan,
        "ruwe": target_g.get("ruwe", np.nan),
        "parallax_mas": target_g.get("parallax_mas", np.nan),
        "sectors_loaded": loaded_secs,
        "n_sectors": len(loaded_secs),
        "ephemeris": {
            "period_d": round(float(period), 7),
            "t0_btjd": round(float(t0_ref), 5),
            "t14_h": trap["t14_h"],
            "t23_h": trap["t23_h"],
            "t23_over_t14": trap["t23_over_t14"],
            "t_circ_max_h": round(float(t_circ_max_h), 3) if np.isfinite(t_circ_max_h) else None,
            "t14_over_tcirc_max": round(float(t14_over_tcirc), 2) if np.isfinite(t14_over_tcirc) else None,
            "trapezoid_depth_ppm": trap["depth_ppm"],
            "det_depth_ppm": round(float(dep_det), 1) if np.isfinite(dep_det) else np.nan,
            "sap_depth_ppm": round(float(dep_sap), 1) if np.isfinite(dep_sap) else np.nan,
            "snr_nominal": round(float(snr_det), 2),
            "rp_undiluted_rearth": rp_undil,
            "rp_diluted_rearth": rp_dil,
            "odd_depth_ppm": round(float(d_odd), 1) if np.isfinite(d_odd) else np.nan,
            "even_depth_ppm": round(float(d_even), 1) if np.isfinite(d_even) else np.nan,
            "odd_even_sigma": round(float(oe_sig), 2) if np.isfinite(oe_sig) else np.nan,
            "secondary_depth_ppm": round(float(d_sec), 1) if np.isfinite(d_sec) else np.nan,
            "secondary_sigma": round(float(sec_sig), 2) if np.isfinite(sec_sig) else np.nan,
            "positive_transits": f"{pos_ev}/{tot_ev}",
        },
        "raw_pixel_extraction": raw_pix,
        "gaia_42arcsec_dilution": {
            "dilution_factor": dilution_factor,
            "n_neighbors_42arcsec": len(neighbors_42),
            "n_viable_neb_neighbors": sum(1 for n in neighbors_42 if n["neb_viable"]),
            "closest_viable_neighbors": [n for n in neighbors_42 if n["neb_viable"]][:8],
        },
        "prf_photocenter": {
            "summary": prf_summary,
            "per_sector": prf_rows,
        },
        "prior_art": prior,
        "diagnostic_plot": str(PLOT_DIR / f"vet_TIC{tic}.png"),
    }
    out_json = RES_DIR / f"dossier_TIC{tic}.json"
    out_json.write_text(json.dumps(dossier, indent=2))
    print(f"  Saved dossier -> {out_json.name} | RawPix(1.8px)={r18.get('depth_ppm', 'N/A')}ppm (SNR={r18.get('snr', 'N/A')}) | PRF offset={prf_summary.get('offset_arcsec', 'N/A')}\"")
    return dossier


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tic", type=int, required=True)
    ap.add_argument("--period", type=float, default=0.0)
    ap.add_argument("--t0", type=float, required=True)
    ap.add_argument("--dur-h", type=float, required=True)
    ap.add_argument("--mode", choices=["periodic", "cb"], default="periodic")
    ap.add_argument("--max-tpf", type=int, default=6)
    args = ap.parse_args()
    vet_candidate(args.tic, args.period, args.t0, args.dur_h, mode=args.mode, max_tpf_sectors=args.max_tpf)
