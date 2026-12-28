"""Phase 3: Fresh Bright Quiet QLP FFI Dwarf Sweep (RUWE < 1.2) with Adaptive BLS
and Automatic Borderline Multi-Sector Escalation (SNR >= 7.5 -> ALL Historical Sectors).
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

ROOT = Path(__file__).resolve().parent.parent
W2_CAT = Path(os.environ.get("W2_CAT_DIR", ROOT / "data" / "catalogs"))
CAT = ROOT / "data" / "catalogs"
LC_DIR = ROOT / "data" / "qlp_fresh"
ESC_DIR = ROOT / "data" / "escalated"
RES_DIR = ROOT / "results"
for d in (CAT, LC_DIR, ESC_DIR, RES_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=64, pool_maxsize=64)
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
    ebs = pd.read_csv(W2_CAT / "tess_eb_cat.csv", low_memory=False)
    excl.update(pd.to_numeric(ebs["tess_id"], errors="coerce").dropna().astype(int).tolist())
    # Exclude ALL Wave 2 Niche A and Niche A2 targets
    for fn in ("niche_a_targets.csv", "niche_a2_targets.csv"):
        p = W2_CAT / fn
        if p.exists():
            df = pd.read_csv(p)
            excl.update(pd.to_numeric(df["tic"], errors="coerce").dropna().astype(int).tolist())
    return excl


def parse_spoc_tics(sh_path):
    txt = sh_path.read_text(errors="ignore")
    return set(int(m) for m in re.findall(r"-s\d{4}-(\d{16})-", txt))


def peek_hdr(job):
    tic, sec, pair_str = job
    t16 = f"{int(tic):016d}"
    u = (
        f"https://mast.stsci.edu/api/v0.1/Download/file/?uri="
        f"mast:HLSP/qlp/s{sec:04d}/{t16[:4]}/{t16[4:8]}/{t16[8:12]}/{t16[12:16]}/"
        f"hlsp_qlp_tess_ffi_s{sec:04d}-{t16}_tess_v01_llc.fits"
    )
    try:
        r = SESSION.get(u, headers={"Range": "bytes=0-2879"}, timeout=10)
        if r.status_code in (200, 206) and len(r.content) >= 2880:
            hdr = fits.Header.fromstring(r.content[:2880].decode("ascii", errors="ignore"))
            tmag = hdr.get("TESSMAG", np.nan)
            rad = hdr.get("RADIUS", np.nan)
            mass = hdr.get("MASS", np.nan)
            teff = hdr.get("TEFF", np.nan)
            logg = hdr.get("LOGG", np.nan)
            ra = hdr.get("RA_OBJ", np.nan)
            dec = hdr.get("DEC_OBJ", np.nan)
            if (
                tmag is not None and np.isfinite(float(tmag)) and float(tmag) < 11.5
                and rad is not None and np.isfinite(float(rad)) and 0.15 < float(rad) < 1.65
                and teff is not None and np.isfinite(float(teff)) and 3000 <= float(teff) <= 6600
                and (logg is None or not np.isfinite(float(logg)) or float(logg) >= 4.0)
            ):
                return dict(
                    tic=int(tic), ra=float(ra), dec=float(dec), Tmag=float(tmag),
                    rad=float(rad), mass=float(mass) if mass is not None else np.nan,
                    Teff=float(teff), logg=float(logg) if logg is not None else np.nan,
                    sectors=pair_str,
                )
    except Exception:
        pass
    return None


def query_gaia_ruwe_one(row):
    ra, dec = row["ra"], row["dec"]
    p = {"service": "Mast.Catalogs.GaiaDR3.Cone", "format": "json", "params": {"ra": ra, "dec": dec, "radius": 0.0025}}
    for _ in range(2):
        try:
            r = SESSION.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(p)}, timeout=15)
            if r.status_code == 200:
                data = r.json().get("data", [])
                if data:
                    # Pick brightest match within 9 arcsec
                    best = min(data, key=lambda d: d.get("phot_g_mean_mag") if d.get("phot_g_mean_mag") is not None else 99.0)
                    sid = best.get("source_id", "")
                    ruwe = best.get("ruwe")
                    gmag = best.get("phot_g_mean_mag")
                    return dict(row, gaia_dr3_id=str(sid), ruwe=float(ruwe) if ruwe is not None else np.nan, gmag=float(gmag) if gmag is not None else np.nan)
        except Exception:
            pass
    return dict(row, gaia_dr3_id="", ruwe=np.nan, gmag=np.nan)


def build_fresh_qlp_pool(max_targets=260):
    out_csv = CAT / "w3_qlp_fresh_targets.csv"
    if out_csv.exists():
        df = pd.read_csv(out_csv)
        print(f"Loaded cached fresh QLP pool: {len(df)} targets")
        return df

    excl = load_excluded_tics()
    spoc = (
        parse_spoc_tics(W2_CAT / "spoc_s0101.sh")
        | parse_spoc_tics(W2_CAT / "spoc_s0102.sh")
        | parse_spoc_tics(W2_CAT / "spoc_s0103.sh")
        | parse_spoc_tics(W2_CAT / "spoc_s0104.sh")
    )
    df101 = pd.read_csv(W2_CAT / "qlp_s0101.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})
    df102 = pd.read_csv(W2_CAT / "qlp_s0102.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})
    df103 = pd.read_csv(W2_CAT / "qlp_s0103.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})
    df104 = pd.read_csv(W2_CAT / "qlp_s0104.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})

    ov12 = df101[df101["tic"].isin(set(df102["tic"].values))]
    ov12 = ov12[~ov12["tic"].isin(spoc | excl)]["tic"].values
    ov34 = df103[df103["tic"].isin(set(df104["tic"].values))]
    ov34 = ov34[~ov34["tic"].isin(spoc | excl | set(ov12))]["tic"].values

    rng = np.random.default_rng(20261228)
    s12 = rng.choice(ov12, size=min(55000, len(ov12)), replace=False)
    s34 = rng.choice(ov34, size=min(40000, len(ov34)), replace=False)
    jobs = [(int(t), 102, "101,102") for t in s12] + [(int(t), 104, "103,104") for t in s34]
    print(f"Peeking {len(jobs):,} fresh QLP FITS headers (HTTP 206, 48 threads)...")
    rows = []
    with ThreadPoolExecutor(max_workers=48) as ex:
        for res in ex.map(peek_hdr, jobs):
            if res is not None:
                rows.append(res)
    bdf = pd.DataFrame(rows).drop_duplicates("tic").sort_values("Tmag").reset_index(drop=True)
    print(f"Found {len(bdf)} fresh bright dwarfs (Tmag < 11.5, R* < 1.65). Querying Gaia DR3 RUWE < 1.2...")

    # Query Gaia DR3 RUWE for up to 380 brightest dwarfs
    sub = bdf.head(380).to_dict(orient="records")
    with ThreadPoolExecutor(max_workers=16) as ex:
        enriched = list(ex.map(query_gaia_ruwe_one, sub))
    edf = pd.DataFrame(enriched)
    quiet = edf[(edf["ruwe"].notna()) & (edf["ruwe"] < 1.2)].head(max_targets).reset_index(drop=True)
    quiet.to_csv(out_csv, index=False)
    print(f"Saved {len(quiet)} RUWE < 1.2 quiet bright dwarfs -> {out_csv.name} (Tmag {quiet['Tmag'].min():.2f}-{quiet['Tmag'].max():.2f})")
    return quiet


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


def analyze_qlp_star(row_dict):
    tic = int(row_dict["tic"])
    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    if not files:
        return dict(tic=tic, status="no_data"), None
    ts, dets = [], []
    for fp in files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["det"]) & (z["det"] > 0)
        if m.sum() < 150:
            continue
        ts.append(z["t"][m])
        dets.append(z["det"][m] / np.nanmedian(z["det"][m]))
    if not ts:
        return dict(tic=tic, status="no_good_pts"), None

    t = np.concatenate(ts)
    f = np.concatenate(dets)
    td, fd = robust_detrend(t, f, window_d=1.2, n_iter=2)
    ok = np.isfinite(fd)
    if ok.sum() < 300:
        return dict(tic=tic, status="detrend_fail"), None
    td, fd = td[ok], fd[ok]
    mad = float(1.4826 * np.nanmedian(np.abs(fd - 1.0)))
    if mad > 0.008 or mad <= 0:
        return dict(tic=tic, mad_ppm=round(mad * 1e6, 1), status="noisy"), None

    m_hi = fd < 1.0 + 5.0 * mad
    t_b, f_b = td[m_hi], fd[m_hi]
    baseline = float(np.ptp(t_b))
    max_p = min(24.0, baseline / 2.2)
    durs = [0.04, 0.08, 0.14, 0.22]
    bls = BoxLeastSquares(t_b, f_b, np.full(len(t_b), mad))
    # Wave-3 Adaptive frequency grid!
    periods = bls.autoperiod(durs, minimum_period=0.5, maximum_period=max_p, frequency_factor=1.0)
    res = bls.power(periods, durs, objective="snr")

    best_i = int(np.argmax(res.power))
    snr = float(res.power[best_i])
    p_best = float(res.period[best_i])
    t0_best = float(res.transit_time[best_i])
    dur_h = float(res.duration[best_i] * 24.0)
    depth_ppm = float(res.depth[best_i] * 1e6)

    # Count distinct transits observed
    ev = np.rint((t_b - t0_best) / p_best)
    in_tr = np.abs(((t_b - t0_best + 0.5 * p_best) % p_best) - 0.5 * p_best) < (res.duration[best_i] / 2.0)
    n_tr = int(len(np.unique(ev[in_tr])))

    # Inverted control (every 4th grid point for speed)
    bls_inv = BoxLeastSquares(t_b, 2.0 - f_b, np.full(len(t_b), mad))
    res_inv = bls_inv.power(periods[::4], durs, objective="snr")
    inv_snr = float(np.max(res_inv.power))

    summ = dict(
        tic=tic, Tmag=round(float(row_dict["Tmag"]), 3), rad=round(float(row_dict["rad"]), 3),
        Teff=round(float(row_dict["Teff"]), 0), ruwe=round(float(row_dict["ruwe"]), 3),
        gaia_dr3_id=str(row_dict.get("gaia_dr3_id", "")),
        ra=round(float(row_dict["ra"]), 6), dec=round(float(row_dict["dec"]), 6),
        n_sec=len(ts), mad_ppm=round(mad * 1e6, 1),
        bls_snr=round(snr, 2), inv_snr=round(inv_snr, 2),
        period=round(p_best, 6), t0=round(t0_best, 4), dur_h=round(dur_h, 2),
        depth_ppm=round(depth_ppm, 1), n_tr=n_tr, status="ok",
    )

    # Wave-3 Borderline Multi-Sector Escalation Trigger: SNR >= 7.5!
    esc = None
    if snr >= 7.5 and snr >= inv_snr * 1.15 and 250 <= depth_ppm <= 35000 and n_tr >= 3:
        esc = summ.copy()
    return summ, esc


def query_all_qlp_sectors_mast(tic):
    """Query MAST CAOM API for all available QLP sectors of a TIC."""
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
        r = SESSION.post("https://mast.stsci.edu/api/v0/invoke", data={"request": json.dumps(payload)}, timeout=30)
        if r.status_code == 200:
            rows = r.json().get("data", [])
            secs = sorted(set(int(m.group(1)) for row in rows for m in [re.search(r"s(\d{4})", row.get("obs_id", ""))] if m))
            return secs
    except Exception:
        pass
    return []


def escalate_borderline(esc_list):
    print(f"\n=== Escalating {len(esc_list)} borderline (SNR >= 7.5) targets to ALL historical TESS sectors ===")
    survivors = []
    for c in esc_list:
        tic = int(c["tic"])
        secs = query_all_qlp_sectors_mast(tic)
        if not secs:
            continue
        jobs = [(tic, s, str(ESC_DIR)) for s in secs]
        with ThreadPoolExecutor(max_workers=12) as ex:
            list(ex.map(download_qlp_to, jobs))

        files = sorted(ESC_DIR.glob(f"{tic}_s*.npz"))
        ts_all, fs_all, sec_nums = [], [], []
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
            sec_nums.append(snum)
            ts_all.append(td[ok])
            fs_all.append(fd[ok])
            if snum < 101:
                ts_hist.append(td[ok])
                fs_hist.append(fd[ok])

        if len(sec_nums) < 2:
            continue
        t_all = np.concatenate(ts_all)
        f_all = np.concatenate(fs_all)
        order = np.argsort(t_all)
        t_all, f_all = t_all[order], f_all[order]
        mad = float(1.4826 * np.nanmedian(np.abs(f_all - 1.0)))
        m_hi = f_all < 1.0 + 5.0 * mad
        t_b, f_b = t_all[m_hi], f_all[m_hi]

        # Fine period search around discovered period P0 (and 0.5*P0, 2*P0) across full multi-year baseline!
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

        # Historical-only SNR at refined ephemeris
        hist_snr = 0.0
        if ts_hist:
            th = np.concatenate(ts_hist)
            fh = np.concatenate(fs_hist)
            mad_h = float(1.4826 * np.nanmedian(np.abs(fh - 1.0)))
            mh = fh < 1.0 + 5.0 * mad_h
            bh = BoxLeastSquares(th[mh], fh[mh], np.full(mh.sum(), mad_h))
            rh = bh.power([p_ref], [dur_ref], objective="snr")
            hist_snr = float(rh.power[0])

        # Odd/Even & Secondary Eclipse check
        ph = ((t_b - t0_ref + 0.5 * p_ref) % p_ref) - 0.5 * p_ref
        ev = np.rint((t_b - t0_ref) / p_ref).astype(int)
        in_m = np.abs(ph) < 0.45 * dur_ref
        oot_m = (np.abs(ph) > 0.8 * dur_ref) & (np.abs(ph) < 2.5 * dur_ref)
        odd_m = in_m & (ev % 2 != 0)
        even_m = in_m & (ev % 2 == 0)
        oot_med = float(np.nanmedian(f_b[oot_m])) if oot_m.sum() > 20 else 1.0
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
            oe_sigma=round(oe_sigma, 2),
            sec_depth_ppm=round(d_sec, 1),
            sec_sigma=round(sec_sigma, 2),
        )
        print(
            f"  TIC {tic}: {len(sec_nums)} secs ({len(ts_hist)} hist) | 2-sec SNR={c['bls_snr']} -> "
            f"Joint SNR={rec['joint_snr']} (Hist={rec['hist_snr']}), P={rec['refined_period']}d, "
            f"depth={rec['refined_depth_ppm']}ppm, OE={rec['oe_sigma']}sig, Sec={rec['sec_sigma']}sig"
        )
        if joint_snr >= 10.0 and (len(ts_hist) == 0 or hist_snr >= 4.5) and oe_sigma < 3.5 and sec_sigma < 3.5:
            survivors.append(rec)
    return survivors


def main():
    pool = build_fresh_qlp_pool(260)
    jobs = []
    for _, r in pool.iterrows():
        for s in str(r["sectors"]).split(","):
            jobs.append((int(r["tic"]), int(s), str(LC_DIR)))
    print(f"Downloading {len(jobs)} fresh QLP dual-sector light curves across {len(pool)} RUWE<1.2 dwarfs...")
    ok_cnt = 0
    with ThreadPoolExecutor(max_workers=32) as ex:
        for tic, sec, st in ex.map(download_qlp_to, jobs):
            if st in ("ok", "cached"):
                ok_cnt += 1
    print(f"Downloaded/cached {ok_cnt} / {len(jobs)} QLP light curves.")

    rows = pool.to_dict(orient="records")
    summaries, escalated_in = [], []
    with ProcessPoolExecutor(max_workers=8) as ex:
        for summ, esc in ex.map(analyze_qlp_star, rows):
            summaries.append(summ)
            if esc is not None:
                escalated_in.append(esc)

    sdf = pd.DataFrame(summaries)
    sdf.to_csv(RES_DIR / "w3_qlp_fresh_sweep.csv", index=False)
    (RES_DIR / "w3_qlp_borderline_escalated.json").write_text(json.dumps(escalated_in, indent=2))
    usable = (sdf["status"] == "ok").sum()
    print(f"\n2-sector Adaptive BLS done: {len(sdf)} swept, {usable} usable, {len(escalated_in)} triggered SNR>=7.5 escalation.")

    survivors = escalate_borderline(escalated_in)
    (RES_DIR / "w3_qlp_multisector_survivors.json").write_text(json.dumps(survivors, indent=2))
    print(f"\n=== Phase 3 Complete: {len(survivors)} multi-sector QLP survivors ===")


if __name__ == "__main__":
    main()
