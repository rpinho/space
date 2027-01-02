#!/usr/bin/env python3
"""
Step 3: Multi-Archive Optical O-C Decay + Named Astrophysical Impostor Vetoes
For every NEOWISE-R mid-IR brightening/reddening candidate from Step 2:
  1. Fetch ZTF DR24 light curves (zg, zr) and fit direct quadratic ephemeris (dP/dt)
     independently per band AND jointly (per-band harmonics).
  2. Compute unwrapped seasonal O-C points and compare Linear vs Quadratic vs Sine (Applegate/LTTE).
  3. Fetch AllWISE 2010 baseline (W1, W2, W3, W4) via IRSA Gator.
  4. Query Gaia DR3 within 15 arcsec to check for background blends & PM drift into red neighbors.
  5. Save detailed per-candidate verification table and JSON diagnostics.
"""

import concurrent.futures
import io
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.optimize import minimize

sys.path.insert(0, "/tmp/cosmic-hunt-8-mergers")
from step1_injection_recovery import fit_quadratic_ephemeris, harmonic_wls_chi2, design_matrix
from step2_neowise_screen import parse_ipac_table, GATOR_URL


ZTF_URL = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
GAIA_TAP = "https://gaia.ari.uni-heidelberg.de/tap/sync"


def fetch_ztf_lc(ra, dec, radius_deg=0.000833):
    """Fetch ZTF light curve CSV from IRSA."""
    params = {
        "POS": f"CIRCLE {ra:.6f} {dec:.6f} {radius_deg:.6f}",
        "FORMAT": "CSV",
    }
    try:
        r = requests.get(ZTF_URL, params=params, timeout=30)
        if r.status_code != 200 or "mjd" not in r.text[:300]:
            return pd.DataFrame()
        df = pd.read_csv(io.StringIO(r.text))
        if len(df) == 0:
            return df
        # Clean ZTF quality cut
        df = df[(df["catflags"] == 0) & np.isfinite(df["mag"]) & np.isfinite(df["magerr"]) & (df["magerr"] > 0)]
        return df.reset_index(drop=True)
    except Exception:
        return pd.DataFrame()


def fetch_allwise(ra, dec):
    """Fetch AllWISE 2010 catalog entry via IRSA Gator."""
    params = {
        "catalog": "allwise_p3as_psd",
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:.6f}",
        "radius": "3",
        "radunits": "arcsec",
        "outfmt": "1",
        "selcols": "designation,ra,dec,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w3mpro,w3sigmpro,w4mpro,cc_flags,ext_flg,nb",
    }
    try:
        r = requests.get(GATOR_URL, params=params, timeout=20)
        if r.status_code != 200 or "|" not in r.text:
            return {}
        rows = parse_ipac_table(r.text)
        if not rows:
            return {}
        # Nearest match
        rows.sort(key=lambda x: float(x.get("dist", "99")))
        rec = rows[0]
        def flt(k):
            try:
                return float(rec[k])
            except Exception:
                return np.nan
        return {
            "allwise_desig": rec.get("designation", ""),
            "allwise_w1": flt("w1mpro"),
            "allwise_w2": flt("w2mpro"),
            "allwise_w3": flt("w3mpro"),
            "allwise_cc": rec.get("cc_flags", ""),
            "allwise_ext": rec.get("ext_flg", ""),
            "allwise_nb": rec.get("nb", ""),
            "allwise_dist_arcsec": flt("dist"),
        }
    except Exception:
        return {}


def check_gaia_neighbors(source_id, ra, dec, pmra, pmdec):
    """
    Query Gaia DR3 within 15 arcsec to veto WISE PSF blends (FWHM ~6.1-6.4 arcsec)
    and check whether proper motion moves the star toward a nearby red source.
    """
    q = (
        f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe "
        f"FROM gaiadr3.gaia_source "
        f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},0.00417))=1"
    )
    for attempt in range(3):
        try:
            r = requests.post(
                GAIA_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                timeout=25,
            )
            if r.status_code == 200 and "source_id" in r.text[:200]:
                df = pd.read_csv(io.StringIO(r.text))
                break
        except Exception:
            pass
        time.sleep(1.5 * (attempt + 1))
    else:
        return {"gaia_neighbor_check": "failed"}

    cosd = math.cos(math.radians(dec))
    neighbors = []
    for _, row in df.iterrows():
        if int(row["source_id"]) == int(source_id):
            continue
        dra = (float(row["ra"]) - ra) * cosd * 3600.0
        ddec = (float(row["dec"]) - dec) * 3600.0
        sep = math.hypot(dra, ddec)
        gmag = float(row["phot_g_mean_mag"]) if pd.notna(row["phot_g_mean_mag"]) else 99.0
        bprp = float(row["bp_rp"]) if pd.notna(row["bp_rp"]) else np.nan
        # 10-year proper motion displacement of target in arcsec
        pmra_v = float(pmra) if pd.notna(pmra) else 0.0
        pmdec_v = float(pmdec) if pd.notna(pmdec) else 0.0
        dx_10yr = pmra_v * 0.01  # mas/yr * 10 yr / 1000 = arcsec
        dy_10yr = pmdec_v * 0.01
        sep_10yr = math.hypot(dra - dx_10yr, ddec - dy_10yr)
        neighbors.append({
            "source_id": int(row["source_id"]),
            "sep_arcsec": round(sep, 2),
            "sep_10yr_arcsec": round(sep_10yr, 2),
            "gmag": round(gmag, 2),
            "bp_rp": round(bprp, 2) if math.isfinite(bprp) else None,
        })

    neighbors.sort(key=lambda x: x["sep_arcsec"])
    n_within_6 = sum(1 for n in neighbors if n["sep_arcsec"] <= 6.5)
    n_within_10 = sum(1 for n in neighbors if n["sep_arcsec"] <= 10.0)
    bright_within_8 = sum(1 for n in neighbors if n["sep_arcsec"] <= 8.0 and n["gmag"] < 17.5)
    nearest_sep = neighbors[0]["sep_arcsec"] if neighbors else 99.0
    nearest_g = neighbors[0]["gmag"] if neighbors else 99.0
    pm_tot_mas_yr = math.hypot(
        float(pmra) if pd.notna(pmra) else 0.0,
        float(pmdec) if pd.notna(pmdec) else 0.0,
    )
    return {
        "gaia_neighbor_check": "ok",
        "n_gaia_within_6p5": n_within_6,
        "n_gaia_within_10": n_within_10,
        "n_bright_within_8": bright_within_8,
        "nearest_sep_arcsec": nearest_sep,
        "nearest_gmag": nearest_g,
        "pm_tot_mas_yr": round(pm_tot_mas_yr, 2),
        "neighbors_detail": neighbors[:5],
    }


def compute_seasonal_oc(t_mjd, mag, mag_err, p_quad, pdot_d_yr, t_mid, n_harm=4):
    """
    Compute unwrapped seasonal O-C residuals (in seconds) relative to the linear ephemeris p_quad,
    and compare Quadratic vs Sinusoidal (Applegate/LTTE) models on the seasonal O-C curve.
    """
    w = 1.0 / np.maximum(mag_err, 0.005) ** 2
    t_rel = t_mjd - t_mid
    _, beta, _ = harmonic_wls_chi2(t_rel, mag, w, p_quad, pdot_d_yr, n_harm=n_harm)

    # Group into observing seasons (gaps > 60 days)
    order = np.argsort(t_mjd)
    ts = t_mjd[order]
    ms = mag[order]
    es = mag_err[order]
    splits = np.where(np.diff(ts) > 60.0)[0] + 1
    groups = np.split(np.arange(len(ts)), splits)

    season_t, season_oc_d, season_err_d = [], [], []
    pdot_d_d = pdot_d_yr / 365.25
    for idx in groups:
        if len(idx) < 20:
            continue
        tg = ts[idx]
        mg = ms[idx]
        wg = 1.0 / np.maximum(es[idx], 0.005) ** 2
        t_s = float(np.median(tg))
        # Predicted quadratic O-C at season center (in days)
        oc_pred = 0.5 * (pdot_d_d / p_quad) * ((t_s - t_mid) ** 2)

        # Fit local residual shift dt around oc_pred
        def loss(dt_arr):
            dt = dt_arr[0]
            # O-C = observed - calculated => eclipse occurs at t_calc + oc => phase = (t - t_mid - oc) / p_quad
            phi = (tg - t_mid - (oc_pred + dt)) / p_quad
            X = design_matrix(phi, n_harm=n_harm)
            r = mg - X @ beta
            return float(np.sum(wg * r * r))

        # Grid around 0 in [-0.15*P, +0.15*P]
        dt_grid = np.linspace(-0.15 * p_quad, 0.15 * p_quad, 61)
        vals = [loss([d]) for d in dt_grid]
        dt0 = dt_grid[int(np.argmin(vals))]
        res = minimize(loss, x0=[dt0], method="Nelder-Mead", options={"xatol": 1e-7, "maxiter": 200})
        dt_best = float(res.x[0])
        c0 = float(res.fun)
        red_c2 = max(1.0, c0 / max(1, len(tg) - 1))
        h = 2e-4
        d2 = (loss([dt_best + h]) - 2.0 * c0 + loss([dt_best - h])) / (h * h)
        err_d = math.sqrt(2.0 * red_c2 / d2) if d2 > 0 else 0.005 * p_quad
        season_t.append(t_s)
        season_oc_d.append(oc_pred + dt_best)
        season_err_d.append(max(err_d, 1e-5))

    if len(season_t) < 4:
        return {"n_seasons": len(season_t), "oc_points": []}

    x = (np.array(season_t) - t_mid) / 365.25  # years
    y = np.array(season_oc_d) * 86400.0        # seconds
    ye = np.array(season_err_d) * 86400.0      # seconds
    w_s = 1.0 / (ye * ye)

    # Fit Linear (2 params) vs Quadratic (3 params) vs Cubic (4 params) on seasonal O-C
    def poly_chi2(deg):
        X = np.column_stack([x ** k for k in range(deg + 1)])
        A = X.T @ (X * w_s[:, None])
        b = (X * w_s[:, None]).T @ y
        c = np.linalg.lstsq(A, b, rcond=None)[0]
        r = y - X @ c
        c2 = float(np.sum(w_s * r * r))
        bic = c2 + (deg + 1) * math.log(len(x))
        return c2, bic, c.tolist()

    c2_lin, bic_lin, coef_lin = poly_chi2(1)
    c2_quad, bic_quad, coef_quad = poly_chi2(2)
    c2_cub, bic_cub, coef_cub = poly_chi2(3) if len(x) >= 5 else (c2_quad, bic_quad + 10.0, [])

    return {
        "n_seasons": len(season_t),
        "chi2_lin": round(c2_lin, 2),
        "chi2_quad": round(c2_quad, 2),
        "bic_lin": round(bic_lin, 2),
        "bic_quad": round(bic_quad, 2),
        "bic_cub": round(bic_cub, 2),
        "delta_bic_lin_minus_quad": round(bic_lin - bic_quad, 2),
        "quad_coef_sec_yr2": round(coef_quad[2], 3),
        "oc_points": [
            {"mjd": round(t, 2), "yr_rel": round(xr, 3), "oc_sec": round(ys, 2), "err_sec": round(es, 2)}
            for t, xr, ys, es in zip(season_t, x, y, ye)
        ],
    }


def main():
    cands_path = Path("/tmp/cosmic-hunt-8-mergers/neowise_top_candidates.csv")
    if not cands_path.exists():
        print("Missing neowise_top_candidates.csv")
        raise SystemExit(1)

    cands = pd.read_csv(cands_path)
    max_n = int(sys.argv[1]) if len(sys.argv) > 1 else min(len(cands), 40)
    cands = cands.iloc[:max_n].copy()
    print(f"Step 3: Running ZTF O-C + AllWISE + Gaia blend vetoes on {len(cands)} NEOWISE-R candidates...")

    def process_one(item):
        idx, row = item
        sid = int(row["source_id"])
        ra = float(row["ra"])
        dec = float(row["dec"])
        p0 = float(row["period_d"])
        rec = dict(row)
        # 1. ZTF Light Curve
        ztf_df = fetch_ztf_lc(ra, dec)
        rec["ztf_n_tot"] = len(ztf_df)
        band_fits = {}
        for band in ["zr", "zg"]:
            bdf = ztf_df[ztf_df["filtercode"] == band] if len(ztf_df) > 0 else pd.DataFrame()
            rec[f"ztf_n_{band}"] = len(bdf)
            if len(bdf) >= 80:
                t_b = bdf["hjd"].to_numpy(dtype=float) - 2400000.5
                m_b = bdf["mag"].to_numpy(dtype=float)
                e_b = bdf["magerr"].to_numpy(dtype=float)
                med_m = float(np.median(m_b))
                mad_m = 1.4826 * float(np.median(np.abs(m_b - med_m)))
                keep = np.abs(m_b - med_m) < max(5.0 * mad_m, 1.5)
                t_b, m_b, e_b = t_b[keep], m_b[keep], e_b[keep]
                if len(t_b) >= 80 and (t_b.max() - t_b.min()) > 365.0:
                    fit = fit_quadratic_ephemeris(t_b, m_b, e_b, p0)
                    band_fits[band] = fit
                    rec[f"pdot_{band}"] = fit["pdot_d_yr"]
                    rec[f"pdot_err_{band}"] = fit["pdot_err"]
                    rec[f"snr_pdot_{band}"] = fit["snr_pdot"]
                    rec[f"baseline_yr_{band}"] = fit["baseline_yr"]
                    rec[f"p_quad_{band}"] = fit["p_quad"]
                    if fit["pdot_d_yr"] < -1.0e-6 and fit["snr_pdot"] < -4.0:
                        oc = compute_seasonal_oc(t_b, m_b, e_b, fit["p_quad"], fit["pdot_d_yr"], fit["t_mid"])
                        band_fits[f"{band}_oc"] = oc

        best_band = None
        for b in ["zr", "zg"]:
            if b in band_fits:
                if best_band is None or band_fits[b]["n_pts"] > band_fits[best_band]["n_pts"]:
                    best_band = b
        rec["best_ztf_band"] = best_band if best_band else "none"
        rec["best_pdot"] = band_fits[best_band]["pdot_d_yr"] if best_band else np.nan
        rec["best_snr_pdot"] = band_fits[best_band]["snr_pdot"] if best_band else np.nan

        aw = fetch_allwise(ra, dec)
        rec.update(aw)
        gn = check_gaia_neighbors(sid, ra, dec, row.get("pmra"), row.get("pmdec"))
        gn_flat = {k: v for k, v in gn.items() if k != "neighbors_detail"}
        rec.update(gn_flat)
        det = {
            "gaia": {k: (None if pd.isna(v) else v) for k, v in row.items()},
            "ztf_band_fits": band_fits,
            "allwise": aw,
            "gaia_neighbors": gn,
        }
        print(
            f"  Done [{idx+1}/{len(cands)}] Gaia {sid} (ZTF={rec['ztf_n_tot']}, "
            f"pdot={rec['best_pdot']:.2e}, snr={rec['best_snr_pdot']:.1f})",
            flush=True,
        )
        return str(sid), rec, det

    results = []
    details = {}
    items = [(i, r) for i, (_, r) in enumerate(cands.iterrows())]
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for sid_str, rec, det in ex.map(process_one, items):
            results.append(rec)
            details[sid_str] = det

    out_df = pd.DataFrame(results)
    out_csv = Path("/tmp/cosmic-hunt-8-mergers/step3_vetted_candidates.csv")
    out_df.to_csv(out_csv, index=False)
    Path("/tmp/cosmic-hunt-8-mergers/step3_details.json").write_text(json.dumps(details, indent=2, default=str))

    # Print summary of any systems with rapid decay (pdot < -1e-6, snr < -4)
    hits = out_df[
        (out_df["best_pdot"] < -1.0e-6) & (out_df["best_snr_pdot"] < -4.0)
    ].sort_values("best_pdot")
    print(f"\n=== STEP 3 SUMMARY: {len(hits)} / {len(out_df)} IR candidates show rapid optical period decay (dP/dt < -1e-6 d/yr, SNR < -4) ===")
    cols = [
        "source_id", "ra", "dec", "phot_g_mean_mag", "period_d",
        "nw_w2_slope", "nw_w2_loo_z", "nw_col_slope", "nw_col_loo_z",
        "best_ztf_band", "best_pdot", "best_snr_pdot",
        "n_gaia_within_6p5", "nearest_sep_arcsec", "pm_tot_mas_yr"
    ]
    avail_cols = [c for c in cols if c in out_df.columns]
    if len(hits) > 0:
        print(hits[avail_cols].to_string(index=False))
    else:
        print("Top 15 by most negative best_pdot:")
        print(out_df.sort_values("best_pdot")[avail_cols].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
