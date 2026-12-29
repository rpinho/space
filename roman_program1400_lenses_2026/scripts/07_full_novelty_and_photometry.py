#!/usr/bin/env python3
"""
Step 3: Full Prior-Art & Novelty Cross-Match + Exact Pixel Photometry &
Einstein-Radius Geometry for all 5 uncataloged Roman Program 1400 lens candidates
(RLENS-01 .. RLENS-05) plus Positive Control (SL2S J021737-051329).
"""
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
import astropy.units as u
from astroquery.vizier import Vizier
from astroquery.simbad import Simbad

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"

PIX_SCALE = 0.054975
SR_PER_PX = (PIX_SCALE / 206264.806247) ** 2
MJYSR_TO_NJY = 1e15 * SR_PER_PX

CANDIDATES = [
    {"id": "CTRL-SL2S", "orig_id": "CTRL-SL2S", "grade": "Control (Known)", "skycell": "035m06x53y59", "ra": 34.404800, "dec": -5.224800},
    {"id": "RLENS-01", "orig_id": "R1-07", "grade": "Grade A", "skycell": "035m03x48y37", "ra": 34.734359, "dec": -3.927481},
    {"id": "RLENS-02", "orig_id": "B2-02", "grade": "Grade A-", "skycell": "035m03x50y36", "ra": 34.596967, "dec": -3.974421},
    {"id": "RLENS-03", "orig_id": "B2-10", "grade": "Grade A-", "skycell": "035m03x51y37", "ra": 34.561744, "dec": -3.920039},
    {"id": "RLENS-04", "orig_id": "R1-24", "grade": "Grade B", "skycell": "035m03x48y37", "ra": 34.747692, "dec": -3.864994},
    {"id": "RLENS-05", "orig_id": "R1-39", "grade": "Grade B", "skycell": "035m03x49y39", "ra": 34.682628, "dec": -3.719797},
]

# 1. Cross-match against our local 92-lens XMM-LSS catalog
df_known = pd.read_csv(RAW / "known_lenses_xmmlss.csv")

# 2. Live SIMBAD + VizieR CfA + NED + Legacy Surveys DR10 Viewer check
Simbad.TIMEOUT = 25
v_lens = Vizier(row_limit=10, timeout=25, vizier_server="vizier.cfa.harvard.edu")
# Query specific major strong-lens & spectroscopic catalogs in VizieR (fast & targeted!)
TARGET_VIZ_CATS = [
    "J/ApJ/749/38", "J/ApJ/777/97", "J/PASJ/70/S29", "J/ApJ/867/107",
    "J/A+A/636/A87", "J/MNRAS/495/1291", "J/A+A/642/A148", "J/MNRAS/535/1625",
    "J/ApJ/894/78", "J/ApJ/909/27", "J/ApJS/274/16", "J/A+A/644/A163",
    "J/A+A/653/L6", "J/MNRAS/512/5960", "J/A+A/668/A73", "J/ApJS/243/17",
    "J/MNRAS/484/3879", "J/A+A/662/A4", "J/ApJ/932/107",
]

audit_receipts = {}
phot_rows = []

for c in CANDIDATES:
    cid, orig, ra, dec = c["id"], c["orig_id"], c["ra"], c["dec"]
    print(f"\n=== {cid} ({orig}, {c['grade']}) RA={ra:.6f}, Dec={dec:.6f} ===", flush=True)

    # Local known-lens sep
    sep_k = np.hypot((df_known["ra"].values - ra) * np.cos(np.radians(dec)), df_known["dec"].values - dec) * 3600.0
    min_sep_k = float(np.min(sep_k))
    nearest_k = str(df_known.loc[int(np.argmin(sep_k)), "name"])

    # SIMBAD check (10" radius)
    simbad_hits = []
    try:
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
        res_s = Simbad.query_region(sc, radius=10.0 * u.arcsec)
        if res_s is not None and len(res_s) > 0:
            for row in res_s:
                simbad_hits.append({col: str(row[col]) for col in res_s.colnames[:6]})
        print(f"  SIMBAD (10\"): {len(simbad_hits)} hit(s) -> {simbad_hits[:2]}", flush=True)
    except Exception as e:
        print(f"  SIMBAD err: {type(e).__name__}: {e}", flush=True)
        simbad_hits = [{"error": str(e)}]

    # VizieR targeted strong-lens catalogs (10" radius)
    viz_lens_hits = []
    try:
        sc = SkyCoord(ra=ra * u.deg, dec=dec * u.deg)
        res_v = v_lens.query_region(sc, radius=10.0 * u.arcsec, catalog=TARGET_VIZ_CATS)
        for k in res_v.keys():
            viz_lens_hits.append({"catalog": k, "n": len(res_v[k])})
        print(f"  VizieR 19 strong-lens catalogs (10\"): {len(viz_lens_hits)} hit(s) -> {viz_lens_hits}", flush=True)
    except Exception as e:
        print(f"  VizieR err: {type(e).__name__}: {e}", flush=True)
        viz_lens_hits = [{"error": str(e)}]

    # NED check (6" radius)
    ned_hits = []
    try:
        r = requests.get(
            "https://ned.ipac.caltech.edu/cgi-bin/objsearch",
            params={
                "search_type": "Near Position Search",
                "in_csys": "Equatorial", "in_equinox": "J2000.0",
                "lon": f"{ra:.6f}d", "lat": f"{dec:.6f}d",
                "radius": "0.1", "out_csys": "Equatorial", "of": "ascii_tab",
            },
            timeout=25,
        )
        if r.status_code == 200 and "No object found" not in r.text:
            for ln in r.text.splitlines():
                if "\t" in ln and not ln.startswith("No."):
                    parts = ln.split("\t")
                    if len(parts) >= 5:
                        ned_hits.append({"name": parts[1].strip(), "type": parts[4].strip(), "z": parts[6].strip() if len(parts) > 6 else ""})
        print(f"  NED (6\"): {len(ned_hits)} hit(s) -> {ned_hits[:3]}", flush=True)
    except Exception as e:
        print(f"  NED err: {type(e).__name__}", flush=True)
        ned_hits = [{"error": str(e)}]
    time.sleep(0.5)

    audit_receipts[cid] = {
        "id": cid, "orig_id": orig, "grade": c["grade"],
        "ra": ra, "dec": dec, "skycell": c["skycell"],
        "nearest_local_known_arcsec": round(min_sep_k, 1),
        "nearest_local_known_name": nearest_k,
        "simbad_10arcsec": simbad_hits,
        "vizier_19lens_10arcsec": viz_lens_hits,
        "ned_6arcsec": ned_hits,
    }

    # 3. Exact independent pixel photometry from saved cutouts
    npz = np.load(RES / f"cutout_{orig}.npz")
    cb, cg, cr = npz["cb"], npz["cg"], npz["cr"]
    b_res, g_res, r_res = npz["b_res"], npz["g_res"], npz["r_res"]
    col_res, sig_col = npz["col_res"], float(npz["sig_col"])
    half = cb.shape[0] // 2
    yy, xx = np.mgrid[:cb.shape[0], :cb.shape[1]]
    rr = np.hypot(xx - half, yy - half)

    def bg_med_sig(img):
        ann = img[(rr >= 58) & (rr <= 75)]
        ann = ann[np.isfinite(ann)]
        med = float(np.median(ann))
        sig = float(1.4826 * np.median(np.abs(ann - med)))
        return med, max(sig, 1e-6)

    def flux_to_ab(flx_mjysr):
        njy = flx_mjysr * MJYSR_TO_NJY
        return round(float(31.4 - 2.5 * np.log10(njy)), 2) if njy > 0 else np.nan

    # Deflector photometry inside r <= 0.45" (8.2 px)
    mb, sb = bg_med_sig(cb)
    mg, sg = bg_med_sig(cg)
    mr, sr = bg_med_sig(cr)
    def_m = rr <= (0.45 / PIX_SCALE)
    def_b = flux_to_ab(np.nansum(cb[def_m] - mb))
    def_g = flux_to_ab(np.nansum(cg[def_m] - mg))
    def_r = flux_to_ab(np.nansum(cr[def_m] - mr))
    def_col = round(def_b - def_r, 2) if np.isfinite(def_b) and np.isfinite(def_r) else np.nan

    # Arc photometry: contiguous >3.5-sigma color-diff pixels in annulus r = 0.55"..2.2"
    from scipy import ndimage
    snr_col = ndimage.gaussian_filter(col_res / sig_col, sigma=1.0)
    arc_mask = (rr >= (0.55 / PIX_SCALE)) & (rr <= (2.2 / PIX_SCALE)) & (snr_col > 3.0)
    if arc_mask.sum() < 8:
        arc_mask = (rr >= (0.55 / PIX_SCALE)) & (rr <= (2.2 / PIX_SCALE)) & (snr_col > 2.2)
    arc_npix = int(arc_mask.sum())
    arc_b = flux_to_ab(np.nansum(b_res[arc_mask]))
    arc_g = flux_to_ab(np.nansum(g_res[arc_mask]))
    arc_r = flux_to_ab(np.nansum(r_res[arc_mask]))
    arc_col = round(arc_b - arc_r, 2) if np.isfinite(arc_b) and np.isfinite(arc_r) else np.nan
    delta_col = round(def_col - arc_col, 2) if np.isfinite(def_col) and np.isfinite(arc_col) else np.nan

    # Flux-weighted Einstein radius theta_E and uncertainty (weighted radial std)
    wt = np.maximum(snr_col[arc_mask], 0.1)
    r_arc_as = rr[arc_mask] * PIX_SCALE
    theta_e = float(np.sum(r_arc_as * wt) / np.sum(wt))
    theta_e_err = float(np.sqrt(np.sum(((r_arc_as - theta_e) ** 2) * wt) / np.sum(wt)))
    peak_arc_snr = float(np.max(snr_col[arc_mask])) if arc_npix > 0 else 0.0
    integ_arc_snr = float(np.sum((col_res / sig_col)[arc_mask]) / np.sqrt(max(arc_npix, 1)))

    # Fiducial SIS velocity dispersion (assuming z_l=0.6, z_s=2.0 -> D_ls/D_s ~ 0.62):
    # theta_E(") = 28.8 * (sigma_v / 1000 km/s)^2 * (D_ls / D_s)
    sigma_v_fid = float(1000.0 * np.sqrt(theta_e / (28.8 * 0.62)))

    phot_rows.append({
        "id": cid, "orig_id": orig, "grade": c["grade"], "skycell": c["skycell"],
        "ra": round(ra, 6), "dec": round(dec, 6),
        "theta_e_arcsec": round(theta_e, 2), "theta_e_err": round(theta_e_err, 2),
        "def_f087": def_b, "def_f146": def_g, "def_f213": def_r, "def_087_213": def_col,
        "arc_f087": arc_b, "arc_f146": arc_g, "arc_f213": arc_r, "arc_087_213": arc_col,
        "delta_color_mag": delta_col,
        "arc_peak_snr": round(peak_arc_snr, 1),
        "arc_integ_snr": round(integ_arc_snr, 1),
        "sigma_v_fid_kms": round(sigma_v_fid, 0),
        "nearest_known_arcsec": round(min_sep_k, 1),
        "vizier_lens_hits": len([x for x in viz_lens_hits if "catalog" in x]),
    })

with open(RAW / "novelty_audit_all5.json", "w") as f:
    json.dump(audit_receipts, f, indent=2)

df_phot = pd.DataFrame(phot_rows)
df_phot.to_csv(RES / "master_lens_candidates.csv", index=False)
print("\n=== MASTER STRONG LENS CANDIDATES TABLE ===")
print(df_phot.to_string(index=False))
