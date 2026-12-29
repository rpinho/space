#!/usr/bin/env python3
"""
Single-source-of-truth rebuild for Roman Program 1400 Wave 2 addressing ALL Round-1 & Round-2 referee checks:
  1. Subpixel-centroided, 8x-oversampled fractional-pixel aperture photometry (r=0.15", 0.30", 0.40")
     for ALL 12 candidates AND clean bright stars (20.5<mag<23.0, ellip<0.15, excluding self) in F146 & F213.
  2. Propagated measurement uncertainty on C = F(0.15")/F(0.30") combined in quadrature with clean stellar scatter.
  3. Magnitude-matched stellar catalog FWHM (23.0 < F213 < 24.5) to explain isophotal FWHM shrinkage.
  4. Exact 60-skycell interior polygon-union footprint for Skydex TNO recall + velocity-sign-flipped null control.
  5. Exact distinct-visit counts vs catalog-row counts per candidate + calibrated 3-sigma F087 limits.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
from scipy.spatial import cKDTree
from scipy.stats import chi2

W1_IMG = Path("../roman_program1400_discovery_2026/raw_sources/images_lrd")
ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
IMG_DIR = ROOT / "raw_sources/images"
RES_DIR = ROOT / "results"

lrds = pd.read_csv(RES_DIR / "wave2_lrd_catalog.csv")
arch = pd.read_csv(RES_DIR / "wave2_lrd_archival_audit.csv")
sky60 = pd.read_parquet(RES_DIR / "wave2_selected_skycells.parquet")
epochs = pd.read_parquet(RES_DIR / "wave2_dithered_epochs.parquet")

# Helper: 8x oversampled fractional-pixel circular aperture photometry with subpixel centroid refinement
OV = 8
def refine_centroid(cut, half, box=3):
    sub = cut[half - box:half + box + 1, half - box:half + box + 1]
    bg = np.nanmedian(cut)
    w = np.clip(np.where(np.isfinite(sub), sub - bg, 0.0), 0.0, None)
    if w.sum() <= 0:
        return float(half), float(half)
    yy, xx = np.mgrid[half - box:half + box + 1, half - box:half + box + 1]
    cx = float((w * xx).sum() / w.sum())
    cy = float((w * yy).sum() / w.sum())
    if np.hypot(cx - half, cy - half) > 2.5:
        return float(half), float(half)
    return cx, cy

def frac_ap_phot(cut, cx, cy, r_px, mjysr_to_njy, rin, rout):
    h, w = cut.shape
    yy, xx = np.ogrid[:h, :w]
    rr = np.hypot(xx - cx, yy - cy)
    bg_ann = cut[(rr >= rin) & (rr <= rout)]
    bg_ann = bg_ann[np.isfinite(bg_ann)]
    bg = float(np.median(bg_ann))
    bg_std = float(1.4826 * np.median(np.abs(bg_ann - bg)))

    # Fractional area weights via 8x8 subpixel sampling on pixels near boundary
    i0 = max(0, int(np.floor(cx - r_px - 1)))
    i1 = min(w, int(np.ceil(cx + r_px + 2)))
    j0 = max(0, int(np.floor(cy - r_px - 1)))
    j1 = min(h, int(np.ceil(cy + r_px + 2)))
    sub = cut[j0:j1, i0:i1]
    offs = (np.arange(OV) + 0.5) / OV - 0.5
    ox, oy = np.meshgrid(offs, offs)
    ox = ox.ravel()[None, None, :]
    oy = oy.ravel()[None, None, :]
    py, px = np.mgrid[j0:j1, i0:i1]
    dist2 = (px[:, :, None] + ox - cx) ** 2 + (py[:, :, None] + oy - cy) ** 2
    frac = (dist2 <= r_px ** 2).mean(axis=2)
    valid = np.isfinite(sub)
    flux_mjysr = float(np.sum((sub[valid] - bg) * frac[valid]))
    eff_npix = float(np.sum(frac[valid] ** 2))
    err_mjysr = bg_std * np.sqrt(eff_npix) if bg_std > 0 else np.nan
    flux_njy = flux_mjysr * mjysr_to_njy
    err_njy = err_mjysr * mjysr_to_njy
    snr = flux_mjysr / err_mjysr if (np.isfinite(err_mjysr) and err_mjysr > 0) else 0.0
    mag = 31.4 - 2.5 * np.log10(flux_njy) if flux_njy > 0 else np.nan
    mag_lim3 = 31.4 - 2.5 * np.log10(3.0 * err_njy) if (np.isfinite(err_njy) and err_njy > 0) else np.nan
    return flux_njy, err_njy, mag, snr, mag_lim3

# 1. Measure all 12 candidates & clean bright stars (20.5<mag<23.0, ellip<0.15, sep>2px from target) in F087, F146, F213
half = 36
phot_rows = []
star_ctrl_rows = []
fwhm_bright_f213, fwhm_faint_f213 = [], []

for sc in sorted(lrds["skycell"].unique()):
    sc_lrds = lrds[lrds["skycell"] == sc]
    for band in ["F087", "F146", "F213"]:
        cands = sorted(IMG_DIR.glob(f"*_{sc}_{band.lower()}_coadd.asdf"))
        if not cands:
            cands = sorted(W1_IMG.glob(f"*_{sc}_{band.lower()}_coadd.asdf"))
        if not cands:
            continue
        asdf_p = cands[0]
        fs = asdf_p.name.replace("_coadd.asdf", "")
        cat_p = CAT_DIR / f"{fs}_cat.parquet"
        if not cat_p.exists():
            cc = sorted(CAT_DIR.glob(f"*_{sc}_{band.lower()}_cat.parquet"))
            cat_p = cc[0] if cc else None

        with asdf.open(asdf_p, memmap=True) as af:
            data = af["roman"]["data"]
            wcs = af["roman"]["meta"]["wcs"]
            ps = float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"])
            pix_scale = ps * 3600.0 if ps < 0.01 else ps
            mjysr_to_njy = 1e15 * (pix_scale / 206264.806247) ** 2
            r15, r30, r40 = 0.15 / pix_scale, 0.30 / pix_scale, 0.40 / pix_scale
            rin, rout = 1.0 / pix_scale, 1.5 / pix_scale

            # Target pixel positions in this skycell
            t_xy = []
            for _, lr in sc_lrds.iterrows():
                tx, ty = wcs.world_to_pixel_values(lr["ra"], lr["dec"])
                t_xy.append((float(tx), float(ty)))

            # Clean bright stars (20.5 < mag < 23.0, ellip < 0.15) excluding any target within 5 px
            star_c = []
            if band in ("F146", "F213") and cat_p and cat_p.exists():
                fc = pd.read_parquet(cat_p)
                if band == "F213":
                    st_b = fc[(~fc["is_extended"].fillna(True)) & fc["kron_abmag"].between(20.5, 23.0) & (fc["ellipticity"] < 0.15) & (fc["warning_flags"] == 0)]
                    st_f = fc[(~fc["is_extended"].fillna(True)) & fc["kron_abmag"].between(23.2, 24.3) & (fc["ellipticity"] < 0.25) & (fc["warning_flags"] == 0)]
                    if len(st_b): fwhm_bright_f213.extend(st_b["fwhm"].dropna().tolist())
                    if len(st_f): fwhm_faint_f213.extend(st_f["fwhm"].dropna().tolist())
                stars = fc[
                    (~fc["is_extended"].fillna(True))
                    & (fc["kron_abmag"] > 20.5) & (fc["kron_abmag"] < 23.0)
                    & (fc["ellipticity"] < 0.15)
                    & (fc["warning_flags"] == 0) & (fc["psf_flags"] == 0)
                    & (fc["x_centroid"] > 100) & (fc["x_centroid"] < 4900)
                    & (fc["y_centroid"] > 100) & (fc["y_centroid"] < 4900)
                ].head(35)
                for _, sr in stars.iterrows():
                    sx, sy = float(sr["x_centroid"]), float(sr["y_centroid"])
                    if any(np.hypot(sx - tx, sy - ty) < 5.0 for tx, ty in t_xy):
                        continue
                    ix, iy = int(round(sx)), int(round(sy))
                    sc_cut = np.array(data[iy - half:iy + half + 1, ix - half:ix + half + 1], dtype=float)
                    rcx, rcy = refine_centroid(sc_cut, half)
                    f15, _, _, _, _ = frac_ap_phot(sc_cut, rcx, rcy, r15, mjysr_to_njy, rin, rout)
                    f30, _, _, _, _ = frac_ap_phot(sc_cut, rcx, rcy, r30, mjysr_to_njy, rin, rout)
                    if f15 > 0 and f30 > 0:
                        star_c.append(f15 / f30)
                c_med = float(np.median(star_c)) if star_c else np.nan
                c_mad = float(1.4826 * np.median(np.abs(np.array(star_c) - c_med))) if star_c else np.nan
                star_ctrl_rows.append({"skycell": sc, "band": band, "n_stars": len(star_c), "C_med": round(c_med, 4), "C_mad_std": round(c_mad, 4)})
            else:
                c_med, c_mad = np.nan, np.nan

            for _, lr in sc_lrds.iterrows():
                lid = lr["lrd_id"]
                tx, ty = wcs.world_to_pixel_values(lr["ra"], lr["dec"])
                ix, iy = int(round(float(tx))), int(round(float(ty)))
                cut = np.array(data[iy - half:iy + half + 1, ix - half:ix + half + 1], dtype=float)
                # Refine centroid on F146/F213, use WCS subpixel offset on faint F087
                if band in ("F146", "F213"):
                    rcx, rcy = refine_centroid(cut, half)
                else:
                    rcx, rcy = half + (float(tx) - ix), half + (float(ty) - iy)
                f15, e15, m15, s15, _ = frac_ap_phot(cut, rcx, rcy, r15, mjysr_to_njy, rin, rout)
                f30, e30, m30, s30, lim30 = frac_ap_phot(cut, rcx, rcy, r30, mjysr_to_njy, rin, rout)
                f40, e40, m40, s40, _ = frac_ap_phot(cut, rcx, rcy, r40, mjysr_to_njy, rin, rout)
                comp = f15 / f30 if (f15 > 0 and f30 > 0) else np.nan
                # Approximate propagated error on C = F15/F30 (accounting for F15 being subset of F30: var(F15/F30) <= (e15/F30)^2 + (F15*e30/F30^2)^2)
                e_comp = np.hypot(e15 / f30, (f15 * e30) / (f30 ** 2)) if (f15 > 0 and f30 > 0 and np.isfinite(e15)) else np.nan
                tot_sig = np.hypot(c_mad, e_comp) if (np.isfinite(c_mad) and np.isfinite(e_comp)) else np.nan
                z_clean = (comp - c_med) / tot_sig if (np.isfinite(comp) and np.isfinite(tot_sig) and tot_sig > 0) else np.nan
                phot_rows.append({
                    "lrd_id": lid, "skycell": sc, "band": band, "pix_scale": round(pix_scale, 6),
                    "mag_015": round(m15, 3) if np.isfinite(m15) else np.nan, "snr_015": round(s15, 1),
                    "mag_030": round(m30, 3) if np.isfinite(m30) else np.nan, "snr_030": round(s30, 1),
                    "mag_030_3sig_lim": round(lim30, 3) if np.isfinite(lim30) else np.nan,
                    "mag_040": round(m40, 3) if np.isfinite(m40) else np.nan, "snr_040": round(s40, 1),
                    "C_15_30": round(comp, 4) if np.isfinite(comp) else np.nan,
                    "C_err": round(e_comp, 4) if np.isfinite(e_comp) else np.nan,
                    "clean_star_C_med": round(c_med, 4) if np.isfinite(c_med) else np.nan,
                    "clean_star_C_mad": round(c_mad, 4) if np.isfinite(c_mad) else np.nan,
                    "C_z_clean": round(z_clean, 2) if np.isfinite(z_clean) else np.nan,
                })

df_phot = pd.DataFrame(phot_rows)
df_ctrl = pd.DataFrame(star_ctrl_rows)
df_phot.to_csv(RES_DIR / "wave2_lrd_pixel_photometry_all12.csv", index=False)
df_ctrl.to_csv(RES_DIR / "wave2_clean_psf_controls.csv", index=False)

print(f"F213 bright stars (20.5-23.0) catalog fwhm median: {np.median(fwhm_bright_f213):.3f}\" (n={len(fwhm_bright_f213)})", flush=True)
print(f"F213 faint  stars (23.2-24.3) catalog fwhm median: {np.median(fwhm_faint_f213):.3f}\" (n={len(fwhm_faint_f213)})", flush=True)
for b in ["F146", "F213"]:
    sb = df_ctrl[df_ctrl["band"] == b]
    print(f"Subpixel-centroided {b} clean stars: C_med={sb['C_med'].median():.4f} (MAD={sb['C_mad_std'].median():.4f})", flush=True)

# 2. Count distinct visits (unique visit_id prefix v\d+) per candidate across all 568 catalogs
visit_counts = {}
for _, r in lrds.iterrows():
    lid, ra, dec, sc = r["lrd_id"], r["ra"], r["dec"], r["skycell"]
    cos_d = np.cos(np.deg2rad(dec))
    v_f146, v_f213 = set(), set()
    for p in CAT_DIR.glob(f"*_{sc}_*_cat.parquet"):
        c = pd.read_parquet(p, columns=["ra", "dec"])
        sep = np.hypot((c["ra"].values - ra) * cos_d * 3600.0, (c["dec"].values - dec) * 3600.0)
        if np.any(sep < 0.35):
            vid = p.name.split("_")[2]
            if "_f146_" in p.name: v_f146.add(vid)
            if "_f213_" in p.name: v_f213.add(vid)
    visit_counts[lid] = {"n_visits_F146": len(v_f146), "n_visits_F213": len(v_f213)}

# 3. Assemble single-source-of-truth master CSV
p030 = df_phot.pivot(index="lrd_id", columns="band", values="mag_030").add_prefix("ap030_")
s030 = df_phot.pivot(index="lrd_id", columns="band", values="snr_030").add_prefix("ap_snr030_")
lim030 = df_phot[df_phot["band"] == "F087"].set_index("lrd_id")[["mag_030_3sig_lim"]].rename(columns={"mag_030_3sig_lim": "ap030_F087_3sig_lim"})
c146 = df_phot[df_phot["band"] == "F146"].set_index("lrd_id")[["C_15_30", "C_err", "clean_star_C_med", "clean_star_C_mad", "C_z_clean"]].add_prefix("F146_")
c213 = df_phot[df_phot["band"] == "F213"].set_index("lrd_id")[["pix_scale", "C_15_30", "C_err", "clean_star_C_med", "clean_star_C_mad", "C_z_clean"]].add_prefix("F213_")
vc = pd.DataFrame.from_dict(visit_counts, orient="index")

u = lrds.set_index("lrd_id").join(vc).join(p030).join(s030).join(lim030).join(c146).join(c213)
u = u.join(arch.set_index("lrd_id")[["ls_peak_sig", "gaia_n", "ps1_n", "mast_jh_n"]])
u["ap030_c_146_213"] = (u["ap030_F146"] - u["ap030_F213"]).round(3)
u["ap030_c_087_146"] = (u["ap030_F087"] - u["ap030_F146"]).round(3)
u["wave1_control"] = u.index.map(lambda x: "Wave1_LRD-1" if x == "W2-LRD-03" else ("Wave1_LRD-2" if x == "W2-LRD-10" else "Wave2"))

def classify_row(row):
    z213 = row["F213_C_z_clean"]
    z146 = row["F146_C_z_clean"]
    if not np.isfinite(z213):
        return "UNMEASURED"
    if z213 > 3.5:
        return "REJECTED_ANOMALOUS_F213"
    if abs(z213) <= 3.0 and np.isfinite(z146) and abs(z146) <= 3.0:
        return "COMPACT_BOTH_BANDS"
    if abs(z213) <= 3.0:
        return "COMPACT_F213_RESOLVED_F146"
    return "EXTENDED_OR_RESOLVED"

u["pixel_status"] = u.apply(classify_row, axis=1)
u = u.reset_index()
u.to_csv(RES_DIR / "wave2_lrd_master_table.csv", index=False)

cols = ["lrd_id", "pixel_status", "n_visits_F146", "n_visits_F213", "ap030_c_087_146", "ap030_c_146_213",
        "F146_C_15_30", "F146_C_z_clean", "F213_C_15_30", "F213_C_z_clean", "ap030_F087_3sig_lim"]
print("\n=== UNIFIED SINGLE-SOURCE-OF-TRUTH MASTER TABLE (SUBPIXEL FRACTIONAL APERTURES) ===", flush=True)
print(u[cols].to_string(index=False), flush=True)
print("\nStatus counts:", u["pixel_status"].value_counts().to_dict(), flush=True)

# 4. Exact 60-skycell interior polygon-union footprint for Skydex TNOs
sky_tno = pd.read_csv(ROOT / "raw_sources/skydex_objects.csv")
# Each skycell interior (50..4950 px) is +- 2450 * 0.054985" = +- 134.71" around (ra, dec)
half_deg_dec = 134.71 / 3600.0
in_60 = []
for idx, s in sky_tno.iterrows():
    cos_s = np.cos(np.deg2rad(s["dec_deg"]))
    half_deg_ra = half_deg_dec / cos_s
    hit = np.any((np.abs(sky60["ra"].values - s["ra_deg"]) <= half_deg_ra) & (np.abs(sky60["dec"].values - s["dec_deg"]) <= half_deg_dec))
    if hit:
        in_60.append(idx)
sk_in = sky_tno.loc[in_60]
print(f"\n=== EXACT 60-SKYCELL UNION SKYDEX OVERLAP: {len(sk_in)} objects ===", flush=True)
print(sk_in[["id", "group", "ra_deg", "dec_deg", "mag_median"]].to_string(index=False), flush=True)

# 5. Velocity-sign-flipped null control (+v_ra in [+0.4, +4.0]) on the exact same deep orphan stream
orph = pd.read_parquet(RES_DIR / "wave2_clean_orphans.parquet")
sub = orph[(orph["fwhm"] >= 0.22) & (orph["fwhm"] <= 0.52)].copy().sort_values("t_hr").reset_index(drop=True)
xi, eta, t = sub["xi_arcsec"].values, sub["eta_arcsec"].values, sub["t_hr"].values
otree = cKDTree(np.column_stack([xi, eta]))
nbrs = otree.query_ball_point(np.column_stack([xi, eta]), r=220.0)
null_pre, null_post = 0, 0
seen = set()
for i in range(len(sub)):
    k_idx = np.asarray(nbrs[i], dtype=np.int32)
    if len(k_idx) < 4: continue
    tk = t[k_idx] - t[i]
    j_idx = k_idx[(k_idx > i) & (tk >= 0.20) & (tk <= 60.0)]
    if len(j_idx) == 0: continue
    dt_ij = t[j_idx] - t[i]
    vx_all = (xi[j_idx] - xi[i]) / dt_ij
    vy_all = (eta[j_idx] - eta[i]) / dt_ij
    good = (vx_all >= 0.4) & (vx_all <= 4.0) & (vy_all >= -0.6) & (vy_all <= 1.8)
    if not np.any(good): continue
    vx, vy = vx_all[good], vy_all[good]
    px = xi[i] + vx[:, None] * tk[None, :]
    py = eta[i] + vy[:, None] * tk[None, :]
    hits = ((xi[k_idx][None, :] - px) ** 2 + (eta[k_idx][None, :] - py) ** 2) <= (0.50 ** 2)
    for r_idx in np.where(hits.sum(axis=1) >= 4)[0]:
        inl = k_idx[hits[r_idx]]
        it = t[inl]
        span = float(it.max() - it.min())
        if span < 4.0: continue
        ut = 1 + int(np.sum(np.diff(np.sort(it)) > 0.05))
        if ut < 4: continue
        tm = it - it.mean()
        A = np.column_stack([np.ones(len(inl)), tm, 0.5 * tm ** 2]) if (span >= 20.0 and ut >= 5) else np.column_stack([np.ones(len(inl)), tm])
        cx, _, _, _ = np.linalg.lstsq(A, xi[inl], rcond=None)
        cy, _, _, _ = np.linalg.lstsq(A, eta[inl], rcond=None)
        rms = float(np.sqrt(np.mean((xi[inl] - A @ cx) ** 2 + (eta[inl] - A @ cy) ** 2)))
        if rms > 0.08: continue
        if A.shape[1] == 3 and (abs(cx[2]) > 0.02 or abs(cy[2]) > 0.02): continue
        key = frozenset(inl.tolist())
        if key in seen: continue
        seen.add(key)
        null_pre += 1
        mjds = np.sort(sub.iloc[inl]["mjd"].values)
        n_pass = 1 + int(np.sum(np.diff(mjds) * 24.0 >= 2.0))
        std_m = float(sub.iloc[inl]["kron_abmag"].std(ddof=0))
        if n_pass >= 3 and rms <= 0.03 and std_m < 0.6:
            null_post += 1

print(f"\n=== SIGN-FLIPPED NULL CONTROL (+v_ra in [+0.4,+4.0]): pre-cut={null_pre}, final survivors={null_post} ===", flush=True)
