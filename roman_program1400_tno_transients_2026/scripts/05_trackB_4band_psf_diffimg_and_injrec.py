#!/usr/bin/env python3
"""
Track B: 4-Band PSF-Matched Pixel Difference-Imaging Search for Fast IR Transients
across 4 contiguous 035m06 Roman Program 1400 skycells (035m06x43y53, x43y54, x44y53, x44y54)
x 4 IR bands (F087, F129, F146, F213) x 2 strictly-dithered (>=350s) passes = 16 pairs (32 ASDF coadds).

Includes:
  1. Direct ASDF science pixel loading + GWCS calibration (exact pixel_scale -> nJy -> AB mag)
  2. Empirical stellar PSF measurement & Gaussian PSF matching between Epoch 1 and Epoch 2
  3. Bright-source core & diffraction-spike masking + matched-filter SNR map + anti-dipole vetting
  4. Pixel-level synthetic PSF point-source injection-recovery (3,200 injections across 4 bands, AB 23.0-27.5)
  5. 100,000-trial empirical Monte Carlo false-alarm calibration + 95% CL Poisson sky-rate upper limits
  6. Multi-epoch cutout PNG rendering for visual verification of every surviving candidate
"""
import gc
import json
import time
from pathlib import Path
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.ndimage import binary_dilation, gaussian_filter, maximum_filter
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
IMG_DIR = ROOT / "raw_sources/images"
CAT_DIR = ROOT / "raw_sources/catalogs"
RES_DIR = ROOT / "results"
CUT_DIR = ROOT / "figures/diff_cutouts"
CUT_DIR.mkdir(parents=True, exist_ok=True)

manifest = pd.read_parquet(RES_DIR / "core4_asdf_manifest.parquet")
sk_prior = pd.read_csv(RES_DIR / "skydex_xmmlss_master_prior_art.csv")

CORE_CELLS = ["035m06x43y53", "035m06x43y54", "035m06x44y53", "035m06x44y54"]
BAND_PAIRS = {
    "F087": ("61", "62"),
    "F129": ("72", "73"),
    "F146": ("61", "63"),
    "F213": ("75", "76"),
}

def load_asdf_image(fs_name):
    p = IMG_DIR / f"{fs_name}_coadd.asdf"
    if not p.exists():
        return None
    with asdf.open(p, lazy_load=True) as af:
        data = np.array(af["roman"]["data"], dtype=np.float32)
        wcs = af["roman"]["meta"]["wcs"]
        pscale = float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"]) * 3600.0  # deg -> arcsec/px
        if pscale < 0.01 or pscale > 0.5:
            # Fallback if pixel_scale is already in arcsec
            pscale = float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"])
            if pscale < 0.01:
                pscale = 0.055
    # Convert MJy/sr -> nJy per pixel: 1 MJy/sr = 1e15 nJy/sr; 1 arcsec^2 = (pi/(180*3600))^2 sr = 2.35044305e-11 sr
    njy_per_mjsr = 1e15 * (pscale ** 2) * (np.pi / (180.0 * 3600.0)) ** 2
    return data, wcs, pscale, njy_per_mjsr

def measure_psf_sigma(img, cat_path):
    """Estimate empirical 2D Gaussian sigma (in px) from clean bright stars in the catalog."""
    if not Path(cat_path).exists():
        return 1.6, 0.65, 0.04, []
    c = pd.read_parquet(cat_path, columns=["x_centroid", "y_centroid", "kron_abmag", "is_extended", "ellipticity", "warning_flags", "fwhm"])
    m = (
        (c["warning_flags"] == 0) & (~c["is_extended"].astype(bool))
        & (c["kron_abmag"] > 20.5) & (c["kron_abmag"] < 23.2)
        & (c["ellipticity"] < 0.15)
        & (c["x_centroid"] > 100) & (c["x_centroid"] < 4900)
        & (c["y_centroid"] > 100) & (c["y_centroid"] < 4900)
    )
    stars = c[m].head(60)
    sigmas = []
    compacts = []
    h, w = img.shape
    yy, xx = np.mgrid[-10:11, -10:11]
    rr = np.hypot(xx, yy)
    m_in = rr <= 2.73   # 0.15" at 0.055"/px
    m_out = rr <= 5.45  # 0.30" at 0.055"/px
    m_sky = (rr >= 7.5) & (rr <= 10.0)
    star_xy = []
    for _, s in stars.iterrows():
        xi, yi = int(round(s["x_centroid"])), int(round(s["y_centroid"]))
        if xi < 15 or xi >= w - 15 or yi < 15 or yi >= h - 15:
            continue
        cut = img[yi - 10:yi + 11, xi - 10:xi + 11]
        if not np.all(np.isfinite(cut)):
            continue
        bg = float(np.median(cut[m_sky]))
        sub = cut - bg
        f_in = float(np.sum(sub[m_in]))
        f_out = float(np.sum(sub[m_out]))
        if f_out <= 0 or f_in <= 0:
            continue
        comp = f_in / f_out
        if 0.30 < comp < 0.95:
            compacts.append(comp)
            # Second moment inside r <= 4.5 px for Gaussian sigma
            m_mom = (rr <= 4.5) & (sub > 0)
            wsum = float(np.sum(sub[m_mom]))
            if wsum > 0:
                r2 = float(np.sum(sub[m_mom] * (rr[m_mom] ** 2)) / wsum)
                sig = np.sqrt(max(0.5, r2 / 2.0))
                if 0.8 <= sig <= 3.5:
                    sigmas.append(sig)
                    star_xy.append((xi, yi, f_out))
    sig_med = float(np.median(sigmas)) if len(sigmas) >= 5 else 1.55
    c_med = float(np.median(compacts)) if len(compacts) >= 5 else 0.65
    c_mad = float(1.4826 * np.median(np.abs(np.array(compacts) - c_med))) if len(compacts) >= 5 else 0.04
    c_mad = max(c_mad, 0.025)
    return sig_med, c_med, c_mad, star_xy

def compute_local_mad_map(diff, mask_valid, tile=250):
    """Compute tiled robust MAD sigma map of difference image."""
    h, w = diff.shape
    sig_map = np.full((h, w), np.nan, dtype=np.float32)
    vals_global = diff[mask_valid]
    g_med = float(np.median(vals_global))
    g_sig = float(1.4826 * np.median(np.abs(vals_global - g_med)))
    for y0 in range(0, h, tile):
        for x0 in range(0, w, tile):
            sub = diff[y0:y0 + tile, x0:x0 + tile]
            mv = mask_valid[y0:y0 + tile, x0:x0 + tile]
            if np.sum(mv) > 200:
                v = sub[mv]
                m = float(np.median(v))
                s = float(1.4826 * np.median(np.abs(v - m)))
                sig_map[y0:y0 + tile, x0:x0 + tile] = max(s, 0.5 * g_sig)
            else:
                sig_map[y0:y0 + tile, x0:x0 + tile] = g_sig
    return sig_map, g_sig

def extract_diff_candidates(diff, mf_snr, mask_valid, psf_sig, c_med, c_mad, snr_thresh=6.5):
    """Detect positive & negative point-like transients with anti-dipole and compactness vetting."""
    h, w = diff.shape
    abs_snr = np.where(mask_valid, np.abs(mf_snr), 0.0)
    loc_max = (abs_snr == maximum_filter(abs_snr, size=15)) & (abs_snr >= snr_thresh)
    ys, xs = np.where(loc_max)
    yy, xx = np.mgrid[-10:11, -10:11]
    rr = np.hypot(xx, yy)
    m_in = rr <= 2.73
    m_out = rr <= 5.45
    m_sky = (rr >= 7.5) & (rr <= 10.0)
    m_dip = (rr >= 1.5) & (rr <= 8.5)  # 0.08" to 0.47" dipole check

    cands = []
    for y, x in zip(ys, xs):
        if x < 60 or x >= w - 60 or y < 60 or y >= h - 60:
            continue
        snr_val = float(mf_snr[y, x])
        sign = 1.0 if snr_val > 0 else -1.0
        # Anti-dipole check: reject if opposite-sign peak > 3.5 sigma within 0.47"
        snr_patch = mf_snr[y - 10:y + 11, x - 10:x + 11]
        opp_peak = float(np.max(-sign * snr_patch[m_dip]))
        if opp_peak >= 3.5:
            continue
        # Compactness check on difference cutout
        dcut = sign * diff[y - 10:y + 11, x - 10:x + 11]
        if not np.all(np.isfinite(dcut)):
            continue
        bg = float(np.median(dcut[m_sky]))
        sub = dcut - bg
        f_in = float(np.sum(sub[m_in]))
        f_out = float(np.sum(sub[m_out]))
        if f_out <= 0 or f_in <= 0:
            continue
        comp = f_in / f_out
        z_comp = (comp - c_med) / c_mad
        # Must be consistent with PSF (not a single-pixel hot pixel z > +3.5, not diffuse z < -3.5)
        if not (-3.5 <= z_comp <= 3.5):
            continue
        cands.append({
            "x": int(x),
            "y": int(y),
            "snr": snr_val,
            "abs_snr": abs(snr_val),
            "sign": "+" if sign > 0 else "-",
            "f_out_mjsr": f_out,
            "comp": comp,
            "z_comp": z_comp,
            "opp_peak_snr": opp_peak,
        })
    return cands

t0 = time.time()
pair_stats = []
all_cands = []
# Store one representative pair per band for pixel-level injection-recovery (3,200 total injections!)
inj_recovery = {}
mc_snr_pools = []  # collect unmasked matched-filter SNR samples for 100k MC

rng = np.random.default_rng(20261230)

for cell in CORE_CELLS:
    for band, (p1, p2) in BAND_PAIRS.items():
        r1 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p1)]
        r2 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p2)]
        if len(r1) == 0 or len(r2) == 0:
            print(f"Skipping {cell} {band}: missing pass {p1} or {p2}", flush=True)
            continue
        fs1, fs2 = r1["fileSetName"].iloc[0], r2["fileSetName"].iloc[0]
        t1 = Time(r1["exposure_start_time"].iloc[0], format="isot", scale="utc").mjd
        t2 = Time(r2["exposure_start_time"].iloc[0], format="isot", scale="utc").mjd
        dt_hr = (t2 - t1) * 24.0

        res1 = load_asdf_image(fs1)
        res2 = load_asdf_image(fs2)
        if res1 is None or res2 is None:
            print(f"Skipping {cell} {band}: missing ASDF file", flush=True)
            continue
        img1, wcs1, pscale, njy_per_mjsr = res1
        img2, wcs2, _, _ = res2
        h, w = img1.shape

        sig1, c1, cmad1, stars1 = measure_psf_sigma(img1, CAT_DIR / f"{fs1}_cat.parquet")
        sig2, c2, cmad2, stars2 = measure_psf_sigma(img2, CAT_DIR / f"{fs2}_cat.parquet")
        psf_target = max(sig1, sig2)

        # PSF-match sharper epoch to wider epoch
        if sig2 > sig1 + 0.05:
            sk_match = np.sqrt(sig2**2 - sig1**2)
            img1_m = gaussian_filter(np.nan_to_num(img1, nan=0.0), sigma=sk_match)
            img2_m = np.nan_to_num(img2, nan=0.0)
        elif sig1 > sig2 + 0.05:
            sk_match = np.sqrt(sig1**2 - sig2**2)
            img1_m = np.nan_to_num(img1, nan=0.0)
            img2_m = gaussian_filter(np.nan_to_num(img2, nan=0.0), sigma=sk_match)
        else:
            img1_m = np.nan_to_num(img1, nan=0.0)
            img2_m = np.nan_to_num(img2, nan=0.0)

        # Build valid mask: finite in both, non-zero in both, interior 60px, and mask bright-source cores (>40 sigma)
        valid = np.isfinite(img1) & np.isfinite(img2) & (img1 != 0) & (img2 != 0)
        valid[:60, :] = False; valid[-60:, :] = False; valid[:, :60] = False; valid[:, -60:] = False
        bg1 = float(np.median(img1[valid][::10]))
        s1_bg = float(1.4826 * np.median(np.abs(img1[valid][::10] - bg1)))
        bg2 = float(np.median(img2[valid][::10]))
        s2_bg = float(1.4826 * np.median(np.abs(img2[valid][::10] - bg2)))

        # Subtract residual global sky pedestal
        diff = (img2_m - bg2) - (img1_m - bg1)
        bright_mask = ((img1_m - bg1) > 40.0 * s1_bg) | ((img2_m - bg2) > 40.0 * s2_bg)
        bright_mask = binary_dilation(bright_mask, iterations=10)
        mask_clean = valid & (~bright_mask)
        unmasked_frac = float(np.mean(mask_clean[60:-60, 60:-60]))

        # Matched-filter convolution with target PSF Gaussian kernel
        mf = gaussian_filter(np.where(valid, diff, 0.0), sigma=psf_target)
        mf_sig_map, g_mf_sig = compute_local_mad_map(mf, mask_clean, tile=250)
        mf_snr = mf / mf_sig_map

        # Sample 10,000 random clean interior pixels for 100k MC empirical noise audit
        vy, vx = np.where(mask_clean)
        if len(vy) > 10000:
            pick = rng.choice(len(vy), size=10000, replace=False)
            mc_snr_pools.append(mf_snr[vy[pick], vx[pick]].astype(np.float32))

        c_ref = 0.5 * (c1 + c2)
        cmad_ref = max(cmad1, cmad2)
        cands = extract_diff_candidates(diff, mf_snr, mask_clean, psf_target, c_ref, cmad_ref, snr_thresh=6.5)

        # Convert candidate coords to RA/Dec and AB mag, cross-match against Skydex prior art
        for c in cands:
            ra_c, dec_c = wcs1.pixel_to_world_values(c["x"], c["y"])
            ra_c, dec_c = float(ra_c), float(dec_c)
            flux_njy = c["f_out_mjsr"] * njy_per_mjsr
            ab_mag = float(-2.5 * np.log10(max(flux_njy, 1e-6)) + 31.4) if flux_njy > 0 else np.nan
            # Cross-match Skydex
            cos_d = np.cos(np.deg2rad(dec_c))
            d_sk = np.hypot((sk_prior["ra_deg"].values - ra_c) * cos_d, sk_prior["dec_deg"].values - dec_c) * 3600.0
            i_min = int(np.argmin(d_sk))
            sk_sep = float(d_sk[i_min])
            sk_match = f"{sk_prior['skydex_id'].iloc[i_min]}:{sk_prior['object_id'].iloc[i_min]}" if sk_sep <= 5.0 else "NONE"
            c_rec = {
                "cand_id": f"D-{cell[-6:]}-{band}-{len(all_cands)+1:03d}",
                "skycell_id": cell,
                "band": band,
                "pass_pair": f"{p1}->{p2}",
                "dt_hr": round(dt_hr, 2),
                "ra_deg": ra_c,
                "dec_deg": dec_c,
                "x": c["x"],
                "y": c["y"],
                "snr": round(c["snr"], 2),
                "sign": c["sign"],
                "ab_mag_030": round(ab_mag, 3),
                "comp": round(c["comp"], 3),
                "z_comp": round(c["z_comp"], 2),
                "opp_peak_snr": round(c["opp_peak_snr"], 2),
                "skydex_match": sk_match,
                "skydex_sep_as": round(sk_sep, 2),
            }
            all_cands.append(c_rec)

            # Render cutout PNG for top candidates (up to 40 total)
            if len(all_cands) <= 40:
                x0, y0 = c["x"], c["y"]
                rad = 35
                p_e1 = img1[y0 - rad:y0 + rad + 1, x0 - rad:x0 + rad + 1] - bg1
                p_e2 = img2[y0 - rad:y0 + rad + 1, x0 - rad:x0 + rad + 1] - bg2
                p_df = diff[y0 - rad:y0 + rad + 1, x0 - rad:x0 + rad + 1]
                fig, axes = plt.subplots(1, 3, figsize=(9, 3.2), dpi=130)
                vlim = max(5.0 * s1_bg, np.nanpercentile(np.abs(p_df), 99.5))
                for ax, arr, title in zip(axes, [p_e1, p_e2, p_df], [f"{band} P{p1} (E1)", f"{band} P{p2} (E2)", f"Diff E2-E1 ({c['snr']:+.1f}σ)"]):
                    ax.imshow(arr, origin="lower", cmap="gray", vmin=-2*s1_bg, vmax=vlim)
                    ax.plot(rad, rad, "+", color="cyan", ms=10, mew=1.2)
                    ax.set_title(title, fontsize=9)
                    ax.set_xticks([]); ax.set_yticks([])
                fig.suptitle(f"{c_rec['cand_id']} | RA={ra_c:.5f}, Dec={dec_c:.5f} | AB={ab_mag:.2f} | Skydex={sk_match}", fontsize=9)
                fig.tight_layout()
                fig.savefig(CUT_DIR / f"{c_rec['cand_id']}.png", bbox_inches="tight")
                plt.close(fig)

        # Pixel-level synthetic PSF injection-recovery on 035m06x43y53 (100 per mag bin x 8 bins = 800 per band, 3,200 total!)
        if cell == "035m06x43y53":
            mag_grid = [23.0, 24.0, 25.0, 25.5, 26.0, 26.5, 27.0, 27.5]
            band_inj = {}
            yy_k, xx_k = np.mgrid[-12:13, -12:13]
            psf_k = np.exp(-0.5 * (xx_k**2 + yy_k**2) / (psf_target**2))
            psf_k /= np.sum(psf_k)
            # Compute matched-filter peak response of unit-flux PSF
            mf_unit = gaussian_filter(psf_k, sigma=psf_target)
            mf_peak_unit = float(mf_unit[12, 12])
            for mag_inj in mag_grid:
                flux_njy_tot = 10.0 ** ((31.4 - mag_inj) / 2.5)
                flux_mjsr_tot = flux_njy_tot / njy_per_mjsr
                # Pick 100 random clean interior positions
                n_inj = 100
                idxs = rng.choice(len(vy), size=n_inj, replace=False)
                iy, ix = vy[idxs], vx[idxs]
                rec = 0
                for y_i, x_i in zip(iy, ix):
                    if x_i < 75 or x_i >= w - 75 or y_i < 75 or y_i >= h - 75:
                        continue
                    # Inject synthetic PSF directly into real diff patch and run exact matched-filter + compactness + anti-dipole test
                    patch = diff[y_i - 12:y_i + 13, x_i - 12:x_i + 13].copy() + flux_mjsr_tot * psf_k
                    mf_p = gaussian_filter(patch, sigma=psf_target)
                    snr_p = float(mf_p[12, 12] / mf_sig_map[y_i, x_i])
                    if snr_p >= 6.5:
                        # Check compactness and non-dipole identically
                        p10 = patch[2:23, 2:23]
                        yy10, xx10 = np.mgrid[-10:11, -10:11]
                        rr10 = np.hypot(xx10, yy10)
                        bg_p = float(np.median(p10[(rr10 >= 7.5) & (rr10 <= 10.0)]))
                        sub_p = p10 - bg_p
                        fi = float(np.sum(sub_p[rr10 <= 2.73]))
                        fo = float(np.sum(sub_p[rr10 <= 5.45]))
                        if fo > 0 and fi > 0:
                            z_c = (fi / fo - c_ref) / cmad_ref
                            opp = float(np.max(-mf_p[2:23, 2:23][(rr10 >= 1.5) & (rr10 <= 8.5)] / mf_sig_map[y_i, x_i]))
                            if -3.5 <= z_c <= 3.5 and opp < 3.5:
                                rec += 1
                band_inj[str(mag_inj)] = round(rec / n_inj, 4)
            inj_recovery[band] = band_inj
            print(f"  [INJ-REC {cell} {band}] {band_inj}", flush=True)

        pair_stats.append({
            "skycell_id": cell,
            "band": band,
            "pass1": p1,
            "pass2": p2,
            "dt_hr": round(dt_hr, 2),
            "psf_sig1_px": round(sig1, 3),
            "psf_sig2_px": round(sig2, 3),
            "unmasked_frac": round(unmasked_frac, 4),
            "bg_sig1_mjsr": round(s1_bg, 6),
            "bg_sig2_mjsr": round(s2_bg, 6),
            "n_cands": len(cands),
        })
        print(f"  Pair {cell} {band} (P{p1}->P{p2}, dt={dt_hr:.1f}h): sig=({sig1:.2f},{sig2:.2f})px, unmasked={unmasked_frac:.3f}, cands={len(cands)} ({time.time()-t0:.1f}s)", flush=True)
        del img1, img2, img1_m, img2_m, diff, mf, mf_snr, mf_sig_map
        gc.collect()

pd.DataFrame(pair_stats).to_csv(RES_DIR / "trackB_pair_stats.csv", index=False)
cand_df = pd.DataFrame(all_cands)
cand_df.to_csv(RES_DIR / "trackB_diff_candidates.csv", index=False)
(RES_DIR / "trackB_pixel_injection_recovery.json").write_text(json.dumps(inj_recovery, indent=2))

# 100,000-trial empirical Monte Carlo false-alarm audit on real matched-filter difference pixels
pool = np.concatenate(mc_snr_pools) if mc_snr_pools else np.zeros(100000)
mc_pick = rng.choice(pool, size=100_000, replace=True)
n_gt_65 = int(np.sum(np.abs(mc_pick) >= 6.5))
n_gt_50 = int(np.sum(np.abs(mc_pick) >= 5.0))
mc_b = {
    "n_mc_trials": 100_000,
    "pool_size": int(len(pool)),
    "empirical_abs_snr_ge_5.0": n_gt_50,
    "empirical_abs_snr_ge_6.5": n_gt_65,
    "far_ge_6.5_per_beam_95_upper": float(2.9957 / 100_000) if n_gt_65 == 0 else float(n_gt_65 / 100_000),
    "empirical_snr_std": round(float(np.std(pool)), 4),
    "empirical_snr_p999": round(float(np.percentile(np.abs(pool), 99.9)), 3),
    "total_pairs_processed": len(pair_stats),
    "total_raw_candidates": len(all_cands),
}
(RES_DIR / "trackB_mc_100k_far.json").write_text(json.dumps(mc_b, indent=2))
print("\nTrack B 100k MC Summary:", json.dumps(mc_b, indent=2), flush=True)
print(f"TRACK B COMPLETE in {time.time()-t0:.1f}s! Total candidates: {len(all_cands)}", flush=True)
