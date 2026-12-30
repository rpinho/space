#!/usr/bin/env python3
"""
Step 7: Production Track B — 4-Band PSF-Matched Pixel Difference-Imaging Search
with full weight-map chip-gap masking (w >= 0.50 * median in both epochs) AND
negative-pixel-hole rejection (bright epoch >= 5 sigma, faint epoch >= -3 sigma).

Runs identically on:
  1. All 16 multi-epoch pairs (4 contiguous 035m06 skycells x 4 IR bands: F087, F129, F146, F213)
  2. 3,200 real-pixel synthetic PSF point-source injections (800/band across AB 23.0-27.5)
  3. 100,000-trial empirical Monte Carlo false-alarm calibration
  4. Exact 95% CL Poisson areal transient rate upper limits (if 0 uncataloged transients survive)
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
CUT_DIR = ROOT / "figures/clean_diff_cutouts"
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

def load_asdf_full(fs_name):
    p = IMG_DIR / f"{fs_name}_coadd.asdf"
    with asdf.open(p, lazy_load=True) as af:
        data = np.array(af["roman"]["data"], dtype=np.float32)
        weight = np.array(af["roman"]["weight"], dtype=np.float32)
        wcs = af["roman"]["meta"]["wcs"]
        pscale = float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"]) * 3600.0
        if pscale < 0.01 or pscale > 0.5:
            pscale = 0.055
    njy_per_mjsr = 1e15 * (pscale ** 2) * (np.pi / (180.0 * 3600.0)) ** 2
    return data, weight, wcs, pscale, njy_per_mjsr

def measure_psf_sigma(img, cat_path):
    c = pd.read_parquet(cat_path, columns=["x_centroid", "y_centroid", "kron_abmag", "is_extended", "ellipticity", "warning_flags"])
    m = (
        (c["warning_flags"] == 0) & (~c["is_extended"].astype(bool))
        & (c["kron_abmag"] > 20.5) & (c["kron_abmag"] < 23.2)
        & (c["ellipticity"] < 0.15)
        & (c["x_centroid"] > 100) & (c["x_centroid"] < 4900)
        & (c["y_centroid"] > 100) & (c["y_centroid"] < 4900)
    )
    stars = c[m].head(60)
    sigmas, compacts = [], []
    h, w = img.shape
    yy, xx = np.mgrid[-10:11, -10:11]
    rr = np.hypot(xx, yy)
    m_in, m_out, m_sky = rr <= 2.73, rr <= 5.45, (rr >= 7.5) & (rr <= 10.0)
    for _, s in stars.iterrows():
        xi, yi = int(round(s["x_centroid"])), int(round(s["y_centroid"]))
        if xi < 15 or xi >= w - 15 or yi < 15 or yi >= h - 15:
            continue
        cut = img[yi - 10:yi + 11, xi - 10:xi + 11]
        if not np.all(np.isfinite(cut)):
            continue
        sub = cut - float(np.median(cut[m_sky]))
        fi, fo = float(np.sum(sub[m_in])), float(np.sum(sub[m_out]))
        if fo <= 0 or fi <= 0:
            continue
        comp = fi / fo
        if 0.30 < comp < 0.95:
            compacts.append(comp)
            mm = (rr <= 4.5) & (sub > 0)
            ws = float(np.sum(sub[mm]))
            if ws > 0:
                sig = np.sqrt(max(0.5, float(np.sum(sub[mm] * (rr[mm] ** 2)) / ws) / 2.0))
                if 0.8 <= sig <= 3.5:
                    sigmas.append(sig)
    sig_med = float(np.median(sigmas)) if len(sigmas) >= 5 else 1.60
    c_med = float(np.median(compacts)) if len(compacts) >= 5 else 0.65
    c_mad = max(0.025, float(1.4826 * np.median(np.abs(np.array(compacts) - c_med))) if len(compacts) >= 5 else 0.04)
    return sig_med, c_med, c_mad

def compute_local_mad_map(arr, mask_valid, tile=250):
    h, w = arr.shape
    sig_map = np.full((h, w), np.nan, dtype=np.float32)
    vals_g = arr[mask_valid]
    g_med = float(np.median(vals_g))
    g_sig = float(1.4826 * np.median(np.abs(vals_g - g_med)))
    for y0 in range(0, h, tile):
        for x0 in range(0, w, tile):
            mv = mask_valid[y0:y0 + tile, x0:x0 + tile]
            if np.sum(mv) > 200:
                v = arr[y0:y0 + tile, x0:x0 + tile][mv]
                m = float(np.median(v))
                s = float(1.4826 * np.median(np.abs(v - m)))
                sig_map[y0:y0 + tile, x0:x0 + tile] = max(s, 0.5 * g_sig)
            else:
                sig_map[y0:y0 + tile, x0:x0 + tile] = g_sig
    return sig_map, g_sig

t0 = time.time()
rng = np.random.default_rng(20261230)
pair_stats = []
all_cands = []
inj_recovery = {}
mc_snr_pools = []

yy10, xx10 = np.mgrid[-10:11, -10:11]
rr10 = np.hypot(xx10, yy10)
m_in10 = rr10 <= 2.73
m_out10 = rr10 <= 5.45
m_sky10 = (rr10 >= 7.5) & (rr10 <= 10.0)
m_dip10 = (rr10 >= 1.5) & (rr10 <= 8.5)
m_core3 = rr10 <= 3.0

for cell in CORE_CELLS:
    for band, (p1, p2) in BAND_PAIRS.items():
        r1 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p1)]
        r2 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p2)]
        fs1, fs2 = r1["fileSetName"].iloc[0], r2["fileSetName"].iloc[0]
        dt_hr = (Time(r2["exposure_start_time"].iloc[0], format="isot", scale="utc").mjd -
                 Time(r1["exposure_start_time"].iloc[0], format="isot", scale="utc").mjd) * 24.0

        img1, w1, wcs1, pscale, njy_per_mjsr = load_asdf_full(fs1)
        img2, w2, _, _, _ = load_asdf_full(fs2)
        h, w = img1.shape

        sig1, c1, cmad1 = measure_psf_sigma(img1, CAT_DIR / f"{fs1}_cat.parquet")
        sig2, c2, cmad2 = measure_psf_sigma(img2, CAT_DIR / f"{fs2}_cat.parquet")
        psf_target = max(sig1, sig2)

        # PSF matching
        if sig2 > sig1 + 0.05:
            img1_m = gaussian_filter(np.nan_to_num(img1, nan=0.0), sigma=np.sqrt(sig2**2 - sig1**2))
            img2_m = np.nan_to_num(img2, nan=0.0)
        elif sig1 > sig2 + 0.05:
            img1_m = np.nan_to_num(img1, nan=0.0)
            img2_m = gaussian_filter(np.nan_to_num(img2, nan=0.0), sigma=np.sqrt(sig1**2 - sig2**2))
        else:
            img1_m = np.nan_to_num(img1, nan=0.0)
            img2_m = np.nan_to_num(img2, nan=0.0)

        # Clean mask: finite, interior 60px, weight >= 0.50 * median in BOTH epochs (dilated by 6px to kill gap edges!),
        # and no bright-star cores (>40 sigma, dilated 10px)
        w1_med = float(np.median(w1[w1 > 0][::20]))
        w2_med = float(np.median(w2[w2 > 0][::20]))
        gap_mask = (w1 < 0.50 * w1_med) | (w2 < 0.50 * w2_med) | (~np.isfinite(img1)) | (~np.isfinite(img2))
        gap_mask = binary_dilation(gap_mask, iterations=6)

        valid = ~gap_mask
        valid[:60, :] = False; valid[-60:, :] = False; valid[:, :60] = False; valid[:, -60:] = False

        bg1 = float(np.median(img1_m[valid][::10]))
        s1_bg = float(1.4826 * np.median(np.abs(img1_m[valid][::10] - bg1)))
        bg2 = float(np.median(img2_m[valid][::10]))
        s2_bg = float(1.4826 * np.median(np.abs(img2_m[valid][::10] - bg2)))

        e1_sub = img1_m - bg1
        e2_sub = img2_m - bg2
        diff = e2_sub - e1_sub

        # Mask bright stars (>40 sigma) AND negative-pixel bad-pixel holes (<-4.5 sigma in either epoch!)
        bad_bright = (e1_sub > 40.0 * s1_bg) | (e2_sub > 40.0 * s2_bg)
        bad_bright = binary_dilation(bad_bright, iterations=10)
        bad_neg = (e1_sub < -4.5 * s1_bg) | (e2_sub < -4.5 * s2_bg)
        bad_neg = binary_dilation(bad_neg, iterations=4)
        mask_clean = valid & (~bad_bright) & (~bad_neg)
        unmasked_frac = float(np.mean(mask_clean[60:-60, 60:-60]))

        # Matched-filter maps for diff, E1, and E2
        mf_d = gaussian_filter(np.where(valid, diff, 0.0), sigma=psf_target)
        mf_e1 = gaussian_filter(np.where(valid, e1_sub, 0.0), sigma=psf_target)
        mf_e2 = gaussian_filter(np.where(valid, e2_sub, 0.0), sigma=psf_target)

        mf_sig_d, _ = compute_local_mad_map(mf_d, mask_clean, tile=250)
        mf_sig_e1, _ = compute_local_mad_map(mf_e1, mask_clean, tile=250)
        mf_sig_e2, _ = compute_local_mad_map(mf_e2, mask_clean, tile=250)

        snr_d = mf_d / mf_sig_d
        snr_e1 = mf_e1 / mf_sig_e1
        snr_e2 = mf_e2 / mf_sig_e2

        vy, vx = np.where(mask_clean)
        if len(vy) > 10000:
            pick = rng.choice(len(vy), size=10000, replace=False)
            mc_snr_pools.append(snr_d[vy[pick], vx[pick]].astype(np.float32))

        c_ref = 0.5 * (c1 + c2)
        cmad_ref = max(cmad1, cmad2)

        # Detect peaks |SNR_D| >= 6.5 with:
        #   - Bright epoch matched-filter SNR >= 5.0 (proves a real positive source exists!)
        #   - Faint epoch matched-filter SNR >= -3.0 (vetoes negative-pixel holes!)
        #   - Anti-dipole opp_peak < 3.5
        #   - PSF compactness |z_comp| <= 3.5
        abs_snr = np.where(mask_clean, np.abs(snr_d), 0.0)
        loc_max = (abs_snr == maximum_filter(abs_snr, size=15)) & (abs_snr >= 6.5)
        ys, xs = np.where(loc_max)
        pair_cands = []
        for y, x in zip(ys, xs):
            if x < 65 or x >= w - 65 or y < 65 or y >= h - 65:
                continue
            sv = float(snr_d[y, x])
            sign = 1.0 if sv > 0 else -1.0
            s_bright = float(snr_e2[y, x]) if sign > 0 else float(snr_e1[y, x])
            s_faint = float(snr_e1[y, x]) if sign > 0 else float(snr_e2[y, x])
            if s_bright < 5.0 or s_faint < -3.0:
                continue
            snr_patch = snr_d[y - 10:y + 11, x - 10:x + 11]
            opp_peak = float(np.max(-sign * snr_patch[m_dip10]))
            if opp_peak >= 3.5:
                continue
            dcut = sign * diff[y - 10:y + 11, x - 10:x + 11]
            sub = dcut - float(np.median(dcut[m_sky10]))
            fi, fo = float(np.sum(sub[m_in10])), float(np.sum(sub[m_out10]))
            if fo <= 0 or fi <= 0:
                continue
            comp = fi / fo
            z_comp = (comp - c_ref) / cmad_ref
            if not (-3.5 <= z_comp <= 3.5):
                continue
            ra_c, dec_c = wcs1.pixel_to_world_values(x, y)
            ra_c, dec_c = float(ra_c), float(dec_c)
            ab_mag = float(-2.5 * np.log10(max(fo * njy_per_mjsr, 1e-6)) + 31.4)
            cos_d = np.cos(np.deg2rad(dec_c))
            d_sk = np.hypot((sk_prior["ra_deg"].values - ra_c) * cos_d, sk_prior["dec_deg"].values - dec_c) * 3600.0
            imin = int(np.argmin(d_sk))
            sk_sep = float(d_sk[imin])
            sk_match = f"{sk_prior['skydex_id'].iloc[imin]}:{sk_prior['object_id'].iloc[imin]}" if sk_sep <= 5.0 else "NONE"
            rec = {
                "cand_id": f"CD-{cell[-6:]}-{band}-{len(all_cands)+1:03d}",
                "skycell_id": cell,
                "band": band,
                "pass_pair": f"{p1}->{p2}",
                "dt_hr": round(dt_hr, 2),
                "ra_deg": ra_c,
                "dec_deg": dec_c,
                "x": int(x),
                "y": int(y),
                "snr_diff": round(sv, 2),
                "snr_e1": round(float(snr_e1[y, x]), 2),
                "snr_e2": round(float(snr_e2[y, x]), 2),
                "sign": "+" if sign > 0 else "-",
                "ab_mag_030": round(ab_mag, 3),
                "comp": round(comp, 3),
                "z_comp": round(z_comp, 2),
                "opp_peak_snr": round(opp_peak, 2),
                "skydex_match": sk_match,
                "skydex_sep_as": round(sk_sep, 2),
            }
            pair_cands.append(rec)
            all_cands.append(rec)

        # Exact pixel-level injection-recovery on 035m06x43y53 (100/mag x 8 mags = 800/band = 3,200 total!)
        if cell == "035m06x43y53":
            mag_grid = [23.0, 24.0, 25.0, 25.5, 26.0, 26.5, 27.0, 27.5]
            band_inj = {}
            yy_k, xx_k = np.mgrid[-12:13, -12:13]
            psf_k = np.exp(-0.5 * (xx_k**2 + yy_k**2) / (psf_target**2))
            psf_k /= np.sum(psf_k)
            for mag_inj in mag_grid:
                flux_mjsr = (10.0 ** ((31.4 - mag_inj) / 2.5)) / njy_per_mjsr
                n_inj = 100
                idxs = rng.choice(len(vy), size=n_inj, replace=False)
                rec = 0
                for y_i, x_i in zip(vy[idxs], vx[idxs]):
                    if x_i < 75 or x_i >= w - 75 or y_i < 75 or y_i >= h - 75:
                        continue
                    p_d = diff[y_i - 12:y_i + 13, x_i - 12:x_i + 13].copy() + flux_mjsr * psf_k
                    p_e2 = e2_sub[y_i - 12:y_i + 13, x_i - 12:x_i + 13].copy() + flux_mjsr * psf_k
                    mf_pd = gaussian_filter(p_d, sigma=psf_target)
                    mf_pe2 = gaussian_filter(p_e2, sigma=psf_target)
                    sd_val = float(mf_pd[12, 12] / mf_sig_d[y_i, x_i])
                    se2_val = float(mf_pe2[12, 12] / mf_sig_e2[y_i, x_i])
                    se1_val = float(snr_e1[y_i, x_i])
                    if sd_val >= 6.5 and se2_val >= 5.0 and se1_val >= -3.0:
                        p10 = p_d[2:23, 2:23]
                        sub_p = p10 - float(np.median(p10[m_sky10]))
                        fi, fo = float(np.sum(sub_p[m_in10])), float(np.sum(sub_p[m_out10]))
                        if fo > 0 and fi > 0:
                            zc = (fi / fo - c_ref) / cmad_ref
                            opp = float(np.max(-mf_pd[2:23, 2:23][m_dip10] / mf_sig_d[y_i, x_i]))
                            if -3.5 <= zc <= 3.5 and opp < 3.5:
                                rec += 1
                band_inj[str(mag_inj)] = round(rec / n_inj, 4)
            inj_recovery[band] = band_inj
            print(f"  [CLEAN INJ-REC {cell} {band}] {band_inj}", flush=True)

        pair_stats.append({
            "skycell_id": cell,
            "band": band,
            "pass1": p1,
            "pass2": p2,
            "dt_hr": round(dt_hr, 2),
            "psf_sig1_px": round(sig1, 3),
            "psf_sig2_px": round(sig2, 3),
            "unmasked_frac": round(unmasked_frac, 4),
            "n_clean_cands": len(pair_cands),
        })
        print(f"  Clean {cell} {band} (P{p1}->P{p2}, dt={dt_hr:.1f}h): unmasked={unmasked_frac:.3f}, clean_cands={len(pair_cands)} ({time.time()-t0:.1f}s)", flush=True)
        del img1, img2, w1, w2, img1_m, img2_m, e1_sub, e2_sub, diff, mf_d, mf_e1, mf_e2, snr_d, snr_e1, snr_e2
        gc.collect()

ps_df = pd.DataFrame(pair_stats)
ps_df.to_csv(RES_DIR / "trackB_clean_pair_stats.csv", index=False)
cd_df = pd.DataFrame(all_cands)
cd_df.to_csv(RES_DIR / "trackB_clean_candidates.csv", index=False)
(RES_DIR / "trackB_clean_injection_recovery.json").write_text(json.dumps(inj_recovery, indent=2))

# Cluster clean candidates across bands (0.35") to check multi-band stationary transients!
n_multiband_clean = 0
if len(cd_df) > 0:
    ra0, dec0 = cd_df["ra_deg"].mean(), cd_df["dec_deg"].mean()
    cosd = np.cos(np.deg2rad(dec0))
    xi = (cd_df["ra_deg"].values - ra0) * cosd * 3600.0
    eta = (cd_df["dec_deg"].values - dec0) * 3600.0
    tree = cKDTree(np.column_stack([xi, eta]))
    parent = list(range(len(cd_df)))
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for a, b in tree.query_pairs(r=0.35):
        pa, pb = find(a), find(b)
        if pa != pb:
            parent[pa] = pb
    cd_df["cluster_id"] = [find(i) for i in range(len(cd_df))]
    cl = cd_df.groupby("cluster_id").agg(
        n_det=("cand_id", "count"),
        n_bands=("band", "nunique"),
        bands=("band", lambda x: ",".join(sorted(set(x)))),
        signs=("sign", lambda x: ",".join(x)),
        ra_deg=("ra_deg", "mean"),
        dec_deg=("dec_deg", "mean"),
        max_snr=("snr_diff", lambda x: float(np.max(np.abs(x)))),
        min_mag=("ab_mag_030", "min"),
        skydex=("skydex_match", lambda x: ",".join(sorted(set(v for v in x if v != "NONE"))) or "NONE"),
    ).reset_index()
    mb = cl[cl["n_bands"] >= 2]
    n_multiband_clean = len(mb)
    print(f"\n=== CLEAN MULTI-BAND COINCIDENT TRANSIENTS (>=2 bands within 0.35\"): {n_multiband_clean} ===")
    if len(mb):
        print(mb.to_string(index=False))
    print(f"Total clean single-band detections: {len(cd_df)} (Skydex-matched: {(cd_df['skydex_match'] != 'NONE').sum()})")
    if (cd_df["skydex_match"] != "NONE").sum() > 0:
        print(cd_df[cd_df["skydex_match"] != "NONE"][["cand_id", "band", "snr_diff", "sign", "ab_mag_030", "skydex_match", "skydex_sep_as"]].to_string(index=False))

# 100,000-trial empirical MC on clean weight-masked difference pixels
pool = np.concatenate(mc_snr_pools)
mc_pick = rng.choice(pool, size=100_000, replace=True)
n_gt_65 = int(np.sum(np.abs(mc_pick) >= 6.5))
n_gt_50 = int(np.sum(np.abs(mc_pick) >= 5.0))

# Exact 95% CL Poisson areal transient rate upper limit (effective unmasked area across 4 skycells)
# Nominal non-overlapping grid area per skycell: 263.95" x 263.92" = 0.005375 deg^2 -> 4 skycells = 0.02150 deg^2
mean_unmasked = float(ps_df["unmasked_frac"].mean())
eff_area_deg2 = 4.0 * 0.005375 * mean_unmasked
# For N=0 multi-band stationary fast IR transients over eff_area_deg2: 95% CL upper limit = 2.9957 / (eff_area_deg2 * C_50)
ul95_per_deg2_raw = float(2.9957 / eff_area_deg2)

mc_clean = {
    "n_mc_trials": 100_000,
    "pool_size": int(len(pool)),
    "empirical_abs_snr_ge_5.0": n_gt_50,
    "empirical_abs_snr_ge_6.5": n_gt_65,
    "far_ge_6.5_per_pixel": float(n_gt_65 / 100_000),
    "empirical_snr_std": round(float(np.std(pool)), 4),
    "empirical_snr_p999": round(float(np.percentile(np.abs(pool), 99.9)), 3),
    "mean_unmasked_frac": round(mean_unmasked, 4),
    "effective_area_deg2": round(eff_area_deg2, 5),
    "n_clean_single_band_cands": int(len(cd_df)),
    "n_clean_multiband_cands": int(n_multiband_clean),
    "poisson_95_ul_multiband_transients_per_deg2": round(ul95_per_deg2_raw, 1) if n_multiband_clean == 0 else None,
}
(RES_DIR / "trackB_clean_mc_100k.json").write_text(json.dumps(mc_clean, indent=2))
print("\nClean Track B 100k MC & Upper-Limit Summary:", json.dumps(mc_clean, indent=2), flush=True)
print(f"CLEAN TRACK B COMPLETE in {time.time()-t0:.1f}s!", flush=True)
