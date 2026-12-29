#!/usr/bin/env python3
"""
Download calibrated dithered (>=350s) *_coadd.asdf images (F087, F146, F213) for
top Wave 2 LRD skycells (035m03x51y38, 035m03x49y32, 035m03x49y39, 035m03x47y38)
and reuse Wave 1's 035m03x47y31 ASDFs.
Then run exact GWCS pixel-scale (0.054975"/px) aperture photometry (r=0.15", 0.30", 0.40")
and empirical PSF compactness C = F(0.15")/F(0.30") vs clean field stars on EVERY skycell!
"""
import os
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import asdf
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

W1_IMG = Path("../roman_program1400_discovery_2026/raw_sources/images_lrd")
ROOT = Path(".")
IMG_DIR = ROOT / "raw_sources/images"
CAT_DIR = ROOT / "raw_sources/catalogs"
OPT_DIR = ROOT / "raw_sources/optical"
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"
IMG_DIR.mkdir(parents=True, exist_ok=True)

lrds = pd.read_csv(RES_DIR / "wave2_lrd_catalog.csv")
epochs = pd.read_parquet(RES_DIR / "wave2_dithered_epochs.parquet")

# Target skycells covering 7 of the 12 LRDs (5 brand-new + 2 Wave 1 controls):
# 035m03x51y38 (W2-LRD-01), 035m03x47y38 (W2-LRD-02), 035m03x47y31 (W2-LRD-03, W2-LRD-10),
# 035m03x49y32 (W2-LRD-07, W2-LRD-08), 035m03x49y39 (W2-LRD-09)
target_skycells = ["035m03x51y38", "035m03x47y38", "035m03x49y32", "035m03x49y39", "035m03x47y31"]
target_bands = ["F087", "F146", "F213"]

# Pick the deepest (longest exposure_time) dithered coadd per (skycell, band)
plan = []
for sc in target_skycells:
    for band in target_bands:
        if sc == "035m03x47y31":
            # Reuse Wave 1 ASDFs directly!
            w1_match = list(W1_IMG.glob(f"*_{sc}_{band.lower()}_coadd.asdf"))
            if w1_match:
                plan.append({"skycell": sc, "band": band, "fileSetName": w1_match[0].name.replace("_coadd.asdf", ""), "path": str(w1_match[0]), "need_dl": False})
                continue
        sub = epochs[(epochs["skycell_id"] == sc) & (epochs["optical_element"] == band)].sort_values("exp", ascending=False)
        if len(sub) > 0:
            fs = sub.iloc[0]["fileSetName"]
            dst = IMG_DIR / f"{fs}_coadd.asdf"
            plan.append({"skycell": sc, "band": band, "fileSetName": fs, "path": str(dst), "need_dl": not (dst.exists() and dst.stat().st_size > 1e7)})

print(f"ASDF download plan: {len(plan)} files ({sum(p['need_dl'] for p in plan)} to download)", flush=True)

BASE_URL = "https://mast.stsci.edu/search/roman_wfi/api/v0.1/retrieve_product"
session = requests.Session()
adapter = requests.adapters.HTTPAdapter(pool_connections=8, pool_maxsize=8)
session.mount("https://", adapter)

def dl_one(item):
    if not item["need_dl"]:
        return ("CACHE", item["fileSetName"], 0)
    fs = item["fileSetName"]
    fname = f"{fs}_coadd.asdf"
    dst = Path(item["path"])
    url = f"{BASE_URL}?product_name={fs}/{fname}"
    for attempt in range(2):
        try:
            r = session.get(url, timeout=30, stream=True)
            if r.status_code == 200:
                tmp = dst.with_suffix(".tmp")
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1048576):
                        if chunk:
                            f.write(chunk)
                if tmp.stat().st_size > 1e7:
                    tmp.rename(dst)
                    return ("OK", fname, dst.stat().st_size)
                tmp.unlink(missing_ok=True)
        except Exception as e:
            if attempt == 1:
                return (f"ERR:{type(e).__name__}", fname, 0)
        time.sleep(1.0)
    return ("FAIL", fname, 0)

t0 = time.time()
with ThreadPoolExecutor(max_workers=4) as ex:
    futs = [ex.submit(dl_one, p) for p in plan]
    for fut in as_completed(futs):
        st, fn, sz = fut.result()
        print(f"  [{st}] {fn} ({sz/1e6:.1f} MB) [{time.time()-t0:.1f}s]", flush=True)

# Now measure exact GWCS pixel-scale aperture photometry + empirical PSF compactness for all 7 LRDs!
def ap_phot(cut, half, r_px, mjysr_to_njy, r_in_px, r_out_px):
    yy, xx = np.ogrid[:cut.shape[0], :cut.shape[1]]
    rr = np.hypot(xx - half, yy - half)
    bg_ann = cut[(rr >= r_in_px) & (rr <= r_out_px)]
    bg = float(np.nanmedian(bg_ann))
    bg_std = float(1.4826 * np.nanmedian(np.abs(bg_ann - bg)))
    ap_mask = rr <= r_px
    flux_mjysr = float(np.nansum(cut[ap_mask] - bg))
    flux_njy = flux_mjysr * mjysr_to_njy
    snr = flux_mjysr / (bg_std * np.sqrt(ap_mask.sum())) if bg_std > 0 else 0.0
    abmag = 31.4 - 2.5 * np.log10(flux_njy) if flux_njy > 0 else np.nan
    return flux_njy, abmag, snr

plan_map = {(p["skycell"], p["band"]): p for p in plan}
ver_lrds = lrds[lrds["skycell"].isin(target_skycells)].copy().reset_index(drop=True)
half = 36  # 73x73 px = 4.0" x 4.0" at 0.054975"/px

phot_rows = []
cuts_by_lrd = {row["lrd_id"]: {} for _, row in ver_lrds.iterrows()}

for sc in target_skycells:
    sc_lrds = ver_lrds[ver_lrds["skycell"] == sc]
    # Grab up to 25 clean unsaturated PSF stars on this skycell from F213 catalog
    f213_item = plan_map.get((sc, "F213"))
    if not f213_item or not Path(f213_item["path"]).exists():
        continue
    cat_f213 = CAT_DIR / f"{f213_item['fileSetName']}_cat.parquet"
    if not cat_f213.exists():
        # fallback to any F213 catalog in this skycell
        cands = list(CAT_DIR.glob(f"*_{sc}_f213_cat.parquet"))
        cat_f213 = cands[0] if cands else None
    psf_stars = pd.DataFrame()
    if cat_f213 and cat_f213.exists():
        fc = pd.read_parquet(cat_f213)
        psf_stars = fc[
            (~fc["is_extended"].fillna(True))
            & (fc["kron_abmag"] > 20.5) & (fc["kron_abmag"] < 23.8)
            & (fc["warning_flags"] == 0) & (fc["psf_flags"] == 0)
            & (fc["x_centroid"] > 100) & (fc["x_centroid"] < 4900)
            & (fc["y_centroid"] > 100) & (fc["y_centroid"] < 4900)
        ].head(25)

    for band in target_bands:
        item = plan_map.get((sc, band))
        if not item or not Path(item["path"]).exists():
            continue
        with asdf.open(item["path"], memmap=True) as af:
            data = af["roman"]["data"]
            wcs = af["roman"]["meta"]["wcs"]
            pix_scale = float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"]) * 3600.0 if float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"]) < 0.01 else float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"])
            sr_per_px = (pix_scale / 206264.806247) ** 2
            mjysr_to_njy = 1e15 * sr_per_px
            r15 = 0.15 / pix_scale
            r30 = 0.30 / pix_scale
            r40 = 0.40 / pix_scale
            rin = 1.0 / pix_scale
            rout = 1.5 / pix_scale

            # Control PSF stars compactness C = F(0.15") / F(0.30")
            star_c = []
            if band == "F213" and len(psf_stars) > 0:
                for _, sr in psf_stars.iterrows():
                    sx, sy = int(round(sr["x_centroid"])), int(round(sr["y_centroid"]))
                    if sx - half < 0 or sy - half < 0 or sx + half >= data.shape[1] or sy + half >= data.shape[0]:
                        continue
                    sc_cut = np.array(data[sy - half:sy + half + 1, sx - half:sx + half + 1], dtype=float)
                    f15, _, _ = ap_phot(sc_cut, half, r15, mjysr_to_njy, rin, rout)
                    f30, _, _ = ap_phot(sc_cut, half, r30, mjysr_to_njy, rin, rout)
                    if f15 > 0 and f30 > 0:
                        star_c.append(f15 / f30)
            star_c_med = float(np.median(star_c)) if star_c else np.nan
            star_c_std = float(np.std(star_c, ddof=1)) if len(star_c) > 1 else np.nan

            for _, lr in sc_lrds.iterrows():
                lid = lr["lrd_id"]
                cx, cy = wcs.world_to_pixel_values(lr["ra"], lr["dec"])
                ix, iy = int(round(float(cx))), int(round(float(cy)))
                cut = np.array(data[iy - half:iy + half + 1, ix - half:ix + half + 1], dtype=float)
                cuts_by_lrd[lid][band] = cut
                f15, m15, s15 = ap_phot(cut, half, r15, mjysr_to_njy, rin, rout)
                f30, m30, s30 = ap_phot(cut, half, r30, mjysr_to_njy, rin, rout)
                f40, m40, s40 = ap_phot(cut, half, r40, mjysr_to_njy, rin, rout)
                comp = f15 / f30 if (f15 > 0 and f30 > 0) else np.nan
                c_sig = (comp - star_c_med) / star_c_std if (np.isfinite(comp) and np.isfinite(star_c_std) and star_c_std > 0) else np.nan
                phot_rows.append({
                    "lrd_id": lid, "skycell": sc, "band": band, "pix_scale": round(pix_scale, 6),
                    "mag_015": round(m15, 3) if np.isfinite(m15) else np.nan, "snr_015": round(s15, 1),
                    "mag_030": round(m30, 3) if np.isfinite(m30) else np.nan, "snr_030": round(s30, 1),
                    "mag_040": round(m40, 3) if np.isfinite(m40) else np.nan, "snr_040": round(s40, 1),
                    "C_15_30": round(comp, 4) if np.isfinite(comp) else np.nan,
                    "star_C_med": round(star_c_med, 4) if np.isfinite(star_c_med) else np.nan,
                    "star_C_std": round(star_c_std, 4) if np.isfinite(star_c_std) else np.nan,
                    "C_offset_sigma": round(c_sig, 2) if np.isfinite(c_sig) else np.nan,
                })

df_phot = pd.DataFrame(phot_rows)
df_phot.to_csv(RES_DIR / "wave2_lrd_pixel_photometry.csv", index=False)
print("\n=== DIRECT CALIBRATED ASDF PIXEL VERIFICATION (GWCS 0.054975\"/px) ===", flush=True)
print(df_phot.to_string(index=False), flush=True)

# Render visual inspection contact sheet for all 7 pixel-verified LRDs
n_r = len(ver_lrds)
fig, axes = plt.subplots(n_r, 5, figsize=(13.5, 2.5 * n_r), dpi=150)
if n_r == 1:
    axes = axes[None, :]
for i, (_, lr) in enumerate(ver_lrds.iterrows()):
    lid = lr["lrd_id"]
    ax0 = axes[i, 0]
    ls_p = OPT_DIR / f"{lid}_ls_dr10.jpg"
    if ls_p.exists():
        img = np.array(Image.open(ls_p))
        ax0.imshow(img)
        ax0.plot(img.shape[1] / 2, img.shape[0] / 2, "+", color="lime", ms=9, mew=1.1)
    ax0.set_ylabel(f"{lid}\nc={lr['c_146_213']:+.2f}", fontsize=9, fontweight="bold")
    if i == 0:
        ax0.set_title("Legacy DR10 (g,r,i,z)", fontsize=9.5, fontweight="bold")
    ax0.set_xticks([]); ax0.set_yticks([])

    for j, band in enumerate(["F087", "F146", "F213"], start=1):
        ax = axes[i, j]
        cut = cuts_by_lrd[lid].get(band)
        if cut is not None:
            bg = np.nanmedian(cut)
            sig = 1.4826 * np.nanmedian(np.abs(cut - bg))
            ax.imshow(np.arcsinh((cut - bg) / (3.0 * sig + 1e-6)), origin="lower", cmap="inferno", vmin=-0.5, vmax=3.5)
            ax.plot(half, half, "+", color="cyan", ms=8, mew=0.9, alpha=0.8)
        if i == 0:
            ax.set_title(f"Roman {band}", fontsize=9.5, fontweight="bold")
        ax.set_xticks([]); ax.set_yticks([])

    ax4 = axes[i, 4]
    if all(b in cuts_by_lrd[lid] for b in ("F087", "F146", "F213")):
        def nc(arr):
            bg = np.nanmedian(arr)
            sig = 1.4826 * np.nanmedian(np.abs(arr - bg))
            v = np.arcsinh(np.clip((arr - bg) / (3.0 * sig + 1e-6), 0, 50))
            return np.clip(v / np.arcsinh(15.0), 0, 1)
        rgb = np.dstack([nc(cuts_by_lrd[lid]["F213"]), nc(cuts_by_lrd[lid]["F146"]), nc(cuts_by_lrd[lid]["F087"])])
        ax4.imshow(rgb, origin="lower")
        ax4.plot(half, half, "+", color="white", ms=8, mew=0.8, alpha=0.7)
    if i == 0:
        ax4.set_title("Roman RGB (F087/146/213)", fontsize=9.5, fontweight="bold")
    ax4.set_xticks([]); ax4.set_yticks([])

plt.tight_layout()
out_sheet = FIG_DIR / "wave2_lrd_pixel_qc.png"
plt.savefig(out_sheet, dpi=150)
print(f"\nSaved visual QC sheet: {out_sheet}", flush=True)
