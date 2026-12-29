#!/usr/bin/env python3
"""
1. Extract calibrated 4-band (F087, F129, F146, F213) + RGB postage stamps of LRD-1 & LRD-2 from real Roman ASDF coadds.
2. Independently measure aperture photometry (r=0.2", 0.4") and compactness ratio (F0.2/F0.4) vs nearby Gaia stars!
3. Save diagnostic cutout figure for visual inspection via read_file.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(".")
IMG_DIR = ROOT / "raw_sources/images_lrd"
CAT_DIR = ROOT / "raw_sources/catalogs"
FIG_DIR = ROOT / "figures"

coadds = [
    ("F087 (0.87 μm)", "F087", IMG_DIR / "r01400_p_v01061001001030_035m03x47y31_f087_coadd.asdf"),
    ("F129 (1.29 μm)", "F129", IMG_DIR / "r01400_p_v01072001001030_035m03x47y31_f129_coadd.asdf"),
    ("F146 (1.46 μm)", "F146", IMG_DIR / "r01400_p_v01062001002003_035m03x47y31_f146_coadd.asdf"),
    ("F213 (2.13 μm)", "F213", IMG_DIR / "r01400_p_v01075001001030_035m03x47y31_f213_coadd.asdf"),
]

targets = [
    ("LRD-1 (34.83270, -4.31303)", "LRD-1", 2711.2, 3778.5, IMG_DIR / "LRD-1_ls_dr10.jpg"),
    ("LRD-2 (34.84449, -4.36345)", "LRD-2", 1942.3,  476.1, IMG_DIR / "LRD-2_ls_dr10.jpg"),
]

# Measure independent circular aperture flux (in MJy/sr -> nJy) & compactness on each band
# Roman skycell pixel scale = 0.11 arcsec/px
PIX_SCALE = 0.11  # arcsec/px
# 1 MJy/sr * (0.11/206264.806)^2 * 1e15 nJy/MJy = 284.426 nJy per (MJy/sr * pixel)
SR_PER_PX = (PIX_SCALE / 206264.806247)**2
MJYSR_TO_NJY = 1e15 * SR_PER_PX

def ap_phot(cut, half, r_px, r_in=14, r_out=20):
    yy, xx = np.ogrid[:cut.shape[0], :cut.shape[1]]
    rr = np.hypot(xx - half, yy - half)
    bg_ann = cut[(rr >= r_in) & (rr <= r_out)]
    bg = float(np.nanmedian(bg_ann))
    bg_std = float(1.4826 * np.nanmedian(np.abs(bg_ann - bg)))
    ap_mask = rr <= r_px
    flux_mjysr = float(np.nansum(cut[ap_mask] - bg))
    flux_njy = flux_mjysr * MJYSR_TO_NJY
    snr = flux_mjysr / (bg_std * np.sqrt(ap_mask.sum())) if bg_std > 0 else 0.0
    abmag = 31.4 - 2.5 * np.log10(flux_njy) if flux_njy > 0 else np.nan
    return flux_njy, abmag, snr, bg, bg_std

# Also grab 15 clean bright unsaturated stars from 035m03x47y31 F213 catalog to measure empirical PSF compactness!
f213_cat = pd.read_parquet(list(CAT_DIR.rglob("r01400_p_v01075001001030_035m03x47y31_f213_cat.parquet"))[0])
psf_stars = f213_cat[
    (~f213_cat["is_extended"].fillna(True))
    & (f213_cat["kron_abmag"] > 20.5) & (f213_cat["kron_abmag"] < 23.0)
    & (f213_cat["warning_flags"] == 0) & (f213_cat["psf_flags"] == 0)
    & (f213_cat["x_centroid"] > 100) & (f213_cat["x_centroid"] < 4900)
    & (f213_cat["y_centroid"] > 100) & (f213_cat["y_centroid"] < 4900)
].head(20)

half = 25  # 51x51 px = 5.6" x 5.6"
cuts = {tag: {} for _, tag, _, _, _ in targets}
phot_rows = []

for title, band, path in coadds:
    if not path.exists():
        print(f"MISSING {path}")
        continue
    with asdf.open(path, memmap=True) as af:
        data = af["roman"]["data"]
        # Measure empirical PSF compactness in F213 & F146
        star_ratios = []
        if band in ("F146", "F213"):
            for _, sr in psf_stars.iterrows():
                sx, sy = int(round(sr["x_centroid"])), int(round(sr["y_centroid"]))
                sc = np.array(data[sy-half:sy+half+1, sx-half:sx+half+1], dtype=float)
                f2, _, _, _, _ = ap_phot(sc, half, r_px=0.20/PIX_SCALE)
                f4, _, _, _, _ = ap_phot(sc, half, r_px=0.40/PIX_SCALE)
                if f4 > 0 and f2 > 0:
                    star_ratios.append(f2 / f4)
            print(f"[{band}] Empirical PSF star compactness C = F(0.2\")/F(0.4\") (n={len(star_ratios)}): "
                  f"median={np.median(star_ratios):.3f} ± {np.std(star_ratios):.3f}", flush=True)

        for tlabel, tag, cx, cy, _ in targets:
            ix, iy = int(round(cx)), int(round(cy))
            cut = np.array(data[iy-half:iy+half+1, ix-half:ix+half+1], dtype=float)
            cuts[tag][band] = cut
            f2, m2, s2, bg, bgs = ap_phot(cut, half, r_px=0.20/PIX_SCALE)
            f4, m4, s4, _, _ = ap_phot(cut, half, r_px=0.40/PIX_SCALE)
            comp = f2 / f4 if f4 > 0 else np.nan
            print(f"  {tag} {band}: r=0.2\" mag={m2:.2f} ({f2:.0f} nJy, SNR={s2:.1f}); "
                  f"r=0.4\" mag={m4:.2f} ({f4:.0f} nJy, SNR={s4:.1f}); C(0.2/0.4)={comp:.3f}", flush=True)
            phot_rows.append({
                "target": tag, "band": band, "f02_njy": f2, "mag02": m2, "snr02": s2,
                "f04_njy": f4, "mag04": m4, "snr04": s4, "compactness": comp
            })

pd.DataFrame(phot_rows).to_csv(ROOT / "results/lrd_independent_photometry.csv", index=False)

# Render 2 x 6 visual inspection sheet: LS-DR10 Optical | F087 | F129 | F146 | F213 | Roman RGB (F087/F146/F213)
fig, axes = plt.subplots(2, 6, figsize=(15.5, 5.5), dpi=160)
for row_i, (tlabel, tag, cx, cy, ls_path) in enumerate(targets):
    # Col 0: Legacy Survey DR10 optical
    ax0 = axes[row_i, 0]
    if ls_path.exists():
        img_ls = np.array(Image.open(ls_path))
        ax0.imshow(img_ls)
        h, w = img_ls.shape[:2]
        ax0.plot(w/2, h/2, "+", color="lime", ms=10, mew=1.2)
    ax0.set_title("Legacy DR10 (g,r,i,z)" if row_i == 0 else "", fontsize=9.5, fontweight="bold")
    ax0.set_ylabel(tlabel, fontsize=9.5, fontweight="bold")
    ax0.set_xticks([]); ax0.set_yticks([])

    # Cols 1-4: Roman F087, F129, F146, F213
    for col_i, (title, band, _) in enumerate(coadds, start=1):
        ax = axes[row_i, col_i]
        cut = cuts[tag].get(band)
        if cut is not None:
            bg = np.nanmedian(cut)
            sig = 1.4826 * np.nanmedian(np.abs(cut - bg))
            ax.imshow(np.arcsinh((cut - bg) / (3.0 * sig + 1e-6)), origin="lower", cmap="inferno", vmin=-0.5, vmax=3.5)
            ax.plot(half, half, "+", color="cyan", ms=9, mew=1.0, alpha=0.8)
        ax.set_title(f"Roman {title}" if row_i == 0 else "", fontsize=9.5, fontweight="bold")
        ax.set_xticks([]); ax.set_yticks([])

    # Col 5: Roman RGB (R=F213, G=F146, B=F087)
    ax5 = axes[row_i, 5]
    if all(b in cuts[tag] for b in ("F087", "F146", "F213")):
        def norm_ch(arr, scale=3.0):
            bg = np.nanmedian(arr)
            sig = 1.4826 * np.nanmedian(np.abs(arr - bg))
            v = np.arcsinh(np.clip((arr - bg) / (scale * sig + 1e-6), 0, 50))
            return np.clip(v / np.arcsinh(15.0), 0, 1)
        rgb = np.dstack([
            norm_ch(cuts[tag]["F213"], 3.0),
            norm_ch(cuts[tag]["F146"], 3.0),
            norm_ch(cuts[tag]["F087"], 3.0),
        ])
        ax5.imshow(rgb, origin="lower")
        ax5.plot(half, half, "+", color="white", ms=9, mew=0.9, alpha=0.7)
    ax5.set_title("Roman RGB (F087/F146/F213)" if row_i == 0 else "", fontsize=9.5, fontweight="bold")
    ax5.set_xticks([]); ax5.set_yticks([])

plt.tight_layout()
out_png = FIG_DIR / "lrd_cutouts_audit.png"
plt.savefig(out_png, dpi=160)
print(f"\nSaved {out_png}")
