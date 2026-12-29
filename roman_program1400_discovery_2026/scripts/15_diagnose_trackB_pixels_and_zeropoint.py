#!/usr/bin/env python3
"""
1. Check visit-level photometric zeropoint offset across ALL stationary stars between
   v01072001002015_f106 vs v01072001002003_f106 (and v01072001001018_f129 vs v01072001001030_f129)!
2. Render real calibrated pixel cutouts of B1_FlareCand (2062.5, 4658.1) and B3_VarCand (1132.8, 3313.5)
   from the downloaded *_coadd.asdf files + inspect their weight maps and individual_image_meta!
"""
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
IMG_DIR = ROOT / "raw_sources/images_trackB"
FIG_DIR = ROOT / "figures"

# 1. Compare ALL stars between F106 epochs (2015 vs 2003) and F129 epochs (1018 vs 1030) in 035m03x47y33
def compare_pair(fs_a, fs_b, label):
    pa = list(CAT_DIR.rglob(f"{fs_a}_cat.parquet"))[0]
    pb = list(CAT_DIR.rglob(f"{fs_b}_cat.parquet"))[0]
    ca = pd.read_parquet(pa)
    cb = pd.read_parquet(pb)
    ca = ca[(ca["det_significance"] >= 10) & (ca["warning_flags"] == 0) & np.isfinite(ca["psf_flux"]) & (ca["psf_flux"] > 0)]
    cb = cb[(cb["det_significance"] >= 10) & (cb["warning_flags"] == 0) & np.isfinite(cb["psf_flux"]) & (cb["psf_flux"] > 0)]
    ta = cKDTree(np.column_stack([ca["x_centroid"], ca["y_centroid"]]))
    dist, idx = ta.query(np.column_stack([cb["x_centroid"], cb["y_centroid"]]))
    m = dist < 1.0
    fa = ca["psf_flux"].values[idx[m]]
    fb = cb["psf_flux"].values[m]
    dmag = 2.5 * np.log10(fa / fb)
    x_m = cb["x_centroid"].values[m]
    y_m = cb["y_centroid"].values[m]
    print(f"\n=== {label}: {fs_a} vs {fs_b} ({m.sum()} matched stars) ===")
    print(f"  dmag quantiles: {np.quantile(dmag, [0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99]).round(3)}")
    outliers = np.abs(dmag) > 0.5
    print(f"  Outliers (|dmag| > 0.5): {outliers.sum()} ({100*outliers.mean():.2f}%)")
    if outliers.sum() > 0:
        print(f"  Outlier (x, y) range: x=[{x_m[outliers].min():.0f}, {x_m[outliers].max():.0f}], y=[{y_m[outliers].min():.0f}, {y_m[outliers].max():.0f}]")
        # Print top 10 outliers
        order = np.argsort(-np.abs(dmag))[:10]
        for k in order:
            print(f"    x={x_m[k]:7.1f} y={y_m[k]:7.1f} dmag={dmag[k]:+.3f} mag_a={ca['kron_abmag'].values[idx[m]][k]:.2f} mag_b={cb['kron_abmag'].values[m][k]:.2f}")

compare_pair("r01400_p_v01072001002015_035m03x47y33_f106", "r01400_p_v01072001002003_035m03x47y33_f106", "F106 FlareEpoch vs Quiescent")
compare_pair("r01400_p_v01072001001018_035m03x47y33_f129", "r01400_p_v01072001001030_035m03x47y33_f129", "F129 FlareEpoch vs Quiescent")

# 2. Inspect actual pixel cutouts + weight maps for B1_FlareCand and B3_VarCand
coadds = [
    ("F129_Dec24_2228 (Flare?)", IMG_DIR / "r01400_p_v01072001001018_035m03x47y33_f129_coadd.asdf"),
    ("F106_Dec25_0310 (Quiescent)", IMG_DIR / "r01400_p_v01072001002003_035m03x47y33_f106_coadd.asdf"),
    ("F106_Dec25_0650 (Flare?)", IMG_DIR / "r01400_p_v01072001002015_035m03x47y33_f106_coadd.asdf"),
]

fig, axes = plt.subplots(2, 3, figsize=(11, 7.5), dpi=150)
targets = [
    ("B1_FlareCand (x=2062.5, y=4658.1)", 2062, 4658),
    ("B3_VarCand (x=1132.8, y=3313.5)", 1133, 3313),
]

for col_i, (title, path) in enumerate(coadds):
    with asdf.open(path, memmap=True) as af:
        data = af["roman"]["data"]
        wht = af["roman"]["weight"]
        cinfo = af["roman"]["meta"]["coadd_info"]
        print(f"\nASDF {title}: exptime={cinfo.get('exposure_time'):.1f}s, max_exptime={cinfo.get('max_exposure_time'):.1f}s")
        for row_i, (tname, cx, cy) in enumerate(targets):
            half = 30
            cut = np.array(data[cy-half:cy+half+1, cx-half:cx+half+1], dtype=float)
            wcut = np.array(wht[cy-half:cy+half+1, cx-half:cx+half+1], dtype=float)
            peak = np.nanmax(cut[half-5:half+6, half-5:half+6])
            bg = np.nanmedian(cut)
            w_med = np.nanmedian(wcut)
            n_zero_w = int(np.sum(wcut == 0))
            print(f"  {tname}: peak={peak:.3f}, bg={bg:.3f}, weight_med={w_med:.2f}, zero_weight_px={n_zero_w}")
            ax = axes[row_i, col_i]
            vmin, vmax = np.nanpercentile(cut, [5, 99.5])
            ax.imshow(cut, origin="lower", cmap="magma", vmin=vmin, vmax=vmax)
            ax.plot(half, half, "+", color="cyan", ms=12, mew=1.2)
            ax.set_title(f"{title}\npeak={peak:.2f}, w={w_med:.1f}", fontsize=9)
            if col_i == 0:
                ax.set_ylabel(tname, fontsize=9)
            ax.set_xticks([]); ax.set_yticks([])

plt.tight_layout()
out_png = FIG_DIR / "trackB_cutout_audit.png"
plt.savefig(out_png, dpi=150)
print(f"\nSaved {out_png}")
