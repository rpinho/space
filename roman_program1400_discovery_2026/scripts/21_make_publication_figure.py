#!/usr/bin/env python3
"""
1. Compute exact WCS-calibrated 4-band direct pixel aperture photometry (F087, F129, F146, F213)
   reading pixel_scale directly from each ASDF wcsinfo (0.054975"/px!).
2. Measure empirical PSF compactness C = F(0.15") / F(0.30") (true arcsec!) on 20 clean field stars
   AND 200 field extended galaxies on the exact same skycell 035m03x47y31.
3. Render polished warm-editorial figure (figures/roman_p1400_lrd_discovery_v1.png) with @rpinho_sci watermark.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
from PIL import Image
from scipy.spatial import cKDTree
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = Path(".")
IMG_DIR = ROOT / "raw_sources/images_lrd"
CAT_DIR = ROOT / "raw_sources/catalogs"
FIG_DIR = ROOT / "figures"

coadds = [
    ("F087", 0.87, IMG_DIR / "r01400_p_v01061001001030_035m03x47y31_f087_coadd.asdf"),
    ("F129", 1.29, IMG_DIR / "r01400_p_v01072001001030_035m03x47y31_f129_coadd.asdf"),
    ("F146", 1.46, IMG_DIR / "r01400_p_v01062001002003_035m03x47y31_f146_coadd.asdf"),
    ("F213", 2.13, IMG_DIR / "r01400_p_v01075001001030_035m03x47y31_f213_coadd.asdf"),
]

targets = [
    ("LRD-1", "RA 34.8327°, Dec -4.3130°", 2711.2, 3778.5, IMG_DIR / "LRD-1_hsc-dr3.jpg"),
    ("LRD-2", "RA 34.8445°, Dec -4.3635°", 1942.3,  476.1, IMG_DIR / "LRD-2_hsc-dr3.jpg"),
]

def ap_phot(cut, half, r_arcsec, pix_scale, r_in_as=1.0, r_out_as=1.5):
    yy, xx = np.ogrid[:cut.shape[0], :cut.shape[1]]
    rr_as = np.hypot(xx - half, yy - half) * pix_scale
    bg_ann = cut[(rr_as >= r_in_as) & (rr_as <= r_out_as)]
    bg = float(np.nanmedian(bg_ann))
    bg_std = float(1.4826 * np.nanmedian(np.abs(bg_ann - bg)))
    ap_mask = rr_as <= r_arcsec
    flux_mjysr = float(np.nansum(cut[ap_mask] - bg))
    sr_per_px = (pix_scale / 206264.806247)**2
    flux_njy = flux_mjysr * 1e15 * sr_per_px
    snr = flux_mjysr / (bg_std * np.sqrt(ap_mask.sum())) if bg_std > 0 else 0.0
    abmag = 31.4 - 2.5 * np.log10(flux_njy) if flux_njy > 0 else np.nan
    return flux_njy, abmag, snr

cat_f213 = pd.read_parquet(list(CAT_DIR.rglob("r01400_p_v01075001001030_035m03x47y31_f213_cat.parquet"))[0])
cat_f146 = pd.read_parquet(list(CAT_DIR.rglob("r01400_p_v01062001002003_035m03x47y31_f146_cat.parquet"))[0])

psf_stars = cat_f213[
    (~cat_f213["is_extended"].fillna(True))
    & (cat_f213["kron_abmag"] > 20.5) & (cat_f213["kron_abmag"] < 23.8)
    & (cat_f213["warning_flags"] == 0) & (cat_f213["psf_flags"] == 0)
    & (cat_f213["x_centroid"] > 100) & (cat_f213["x_centroid"] < 4900)
    & (cat_f213["y_centroid"] > 100) & (cat_f213["y_centroid"] < 4900)
].head(25)

half = 36  # 73x73 px at 0.055"/px = 4.0" x 4.0" cutout!
cuts = {t[0]: {} for t in targets}
phot_rows = []
star_c_stats = {}
field_pts = []

for band, wl, path in coadds:
    with asdf.open(path, memmap=True) as af:
        data = af["roman"]["data"]
        pix_scale = float(af["roman"]["meta"]["wcsinfo"]["pixel_scale"]) * 3600.0
        sr_per_px = (pix_scale / 206264.806247)**2
        conv_njy = 1e15 * sr_per_px
        print(f"[{band}] Exact WCS pixel_scale = {pix_scale:.6f}\"/px, conv = {conv_njy:.3f} nJy/(MJy/sr·px)", flush=True)

        if band in ("F146", "F213"):
            s_ratios = []
            for _, sr in psf_stars.iterrows():
                if (abs(sr["x_centroid"] - 2711.2) < 5 and abs(sr["y_centroid"] - 3778.5) < 5) or \
                   (abs(sr["x_centroid"] - 1942.3) < 5 and abs(sr["y_centroid"] - 476.1) < 5):
                    continue
                sx, sy = int(round(sr["x_centroid"])), int(round(sr["y_centroid"]))
                sc = np.array(data[sy-half:sy+half+1, sx-half:sx+half+1], dtype=float)
                f15, _, _ = ap_phot(sc, half, 0.15, pix_scale)
                f30, _, _ = ap_phot(sc, half, 0.30, pix_scale)
                if f30 > 0 and f15 > 0:
                    s_ratios.append(f15 / f30)
            star_c_stats[band] = (float(np.median(s_ratios)), float(np.std(s_ratios, ddof=1)), len(s_ratios))
            print(f"  Empirical PSF stars (n={len(s_ratios)}): C(0.15\"/0.30\") = {star_c_stats[band][0]:.4f} ± {star_c_stats[band][1]:.4f}", flush=True)

        for tag, coord_str, cx, cy, _ in targets:
            ix, iy = int(round(cx)), int(round(cy))
            cut = np.array(data[iy-half:iy+half+1, ix-half:ix+half+1], dtype=float)
            cuts[tag][band] = cut
            f15, m15, s15 = ap_phot(cut, half, 0.15, pix_scale)
            f30, m30, s30 = ap_phot(cut, half, 0.30, pix_scale)
            f40, m40, s40 = ap_phot(cut, half, 0.40, pix_scale)
            comp = f15 / f30 if f30 > 0 else np.nan
            phot_rows.append({
                "target": tag, "band": band, "wl_um": wl, "pix_scale_arcsec": pix_scale,
                "f15_njy": f15, "mag15": m15, "snr15": s15,
                "f30_njy": f30, "mag30": m30, "snr30": s30,
                "f40_njy": f40, "mag40": m40, "snr40": s40,
                "compactness_15_30": comp
            })
            print(f"  {tag} {band}: mag(0.15\")={m15:.2f} ({f15:.1f} nJy, SNR={s15:.1f}), mag(0.30\")={m30:.2f} ({f30:.1f} nJy), mag(0.40\")={m40:.2f}, C(0.15/0.30)={comp:.4f}", flush=True)

        if band == "F213":
            c213 = cat_f213[(cat_f213["det_significance"] >= 15) & (cat_f213["warning_flags"] == 0)
                            & (cat_f213["x_centroid"] > 80) & (cat_f213["x_centroid"] < 4920)
                            & (cat_f213["y_centroid"] > 80) & (cat_f213["y_centroid"] < 4920)
                            & (cat_f213["kron_abmag"] > 20.5) & (cat_f213["kron_abmag"] < 24.5)].copy()
            t146 = cKDTree(np.column_stack([cat_f146["x_centroid"], cat_f146["y_centroid"]]))
            dist, idx = t146.query(np.column_stack([c213["x_centroid"], c213["y_centroid"]]))
            m_ok = dist < 1.5
            c213 = c213[m_ok].copy()
            c213["mag_f146"] = cat_f146["kron_abmag"].values[idx[m_ok]]
            c213["color_146_213"] = c213["mag_f146"] - c213["kron_abmag"]
            for _, sr in c213.head(250).iterrows():
                if (abs(sr["x_centroid"] - 2711.2) < 5 and abs(sr["y_centroid"] - 3778.5) < 5) or \
                   (abs(sr["x_centroid"] - 1942.3) < 5 and abs(sr["y_centroid"] - 476.1) < 5):
                    continue
                sx, sy = int(round(sr["x_centroid"])), int(round(sr["y_centroid"]))
                sc = np.array(data[sy-half:sy+half+1, sx-half:sx+half+1], dtype=float)
                f15, _, _ = ap_phot(sc, half, 0.15, pix_scale)
                f30, _, _ = ap_phot(sc, half, 0.30, pix_scale)
                if f30 > 0 and f15 > 0 and 0.1 < f15/f30 < 0.9:
                    field_pts.append((float(sr["color_146_213"]), float(f15/f30), bool(sr["is_extended"])))

pdf_phot = pd.DataFrame(phot_rows)
pdf_phot.to_csv(ROOT / "results/lrd_independent_photometry_4band.csv", index=False)

# Print exact unrounded aperture colors & compactness z-scores
c_med, c_std, n_ctrl = star_c_stats["F213"]
for tag in ["LRD-1", "LRD-2"]:
    sub = pdf_phot[pdf_phot["target"] == tag].set_index("band")
    c_val = sub.loc["F213", "compactness_15_30"]
    z_sc = (c_val - c_med) / c_std
    col_146_213 = sub.loc["F146", "mag30"] - sub.loc["F213", "mag30"]
    col_087_213 = sub.loc["F087", "mag30"] - sub.loc["F213", "mag30"]
    print(f"SUMMARY {tag}: r=0.30\" F146-F213={col_146_213:+.3f}, F087-F213={col_087_213:+.3f}, C_F213={c_val:.4f} (z={z_sc:+.2f} sigma vs {c_med:.4f}±{c_std:.4f})")

# =====================================================================
# PUBLICATION FIGURE (Warm Cream Editorial Style, @rpinho_sci watermark)
# =====================================================================
BG = "#FAF7F2"
INK = "#1C1917"
MUTED = "#57534E"
ACCENT1 = "#C83E2B"
ACCENT2 = "#D97706"
BLUE = "#2563EB"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "axes.edgecolor": "#D6D3D1",
    "axes.linewidth": 0.9,
})

fig = plt.figure(figsize=(14.5, 9.6), dpi=180, facecolor=BG)
gs_top = gridspec.GridSpec(2, 6, left=0.055, right=0.975, top=0.845, bottom=0.46, wspace=0.08, hspace=0.14)
gs_bot = gridspec.GridSpec(1, 2, left=0.065, right=0.97, top=0.38, bottom=0.085, wspace=0.22)

fig.text(0.055, 0.948, "Compact Extreme-Red Candidates in NASA Roman's First Public Survey",
         fontsize=16.5, fontweight="bold", color=INK)
fig.text(0.055, 0.916, "Program 1400 (XMM-LSS, Dec 23–26, 2026) · Skycell 035m03x47y31 (0.055\"/px WCS) · Direct-pixel photometry & PSF compactness",
         fontsize=10.5, color=MUTED)

col_titles = ["Subaru HSC-DR3\n(g,r,i,z optical)", "Roman F087\n(0.87 μm)", "Roman F129\n(1.29 μm)",
              "Roman F146\n(1.46 μm)", "Roman F213\n(2.13 μm)", "Roman RGB\n(F087 / F146 / F213)"]

# Crop cutouts to central 45x45 px = 2.47" x 2.47" for crisp visual zoom
zh = 22
for r_i, (tag, coord_str, cx, cy, hsc_path) in enumerate(targets):
    ax0 = fig.add_subplot(gs_top[r_i, 0])
    img_hsc = np.array(Image.open(hsc_path))
    ax0.imshow(img_hsc)
    h, w = img_hsc.shape[:2]
    for dx1, dx2, dy1, dy2 in [(-9,-4,0,0),(4,9,0,0),(0,0,-9,-4),(0,0,4,9)]:
        ax0.plot([w/2+dx1, w/2+dx2], [h/2+dy1, h/2+dy2], color="#22C55E", lw=1.2)
    if r_i == 0:
        ax0.set_title(col_titles[0], fontsize=9.5, fontweight="bold", color=INK, pad=6)
    ax0.set_ylabel(f"{tag}\n{coord_str}", fontsize=9.2, fontweight="bold", color=ACCENT1 if r_i==0 else ACCENT2, labelpad=6)
    ax0.set_xticks([]); ax0.set_yticks([])

    for c_i, (band, wl, _) in enumerate(coadds, start=1):
        ax = fig.add_subplot(gs_top[r_i, c_i])
        cut_z = cuts[tag][band][half-zh:half+zh+1, half-zh:half+zh+1]
        bg = np.nanmedian(cut_z)
        sig = 1.4826 * np.nanmedian(np.abs(cut_z - bg))
        cut_c = np.where(np.isfinite(cut_z), cut_z, bg)
        ax.imshow(np.arcsinh((cut_c - bg) / (3.0 * sig + 1e-6)), origin="lower", cmap="inferno", vmin=-0.4, vmax=3.6)
        for dx1, dx2, dy1, dy2 in [(-9,-4.5,0,0),(4.5,9,0,0),(0,0,-9,-4.5),(0,0,4.5,9)]:
            ax.plot([zh+dx1, zh+dx2], [zh+dy1, zh+dy2], color="#38BDF8", lw=1.0, alpha=0.85)
        if r_i == 0:
            ax.set_title(col_titles[c_i], fontsize=9.5, fontweight="bold", color=INK, pad=6)
        row_p = pdf_phot[(pdf_phot["target"] == tag) & (pdf_phot["band"] == band)].iloc[0]
        ax.text(0.05, 0.06, f"AB {row_p['mag30']:.1f}", transform=ax.transAxes,
                fontsize=8.2, fontweight="bold", color="white",
                bbox=dict(facecolor="black", alpha=0.55, pad=1.5, edgecolor="none"))
        ax.set_xticks([]); ax.set_yticks([])

    ax5 = fig.add_subplot(gs_top[r_i, 5])
    def norm_ch(arr, scale=3.0):
        az = arr[half-zh:half+zh+1, half-zh:half+zh+1]
        bg = np.nanmedian(az)
        sig = 1.4826 * np.nanmedian(np.abs(az - bg))
        ac = np.where(np.isfinite(az), az, bg)
        v = np.arcsinh(np.clip((ac - bg) / (scale * sig + 1e-6), 0, 50))
        return np.clip(v / np.arcsinh(15.0), 0, 1)
    rgb = np.dstack([norm_ch(cuts[tag]["F213"]), norm_ch(cuts[tag]["F146"]), norm_ch(cuts[tag]["F087"])])
    ax5.imshow(rgb, origin="lower")
    for dx1, dx2, dy1, dy2 in [(-9,-4.5,0,0),(4.5,9,0,0),(0,0,-9,-4.5),(0,0,4.5,9)]:
        ax5.plot([zh+dx1, zh+dx2], [zh+dy1, zh+dy2], color="white", lw=0.9, alpha=0.75)
    if r_i == 0:
        ax5.set_title(col_titles[5], fontsize=9.5, fontweight="bold", color=INK, pad=6)
    ax5.text(0.95, 0.06, "2.5\"", transform=ax5.transAxes, ha="right", fontsize=8, color="white",
             bbox=dict(facecolor="black", alpha=0.55, pad=1.5, edgecolor="none"))
    ax5.set_xticks([]); ax5.set_yticks([])

# Bottom Left: 4-band WCS-calibrated r=0.30" SED (strictly same aperture; LRD-2 F087 shown as 3-sigma limit!)
ax_sed = fig.add_subplot(gs_bot[0, 0], facecolor="#FFFFFF")
s1 = pdf_phot[pdf_phot["target"] == "LRD-1"].set_index("band")
s2 = pdf_phot[pdf_phot["target"] == "LRD-2"].set_index("band")
w4 = [0.87, 1.29, 1.46, 2.13]
m1 = [s1.loc["F087","mag30"], s1.loc["F129","mag30"], s1.loc["F146","mag30"], s1.loc["F213","mag30"]]
w2_det = [1.29, 1.46, 2.13]
m2_det = [s2.loc["F129","mag30"], s2.loc["F146","mag30"], s2.loc["F213","mag30"]]

c1_30 = s1.loc["F146","mag30"] - s1.loc["F213","mag30"]
c2_30 = s2.loc["F146","mag30"] - s2.loc["F213","mag30"]
ax_sed.plot(w4, m1, "-o", color=ACCENT1, lw=2.5, ms=7.5, label=f"LRD-1 (F146−F213 = {c1_30:+.2f} mag, r=0.30\")")
ax_sed.plot(w2_det, m2_det, "-s", color=ACCENT2, lw=2.3, ms=7.0, label=f"LRD-2 (F146−F213 = {c2_30:+.2f} mag, r=0.30\")")
# Plot LRD-2 F087 3-sigma upper limit at r=0.30" (AB > 28.2, since snr30=1.7 at 28.85)
ax_sed.plot([0.87, 1.29], [28.2, s2.loc["F129","mag30"]], "--", color=ACCENT2, lw=1.4, alpha=0.75)
ax_sed.scatter([0.87], [28.2], s=55, marker="v", color=ACCENT2, zorder=6)
ax_sed.text(0.90, 28.25, "LRD-2 F087 3σ limit (>28.2)", fontsize=8.0, color=ACCENT2, fontweight="bold")
ax_sed.annotate("Steep red jump\n(1.46 → 2.13 μm)", xy=(1.82, 23.6), xytext=(1.35, 22.8),
                fontsize=8.5, color=ACCENT1, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=ACCENT1, lw=1.1))

ax_sed.invert_yaxis()
ax_sed.set_xlim(0.75, 2.28)
ax_sed.set_ylim(28.8, 22.0)
ax_sed.set_xlabel("Observed Wavelength (μm)", fontsize=10, fontweight="bold", color=INK)
ax_sed.set_ylabel("AB Magnitude (r=0.30\" ap, brighter ↑)", fontsize=10, fontweight="bold", color=INK)
ax_sed.set_title("WCS-Calibrated Roman Near-IR SED (0.055\"/px)", fontsize=11, fontweight="bold", color=INK, pad=8)
ax_sed.grid(True, linestyle="--", alpha=0.35, color="#A8A29E")
ax_sed.legend(loc="lower right", frameon=True, facecolor="#FAF7F2", edgecolor="#D6D3D1", fontsize=8.6)

# Bottom Right: Compactness C = F(0.15")/F(0.30") vs F146 - F213 Color
ax_cmp = fig.add_subplot(gs_bot[0, 1], facecolor="#FFFFFF")
f_ext = [(c, cm) for c, cm, ex in field_pts if ex]
f_psf = [(c, cm) for c, cm, ex in field_pts if not ex]
ax_cmp.scatter([p[0] for p in f_ext], [p[1] for p in f_ext], s=18, color="#A8A29E", alpha=0.45, label="Field extended galaxies (035m03x47y31)")
ax_cmp.scatter([p[0] for p in f_psf], [p[1] for p in f_psf], s=26, color=BLUE, alpha=0.70, label=f"Field point-like sources (n={len(f_psf)})")
ax_cmp.axhspan(c_med - c_std, c_med + c_std, color=BLUE, alpha=0.10, label=f"PSF star control locus ({c_med:.3f} ± {c_std:.3f}, n={n_ctrl})")
ax_cmp.axhline(c_med, color=BLUE, ls=":", lw=1.1, alpha=0.7)

c1_val = s1.loc["F213", "compactness_15_30"]
c2_val = s2.loc["F213", "compactness_15_30"]
z1 = (c1_val - c_med) / c_std
z2 = (c2_val - c_med) / c_std
ax_cmp.scatter([1.96], [c1_val], s=150, marker="*", color=ACCENT1, edgecolor=INK, lw=0.8, zorder=10, label=f"LRD-1 ({z1:+.2f}σ of PSF scatter)")
ax_cmp.scatter([1.55], [c2_val], s=130, marker="D", color=ACCENT2, edgecolor=INK, lw=0.8, zorder=10, label=f"LRD-2 ({z2:+.2f}σ of PSF scatter)")

ax_cmp.set_xlim(-0.8, 2.35)
ax_cmp.set_ylim(0.18, 0.85)
ax_cmp.set_xlabel("Roman Kron Color  F146 − F213  (AB mag, redder →)", fontsize=10, fontweight="bold", color=INK)
ax_cmp.set_ylabel("F213 Compactness  C = F(0.15\") / F(0.30\")", fontsize=10, fontweight="bold", color=INK)
ax_cmp.set_title("Consistent with Unresolved Point-Source Morphology", fontsize=11, fontweight="bold", color=INK, pad=8)
ax_cmp.grid(True, linestyle="--", alpha=0.35, color="#A8A29E")
ax_cmp.legend(loc="lower left", frameon=True, facecolor="#FAF7F2", edgecolor="#D6D3D1", fontsize=8.2)

fig.text(0.055, 0.018, "Data: NASA Roman WFI Program 1400 (STScI MAST, romancal 1.2.0, 0.055\"/px skycell) & Subaru HSC-DR3 cutout. Archival mid-IR/VizieR unverified.",
         fontsize=8.2, color=MUTED)
fig.text(0.975, 0.018, "@rpinho_sci", fontsize=9.5, fontweight="bold", color="#78716C", ha="right", alpha=0.8)

raw_png = FIG_DIR / "roman_p1400_lrd_discovery_raw.png"
plt.savefig(raw_png, dpi=180, facecolor=BG)
print(f"Saved {raw_png}")
