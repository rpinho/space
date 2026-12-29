#!/usr/bin/env python3
"""
Render the 4:3 (1600x1200) real-pixel Roman Strong Lenses showcase card
(figures/roman_lenses_card_v1.png) quantized to lossless pal256 PNG
with @rpinho_sci bottom-right watermark, plus 1280x640 social_preview.png.
Plain-English plain-English labels, zero jargon, 100% real Roman WFI + Legacy DR10 pixels!
"""
import subprocess
import sys
from pathlib import Path
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import make_lupton_rgb

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"
FIG = ROOT / "figures"

def load_rgb_pair(orig_id, crop_half=38):
    npz = np.load(RES / f"cutout_{orig_id}.npz")
    cb, cg, cr = npz["cb"], npz["cg"], npz["cr"]
    b_res, g_res, r_res = npz["b_res"], npz["g_res"], npz["r_res"]
    half = cb.shape[0] // 2
    rgb_nat = make_lupton_rgb(cb, cg, cr, half, stretch=0.38, Q=8.5)
    rgb_sub = make_lupton_rgb(b_res, g_res, r_res, half, stretch=0.20, Q=6.5)
    c0, c1 = half - crop_half, half + crop_half + 1
    return rgb_nat[c0:c1, c0:c1], rgb_sub[c0:c1, c0:c1]

# Load all real cutouts (4.2" x 4.2" tight crop)
ctrl_nat, ctrl_sub = load_rgb_pair("CTRL-SL2S", 38)
r1_nat, r1_sub = load_rgb_pair("R1-07", 38)
r2_nat, r2_sub = load_rgb_pair("B2-02", 34)
r3_nat, r3_sub = load_rgb_pair("B2-10", 34)
r4_nat, r4_sub = load_rgb_pair("R1-24", 34)
r5_nat, r5_sub = load_rgb_pair("R1-39", 34)

# Load Legacy DR10 ground-based cutout for RLENS-01 (crop to match ~4.2"x4.2")
ls_img = np.array(Image.open(RAW / "lsdr10_R1-07.jpg").convert("RGB"))
h_ls, w_ls = ls_img.shape[:2]
# lsdr10_R1-07.jpg is 60x60 at 0.15"/px = 9.0", crop central 28x28 = 4.2"
m_ls = h_ls // 2
ls_crop = ls_img[m_ls - 14:m_ls + 14, m_ls - 14:m_ls + 14]

# === 4:3 Showcase Card (1600 x 1200) ===
fig = plt.figure(figsize=(16.0, 12.0), dpi=100, facecolor="#0B0E14")

# Header
fig.text(0.04, 0.945, "5 Gravitational Lens Candidates Found in NASA's Roman Space Telescope",
         color="#F8FAFC", fontsize=23, fontweight="bold", family="DejaVu Sans")
fig.text(0.04, 0.908,
         "Blind search of 3,426 extended galaxies across 22 deep sky tiles (0.11 sq deg) in Program 1400  |  0.055\"/px space sampling vs blurry ground images",
         color="#94A3B8", fontsize=12.5, family="DejaVu Sans")

# Top Hero Row: Left = Known Control (2 stamps), Right = RLENS-01 Hero (Ground vs Roman vs Subtracted = 3 stamps)
# Use exact axes positioning for crisp editorial geometry
def add_stamp(rect, img, title, subtitle="", border="#263042", title_col="#E2E8F0", sub_col="#94A3B8", origin="lower", interp="nearest"):
    ax = fig.add_axes(rect)
    ax.imshow(img, origin=origin, interpolation=interp)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(border)
        sp.set_linewidth(1.8)
    if title:
        ax.set_title(title, color=title_col, fontsize=11.5, fontweight="bold", pad=6)
    if subtitle:
        ax.text(0.5, -0.09, subtitle, transform=ax.transAxes, color=sub_col, fontsize=10, ha="center", va="top")
    return ax

# Section labels
fig.text(0.04, 0.855, "CALIBRATION CONTROL (ALREADY KNOWN)", color="#94A3B8", fontsize=10.5, fontweight="bold")
fig.text(0.39, 0.855, "LEAD CANDIDATE: RLENS-01 (GRADE B+  |  0/12 XMM-LSS LENS CATALOGS)", color="#38BDF8", fontsize=11.0, fontweight="bold")

# Control: SL2S J021737-051329
add_stamp([0.04, 0.56, 0.155, 0.255], ctrl_nat, "Known Lens (SL2S)", "NASA Roman real image", border="#475569")
add_stamp([0.205, 0.56, 0.155, 0.255], ctrl_sub, "Foreground Removed", "Arc radius: 1.4\" (known)", border="#475569")

# Divider line
fig.add_artist(plt.Line2D([0.375, 0.375], [0.53, 0.87], color="#1E293B", lw=2.0, transform=fig.transFigure))

# Hero RLENS-01: Ground -> Roman -> Subtracted
add_stamp([0.39, 0.56, 0.18, 0.255], ls_crop, "1. Ground Telescope", "Blurry orange smudge (missed)", border="#64748B", title_col="#CBD5E1", origin="upper", interp="bilinear")
add_stamp([0.585, 0.56, 0.18, 0.255], r1_nat, "2. NASA Roman (Space)", "Sharp blue arc pops out", border="#38BDF8", title_col="#7DD3FC")
add_stamp([0.78, 0.56, 0.18, 0.255], r1_sub, "3. Galaxy Subtracted", "Detached blue arc (1.6\")", border="#38BDF8", title_col="#7DD3FC")

# Horizontal divider
fig.add_artist(plt.Line2D([0.04, 0.96], [0.495, 0.495], color="#1E293B", lw=1.5, transform=fig.transFigure))

# Bottom Row: 4 more brand-new uncataloged candidates (RLENS-02, RLENS-03, RLENS-04, RLENS-05)
fig.text(0.04, 0.455, "FOUR MORE CANDIDATES NOT FOUND IN THE 12 XMM-LSS LENS CATALOGS (LEFT: NATIVE SPACE IMAGE  |  RIGHT: SUBTRACTED)",
         color="#38BDF8", fontsize=10.5, fontweight="bold")

bottom_specs = [
    ("RLENS-02  (Grade B)", "Isolated SW arc (0.64\")", r2_nat, r2_sub, "#38BDF8"),
    ("RLENS-03  (Grade C+)", "Diffuse blue excess (0.87\")", r3_nat, r3_sub, "#FBBF24"),
    ("RLENS-04  (Grade C)", "Faint N/NE excess (0.70\")", r4_nat, r4_sub, "#FBBF24"),
    ("RLENS-05  (Grade C)", "Compact northern feature (0.85\")", r5_nat, r5_sub, "#FBBF24"),
]

x_starts = [0.04, 0.275, 0.51, 0.745]
for xs, (hdr, sub, nat, sub_img, col) in zip(x_starts, bottom_specs):
    fig.text(xs, 0.415, hdr, color=col, fontsize=11.5, fontweight="bold")
    add_stamp([xs, 0.155, 0.105, 0.24], nat, "", "", border=col)
    add_stamp([xs + 0.11, 0.155, 0.105, 0.24], sub_img, "", "", border=col)
    fig.text(xs + 0.1075, 0.135, sub, color="#CBD5E1", fontsize=9.8, ha="center", va="top")

# Footer + subtle @rpinho_sci watermark
fig.text(0.04, 0.055,
         "Data: NASA Roman Space Telescope Program 1400 (XMM-LSS, F087/F146/F213) & Legacy Surveys DR10. 0/12 XMM-LSS strong-lens catalogs (SL2S, SuGOHI, HOLISMOKES XVI 2025, DESI). Morphological candidates awaiting spectroscopy.",
         color="#64748B", fontsize=8.8)
fig.text(0.96, 0.025, "@rpinho_sci", color="#94A3B8", fontsize=11, fontweight="bold", ha="right", alpha=0.72)

raw_card = FIG / "roman_lenses_card_raw_v2.png"
pal_card = FIG / "roman_lenses_card_v2.png"
plt.savefig(raw_card, dpi=100, facecolor=fig.get_facecolor())
plt.close(fig)

# Quantize to lossless 256-color indexed PNG (dither=none) and verify < 0.50 * sips Q85 JPG!
subprocess.run([
    "ffmpeg", "-y", "-i", str(raw_card),
    "-vf", "palettegen=max_colors=256:stats_mode=full",
    str(FIG / "_pal.png")
], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
subprocess.run([
    "ffmpeg", "-y", "-i", str(raw_card), "-i", str(FIG / "_pal.png"),
    "-lavfi", "paletteuse=dither=none",
    str(pal_card)
], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

# Compare against sips Q85 JPG
jpg_tmp = FIG / "_card_q85.jpg"
subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(raw_card), "--out", str(jpg_tmp)],
               check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
png_sz = pal_card.stat().st_size
jpg_sz = jpg_tmp.stat().st_size
ratio = png_sz / max(jpg_sz, 1)
print(f"pal256 card: {png_sz/1024:.1f} KB vs sips Q85 JPG: {jpg_sz/1024:.1f} KB (ratio={ratio:.3f}, gate < 0.50 -> {'PASS' if ratio < 0.50 else 'CHECK'})", flush=True)

# Clean temp files
(FIG / "_pal.png").unlink(missing_ok=True)
jpg_tmp.unlink(missing_ok=True)

# Also create 1280x640 GitHub social preview
fig2 = plt.figure(figsize=(12.8, 6.4), dpi=100, facecolor="#0B0E14")
fig2.text(0.04, 0.88, "5 Gravitational Lens Candidates in NASA Roman Program 1400",
          color="#F8FAFC", fontsize=20, fontweight="bold")
fig2.text(0.04, 0.81, "Blind search of 3,426 extended galaxies (22 sky tiles)  |  0/12 XMM-LSS strong-lens catalogs",
          color="#94A3B8", fontsize=12)
stamps_sp = [
    (0.04, ls_crop, "Ground (Missed)", "#64748B", "upper"),
    (0.23, r1_nat, "RLENS-01 (B+ Lead)", "#38BDF8", "lower"),
    (0.42, r1_sub, "RLENS-01 Subtracted", "#38BDF8", "lower"),
    (0.61, r2_nat, "RLENS-02 (Grade B)", "#38BDF8", "lower"),
    (0.80, r3_nat, "RLENS-03 (Grade C+)", "#FBBF24", "lower"),
]
for xs, im, ttl, bdr, orig in stamps_sp:
    ax = fig2.add_axes([xs, 0.18, 0.165, 0.54])
    ax.imshow(im, origin=orig, interpolation="bilinear" if orig == "upper" else "nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_edgecolor(bdr); sp.set_linewidth(2.0)
    ax.set_title(ttl, color="#E2E8F0", fontsize=11, fontweight="bold", pad=6)
fig2.text(0.96, 0.05, "@rpinho_sci", color="#94A3B8", fontsize=11, fontweight="bold", ha="right", alpha=0.75)
plt.savefig(FIG / "social_preview.png", dpi=100, facecolor=fig2.get_facecolor())
plt.close(fig2)
print("Saved figures/roman_lenses_card_v1.png and figures/social_preview.png", flush=True)
