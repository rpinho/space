#!/usr/bin/env python3
"""
High-zoom 6-panel diagnostic inspection of Batch 1 finalists + cross-match
against known_lenses_xmmlss.csv.
"""
import glob, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, make_lupton_rgb, bg_stats

ROOT = Path(".")
RAW = ROOT / "raw_sources"
FIG = ROOT / "figures"

finalists = [
    ("R1-24", "035m03x48y37", 34.747692, -3.864994),
    ("R1-07", "035m03x48y37", 34.734359, -3.927481),
    ("R1-13", "035m03x47y31", 34.814055, -4.345372),
    ("R1-06", "035m03x49y39", 34.678456, -3.775256),
    ("B1-21", "035m03x49y41", 34.681644, -3.582096),
    ("R1-17", "035m03x48y37", 34.741162, -3.892060),
    ("R1-10", "035m03x49y41", 34.703070, -3.587869),
]

df_k = pd.read_csv(RAW / "known_lenses_xmmlss.csv")
print("=== Known-Lens Cross-Match (within 15\") ===")
for lbl, sc, ra, dec in finalists:
    sep = np.hypot((df_k["ra"].values - ra) * np.cos(np.radians(dec)), df_k["dec"].values - dec) * 3600.0
    mn = float(np.min(sep))
    who = df_k.loc[int(np.argmin(sep)), "name"]
    print(f"  {lbl} ({ra:.5f}, {dec:.5f}): nearest known lens = {mn:.1f}\" ({who})")

# Map ASDFs
asdfs = (
    glob.glob("../roman_program1400_discovery_2026/raw_sources/**/*coadd.asdf", recursive=True)
    + glob.glob("../roman_program1400_wave2_2026/raw_sources/**/*coadd.asdf", recursive=True)
)
by_sc = {}
pat = re.compile(r"_([0-9]{3}[pm][0-9]{2}x[0-9]{2}y[0-9]{2})_(f\d{3})_coadd\.asdf$")
for p in asdfs:
    m = pat.search(os.path.basename(p))
    if not m: continue
    sc, band = m.group(1), m.group(2).upper()
    by_sc.setdefault(sc, {})
    if band not in by_sc[sc] or os.path.getsize(p) > os.path.getsize(by_sc[sc][band]):
        by_sc[sc][band] = p

half = 80
c0, c1 = half - 45, half + 46  # 91x91 px = 5.0" x 5.0" tight zoom!

fig, axes = plt.subplots(len(finalists), 6, figsize=(15.5, len(finalists) * 2.6), dpi=150)
fig.patch.set_facecolor("#111318")

for row_i, (lbl, sc, ra, dec) in enumerate(finalists):
    with asdf.open(by_sc[sc]["F087"], memmap=True) as af_b, \
         asdf.open(by_sc[sc]["F146"], memmap=True) as af_g, \
         asdf.open(by_sc[sc]["F213"], memmap=True) as af_r:
        ixb, iyb = [int(round(float(v))) for v in af_b["roman"]["meta"]["wcs"].world_to_pixel_values(ra, dec)]
        ixg, iyg = [int(round(float(v))) for v in af_g["roman"]["meta"]["wcs"].world_to_pixel_values(ra, dec)]
        ixr, iyr = [int(round(float(v))) for v in af_r["roman"]["meta"]["wcs"].world_to_pixel_values(ra, dec)]
        cb = np.array(af_b["roman"]["data"][iyb - half:iyb + half + 1, ixb - half:ixb + half + 1], dtype=np.float32)
        cg = np.array(af_g["roman"]["data"][iyg - half:iyg + half + 1, ixg - half:ixg + half + 1], dtype=np.float32)
        cr = np.array(af_r["roman"]["data"][iyr - half:iyr + half + 1, ixr - half:ixr + half + 1], dtype=np.float32)

    m = score_lens_candidate(cb, cg, cr, half)
    rgb_nat = make_lupton_rgb(cb, cg, cr, half, stretch=0.40, Q=8.0)
    rgb_res = make_lupton_rgb(m["b_res"], m["g_res"], m["r_res"], half, stretch=0.20, Q=6.0)
    mb, sb = bg_stats(cb, half)
    mg, sg = bg_stats(cg, half)
    mr, sr = bg_stats(cr, half)

    ax = axes[row_i]
    ax[0].imshow(rgb_nat[c0:c1, c0:c1], origin="lower")
    ax[1].imshow(rgb_res[c0:c1, c0:c1], origin="lower")
    ax[2].imshow(np.arcsinh((cb[c0:c1, c0:c1] - mb) / (2.5 * sb)), origin="lower", cmap="gray_r", vmin=-0.3, vmax=3.5)
    ax[3].imshow(np.arcsinh((cg[c0:c1, c0:c1] - mg) / (2.5 * sg)), origin="lower", cmap="gray_r", vmin=-0.3, vmax=3.5)
    ax[4].imshow(np.arcsinh((cr[c0:c1, c0:c1] - mr) / (2.5 * sr)), origin="lower", cmap="gray_r", vmin=-0.3, vmax=3.5)
    ax[5].imshow(m["col_res"][c0:c1, c0:c1] / m["sig_col"], origin="lower", cmap="RdBu", vmin=-6.0, vmax=12.0)

    titles = [
        f"{lbl} RGB (5\"x5\")\n{ra:.5f}, {dec:.5f}",
        f"Subtracted RGB\nrE={m['theta_e_arcsec']:.2f}\" S={m['arc_score']:.1f}",
        "F087 (0.87 um)",
        "F146 (1.46 um)",
        "F213 (2.13 um)",
        f"F087 - a*F213\nC={m['col_contrast']:.1f}x",
    ]
    for k in range(6):
        if row_i == 0 or k in (0, 1, 5):
            ax[k].set_title(titles[k], color="white", fontsize=8, pad=3)
        ax[k].set_xticks([])
        ax[k].set_yticks([])

plt.tight_layout(h_pad=0.6, w_pad=0.25)
plt.savefig(FIG / "batch1_finalists_zoom.png", dpi=150, facecolor=fig.get_facecolor())
plt.close(fig)
print("Saved figures/batch1_finalists_zoom.png", flush=True)
