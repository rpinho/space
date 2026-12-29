#!/usr/bin/env python3
"""
High-zoom 6-panel diagnostic comparison of ALL 9 uncataloged finalists from
Batch 1 + Batch 2 (22 deep 3-band Program 1400 skycells, 3,426 red ellipticals)
alongside our Positive Control (SL2S J021737-051329) at the exact same 4.5"x4.5" scale.
Also cross-matches against known_lenses_xmmlss.csv and downloads Legacy DR10 cutouts.
"""
import glob, json, os, re, sys
from pathlib import Path
import numpy as np
import pandas as pd
import requests
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, make_lupton_rgb, bg_stats

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"
FIG = ROOT / "figures"

# Look up exact coordinates for B2-29 and R1-39 from scan CSVs
df_b1 = pd.read_csv(RES / "batch1_pure_red_ellipticals.csv")
df_b2 = pd.read_csv(RES / "scan_batch2_candidates.csv")

def exact_coord(df, ra_approx, dec_approx):
    d = np.hypot(df["ra"] - ra_approx, df["dec"] - dec_approx)
    row = df.loc[int(d.idxmin())]
    return row["skycell"], float(row["ra"]), float(row["dec"]), float(row["mag_f146"]), float(row["col_087_213"])

finalists = [
    ("CTRL-SL2S", "035m06x53y59", 34.404800, -5.224800, 18.8, 1.85),
    ("R1-07", *exact_coord(df_b1, 34.734359, -3.927481)),
    ("R1-24", *exact_coord(df_b1, 34.747692, -3.864994)),
    ("R1-39", *exact_coord(df_b1, 34.6826, -3.7198)),
    ("B2-02", *exact_coord(df_b2, 34.596967, -3.974421)),
    ("B2-05", *exact_coord(df_b2, 34.810244, -3.757383)),
    ("B2-10", *exact_coord(df_b2, 34.561744, -3.920039)),
    ("B2-14", *exact_coord(df_b2, 34.553352, -3.864970)),
    ("B2-19", *exact_coord(df_b2, 34.828323, -3.710515)),
    ("B2-29", *exact_coord(df_b2, 34.7241, -3.6561)),
]

df_k = pd.read_csv(RAW / "known_lenses_xmmlss.csv")
print("=== Known-Lens Cross-Match (92 XMM-LSS Cataloged Lenses) ===", flush=True)
for lbl, sc, ra, dec, m146, col in finalists:
    sep = np.hypot((df_k["ra"].values - ra) * np.cos(np.radians(dec)), df_k["dec"].values - dec) * 3600.0
    mn = float(np.min(sep))
    who = df_k.loc[int(np.argmin(sep)), "name"]
    print(f"  {lbl:9s} ({sc}) RA={ra:.6f} Dec={dec:.6f} F146={m146:.2f} F087-F213={col:.2f} | nearest known={mn:.1f}\" ({who[:30]})", flush=True)

# Map all ASDFs on disk
asdfs = (
    glob.glob("../roman_program1400_discovery_2026/raw_sources/**/*coadd.asdf", recursive=True)
    + glob.glob("../roman_program1400_wave2_2026/raw_sources/**/*coadd.asdf", recursive=True)
    + glob.glob(str(RAW / "images/*coadd.asdf"))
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
c0, c1 = half - 41, half + 42  # 83x83 px = 4.56" x 4.56" ultra-crisp zoom!

fig, axes = plt.subplots(len(finalists), 6, figsize=(15.5, len(finalists) * 2.5), dpi=150)
fig.patch.set_facecolor("#111318")

summary_rows = []
for row_i, (lbl, sc, ra, dec, m146, col) in enumerate(finalists):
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

    # Save raw cutouts to npz for fast figure/video rendering later
    np.savez_compressed(
        RES / f"cutout_{lbl}.npz",
        cb=cb, cg=cg, cr=cr,
        b_res=m["b_res"], g_res=m["g_res"], r_res=m["r_res"],
        col_res=m["col_res"], sig_col=m["sig_col"],
        ra=ra, dec=dec, skycell=sc,
    )

    # Download Legacy DR10 cutout (6"x6")
    ls_dst = RAW / f"lsdr10_{lbl}.jpg"
    if not ls_dst.exists():
        try:
            url = f"https://www.legacysurvey.org/viewer/jpeg-cutout?ra={ra:.6f}&dec={dec:.6f}&size=40&layer=ls-dr10&pixscale=0.15"
            r = requests.get(url, timeout=20)
            if r.status_code == 200 and len(r.content) > 400:
                ls_dst.write_bytes(r.content)
        except Exception:
            pass

    summary_rows.append({
        "id": lbl, "skycell": sc, "ra": ra, "dec": dec,
        "mag_f146": m146, "col_087_213": col,
        "arc_score": m["arc_score"], "theta_e_arcsec": m["theta_e_arcsec"],
        "ring_span_deg": m["ring_span_deg"], "tang_ratio": m["tang_ratio"],
        "peak_snr": m["peak_snr"], "col_contrast": m["col_contrast"],
        "has_counter": m["has_counter"], "deflector_q": m["deflector_q"],
    })

    ax = axes[row_i]
    ax[0].imshow(rgb_nat[c0:c1, c0:c1], origin="lower")
    ax[1].imshow(rgb_res[c0:c1, c0:c1], origin="lower")
    ax[2].imshow(np.arcsinh((cb[c0:c1, c0:c1] - mb) / (2.5 * sb)), origin="lower", cmap="gray_r", vmin=-0.3, vmax=3.5)
    ax[3].imshow(np.arcsinh((cg[c0:c1, c0:c1] - mg) / (2.5 * sg)), origin="lower", cmap="gray_r", vmin=-0.3, vmax=3.5)
    ax[4].imshow(np.arcsinh((cr[c0:c1, c0:c1] - mr) / (2.5 * sr)), origin="lower", cmap="gray_r", vmin=-0.3, vmax=3.5)
    ax[5].imshow(m["col_res"][c0:c1, c0:c1] / m["sig_col"], origin="lower", cmap="RdBu", vmin=-6.0, vmax=12.0)

    titles = [
        f"{lbl} (4.6\"x4.6\")\n{ra:.5f}, {dec:.5f}",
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

plt.tight_layout(h_pad=0.5, w_pad=0.25)
plt.savefig(FIG / "all_finalists_6panel_zoom.png", dpi=150, facecolor=fig.get_facecolor())
plt.close(fig)
pd.DataFrame(summary_rows).to_csv(RES / "finalists_metrics.csv", index=False)
print("Saved figures/all_finalists_6panel_zoom.png and results/finalists_metrics.csv", flush=True)
