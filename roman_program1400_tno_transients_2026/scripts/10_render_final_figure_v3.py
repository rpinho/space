#!/usr/bin/env python3
"""
Step 10: Standalone, self-contained publication figure renderer for
figures/roman_p1400_tno_transient_audit_v3.png using ONLY local files inside
roman_program1400_tno_transients_2026/.
"""
import json
from pathlib import Path
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
IMG = ROOT / "raw_sources/images"
FIG = ROOT / "figures"

meta48 = pd.read_parquet(RES / "block48_dithered_skycells.parquet")
cells48 = meta48.groupby("skycell_id")[["ra", "dec"]].median().reset_index()
sk_obj = pd.read_csv(ROOT / "raw_sources/skydex_objects.csv")
sk6 = sk_obj[sk_obj["id"].isin(["R1400-S056", "R1400-S058", "R1400-S059", "R1400-S060", "R1400-S062", "R1400-S063"])]
trA_r2 = json.loads((RES / "trackA_round2_audit.json").read_text())
trB_r2 = json.loads((RES / "trackB_round2_audit.json").read_text())
manifest = pd.read_parquet(RES / "core4_asdf_manifest.parquet")

plt.rcParams.update({"font.family": "sans-serif", "axes.edgecolor": "#333333", "axes.linewidth": 0.9})
fig = plt.figure(figsize=(13.6, 9.8), dpi=180, facecolor="#FAF8F4")
gs = fig.add_gridspec(2, 2, hspace=0.31, wspace=0.25, left=0.07, right=0.96, top=0.90, bottom=0.07)
fig.suptitle("NASA Roman Program 1400 (035m06, XMM-LSS): Multi-Epoch TNO & 4-Band Difference-Imaging Audit",
             fontsize=13.5, fontweight="bold", color="#1A1A1A", y=0.96)
fig.text(0.5, 0.925, "48 skycells (646 dithered catalogs, 1.66M detections) + 4-skycell 4-band pixel differencing (32 ASDF coadds, 15.84 GB)",
         ha="center", fontsize=9.8, color="#4A4A4A")

# Panel A: 48-skycell footprint & real TNO positive controls
axA = fig.add_subplot(gs[0, 0], facecolor="#FFFFFF")
for _, cr in cells48.iterrows():
    is_core = cr["skycell_id"] in {"035m06x43y53", "035m06x43y54", "035m06x44y53", "035m06x44y54"}
    axA.add_patch(plt.Rectangle((cr["ra"] - 0.037, cr["dec"] - 0.0367), 0.074, 0.0734,
                                facecolor="#FDE68A" if is_core else "#E5E7EB",
                                edgecolor="#D97706" if is_core else "#9CA3AF",
                                linewidth=1.3 if is_core else 0.6, alpha=0.55 if is_core else 0.45))
rec_ids = {"R1400-S056", "R1400-S059", "R1400-S062", "R1400-S063"}
for _, sr in sk6.iterrows():
    is_rec = sr["id"] in rec_ids
    axA.scatter(sr["ra_deg"], sr["dec_deg"], s=85 if is_rec else 60,
                c="#0F766E" if is_rec else "#991B1B", marker="o" if is_rec else "x", zorder=5, linewidths=1.8)
    lbl = f"{sr['id']} (98.5 AU)" if sr["id"] == "R1400-S059" else f"{sr['id']} ({sr['dist_best_au']:.0f} AU)"
    off = (-78, -14) if sr["id"] == "R1400-S059" else ((6, 6) if sr["id"] == "R1400-S058" else (5, 4))
    axA.annotate(lbl, (sr["ra_deg"], sr["dec_deg"]), xytext=off, textcoords="offset points",
                 fontsize=7.5, color="#0F766E" if is_rec else "#991B1B",
                 fontweight="bold" if sr["id"] == "R1400-S059" else "normal")
axA.scatter([], [], s=75, c="#0F766E", marker="o", label="Recovered Skydex TNOs (3/3 AB≤26.0; 1/3 fainter)")
axA.scatter([], [], s=55, c="#991B1B", marker="x", label="Unrecovered Skydex TNOs (2, AB>26.1)")
axA.plot([], [], color="#D97706", lw=6, alpha=0.5, label="Track B 4-band pixel diff core (4 cells)")
axA.invert_xaxis()
axA.set_xlabel("Right Ascension (deg, ICRS)", fontsize=9.5)
axA.set_ylabel("Declination (deg, ICRS)", fontsize=9.5)
axA.set_title("A. 48-Skycell 035m06 Footprint & Real-TNO Controls", fontsize=10.5, fontweight="bold", loc="left")
axA.legend(fontsize=7.3, loc="lower left", frameon=True, facecolor="#FFFFFF", framealpha=0.92)
axA.grid(True, ls=":", alpha=0.4)

# Panel B: Linker-stage & Idealized Pre-Mask 4-Cell Recovery
axB = fig.add_subplot(gs[0, 1], facecolor="#FFFFFF")
injA = trA_r2["real_pipeline_inj_rec_by_mag"]
axB.plot([float(k) for k in injA], [v * 100 for v in injA.values()], "k--o", lw=2.0, ms=5,
         label="Track A linker-stage (0.6-3.0\"/h, assumed model)")
for band, col, cut_lbl in [("F087", "#2563EB", "~24.7"), ("F129", "#059669", "~24.6"),
                           ("F146", "#D97706", "~25.2"), ("F213", "#DC2626", "~23.4")]:
    d = trB_r2["premask_4cell_inj_single_band"][band]
    axB.plot([float(k) for k in d], [v * 100 for v in d.values()], "-s", color=col, lw=1.6, ms=4,
             label=f"Track B {band} pre-mask 4-cell (OR-masked ≤{cut_lbl})")
dj = trB_r2["premask_4cell_inj_joint_f087_f146"]
axB.plot([float(k) for k in dj], [v * 100 for v in dj.values()], ":^", color="#7C3AED", lw=2.0, ms=5,
         label="Track B joint F087+F146 step (blind ≤25.2)")
axB.axhline(50, color="#6B7280", ls=":", lw=1.0)
axB.set_xlim(22.8, 27.2)
axB.set_ylim(-3, 106)
axB.set_xlabel("Injected Point-Source Magnitude (AB mag)", fontsize=9.5)
axB.set_ylabel("Recovery Fraction (%)", fontsize=9.5)
axB.set_title("B. Linker-Stage & Idealized Pre-Mask 4-Cell Recovery", fontsize=10.5, fontweight="bold", loc="left")
axB.legend(fontsize=6.7, loc="upper right", frameon=True, facecolor="#FFFFFF", framealpha=0.92)
axB.grid(True, ls=":", alpha=0.4)

# Panel C: Exact Pass 61 Dec 23 position of R1400-S059 (x=2089, y=4516; w1=1.09, w2=0.97)
axC = fig.add_subplot(gs[1, 0], facecolor="#FFFFFF")
r_p61 = manifest[(manifest["skycell_id"] == "035m06x43y53") & (manifest["optical_element"] == "F146") & (manifest["pass"].astype(str) == "61")]["fileSetName"].iloc[0]
r_p63 = manifest[(manifest["skycell_id"] == "035m06x43y53") & (manifest["optical_element"] == "F146") & (manifest["pass"].astype(str) == "63")]["fileSetName"].iloc[0]
with asdf.open(IMG / f"{r_p61}_coadd.asdf", lazy_load=True) as a1, asdf.open(IMG / f"{r_p63}_coadd.asdf", lazy_load=True) as a2:
    xi_c, yi_c = 2089, 4516
    rad = 20
    c1 = np.array(a1["roman"]["data"][yi_c - rad:yi_c + rad + 1, xi_c - rad:xi_c + rad + 1], dtype=np.float32)
    c2 = np.array(a2["roman"]["data"][yi_c - rad:yi_c + rad + 1, xi_c - rad:xi_c + rad + 1], dtype=np.float32)
c1 -= np.nanmedian(c1); c2 -= np.nanmedian(c2); cd_p = c2 - c1
s = max(1e-6, 1.4826 * np.nanmedian(np.abs(cd_p)))
strip = np.hstack([np.clip(c1 / s, -3, 8), np.full((2 * rad + 1, 2), np.nan),
                   np.clip(c2 / s, -3, 8), np.full((2 * rad + 1, 2), np.nan),
                   np.clip(cd_p / s, -8, 4)])
axC.imshow(strip, origin="lower", cmap="gray", vmin=-4, vmax=6)
for cx in [rad, 3 * rad + 3, 5 * rad + 6]:
    axC.add_patch(plt.Circle((cx, rad), 5.0, fill=False, edgecolor="#FACC15", lw=1.2, ls="--"))
axC.set_xticks([rad, 3 * rad + 3, 5 * rad + 6])
axC.set_xticklabels(["F146 P61 (Dec 23, +10.7σ)", "F146 P63 (Dec 27, moved ~71\")", "Diff P63 − P61 (−10.4σ)"], fontsize=8.0)
axC.set_yticks([])
axC.set_title("C. Positive Control: R1400-S059 (98au-object) at Exact Dec 23 Position", fontsize=10.1, fontweight="bold", loc="left")
axC.text(0.02, 0.06, "RA=35.1375°, Dec=-5.6358° | Clean weight (w=1.09, 0.97); rejected by compactness (C=0.577)",
         transform=axC.transAxes, fontsize=7.0, color="#FEF08A",
         bbox=dict(facecolor="#111827", alpha=0.78, edgecolor="none", pad=3))

# Panel D: Forensic Vetting Funnel & Diagnostics
axD = fig.add_subplot(gs[1, 1], facecolor="#FFFFFF")
stages = ["Raw single-band\ndiff peaks (≥6.5σ)", "Raw ≥2-band\ncoincidences",
          "Weight-masked +\nno neg-hole (unique)", "Clean ≥2-band\nstationary coinc.", "Track A new\nTNOs (n_grp≥4)"]
vals = [1331, 12, trB_r2["unique_clean_single_band_positions"], 0, 0]
cols_d = ["#9CA3AF", "#F59E0B", "#3B82F6", "#0F766E", "#0F766E"]
yp = np.arange(len(stages))
bars = axD.barh(yp, vals, color=cols_d, height=0.58, edgecolor="#1F2937", lw=0.7)
axD.set_xscale("symlog", linthresh=5); axD.set_xlim(0, 6500)
axD.set_yticks(yp); axD.set_yticklabels(stages, fontsize=8.5); axD.invert_yaxis()
for bar, v in zip(bars, vals):
    axD.text(max(v, 0.5) * 1.18 + 0.6, bar.get_y() + bar.get_height() / 2, f"{v:,}",
             va="center", fontsize=9, fontweight="bold", color="#111827")
axD.set_xlabel("Candidate Count (symlog scale)", fontsize=9.5)
axD.set_title("D. Artifact Rejection Funnel & Pilot Null Diagnostics", fontsize=10.5, fontweight="bold", loc="left")
mcA = trA_r2["mc_100k_exact_0p65as_whole_visit"]
mcB = trB_r2["pixel_mc_100k_without_replacement"]
axD.text(0.97, 0.10,
         f"Pipeline Null & Tail Diagnostics:\n"
         f"• Track A 10 catalog-perm runs: mean {trA_r2['whole_visit_scrambled_mean']:.2f}/run (sign-flip: 1)\n"
         f"• Track B 100k distinct pixels: {mcB['n_abs_ge_6.5']}/100,000 |SNR|≥6.5 (σ={mcB['std']:.2f}, heavy tail)\n"
         f"• Track B exact ≥2-band usable area: {trB_r2['joint_ge2_bands_area_deg2']:.5f} deg² (65.1%)\n"
         f"• Track A recovered: 4/6 Skydex TNOs (3/3 AB≤26.0), 0 new",
         transform=axD.transAxes, ha="right", va="bottom", fontsize=7.0,
         bbox=dict(facecolor="#F9FAFB", edgecolor="#D1D5DB", boxstyle="round,pad=0.45"))
axD.grid(True, axis="x", ls=":", alpha=0.4)
fig.text(0.985, 0.015, "@rpinho_sci", ha="right", va="bottom", fontsize=8.5, color="#6B7280", alpha=0.75)
out_png = FIG / "roman_p1400_tno_transient_audit_v3.png"
fig.savefig(out_png, dpi=180)
plt.close(fig)
print(f"Reproducibly rendered {out_png}")
