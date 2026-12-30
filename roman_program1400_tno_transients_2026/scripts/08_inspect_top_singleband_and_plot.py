#!/usr/bin/env python3
"""
Step 8: Visually audit the top 6 highest-SNR clean single-band Track B candidates
AND render the publication-grade 4-panel scientific summary figure (with subtle @rpinho_sci watermark).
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

cd = pd.read_csv(RES / "trackB_clean_candidates.csv")
manifest = pd.read_parquet(RES / "core4_asdf_manifest.parquet")
BAND_PAIRS = {"F087": ("61", "62"), "F129": ("72", "73"), "F146": ("61", "63"), "F213": ("75", "76")}

top6 = cd.reindex(cd["snr_diff"].abs().sort_values(ascending=False).index).head(6).reset_index(drop=True)
print("Top 6 clean single-band Track B candidates:")
print(top6[["cand_id", "skycell_id", "band", "sign", "snr_diff", "snr_e1", "snr_e2", "ab_mag_030", "comp", "z_comp"]].to_string(index=False))

# Render 6x3 inspection sheet of top 6 clean single-band candidates
fig, axes = plt.subplots(6, 3, figsize=(8.5, 14.0), dpi=120)
for idx, r in top6.iterrows():
    cell, band = r["skycell_id"], r["band"]
    p1, p2 = BAND_PAIRS[band]
    fs1 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p1)]["fileSetName"].iloc[0]
    fs2 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p2)]["fileSetName"].iloc[0]
    x, y = int(r["x"]), int(r["y"])
    rad = 25
    with asdf.open(IMG / f"{fs1}_coadd.asdf", lazy_load=True) as a1, asdf.open(IMG / f"{fs2}_coadd.asdf", lazy_load=True) as a2:
        c1 = np.array(a1["roman"]["data"][y - rad:y + rad + 1, x - rad:x + rad + 1], dtype=np.float32)
        c2 = np.array(a2["roman"]["data"][y - rad:y + rad + 1, x - rad:x + rad + 1], dtype=np.float32)
    b1, b2 = np.nanmedian(c1), np.nanmedian(c2)
    c1 -= b1; c2 -= b2; cd_p = c2 - c1
    s = max(1e-6, 1.4826 * np.nanmedian(np.abs(cd_p)))
    vhi = max(8 * s, np.nanpercentile(np.abs(cd_p), 99.5))
    for ci, (arr, ttl) in enumerate([(c1, f"{r['cand_id']} {band} E1 ({r['snr_e1']:+.1f}σ)"),
                                     (c2, f"{band} E2 ({r['snr_e2']:+.1f}σ)"),
                                     (cd_p, f"Diff ({r['snr_diff']:+.1f}σ, AB={r['ab_mag_030']:.2f})")]):
        ax = axes[idx, ci]
        ax.imshow(arr, origin="lower", cmap="gray", vmin=-3 * s, vmax=vhi)
        ax.plot(rad, rad, "+", color="cyan", ms=9, mew=1.1)
        ax.set_title(ttl, fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
fig.suptitle("Top 6 Clean Single-Band Track B Difference Peaks (Visual Pixel Audit)", fontsize=10, fontweight="bold")
fig.tight_layout()
fig.savefig(FIG / "trackB_top6_clean_singleband_audit.png", bbox_inches="tight")
plt.close(fig)

# ==============================================================================
# Publication 4-Panel Summary Figure (Warm Editorial / Nature Paper Clean Style)
# ==============================================================================
meta48 = pd.read_parquet(RES / "block48_dithered_skycells.parquet")
cells48 = meta48.groupby("skycell_id")[["ra", "dec"]].median().reset_index()
trA = pd.read_csv(RES / "trackA_tracklets.csv")
injA = json.loads((RES / "trackA_injection_recovery.json").read_text())
injB = json.loads((RES / "trackB_clean_injection_recovery.json").read_text())
mcB = json.loads((RES / "trackB_clean_mc_100k.json").read_text())
sk_all = pd.read_csv(ROOT / "raw_sources/skydex_objects.csv")

plt.rcParams.update({
    "font.family": "sans-serif",
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
})
fig = plt.figure(figsize=(13.5, 9.6), dpi=180, facecolor="#FAF8F4")
gs = fig.add_gridspec(2, 2, hspace=0.30, wspace=0.25, left=0.07, right=0.96, top=0.90, bottom=0.08)

fig.suptitle("NASA Roman Program 1400 (035m06, XMM-LSS): Multi-Epoch TNO & 4-Band Pixel Difference-Imaging Audit",
             fontsize=13.5, fontweight="bold", color="#1A1A1A", y=0.96)
fig.text(0.5, 0.925, "48 skycells (646 dithered catalogs, 1.66M detections) + 4-skycell 4-band PSF-matched pixel differencing (32 ASDF coadds, 15.84 GB)",
         ha="center", fontsize=9.8, color="#4A4A4A")

# Panel A: 48-skycell sky map + recovered Skydex TNOs + 2x2 Track B pixel core
axA = fig.add_subplot(gs[0, 0], facecolor="#FFFFFF")
for _, cr in cells48.iterrows():
    is_core = cr["skycell_id"] in {"035m06x43y53", "035m06x43y54", "035m06x44y53", "035m06x44y54"}
    rect = plt.Rectangle((cr["ra"] - 0.037, cr["dec"] - 0.0367), 0.074, 0.0734,
                         facecolor="#FDE68A" if is_core else "#E5E7EB",
                         edgecolor="#D97706" if is_core else "#9CA3AF",
                         linewidth=1.3 if is_core else 0.6, alpha=0.55 if is_core else 0.45)
    axA.add_patch(rect)
# Plot 2 unrecovered faint Skydex TNOs vs 4 recovered
rec_ids = {"R1400-S056", "R1400-S059", "R1400-S062", "R1400-S063"}
in_blk = sk_all[sk_all["id"].isin({"R1400-S056", "R1400-S058", "R1400-S059", "R1400-S060", "R1400-S062", "R1400-S063"})]
for _, sr in in_blk.iterrows():
    is_rec = sr["id"] in rec_ids
    axA.scatter(sr["ra_deg"], sr["dec_deg"], s=85 if is_rec else 60,
                c="#0F766E" if is_rec else "#991B1B", marker="o" if is_rec else "x",
                zorder=5, linewidths=1.8)
    lbl = f"{sr['id']} (98.5 AU)" if sr["id"] == "R1400-S059" else f"{sr['id']} ({sr['dist_best_au']:.0f} AU)"
    off = (-78, -14) if sr["id"] == "R1400-S059" else ((6, 6) if sr["id"] == "R1400-S058" else (5, 4))
    axA.annotate(lbl, (sr["ra_deg"], sr["dec_deg"]), xytext=off, textcoords="offset points",
                 fontsize=7.5, color="#0F766E" if is_rec else "#991B1B", fontweight="bold" if sr["id"] == "R1400-S059" else "normal")
axA.scatter([], [], s=75, c="#0F766E", marker="o", label="Recovered Skydex TNOs (4/4 at AB≤26.0)")
axA.scatter([], [], s=55, c="#991B1B", marker="x", label="Unrecovered faint Skydex TNOs (2, AB>26.1)")
axA.plot([], [], color="#D97706", lw=6, alpha=0.5, label="Track B 4-band pixel diff core (4 cells)")
axA.invert_xaxis()
axA.set_xlabel("Right Ascension (deg, ICRS)", fontsize=9.5)
axA.set_ylabel("Declination (deg, ICRS)", fontsize=9.5)
axA.set_title("A. 48-Skycell 035m06 Footprint & Real-TNO Controls", fontsize=10.5, fontweight="bold", loc="left")
axA.legend(fontsize=7.5, loc="lower left", frameon=True, facecolor="#FFFFFF", framealpha=0.92)
axA.grid(True, ls=":", alpha=0.4)

# Panel B: Injection-Recovery Completeness Curves (Track A + 4-band Track B real pixels)
axB = fig.add_subplot(gs[0, 1], facecolor="#FFFFFF")
mA = [float(k) for k in injA["by_mag"].keys()]
cA = [v * 100.0 for v in injA["by_mag"].values()]
axB.plot(mA, cA, "k--o", lw=2.0, ms=5, label="Track A TNOs (catalog, N=2,750)")
b_colors = {"F087": "#2563EB", "F129": "#059669", "F146": "#D97706", "F213": "#DC2626"}
for band, col in b_colors.items():
    mB = [float(k) for k in injB[band].keys()]
    cB = [v * 100.0 for v in injB[band].values()]
    axB.plot(mB, cB, "-s", color=col, lw=1.8, ms=4.5, label=f"Track B {band} real-pixel PSF (N=800)")
axB.axhline(50, color="#6B7280", ls=":", lw=1.0)
axB.text(23.05, 52.5, "50% completeness", fontsize=7.5, color="#6B7280")
axB.set_xlim(22.8, 27.6)
axB.set_ylim(-3, 106)
axB.set_xlabel("Injected Point-Source Magnitude (AB mag)", fontsize=9.5)
axB.set_ylabel("Recovery Completeness (%)", fontsize=9.5)
axB.set_title("B. Synthetic Point-Source Injection-Recovery (5,950 Trials)", fontsize=10.5, fontweight="bold", loc="left")
axB.legend(fontsize=7.6, loc="lower left", frameon=True, facecolor="#FFFFFF", framealpha=0.92)
axB.grid(True, ls=":", alpha=0.4)

# Panel C: Real Pixel Comparison — 98au-object (R1400-S059) vs Exposed Pass 61 Negative-Pixel Artifact
axC = fig.add_subplot(gs[1, 0], facecolor="#FFFFFF")
# Load F146 P61 vs P63 at 98au-object (RA=35.129673, Dec=-5.633402 -> 035m06x43y53)
r_p61 = manifest[(manifest["skycell_id"] == "035m06x43y53") & (manifest["optical_element"] == "F146") & (manifest["pass"].astype(str) == "61")]["fileSetName"].iloc[0]
r_p63 = manifest[(manifest["skycell_id"] == "035m06x43y53") & (manifest["optical_element"] == "F146") & (manifest["pass"].astype(str) == "63")]["fileSetName"].iloc[0]
with asdf.open(IMG / f"{r_p61}_coadd.asdf", lazy_load=True) as a1, asdf.open(IMG / f"{r_p63}_coadd.asdf", lazy_load=True) as a2:
    wcs = a1["roman"]["meta"]["wcs"]
    # 98au-object at Dec 27 P63 epoch (approx RA=35.1286, Dec=-5.6331)
    xc, yc = wcs.world_to_pixel_values(35.129673, -5.633402)
    xi_c, yi_c = int(round(float(xc))), int(round(float(yc)))
    rad = 22
    cut1 = np.array(a1["roman"]["data"][yi_c - rad:yi_c + rad + 1, xi_c - rad:xi_c + rad + 1], dtype=np.float32)
    cut2 = np.array(a2["roman"]["data"][yi_c - rad:yi_c + rad + 1, xi_c - rad:xi_c + rad + 1], dtype=np.float32)
cut1 -= np.nanmedian(cut1); cut2 -= np.nanmedian(cut2)
diff_98 = cut2 - cut1
s98 = max(1e-6, 1.4826 * np.nanmedian(np.abs(diff_98)))
# Side-by-side composite strip of E1, E2, Diff
strip = np.hstack([np.clip(cut1 / s98, -3, 8), np.full((2*rad+1, 2), np.nan),
                   np.clip(cut2 / s98, -3, 8), np.full((2*rad+1, 2), np.nan),
                   np.clip(diff_98 / s98, -6, 8)])
axC.imshow(strip, origin="lower", cmap="gray", vmin=-3, vmax=7)
axC.set_xticks([rad, 3*rad+3, 5*rad+6])
axC.set_xticklabels(["F146 Pass 61 (Dec 23)", "F146 Pass 63 (Dec 27)", "Diff (P63 − P61)"], fontsize=8.5)
axC.set_yticks([])
axC.set_title("C. Built-in Positive Control: 98au-object (R1400-S059) Moving in F146 Pixels", fontsize=10.5, fontweight="bold", loc="left")
axC.text(0.02, 0.06, "100.8h baseline | Positive & negative shifted PSF pair confirms real motion",
         transform=axC.transAxes, fontsize=7.8, color="#FEF08A",
         bbox=dict(facecolor="#111827", alpha=0.75, edgecolor="none", pad=3))

# Panel D: Forensic Vetting Funnel & 100k MC Summary
axD = fig.add_subplot(gs[1, 1], facecolor="#FFFFFF")
stages = [
    "Raw single-band\ndiff peaks (≥6.5σ)",
    "Raw ≥2-band\ncoincidences",
    "Weight-masked +\nno neg-hole (1-band)",
    "Clean ≥2-band\nfast IR transients",
    "Track A new\nTNOs (n_grp≥4)",
]
vals = [1331, 12, 140, 0, 0]
cols_d = ["#9CA3AF", "#F59E0B", "#3B82F6", "#0F766E", "#0F766E"]
y_pos = np.arange(len(stages))
bars = axD.barh(y_pos, vals, color=cols_d, height=0.58, edgecolor="#1F2937", lw=0.7)
axD.set_xscale("symlog", linthresh=5)
axD.set_yticks(y_pos)
axD.set_yticklabels(stages, fontsize=8.5)
axD.invert_yaxis()
for bar, v in zip(bars, vals):
    axD.text(max(v, 0.5) * 1.18 + 0.6, bar.get_y() + bar.get_height()/2, f"{v:,}",
             va="center", fontsize=9, fontweight="bold", color="#111827")
axD.set_xlim(0, 6500)
axD.set_xlabel("Candidate Count (symlog scale)", fontsize=9.5)
axD.set_title("D. Artifact Rejection Funnel & Verified Null Upper Limits", fontsize=10.5, fontweight="bold", loc="left")
axD.text(0.97, 0.14,
         "100,000-Trial MC False-Alarm Calibration:\n"
         "• Track A time-scrambled MC: 0 / 100,000 (FAR₉₅ < 3.0×10⁻⁵)\n"
         "• Track B clean pixel MC: 31 / 100,000 (|SNR|≥6.5, σ=1.13)\n"
         "• Track A 95% UL (new TNOs, AB≤26.0): < 11.6 deg⁻²\n"
         "• Track B 95% UL (≥2-band transients): < 281.3 deg⁻²",
         transform=axD.transAxes, ha="right", va="bottom", fontsize=7.6,
         bbox=dict(facecolor="#F9FAFB", edgecolor="#D1D5DB", boxstyle="round,pad=0.5"))
axD.grid(True, axis="x", ls=":", alpha=0.4)

fig.text(0.985, 0.015, "@rpinho_sci", ha="right", va="bottom", fontsize=8.5, color="#6B7280", alpha=0.75)
out_png = FIG / "roman_p1400_tno_transient_audit_v2.png"
fig.savefig(out_png, dpi=180)
plt.close(fig)
print(f"Saved publication figure: {out_png}", flush=True)
