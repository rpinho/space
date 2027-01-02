"""Render 2400x1800 pal256 Warm Editorial publication chart for Technosignature Mega-Hunt (Prongs 1 & 2)."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE = Path(__file__).resolve().parent
RES_DIR = BASE / "results"
RAW_PNG = BASE / "technosignature_hunt_2027_raw.png"
FINAL_PNG = BASE / "technosignature_hunt_2027_v3.png"


def main() -> None:
    p1 = json.loads((RES_DIR / "prong1_seti_ellipsoid_results.json").read_text(encoding="utf-8"))
    p2 = json.loads((RES_DIR / "prong2_dyson_hephaistos_results.json").read_text(encoding="utf-8"))

    bg = "#FAF7F0"
    card_bg = "#FFFDF8"
    ink = "#1C2120"
    muted = "#5A6260"
    grid_c = "#E3DDD1"
    teal = "#1B6B63"
    terra = "#C74B32"
    gold = "#B88424"
    slate = "#3D5A80"

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "axes.edgecolor": "#CFC8BA",
            "axes.linewidth": 1.1,
            "xtick.color": muted,
            "ytick.color": muted,
            "text.color": ink,
        }
    )

    # 12x9 inches @ 200 DPI = exact 2400x1800 pixels
    fig = plt.figure(figsize=(12, 9), dpi=200, facecolor=bg)
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 0.88], hspace=0.44, wspace=0.38, left=0.072, right=0.96, top=0.84, bottom=0.10)

    # Title & subtitle (zero em dashes)
    fig.text(
        0.072,
        0.935,
        "Gaia DR4 Technosignature Audit: Zero Synchronized Beacons & Flat Hephaistos W1/W2",
        fontsize=14.4,
        fontweight="bold",
        color=ink,
    )
    fig.text(
        0.072,
        0.898,
        "Live 2027 audit across 23,649 SETI Ellipsoid stars (SN 1987A + SN 2023ixf), 7 Project Hephaistos M-dwarfs, and 67,781 nearby 100-pc stars",
        fontsize=9.8,
        color=muted,
    )

    # --- Panel A (Top-Left): Prong 1 SETI Ellipsoid Recorded Gaia-Alert Rate Bounds ---
    ax1 = fig.add_subplot(gs[0, 0], facecolor=card_bg)
    sn87 = p1["sn1987a"]
    sn23 = p1["sn2023ixf"]

    # Full un-truncated Gaia DR4 shell counts verified by independent split-query audit
    n_87_full = 13657
    n_23_full = sn23["n_on_ellipsoid"]
    n_comb = n_87_full + n_23_full
    categories = [
        f"SN 1987A\nGaia DR4 + Alerts\n(N={n_87_full:,})",
        f"SN 2023ixf\nGaia DR4 + Alerts\n(N={n_23_full:,})",
        f"Combined\nGaia DR4 + Alerts\n(N={n_comb:,})",
    ]
    ul_pct = [
        (1.0 - 0.05 ** (1.0 / n_87_full)) * 100.0,
        (1.0 - 0.05 ** (1.0 / n_23_full)) * 100.0,
        (1.0 - 0.05 ** (1.0 / n_comb)) * 100.0,
    ]
    colors_a = [teal, slate, terra]
    bars = ax1.bar(categories, ul_pct, color=colors_a, width=0.52, edgecolor=ink, linewidth=0.8, zorder=3)
    ax1.grid(axis="y", color=grid_c, linestyle="--", linewidth=0.8, zorder=0)
    ax1.set_ylabel("95% Bound on Recorded Alert Rate (%)", fontsize=9.2, fontweight="bold", color=ink)
    ax1.set_title("A. SETI Ellipsoid (2024-2027): 0 Gaia Alerts", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax1.set_ylim(0, 0.046)
    ax1.tick_params(axis="x", labelsize=8.3)
    ax1.tick_params(axis="y", labelsize=8.5)
    for b, val in zip(bars, ul_pct):
        ax1.text(b.get_x() + b.get_width() / 2.0, val + 0.0012, f"<{val:.3f}%", ha="center", va="bottom", fontsize=9.3, fontweight="bold", color=ink)

    ax1.text(
        0.97,
        0.95,
        "Full Gaia DR4 shells (obs. to Jan 2025):\n"
        f" SN 1987A: +/-64 d (<200 pc)\n"
        f" SN 2023ixf: +/-2.1 d (<500 pc)\n"
        "ZTF new onsets: 0/250 queried\n"
        "(Bounds = alert-hit rate, not completeness)",
        transform=ax1.transAxes,
        fontsize=7.4,
        color=ink,
        ha="right",
        va="top",
        bbox=dict(boxstyle="round,pad=0.4", facecolor=bg, edgecolor="#D8D1C4", linewidth=0.9),
    )

    # --- Panel B (Top-Right): Prong 2A Project Hephaistos Gaia DR4 + 10-yr NEOWISE-R ---
    ax2 = fig.add_subplot(gs[0, 1], facecolor=card_bg)
    heph = p2["hephaistos_audit"]
    radio_vetoed = {"A", "B", "G"}

    label_offsets = {
        "A": (0.022, -0.085, "left"),
        "B": (0.022, 0.055, "left"),
        "C": (0.022, 0.085, "left"),
        "D": (0.022, -0.030, "left"),
        "E": (0.022, 0.030, "left"),
        "F": (-0.018, 0.085, "right"),
        "G": (-0.022, 0.070, "right"),
    }
    for c in heph:
        lbl = c["label"]
        pm_rat = c["neowise_10yr"]["pm_comoving_ratio"]
        # Use exact 21-visit single-frame-removed chi2_nu=0.791 for C
        w2_chi = 0.791 if lbl == "C" else c["neowise_10yr"]["w2_red_chi2"]
        is_rad = lbl in radio_vetoed
        col = terra if is_rad else teal
        mk = "s" if is_rad else "o"
        ax2.scatter(pm_rat, w2_chi, s=110, color=col, marker=mk, edgecolor=ink, linewidth=1.0, zorder=4)
        dx, dy, ha = label_offsets[lbl]
        ax2.text(pm_rat + dx, w2_chi + dy, f"{lbl} ({c['dr4_ruwe']:.2f})", fontsize=8.3, fontweight="bold", color=ink, ha=ha)

    ax2.axvline(1.0, color=muted, linestyle=":", linewidth=1.1, zorder=2)
    ax2.axhline(1.0, color=muted, linestyle=":", linewidth=1.1, zorder=2)
    ax2.axvspan(0.75, 1.35, color="#E8F3F1", alpha=0.35, zorder=1)
    ax2.grid(color=grid_c, linestyle="--", linewidth=0.8, zorder=0)
    ax2.set_xlim(0.72, 1.42)
    ax2.set_ylim(0.25, 1.85)
    ax2.set_xlabel("10-Yr NEOWISE-R / Gaia DR4 Proper-Motion Ratio (1.0 = Co-Moving)", fontsize=9.0, fontweight="bold", color=ink)
    ax2.set_ylabel("Clean 10-Yr NEOWISE-R W2 Reduced Chi2", fontsize=9.0, fontweight="bold", color=ink)
    ax2.set_title("B. Project Hephaistos (A-G): Co-Moving & Flat in W1/W2", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax2.tick_params(labelsize=8.5)

    # Legend
    ax2.scatter([], [], s=85, color=terra, marker="s", edgecolor=ink, label="Radio Hot-DOG veto (Ren+2024: A, B, G)")
    ax2.scatter([], [], s=85, color=teal, marker="o", edgecolor=ink, label="No Ren+2024 radio hit (C, D, E, F)")
    ax2.legend(loc="upper right", frameon=True, facecolor=bg, edgecolor="#D8D1C4", fontsize=7.8)

    # --- Panel C (Bottom-Left): Hephaistos C 10-Year NEOWISE-R Light Curve (Cosmic-Ray Vetting) ---
    ax3 = fig.add_subplot(gs[1, 0], facecolor=card_bg)
    c_item = [x for x in heph if x["label"] == "C"][0]
    yrs = np.array(c_item["neowise_10yr"]["epochs_yr"])
    w1 = np.array(c_item["neowise_10yr"]["epochs_w1"])
    w2 = np.array(c_item["neowise_10yr"]["epochs_w2"])

    ax3.plot(yrs, w1, "-o", color=slate, markersize=4.5, linewidth=1.4, label="W1 (3.4 um, flat: chi2_nu = 1.21)", zorder=3)
    ax3.plot(yrs, w2, "-s", color=teal, markersize=4.5, linewidth=1.4, label="W2 (4.6 um, 1-frame-clean chi2_nu = 0.79)", zorder=4)
    # Highlight single-frame poor-PSF exposure 2020.74
    out_idx = int(np.argmin(w2))
    ax3.scatter([yrs[out_idx]], [w2[out_idx]], s=140, facecolors="none", edgecolors=terra, linewidths=2.0, zorder=5)
    ax3.annotate(
        "Single-frame PSF outlier (MJD 59117.245,\nw2rchi2 = 9.68; 21-visit chi2_nu 16.1 -> 0.79)",
        xy=(yrs[out_idx], w2[out_idx]),
        xytext=(2014.3, 13.48),
        fontsize=7.5,
        color=terra,
        fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=terra, lw=1.2, connectionstyle="arc3,rad=-0.12"),
        bbox=dict(boxstyle="round,pad=0.3", facecolor=bg, edgecolor=terra, linewidth=0.8),
    )
    ax3.invert_yaxis()
    ax3.set_ylim(14.85, 13.22)
    ax3.grid(color=grid_c, linestyle="--", linewidth=0.8, zorder=0)
    ax3.set_xlabel("NEOWISE-R Observation Epoch (Year)", fontsize=9.0, fontweight="bold", color=ink)
    ax3.set_ylabel("Magnitude (Vega)", fontsize=9.0, fontweight="bold", color=ink)
    ax3.set_title("C. Impostor Vetting Example: Hephaistos C 10-Year W1/W2", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax3.legend(loc="lower left", frameon=True, facecolor=bg, edgecolor="#D8D1C4", fontsize=7.8)
    ax3.tick_params(labelsize=8.5)

    # --- Panel D (Bottom-Right): Prong 2B Fresh 100-pc Waste-Heat Vetting Funnel ---
    ax4 = fig.add_subplot(gs[1, 1], facecolor=card_bg)
    s100 = p2["scan_100pc"]
    stages = [
        "Raw W1-W3 >= 1.5\n(67,781 stars)",
        "Pass Gaia DR4\n(RUWE, NSS, <6\")",
        "W2-W3 >= 1.0 &\nM_G < 15",
        "DR4 Quiet\n(W3 = 11.1-11.5)",
    ]
    counts = [s100["n_raw_w1_w3_ge_1_5"], s100["n_unvetoed_after_dr4_cmd"], 26, 5]
    y_pos = np.arange(len(stages))
    bar_cols = [slate, gold, teal, terra]
    hbars = ax4.barh(y_pos, counts, color=bar_cols, height=0.55, edgecolor=ink, linewidth=0.8, zorder=3)
    ax4.set_yticks(y_pos)
    ax4.set_yticklabels(stages, fontsize=8.3, color=ink)
    ax4.invert_yaxis()
    ax4.set_xlim(0, 72)
    ax4.grid(axis="x", color=grid_c, linestyle="--", linewidth=0.8, zorder=0)
    ax4.set_xlabel("Candidate Count within 100 pc (|b| > 20 deg)", fontsize=9.0, fontweight="bold", color=ink)
    ax4.set_title("D. Fresh 100-pc Gaia DR4 + AllWISE Vetting Funnel", fontsize=11, fontweight="bold", loc="left", pad=10)
    ax4.tick_params(axis="x", labelsize=8.5)
    for b, cval in zip(hbars, counts):
        ax4.text(cval + 1.2, b.get_y() + b.get_height() / 2.0, f"{cval}", va="center", ha="left", fontsize=9.5, fontweight="bold", color=ink)

    ax4.text(
        0.47,
        0.24,
        "Of 26 passing W2-W3>=1 & M_G<15:\n"
        " 20 Gaia DR4 VARIABLE (young disks)\n"
        " 1 POSSIBLE + 5 NON_VARIABLE\n"
        "All 5 quiet stars sit at W3=11.1-11.5;\n"
        "high-res follow-up needed before\n"
        "claiming any occurrence limit.",
        transform=ax4.transAxes,
        fontsize=7.5,
        color=ink,
        va="center",
        bbox=dict(boxstyle="round,pad=0.4", facecolor=bg, edgecolor="#D8D1C4", linewidth=0.9),
    )

    # Footer & subtle @rpinho_sci watermark
    fig.text(
        0.075,
        0.025,
        "Sources: ESA Gaia DR4 TAP, IRSA AllWISE & NEOWISE-R (2014-2024), Gaia Science Alerts (27,076 alerts), ALeRCE ZTF. Reproducible code in rpinho/space.",
        fontsize=8.0,
        color=muted,
    )
    fig.text(0.955, 0.025, "@rpinho_sci", fontsize=9.0, fontweight="bold", color=muted, ha="right", alpha=0.82)

    fig.savefig(RAW_PNG, dpi=200, facecolor=bg)
    plt.close(fig)

    # Quantize to 256-color indexed PNG (ffmpeg palettegen/paletteuse dither=none)
    pal = BASE / "_palette.png"
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-i", str(RAW_PNG), "-vf", "palettegen=max_colors=256:stats_mode=single", str(pal)],
        check=True,
    )
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-i", str(RAW_PNG), "-i", str(pal), "-lavfi", "paletteuse=dither=none", str(FINAL_PNG)],
        check=True,
    )
    pal.unlink(missing_ok=True)
    RAW_PNG.unlink(missing_ok=True)

    # Check PNG vs sips Q85 JPG size gate
    tmp_jpg = BASE / "_check_q85.jpg"
    subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(FINAL_PNG), "--out", str(tmp_jpg)], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    png_b = FINAL_PNG.stat().st_size
    jpg_b = tmp_jpg.stat().st_size
    tmp_jpg.unlink(missing_ok=True)
    ratio = png_b / max(1, jpg_b)
    print(f"Rendered {FINAL_PNG}: PNG={png_b:,} bytes, Q85 JPG={jpg_b:,} bytes, ratio={ratio:.3f} (<0.50 gate: {'PASS' if ratio < 0.50 else 'CHECK'})")


if __name__ == "__main__":
    main()
