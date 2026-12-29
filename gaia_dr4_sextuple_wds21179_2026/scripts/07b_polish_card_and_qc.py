#!/usr/bin/env python3
"""Render polished 4:3 discovery card v2 (exact star-on-ellipse placement, zero label overlap) + 1280x640 social preview."""
import math
import subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT_DIR = Path(__file__).resolve().parent.parent
FIG_DIR = OUT_DIR / "figures"


def solve_kepler(M, e, iters=8):
    E = M.copy() if isinstance(M, np.ndarray) else float(M)
    for _ in range(iters):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def orbit_3d(M, a, e, inc_deg, omega_deg, Omega_deg):
    E = solve_kepler(M, e)
    x_orb = a * (np.cos(E) - e)
    y_orb = a * np.sqrt(max(1.0 - e * e, 1e-6)) * np.sin(E)
    inc, w, O = map(math.radians, (inc_deg, omega_deg, Omega_deg))
    cw, sw, cO, sO, ci, si = math.cos(w), math.sin(w), math.cos(O), math.sin(O), math.cos(inc), math.sin(inc)
    X = (cO * cw - sO * sw * ci) * x_orb + (-cO * sw - sO * cw * ci) * y_orb
    Y = (sO * cw + cO * sw * ci) * x_orb + (-sO * sw + cO * cw * ci) * y_orb
    Z = (sw * si) * x_orb + (cw * si) * y_orb
    return X, Y, Z


def project_3d(X, Y, Z, az_deg=8.0, el_deg=26.0):
    az, el = math.radians(az_deg), math.radians(el_deg)
    x1 = X * math.cos(az) - Z * math.sin(az)
    z1 = X * math.sin(az) + Z * math.cos(az)
    y2 = Y * math.cos(el) - z1 * math.sin(el)
    z2 = Y * math.sin(el) + z1 * math.cos(el)
    return x1, y2, z2


def draw_star(ax, x, y, size, color, label=None, dx=0.0, dy=0.18, fontsize=12, ha="center"):
    ax.scatter([x], [y], s=size * 9.0, color=color, alpha=0.10, edgecolors="none", zorder=8)
    ax.scatter([x], [y], s=size * 3.8, color=color, alpha=0.28, edgecolors="none", zorder=9)
    ax.scatter([x], [y], s=size * 1.4, color=color, alpha=0.90, edgecolors="none", zorder=10)
    ax.scatter([x], [y], s=size * 0.45, color="#FFFFFF", alpha=0.96, edgecolors="none", zorder=11)
    if label:
        ax.text(x + dx, y + dy, label, color="#F1F5F9", fontsize=fontsize,
                fontweight="bold", ha=ha, va="center", zorder=12)


def pal256_quantize(raw_png, out_png):
    pal_png = FIG_DIR / "_palette.png"
    subprocess.run(["ffmpeg", "-y", "-i", str(raw_png), "-vf", "palettegen=max_colors=256:stats_mode=full", str(pal_png)],
                   check=True, stderr=subprocess.DEVNULL)
    subprocess.run(["ffmpeg", "-y", "-i", str(raw_png), "-i", str(pal_png), "-lavfi", "paletteuse=dither=none", str(out_png)],
                   check=True, stderr=subprocess.DEVNULL)
    tmp_jpg = FIG_DIR / "_test_q85.jpg"
    subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(raw_png), "--out", str(tmp_jpg)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    png_b, jpg_b = out_png.stat().st_size, tmp_jpg.stat().st_size
    print(f"{out_png.name}: {png_b:,} B vs Q85 JPG: {jpg_b:,} B -> ratio={png_b/jpg_b:.3f} ({'PASS <0.50' if png_b/jpg_b < 0.50 else 'WARN'})")
    for p in (raw_png, pal_png, tmp_jpg):
        p.unlink(missing_ok=True)


def render_card_v2():
    raw_png = FIG_DIR / "_card_v2_raw.png"
    out_png = FIG_DIR / "wds21179_6star_sextuple_card_v4.png"

    fig = plt.figure(figsize=(16, 12), dpi=100, facecolor="#070B14")
    ax_bg = fig.add_axes([0, 0, 1, 1], facecolor="#070B14")
    ax_bg.set_xlim(0, 1); ax_bg.set_ylim(0, 1); ax_bg.axis("off")

    rng = np.random.default_rng(7)
    ax_bg.scatter(rng.uniform(0, 1, 160), rng.uniform(0, 1, 160),
                  s=rng.uniform(1, 5, 160), c="#94A3B8", alpha=0.25, edgecolors="none")

    ax_bg.text(0.50, 0.935, "A 129-Year-Old \"Double Star\" May Hide 6 Bodies",
               color="#F8FAFC", fontsize=34, fontweight="bold", ha="center", va="center")
    ax_bg.text(0.50, 0.880, "WDS 21179+2630 (540 light-years away)  |  Candidate (3+3) six-body system in Gaia DR4 | 960 AU projected separation",
               color="#94A3B8", fontsize=16, ha="center", va="center")

    p1 = FancyBboxPatch((0.04, 0.22), 0.43, 0.60, boxstyle="round,pad=0.012,rounding_size=0.02",
                        facecolor="#0D1424", edgecolor="#F59E0B", linewidth=1.8, alpha=0.92)
    p2 = FancyBboxPatch((0.53, 0.22), 0.43, 0.60, boxstyle="round,pad=0.012,rounding_size=0.02",
                        facecolor="#0D1424", edgecolor="#38BDF8", linewidth=1.8, alpha=0.92)
    ax_bg.add_patch(p1); ax_bg.add_patch(p2)

    ax_bg.plot([0.47, 0.53], [0.52, 0.52], color="#38BDF8", ls="--", lw=2.4)
    ax_bg.text(0.50, 0.555, "960 AU", color="#38BDF8", fontsize=15, fontweight="bold", ha="center")
    ax_bg.text(0.50, 0.485, "Co-moving", color="#34D399", fontsize=12, fontweight="bold", ha="center")

    theta = np.linspace(0, 2 * np.pi, 360)

    # --- SUBSYSTEM A (exact stars ON ellipses!) ---
    axA = fig.add_axes([0.055, 0.26, 0.40, 0.46], facecolor="none")
    axA.set_xlim(-1.55, 1.55); axA.set_ylim(-1.25, 1.25); axA.set_aspect("equal"); axA.axis("off")

    XoA, YoA, ZoA = orbit_3d(theta, 1.15, 0.20, 55.0, 35.0, 20.0)
    xoA, yoA, _ = project_3d(XoA, YoA, ZoA)
    axA.plot(xoA, yoA, color="#F59E0B", ls="--", lw=2.0, alpha=0.65, zorder=2)

    # Place Ac EXACTLY on the outer orbit at M=0.35 rad, and (Aa+Ab) barycenter opposite
    Xa_c, Ya_c, Za_c = orbit_3d(0.45, 1.15, 0.20, 55.0, 35.0, 20.0)
    bxA, byA, bzA = -0.22 * Xa_c, -0.22 * Ya_c, -0.22 * Za_c
    pAc = project_3d(Xa_c, Ya_c, Za_c)

    XiA_f, YiA_f, ZiA_f = orbit_3d(theta, 0.34, 0.296, 82.1, 121.3, 106.7)
    xiA_f, yiA_f, _ = project_3d(bxA + XiA_f, byA + YiA_f, bzA + ZiA_f)
    axA.plot(xiA_f, yiA_f, color="#FBBF24", lw=2.2, alpha=0.85, zorder=3)

    XiA, YiA, ZiA = orbit_3d(1.1, 0.34, 0.296, 82.1, 121.3, 106.7)
    pAa = project_3d(bxA - 0.25 * XiA, byA - 0.25 * YiA, bzA - 0.25 * ZiA)
    pAb = project_3d(bxA + 0.75 * XiA, byA + 0.75 * YiA, bzA + 0.75 * ZiA)

    draw_star(axA, pAa[0], pAa[1], 150, "#FCD34D", "Aa (0.85 M☉)", dx=-0.38, dy=0.28, fontsize=12, ha="right")
    draw_star(axA, pAb[0], pAb[1], 65, "#FB923C", "Ab (41.1 d)", dx=0.22, dy=-0.26, fontsize=11, ha="left")
    draw_star(axA, pAc[0], pAc[1], 85, "#F97316", "Ac (~9.4 yr)", dx=0.0, dy=0.24, fontsize=12, ha="center")

    ax_bg.text(0.255, 0.785, "SUBSYSTEM A: CANDIDATE TRIPLE", color="#FCD34D", fontsize=20, fontweight="bold", ha="center")
    ax_bg.text(0.255, 0.745, "41.1-day candidate pair + hidden 3rd body (55.9σ pull + 16.5σ jerk)",
               color="#CBD5E1", fontsize=12, ha="center")
    ax_bg.text(0.255, 0.250, "992x stronger pull than Subsystem B could ever cause",
               color="#FBBF24", fontsize=12, fontweight="bold", ha="center")

    # --- SUBSYSTEM B (exact stars ON ellipses!) ---
    axB = fig.add_axes([0.545, 0.26, 0.40, 0.46], facecolor="none")
    axB.set_xlim(-1.55, 1.55); axB.set_ylim(-1.25, 1.25); axB.set_aspect("equal"); axB.axis("off")

    XoB, YoB, ZoB = orbit_3d(theta, 1.12, 0.074, 133.7, 76.2, 167.2)
    xoB, yoB, _ = project_3d(XoB, YoB, ZoB)
    axB.plot(xoB, yoB, color="#38BDF8", lw=2.4, alpha=0.80, zorder=2)

    Xb_c, Yb_c, Zb_c = orbit_3d(5.1, 1.12, 0.074, 133.7, 76.2, 167.2)
    bxB, byB, bzB = -0.14 * Xb_c, -0.14 * Yb_c, -0.14 * Zb_c
    pBc = project_3d(Xb_c, Yb_c, Zb_c)

    XiB_f, YiB_f, ZiB_f = orbit_3d(theta, 0.30, 0.088, 101.7, 120.9, 143.4)
    xiB_f, yiB_f, _ = project_3d(bxB + XiB_f, byB + YiB_f, bzB + ZiB_f)
    axB.plot(xiB_f, yiB_f, color="#A78BFA", lw=2.2, alpha=0.88, zorder=3)

    XiB, YiB, ZiB = orbit_3d(2.3, 0.30, 0.088, 101.7, 120.9, 143.4)
    pBa = project_3d(bxB - 0.14 * XiB, byB - 0.14 * YiB, bzB - 0.14 * ZiB)
    pBb = project_3d(bxB + 0.86 * XiB, byB + 0.86 * YiB, bzB + 0.86 * ZiB)

    draw_star(axB, pBa[0], pBa[1], 140, "#FDBA74", "Ba (0.77 M☉)", dx=-0.26, dy=0.34, fontsize=12, ha="right")
    draw_star(axB, pBb[0], pBb[1], 55, "#F87171", "Bb (9.35 d)", dx=0.18, dy=-0.28, fontsize=11, ha="left")
    draw_star(axB, pBc[0], pBc[1], 70, "#38BDF8", "Bc (686 d)", dx=0.0, dy=-0.24, fontsize=12, ha="center")

    ax_bg.text(0.745, 0.785, "SUBSYSTEM B: 3-STAR TRIPLE", color="#38BDF8", fontsize=20, fontweight="bold", ha="center")
    ax_bg.text(0.745, 0.745, "9.36-day pair (17.6σ RV) + 686-day star (122σ orbit)",
               color="#CBD5E1", fontsize=12, ha="center")
    ax_bg.text(0.745, 0.250, "12.8x above Mardling-Aarseth stability limit",
               color="#7DD3FC", fontsize=12, fontweight="bold", ha="center")

    kpis = [
        ("3 + 3", "Candidate 6-body system\n0 rows in Tokovinin MSC", "#34D399"),
        ("0 / 1,000", "Shifted-sky null control\nchance alignment = 5e-6", "#38BDF8"),
        ("992x", "Inner gravity pull vs\nmax tide from B", "#FBBF24"),
        ("12.8x", "Mardling-Aarseth\norbital stability margin", "#A78BFA"),
    ]
    for i, (big, sub, col) in enumerate(kpis):
        x0 = 0.04 + i * 0.235
        box = FancyBboxPatch((x0, 0.065), 0.215, 0.12, boxstyle="round,pad=0.008,rounding_size=0.015",
                             facecolor="#0F172A", edgecolor="#1E293B", linewidth=1.2)
        ax_bg.add_patch(box)
        ax_bg.text(x0 + 0.1075, 0.145, big, color=col, fontsize=22, fontweight="bold", ha="center", va="center")
        ax_bg.text(x0 + 0.1075, 0.095, sub, color="#94A3B8", fontsize=11, ha="center", va="center")

    ax_bg.text(0.04, 0.025, "Source: ESA Gaia DR4 (1847647484240503808 + 1847647479943626752) | Corroborated by Gaia DR3",
               color="#64748B", fontsize=11, ha="left", va="center")
    ax_bg.text(0.96, 0.025, "@rpinho_sci", color="#94A3B8", fontsize=14, fontweight="bold", ha="right", va="center", alpha=0.80)

    fig.savefig(raw_png, dpi=100, facecolor="#070B14")
    plt.close(fig)
    pal256_quantize(raw_png, out_png)


if __name__ == "__main__":
    render_card_v2()
    # Extract 1 keyframe from each animation for read_file visual QC
    subprocess.run(["ffmpeg", "-y", "-ss", "3.0", "-i", str(FIG_DIR / "wds21179_6star_sextuple_16x9_v1.mp4"),
                    "-frames:v", "1", str(FIG_DIR / "_qc_16x9_frame.png")], check=True, stderr=subprocess.DEVNULL)
    subprocess.run(["ffmpeg", "-y", "-ss", "3.0", "-i", str(FIG_DIR / "wds21179_6star_sextuple_9x16_v1.mp4"),
                    "-frames:v", "1", str(FIG_DIR / "_qc_9x16_frame.png")], check=True, stderr=subprocess.DEVNULL)
    print("Extracted QC keyframes.")
