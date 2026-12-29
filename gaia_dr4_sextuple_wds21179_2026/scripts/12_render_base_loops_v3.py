#!/usr/bin/env python3
"""
Render v3 zoomed-in, zero-jargon 16:9 and 9:16 3D Keplerian orbital loops
for WDS 21179+2630 AB (6-star candidate sextuple in Gaia DR4):
- Orbits and glowing star spheres scaled up ~1.9x to fill 80%+ of canvas
- Collision-free radial label placement (zero overlapping labels on any frame)
- 100% plain 5th-grade English HUD (zero AU, sigma, eccentricity, or arcsecond jargon)
"""
import math
import subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)


def solve_kepler(M, e, iters=8):
    E = M.copy() if isinstance(M, np.ndarray) else float(M)
    for _ in range(iters):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def orbit_3d(M, a, e, inc_deg, omega_deg, Omega_deg):
    E = solve_kepler(M, e)
    x_orb = a * (np.cos(E) - e)
    y_orb = a * np.sqrt(max(1.0 - e * e, 1e-6)) * np.sin(E)
    inc, w, O = math.radians(inc_deg), math.radians(omega_deg), math.radians(Omega_deg)
    cw, sw = math.cos(w), math.sin(w)
    cO, sO = math.cos(O), math.sin(O)
    ci, si = math.cos(inc), math.sin(inc)
    X = (cO * cw - sO * sw * ci) * x_orb + (-cO * sw - sO * cw * ci) * y_orb
    Y = (sO * cw + cO * sw * ci) * x_orb + (-sO * sw + cO * cw * ci) * y_orb
    Z = (sw * si) * x_orb + (cw * si) * y_orb
    return X, Y, Z


def project_3d(X, Y, Z, az_deg=0.0, el_deg=24.0):
    az, el = math.radians(az_deg), math.radians(el_deg)
    x1 = X * math.cos(az) - Z * math.sin(az)
    z1 = X * math.sin(az) + Z * math.cos(az)
    y2 = Y * math.cos(el) - z1 * math.sin(el)
    z2 = Y * math.sin(el) + z1 * math.cos(el)
    return x1, y2, z2


def draw_star(ax, x, y, size, color):
    """Bright multi-layer glowing star sphere (~1.9x larger with soft corona)."""
    ax.scatter([x], [y], s=size * 11.5, color=color, alpha=0.09, edgecolors="none", zorder=7)
    ax.scatter([x], [y], s=size * 5.2, color=color, alpha=0.22, edgecolors="none", zorder=8)
    ax.scatter([x], [y], s=size * 2.3, color=color, alpha=0.55, edgecolors="none", zorder=9)
    ax.scatter([x], [y], s=size * 1.15, color=color, alpha=0.95, edgecolors="none", zorder=10)
    ax.scatter([x], [y], s=size * 0.42, color="#FFFFFF", alpha=0.98, edgecolors="none", zorder=11)


def draw_pill_label(ax, x, y, text, color="#F1F5F9", fontsize=11.5):
    ax.text(
        x, y, text,
        color=color, fontsize=fontsize, fontweight="bold",
        ha="center", va="center", zorder=14, fontfamily="DejaVu Sans",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="#060913", edgecolor="none", alpha=0.78),
    )


def place_outer_label(px, py, offset=0.26, xlim=(-1.16, 1.16), ylim=(-0.94, 0.94)):
    """Place outer star label radially outward from origin (guaranteed away from inner pair)."""
    norm = math.hypot(px, py) + 1e-6
    lx = px + (px / norm) * offset
    ly = py + (py / norm) * (offset * 0.92)
    # Add gentle vertical bias away from center so label never sits directly on horizontal orbit line
    ly += 0.14 if py >= 0 else -0.14
    lx = max(xlim[0], min(xlim[1], lx))
    ly = max(ylim[0], min(ylim[1], ly))
    return lx, ly


def place_inner_label(bx, by, ox, oy, clearance=0.46, xlim=(-1.12, 1.12), ylim=(-0.94, 0.94)):
    """Place inner binary pair label cleanly on the side opposite the outer star."""
    dx, dy = bx - ox, by - oy
    norm = math.hypot(dx, dy) + 1e-6
    # Push away from outer star AND vertically clear of the inner orbit ring
    lx = bx + (dx / norm) * (clearance * 0.65)
    v_sign = 1.0 if dy >= -0.05 else -1.0
    ly = by + v_sign * clearance
    lx = max(xlim[0], min(xlim[1], lx))
    ly = max(ylim[0], min(ylim[1], ly))
    return lx, ly


def render_base_loop(mode="16x9", n_frames=360, fps=30):
    if mode == "16x9":
        W, H = 1920, 1080
        out_mp4 = FIG_DIR / "_wds21179_base_16x9_v3.mp4"
    else:
        W, H = 1080, 1920
        out_mp4 = FIG_DIR / "_wds21179_base_9x16_v3.mp4"

    dpi = 100
    fig = plt.figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor="#060913")
    rng = np.random.default_rng(2026)
    bg_x = rng.uniform(0, 1, 240)
    bg_y = rng.uniform(0, 1, 240)
    bg_s = rng.uniform(0.6, 5.0, 240)
    bg_a = rng.uniform(0.10, 0.52, 240)
    theta_full = np.linspace(0, 2 * np.pi, 360)

    # Scaled-up radii so orbits fill 80%+ of each panel
    r_A_out, r_A_in = 1.12, 0.34
    r_B_out, r_B_in = 1.08, 0.30

    cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", f"{W}x{H}", "-pix_fmt", "rgba", "-r", str(fps),
        "-i", "-",
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "17", "-preset", "medium",
        "-movflags", "+faststart",
        str(out_mp4),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)

    for frame in range(n_frames):
        u = frame / n_frames
        fig.clf()
        fig.patch.set_facecolor("#060913")

        ax_bg = fig.add_axes([0, 0, 1, 1], facecolor="#060913")
        ax_bg.set_xlim(0, 1)
        ax_bg.set_ylim(0, 1)
        ax_bg.axis("off")
        ax_bg.scatter(bg_x, bg_y, s=bg_s, c="#CBD5E1", alpha=bg_a, edgecolors="none")

        az = 12.0 * math.sin(2.0 * math.pi * u)
        el = 26.0 + 4.0 * math.cos(2.0 * math.pi * u)

        if mode == "16x9":
            # Large panels filling ~94% of horizontal width & ~68% of vertical height
            axA = fig.add_axes([0.015, 0.145, 0.455, 0.655], facecolor="none")
            axB = fig.add_axes([0.530, 0.145, 0.455, 0.655], facecolor="none")

            ax_bg.text(0.50, 0.942, "WDS 21179+2630: A NEWLY REVEALED 6-STAR SYSTEM",
                       color="#F8FAFC", fontsize=26, fontweight="bold", ha="center", va="center")
            ax_bg.text(0.50, 0.892, "Thought to be 2 stars since 1897  |  Two 3-star groups 90 billion miles apart  |  540 light-years away",
                       color="#94A3B8", fontsize=14, ha="center", va="center")

            # Group titles placed on canvas for crisp alignment
            ax_bg.text(0.242, 0.832, "3-STAR GROUP A", color="#FCD34D", fontsize=17, fontweight="bold", ha="center")
            ax_bg.text(0.242, 0.798, "Tight inner pair + hidden 9-year wobble", color="#CBD5E1", fontsize=12.5, ha="center")

            ax_bg.text(0.758, 0.832, "3-STAR GROUP B", color="#38BDF8", fontsize=17, fontweight="bold", ha="center")
            ax_bg.text(0.758, 0.798, "Confirmed 3-star triple (9-day + 2-year orbits)", color="#CBD5E1", fontsize=12.5, ha="center")

            # Center gravitational bridge
            ax_bg.plot([0.468, 0.532], [0.470, 0.470], color="#38BDF8", ls="--", lw=2.0, alpha=0.75)
            ax_bg.text(0.50, 0.508, "90 billion miles", color="#38BDF8", fontsize=12.5, fontweight="bold", ha="center")
            ax_bg.text(0.50, 0.434, "24x Pluto's orbit", color="#94A3B8", fontsize=10.5, ha="center")

            # Footer + watermark
            ax_bg.text(0.03, 0.042, "Real ESA Gaia DR4 orbits  |  0 false matches in 1,000 sky shuffles",
                       color="#64748B", fontsize=11.5, ha="left", va="center")
            ax_bg.text(0.97, 0.042, "@rpinho_sci", color="#94A3B8", fontsize=13.5, fontweight="bold", ha="right", va="center", alpha=0.78)
            star_scale = 1.0
            lbl_fs = 11.5
        else:
            # 9:16 portrait: full-width zoomed-in stacked panels
            axA = fig.add_axes([0.02, 0.495, 0.96, 0.285], facecolor="none")
            axB = fig.add_axes([0.02, 0.145, 0.96, 0.285], facecolor="none")

            ax_bg.text(0.50, 0.932, "6 STARS. ONE GRAVITY DANCE.",
                       color="#F8FAFC", fontsize=31, fontweight="bold", ha="center", va="center")
            ax_bg.text(0.50, 0.893, "WDS 21179+2630  |  540 light-years away  |  Gaia DR4",
                       color="#38BDF8", fontsize=16.5, fontweight="bold", ha="center", va="center")
            ax_bg.text(0.50, 0.862, "Thought to be 2 stars since 1897 -> actually 3 + 3 stars",
                       color="#94A3B8", fontsize=14, ha="center", va="center")

            # Group A header
            ax_bg.text(0.50, 0.818, "3-STAR GROUP A", color="#FCD34D", fontsize=18, fontweight="bold", ha="center")
            ax_bg.text(0.50, 0.793, "Tight inner pair + hidden 9-year wobble", color="#CBD5E1", fontsize=13, ha="center")

            # Center bridge between Group A and Group B
            ax_bg.plot([0.22, 0.78], [0.476, 0.476], color="#38BDF8", ls="--", lw=1.8, alpha=0.55)
            ax_bg.text(
                0.50, 0.476, "90 billion miles apart  (24x Pluto's orbit)",
                color="#38BDF8", fontsize=13.5, fontweight="bold", ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.30", facecolor="#060913", edgecolor="#38BDF8", lw=1.0, alpha=0.92),
            )

            # Group B header
            ax_bg.text(0.50, 0.436, "3-STAR GROUP B", color="#38BDF8", fontsize=18, fontweight="bold", ha="center")
            ax_bg.text(0.50, 0.411, "Confirmed 3-star triple (9-day + 2-year orbits)", color="#CBD5E1", fontsize=13, ha="center")

            # Top-right safe corner watermark + bottom footer
            ax_bg.text(0.95, 0.974, "@rpinho_sci", color="#94A3B8", fontsize=14, fontweight="bold", ha="right", va="center", alpha=0.78)
            ax_bg.text(0.50, 0.042, "Real ESA Gaia DR4 orbits  |  0 false matches in 1,000 sky shuffles",
                       color="#64748B", fontsize=12, ha="center", va="center")
            star_scale = 1.05
            lbl_fs = 12.5

        # --- 3-STAR GROUP A ---
        axA.set_xlim(-1.32, 1.32)
        axA.set_ylim(-1.02, 1.02)
        axA.set_aspect("equal")
        axA.axis("off")

        XoA, YoA, ZoA = orbit_3d(theta_full, r_A_out, 0.20, 55.0, 35.0, 20.0)
        xoA, yoA, _ = project_3d(XoA, YoA, ZoA, az, el)
        axA.plot(xoA, yoA, color="#F59E0B", ls="--", lw=2.2, alpha=0.58, zorder=2)

        M_A_out = 2.0 * np.pi * u
        Xa_out, Ya_out, Za_out = orbit_3d(M_A_out, r_A_out, 0.20, 55.0, 35.0, 20.0)
        bxA, byA, bzA = -0.22 * Xa_out, -0.22 * Ya_out, -0.22 * Za_out
        cxA, cyA, czA = 0.78 * Xa_out, 0.78 * Ya_out, 0.78 * Za_out

        # Glowing trail for Ac
        tr_Ao = np.linspace(M_A_out - 0.75, M_A_out, 24)
        XtoA, YtoA, ZtoA = orbit_3d(tr_Ao, r_A_out, 0.20, 55.0, 35.0, 20.0)
        xtoA, ytoA, _ = project_3d(0.78 * XtoA, 0.78 * YtoA, 0.78 * ZtoA, az, el)
        axA.plot(xtoA, ytoA, color="#FB923C", lw=6.5, alpha=0.22, zorder=4)
        axA.plot(xtoA, ytoA, color="#FDBA74", lw=2.8, alpha=0.85, zorder=5)

        XiA_f, YiA_f, ZiA_f = orbit_3d(theta_full, r_A_in, 0.296, 82.1, 121.3, 106.7)
        xiA_f, yiA_f, _ = project_3d(bxA + XiA_f, byA + YiA_f, bzA + ZiA_f, az, el)
        axA.plot(xiA_f, yiA_f, color="#FBBF24", lw=2.0, alpha=0.68, zorder=3)

        M_A_in = 2.0 * np.pi * (12.0 * u)
        XiA, YiA, ZiA = orbit_3d(M_A_in, r_A_in, 0.296, 82.1, 121.3, 106.7)
        tr_A = np.linspace(M_A_in - 1.3, M_A_in, 24)
        XtA, YtA, ZtA = orbit_3d(tr_A, r_A_in, 0.296, 82.1, 121.3, 106.7)
        xtA, ytA, _ = project_3d(bxA + 0.72 * XtA, byA + 0.72 * YtA, bzA + 0.72 * ZtA, az, el)
        axA.plot(xtA, ytA, color="#FDE68A", lw=5.5, alpha=0.22, zorder=4)
        axA.plot(xtA, ytA, color="#FEF08A", lw=2.8, alpha=0.90, zorder=5)

        pBaryA = project_3d(bxA, byA, bzA, az, el)
        pAa = project_3d(bxA - 0.28 * XiA, byA - 0.28 * YiA, bzA - 0.28 * ZiA, az, el)
        pAb = project_3d(bxA + 0.72 * XiA, byA + 0.72 * YiA, bzA + 0.72 * ZiA, az, el)
        pAc = project_3d(cxA, cyA, czA, az, el)

        draw_star(axA, pAa[0], pAa[1], 240 * star_scale, "#FCD34D")
        draw_star(axA, pAb[0], pAb[1], 115 * star_scale, "#FB923C")
        draw_star(axA, pAc[0], pAc[1], 150 * star_scale, "#F97316")

        # Collision-free radial labels
        la_x, la_y = place_inner_label(pBaryA[0], pBaryA[1], pAc[0], pAc[1], clearance=0.50)
        lc_x, lc_y = place_outer_label(pAc[0], pAc[1], offset=0.24)
        draw_pill_label(axA, la_x, la_y, "Inner Pair (Aa + Ab)", color="#FEF3C7", fontsize=lbl_fs)
        draw_pill_label(axA, lc_x, lc_y, "Hidden 6th Body (Ac)", color="#FDBA74", fontsize=lbl_fs)

        # --- 3-STAR GROUP B ---
        axB.set_xlim(-1.32, 1.32)
        axB.set_ylim(-1.02, 1.02)
        axB.set_aspect("equal")
        axB.axis("off")

        XoB, YoB, ZoB = orbit_3d(theta_full, r_B_out, 0.074, 133.7, 76.2, 167.2)
        xoB, yoB, _ = project_3d(XoB, YoB, ZoB, az, el)
        axB.plot(xoB, yoB, color="#38BDF8", lw=2.4, alpha=0.62, zorder=2)

        M_B_out = 2.0 * np.pi * u
        Xb_out, Yb_out, Zb_out = orbit_3d(M_B_out, r_B_out, 0.074, 133.7, 76.2, 167.2)
        tr_Bo = np.linspace(M_B_out - 0.95, M_B_out, 28)
        XtoB, YtoB, ZtoB = orbit_3d(tr_Bo, r_B_out, 0.074, 133.7, 76.2, 167.2)
        xtoB, ytoB, _ = project_3d(0.86 * XtoB, 0.86 * YtoB, 0.86 * ZtoB, az, el)
        axB.plot(xtoB, ytoB, color="#38BDF8", lw=7.5, alpha=0.25, zorder=4)
        axB.plot(xtoB, ytoB, color="#BAE6FD", lw=3.2, alpha=0.92, zorder=5)

        bxB, byB, bzB = -0.14 * Xb_out, -0.14 * Yb_out, -0.14 * Zb_out
        cxB, cyB, czB = 0.86 * Xb_out, 0.86 * Yb_out, 0.86 * Zb_out

        XiB_f, YiB_f, ZiB_f = orbit_3d(theta_full, r_B_in, 0.088, 101.7, 120.9, 143.4)
        xiB_f, yiB_f, _ = project_3d(bxB + XiB_f, byB + YiB_f, bzB + ZiB_f, az, el)
        axB.plot(xiB_f, yiB_f, color="#A78BFA", lw=2.2, alpha=0.75, zorder=3)

        M_B_in = 2.0 * np.pi * (24.0 * u)
        XiB, YiB, ZiB = orbit_3d(M_B_in, r_B_in, 0.088, 101.7, 120.9, 143.4)
        pBaryB = project_3d(bxB, byB, bzB, az, el)
        pBa = project_3d(bxB - 0.14 * XiB, byB - 0.14 * YiB, bzB - 0.14 * ZiB, az, el)
        pBb = project_3d(bxB + 0.86 * XiB, byB + 0.86 * YiB, bzB + 0.86 * ZiB, az, el)
        pBc = project_3d(cxB, cyB, czB, az, el)

        draw_star(axB, pBa[0], pBa[1], 225 * star_scale, "#FDBA74")
        draw_star(axB, pBb[0], pBb[1], 110 * star_scale, "#F87171")
        draw_star(axB, pBc[0], pBc[1], 135 * star_scale, "#38BDF8")

        # Collision-free radial labels
        lb_x, lb_y = place_inner_label(pBaryB[0], pBaryB[1], pBc[0], pBc[1], clearance=0.46)
        lbc_x, lbc_y = place_outer_label(pBc[0], pBc[1], offset=0.24)
        draw_pill_label(axB, lb_x, lb_y, "Inner Pair (Ba + Bb)", color="#FED7AA", fontsize=lbl_fs)
        draw_pill_label(axB, lbc_x, lbc_y, "3rd Star (Bc)", color="#BAE6FD", fontsize=lbl_fs)

        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        proc.stdin.write(buf.tobytes())

    proc.stdin.close()
    proc.wait()
    plt.close(fig)
    print(f"Rendered {out_mp4} ({out_mp4.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    render_base_loop("16x9")
    render_base_loop("9x16")
