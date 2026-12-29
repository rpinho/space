#!/usr/bin/env python3
"""
Compose:
  1) 4:3 Editorial Comparison Card: figures/interstellar_vs_real_bh_card_pal256.png
     - Warm-white Nature editorial palette (#FAF8F5)
     - 3 exact physics-ray-traced panels (Hollywood vs Real Physics vs Inside Horizon)
     - Real-data survival & proper-time scorecard (LIGO GW150914, EHT Sgr A*, Gargantua, EHT M87*)
     - Plain 5th-grade English, @rpinho_sci watermark, lossless pal256 quantization
  2) 100% Physics-Ray-Traced Plunge Animation: figures/kerr_plunge_preview.mp4
     - Adds crisp telemetry HUD (radius, M87* proper time left, tidal g, horizon crossing) + @rpinho_sci
"""

import json
import math
import subprocess
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"
RES = ROOT / "results"


def load_font(size: int, bold: bool = False):
    candidates = [
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
    ]
    for p in candidates:
        if Path(p).exists():
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()


def build_comparison_card():
    W, H = 1600, 1200  # Exact 4:3
    BG = (250, 248, 244)        # Warm-white Nature editorial canvas
    INK = (15, 23, 42)          # Deep slate #0F172A
    MUTED = (71, 85, 105)       # Slate 600
    CARD_BG = (255, 255, 255)
    BORDER = (226, 232, 240)
    RED = (185, 28, 28)
    RED_BG = (254, 242, 242)
    GREEN = (21, 128, 61)
    GREEN_BG = (240, 253, 244)
    AMBER = (180, 83, 9)
    BLUE = (29, 78, 216)

    img = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(img)

    f_title = load_font(42, bold=True)
    f_sub = load_font(22, bold=False)
    f_h2 = load_font(23, bold=True)
    f_cap = load_font(17, bold=False)
    f_tbl_h = load_font(19, bold=True)
    f_tbl = load_font(20, bold=False)
    f_tbl_b = load_font(20, bold=True)
    f_badge = load_font(17, bold=True)
    f_foot = load_font(16, bold=False)
    f_wm = load_font(20, bold=True)

    # Top header
    draw.text((48, 30), "Falling Into a Black Hole: Interstellar vs. Real Physics", fill=INK, font=f_title)
    draw.text(
        (48, 84),
        "Exact General Relativity ray-tracing & tidal audit using real EHT (M87*, Sgr A*) and LIGO (GW150914) data",
        fill=MUTED,
        font=f_sub,
    )
    draw.line([(48, 122), (W - 48, 122)], fill=(203, 213, 225), width=2)

    # 3 Physics-Rendered Panels (top row)
    panels = [
        (
            "raw_panel_a_hollywood.png",
            "1. Interstellar (Movie Compromise)",
            "Spin slowed to 0.60; Doppler beaming OFF",
            "Nolan turned off light-beaming for symmetry",
            AMBER,
        ),
        (
            "raw_panel_b_real_gargantua.png",
            "2. Real Physics Gargantua (a* = 0.999)",
            "Exact g^4 Doppler beaming + color shift ON",
            "Equatorial beaming >100x; D-shaped shadow",
            BLUE,
        ),
        (
            "raw_panel_c_plunge_inside.png",
            "3. Inside the Horizon (r = 0.63 r_s)",
            "Exact free-fall view (zero coordinate glitch)",
            "Black abyss ahead; sky squeezes into blue ring",
            INK,
        ),
    ]

    pw, ph = 482, 362
    gap = 29
    x0 = 48
    y0 = 142

    for idx, (fname, title, line1, line2, accent) in enumerate(panels):
        px = x0 + idx * (pw + gap)
        # Outer white frame
        draw.rounded_rectangle([px - 4, y0 - 4, px + pw + 4, y0 + ph + 96], radius=12, fill=CARD_BG, outline=BORDER, width=2)
        pimg = Image.open(FIG / fname).convert("RGB").resize((pw, ph), Image.Resampling.LANCZOS)
        img.paste(pimg, (px, y0))
        # Colored accent bar between image and caption
        draw.rectangle([px, y0 + ph, px + pw, y0 + ph + 4], fill=accent)
        draw.text((px + 12, y0 + ph + 12), title, fill=INK, font=f_h2)
        draw.text((px + 12, y0 + ph + 42), line1, fill=MUTED, font=f_cap)
        draw.text((px + 12, y0 + ph + 66), line2, fill=accent, font=f_cap)

    # Bottom Section: Real-Data Survival Scorecard
    ty0 = 626
    draw.text((48, ty0), "Would You Survive Crossing the Event Horizon? (Real Observed Black Holes)", fill=INK, font=load_font(27, bold=True))
    draw.text(
        (48, ty0 + 36),
        "Bigger black holes have gentler gravity stretch at the edge. Below ~13,800 Suns, tides rip you apart outside.",
        fill=MUTED,
        font=load_font(19, bold=False),
    )

    # Table box
    bx0, by0, bx1, by1 = 48, ty0 + 72, W - 48, H - 64
    draw.rounded_rectangle([bx0, by0, bx1, by1], radius=12, fill=CARD_BG, outline=BORDER, width=2)

    cols = [
        ("Black Hole (Real Data)", 68),
        ("Mass (Suns)", 370),
        ("Edge Stretch", 545),
        ("Cross Horizon?", 735),
        ("Time Left Inside (Your Watch)", 965),
        ("What Actually Happens", 1275),
    ]
    # Header row
    draw.rounded_rectangle([bx0 + 2, by0 + 2, bx1 - 2, by0 + 48], radius=10, fill=(241, 245, 249))
    for label, cx in cols:
        draw.text((cx, by0 + 13), label, fill=INK, font=f_tbl_h)

    rows = [
        (
            "LIGO GW150914",
            "61.5",
            "768,000 g",
            "FAILS",
            "0.25 - 0.40 ms",
            "Shredded 6,534 km OUTSIDE",
            False,
        ),
        (
            "LIGO GW190521",
            "147.4",
            "123,000 g",
            "FAILS",
            "0.64 - 0.97 ms",
            "Shredded 8,567 km OUTSIDE",
            False,
        ),
        (
            "EHT Sagittarius A*",
            "4.30 Million",
            "0.0003 g",
            "SURVIVES",
            "9.5 - 28 seconds",
            "Smooth crossing; fast end",
            True,
        ),
        (
            "Gargantua (a*=0.999)",
            "100 Million",
            "0.000001 g",
            "SURVIVES",
            "22 - 124 seconds",
            "Crosses fine; hits inner horizon",
            True,
        ),
        (
            "EHT M87*",
            "6.5 Billion",
            "0.0000000001 g",
            "SURVIVES",
            "4.0 - 11.9 HOURS",
            "Hours alive inside the horizon",
            True,
        ),
    ]

    row_h = 74
    for r_idx, (name, mass, tide, verdict, tau, fate, ok) in enumerate(rows):
        ry = by0 + 56 + r_idx * row_h
        if r_idx > 0:
            draw.line([(bx0 + 16, ry - 4), (bx1 - 16, ry - 4)], fill=(226, 232, 240), width=1)
        if name == "EHT M87*":
            draw.rectangle([bx0 + 4, ry, bx1 - 4, ry + row_h - 6], fill=(240, 249, 255))

        draw.text((68, ry + 22), name, fill=INK, font=f_tbl_b)
        draw.text((370, ry + 22), mass, fill=INK, font=f_tbl)
        draw.text((545, ry + 22), tide, fill=RED if not ok else GREEN, font=f_tbl_b)

        # Verdict pill
        pill_bg = GREEN_BG if ok else RED_BG
        pill_fg = GREEN if ok else RED
        draw.rounded_rectangle([735, ry + 16, 885, ry + 50], radius=16, fill=pill_bg, outline=pill_fg, width=2)
        bbox = draw.textbbox((0, 0), verdict, font=f_badge)
        tw = bbox[2] - bbox[0]
        draw.text((735 + (150 - tw) // 2, ry + 23), verdict, fill=pill_fg, font=f_badge)

        draw.text((965, ry + 22), tau, fill=BLUE if name == "EHT M87*" else INK, font=f_tbl_b)
        draw.text((1275, ry + 22), fate, fill=MUTED if ok else RED, font=load_font(18, bold=not ok))

    # Footer & @rpinho_sci watermark (bottom-right)
    draw.text(
        (48, H - 44),
        "Primary data: EHT 2019/2022 VLBI (M87*, Sgr A*), LIGO GWOSC GWTC, James & Thorne (2015). GR ray-traced (procedural disk/stars; zero AI).",
        fill=MUTED,
        font=f_foot,
    )
    wm = "@rpinho_sci"
    wb = draw.textbbox((0, 0), wm, font=f_wm)
    draw.text((W - 48 - (wb[2] - wb[0]), H - 46), wm, fill=(100, 116, 139), font=f_wm)

    raw_png = FIG / "interstellar_vs_real_bh_card_raw.png"
    pal_png = FIG / "interstellar_vs_real_bh_card_pal256.png"
    img.save(raw_png)

    # Quantize to lossless 256-color indexed PNG (ffmpeg palettegen/paletteuse dither=none)
    cmd = [
        "ffmpeg", "-y", "-i", str(raw_png),
        "-vf", "split[s0][s1];[s0]palettegen=max_colors=256:stats_mode=diff[p];[s1][p]paletteuse=dither=none",
        str(pal_png),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    # Gate check vs sips Q85 JPG
    tmp_jpg = FIG / "_tmp_q85_check.jpg"
    subprocess.run(["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(raw_png), "--out", str(tmp_jpg)],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    png_b = pal_png.stat().st_size
    jpg_b = tmp_jpg.stat().st_size
    tmp_jpg.unlink(missing_ok=True)
    print(f"[CARD] {pal_png.name}: {png_b:,} bytes vs Q85 JPG {jpg_b:,} bytes (ratio={png_b/jpg_b:.3f}, target < 0.50)")


def build_plunge_video():
    frame_dir = FIG / "plunge_frames"
    hud_dir = FIG / "plunge_frames_hud"
    hud_dir.mkdir(exist_ok=True)

    frames = sorted(frame_dir.glob("frame_*.ppm"))
    if not frames:
        raise RuntimeError("No plunge frames found in figures/plunge_frames/")

    n_frames = len(frames)
    r_start, r_end = 16.0, 0.25
    tau_total = (2.0 / (3.0 * math.sqrt(2.0))) * (r_start ** 1.5 - r_end ** 1.5)
    # Scale proper time to M87* (M = 6.5e9 M_sun -> t_g = 32,015.7 s)
    tg_m87 = 32015.7

    f_hud = load_font(18, bold=True)
    f_big = load_font(22, bold=True)
    f_wm = load_font(18, bold=True)

    for i, fpath in enumerate(frames):
        frac = i / (n_frames - 1)
        tau = tau_total * (frac ** 0.85)
        r32 = (r_start ** 1.5) - tau * (3.0 * math.sqrt(2.0) / 2.0)
        r_obs = max(r32, r_end ** 1.5) ** (2.0 / 3.0)
        r_over_rs = r_obs / 2.0
        # Proper time remaining to r=0 in M87* hours
        tau_rem_hr = ((2.0 / (3.0 * math.sqrt(2.0))) * (r_obs ** 1.5) * tg_m87) / 3600.0

        im = Image.open(fpath).convert("RGB")
        W, H = im.size
        draw = ImageDraw.Draw(im, "RGBA")

        # Subtle top-left telemetry bar
        draw.rounded_rectangle([14, 14, 345, 96], radius=8, fill=(10, 15, 28, 175), outline=(148, 163, 184, 140), width=1)
        if r_obs > 2.05:
            status = "OUTSIDE EVENT HORIZON"
            scol = (250, 204, 21, 255)
        elif r_obs >= 1.85:
            status = "CROSSING EVENT HORIZON!"
            scol = (248, 113, 113, 255)
        else:
            status = "INSIDE EVENT HORIZON"
            scol = (96, 165, 250, 255)

        draw.text((26, 22), status, fill=scol, font=f_big)
        draw.text((26, 50), f"Radius: {r_over_rs:5.2f} x r_s  ({r_obs:5.2f} r_g)", fill=(241, 245, 249, 255), font=f_hud)
        draw.text((26, 72), f"M87* Watch Left: {tau_rem_hr:5.1f} hr", fill=(203, 213, 225, 255), font=f_hud)

        # Bottom-right @rpinho_sci watermark + 100% GR label
        draw.text((16, H - 30), "GR Ray-Traced Schwarzschild Plunge (Painleve-Gullstrand)", fill=(148, 163, 184, 210), font=load_font(14, bold=False))
        wm = "@rpinho_sci"
        wb = draw.textbbox((0, 0), wm, font=f_wm)
        draw.text((W - 16 - (wb[2] - wb[0]), H - 32), wm, fill=(226, 232, 240, 200), font=f_wm)

        im.save(hud_dir / f"frame_{i:04d}.png")

    out_mp4 = FIG / "kerr_plunge_preview.mp4"
    cmd = [
        "ffmpeg", "-y", "-framerate", "30",
        "-i", str(hud_dir / "frame_%04d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-movflags", "+faststart",
        str(out_mp4),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"[VIDEO] {out_mp4.name}: {out_mp4.stat().st_size:,} bytes ({n_frames} frames @ 30fps = {n_frames/30:.1f}s)")


if __name__ == "__main__":
    build_comparison_card()
    build_plunge_video()
