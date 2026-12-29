#!/usr/bin/env python3
"""
Render 100% real-pixel NASA Roman Space Telescope Program 1400 Wave 2 cinema videos:
  1) figures/roman_program1400_wave2_cinema_16x9.mp4  (1920x1080, 30fps, 27.00s, Charon VO + ambient bed)
  2) figures/roman_program1400_wave2_cinema_9x16.mp4  (1080x1920, 30fps, 27.00s, full-bleed >=95% fill)
  3) figures/roman_wave2_lrd_blink_loop_16x9.mp4      (1920x1080, 30fps, 12.00s, seamless silent loop)

Zero AI b-roll. Every astronomical pixel comes directly from STScI MAST Roman Program 1400 ASDF coadds.
"""
from __future__ import annotations

import json
import math
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
ASSETS = ROOT / "video_work/assets"
WORK = ROOT / "video_work"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

FPS = 30
AUDIO_M4A = WORK / "audio_final.m4a"
FONT_AVENIR = "/System/Library/Fonts/Avenir Next.ttc"
FONT_MONO = "/System/Library/Fonts/Menlo.ttc"

# Exact captions synced verbatim to vo_trimmed.srt (27.003s)
CAPTIONS = [
    (0.05, 6.00, "I scanned 132,285 objects in NASA's brand-new Roman Space Telescope"),
    (6.05, 9.68, "images and found 11 tiny red dots hiding in deep space."),
    (9.75, 11.82, "In shorter light, they almost vanish."),
    (11.88, 14.45, "In deeper infrared, they blaze bright red."),
    (14.52, 18.00, "Unlike normal stars, every dot was checked pixel by pixel."),
    (18.08, 20.80, "One sharp glitch failed the test and got thrown out."),
    (20.92, 24.55, "As a bonus, the same images caught an icy Kuiper Belt object drifting"),
    (24.58, 26.98, "past background stars over 82 hours."),
]

_FONTS: dict[tuple[str, int], ImageFont.FreeTypeFont] = {}
_CACHE: dict[str, Image.Image] = {}
_META: dict = {}


def get_font(weight: str, size: int) -> ImageFont.FreeTypeFont:
    key = (weight, size)
    if key not in _FONTS:
        if weight == "mono":
            _FONTS[key] = ImageFont.truetype(FONT_MONO, size, index=0)
        else:
            idx = {"bold": 0, "demi": 2, "medium": 5, "regular": 7}[weight]
            _FONTS[key] = ImageFont.truetype(FONT_AVENIR, size, index=idx)
    return _FONTS[key]


def clamp(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return lo if x < lo else (hi if x > hi else x)


def smoothstep(x: float) -> float:
    x = clamp(x)
    return x * x * (3.0 - 2.0 * x)


def ease_in_out_cubic(x: float) -> float:
    x = clamp(x)
    return 4 * x * x * x if x < 0.5 else 1 - ((-2 * x + 2) ** 3) / 2


def load_assets():
    global _META
    if _CACHE:
        return
    _META = json.loads((ASSETS / "assets_meta.json").read_text(encoding="utf-8"))
    _CACHE["wf"] = Image.open(ASSETS / "widefield_x47y38_rgb.png").convert("RGB")
    for lid in ["W2-LRD-01", "W2-LRD-02", "W2-LRD-03", "W2-LRD-04", "W2-LRD-08", "NORMAL-STAR"]:
        for suffix in ["rgb", "f087", "f146", "f213"]:
            _CACHE[f"{lid}_{suffix}"] = Image.open(ASSETS / f"{lid}_{suffix}.png").convert("RGB")
    for ep in _META["kbo"]["epochs"]:
        _CACHE[f"kbo_{ep['idx']}"] = Image.open(ep["file"]).convert("RGB")


def crop_zoom(img: Image.Image, cx: float, cy: float, half_w: float, half_h: float, out_w: int, out_h: int) -> Image.Image:
    W, H = img.size
    x0 = clamp(cx - half_w, 0, W - 2)
    y0 = clamp(cy - half_h, 0, H - 2)
    x1 = clamp(cx + half_w, x0 + 2, W)
    y1 = clamp(cy + half_h, y0 + 2, H)
    return img.crop((x0, y0, x1, y1)).resize((out_w, out_h), Image.Resampling.BICUBIC)


def zoom_cutout(img: Image.Image, zoom: float, out_w: int, out_h: int) -> Image.Image:
    W, H = img.size
    cx, cy = W / 2.0, H / 2.0
    aspect = out_w / out_h
    if aspect >= 1.0:
        half_h = (H / 2.0) / zoom
        half_w = min(W / 2.0, half_h * aspect)
        half_h = half_w / aspect
    else:
        half_w = (W / 2.0) / zoom
        half_h = min(H / 2.0, half_w / aspect)
        half_w = half_h * aspect
    return crop_zoom(img, cx, cy, half_w, half_h, out_w, out_h)


def blend_imgs(a: Image.Image, b: Image.Image, alpha: float) -> Image.Image:
    alpha = clamp(alpha)
    if alpha <= 0.0:
        return a
    if alpha >= 1.0:
        return b
    return Image.blend(a, b, alpha)


def draw_reticle(draw: ImageDraw.ImageDraw, cx: int, cy: int, r: int, color: tuple, width: int = 3, gap: int = 10):
    draw.ellipse([cx - r, cy - r, cx + r, cy + r], outline=color, width=width)
    # 4 crisp corner ticks
    tlen = max(10, int(r * 0.35))
    draw.line([cx - r - tlen, cy, cx - r - gap // 2, cy], fill=color, width=width)
    draw.line([cx + r + gap // 2, cy, cx + r + tlen, cy], fill=color, width=width)
    draw.line([cx, cy - r - tlen, cx, cy - r - gap // 2], fill=color, width=width)
    draw.line([cx, cy + r + gap // 2, cx, cy + r + tlen], fill=color, width=width)


def draw_watermark(draw: ImageDraw.ImageDraw, W: int, H: int, is_vertical: bool):
    f = get_font("demi", 26 if not is_vertical else 28)
    txt = "@rpinho_sci"
    bb = draw.textbbox((0, 0), txt, font=f)
    tw, th = bb[2] - bb[0], bb[3] - bb[1]
    if is_vertical:
        # Top-right safe corner on 9:16
        x, y = W - tw - 36, 44
    else:
        # Bottom-right on 16:9
        x, y = W - tw - 36, H - th - 28
    draw.text((x + 2, y + 2), txt, fill=(0, 0, 0, 170), font=f)
    draw.text((x, y), txt, fill=(248, 250, 252, 200), font=f)


def draw_hud_header(draw: ImageDraw.ImageDraw, W: int, title: str, subtitle: str, is_vertical: bool, accent=(239, 68, 68, 255)):
    pad_x = 40 if not is_vertical else 38
    y0 = 32 if not is_vertical else 96
    f_sub = get_font("mono", 20 if not is_vertical else 22)
    f_tit = get_font("bold", 34 if not is_vertical else 40)

    # Dark translucent pill backing
    tw1 = draw.textbbox((0, 0), subtitle, font=f_sub)[2]
    tw2 = draw.textbbox((0, 0), title, font=f_tit)[2]
    bw = min(W - 2 * pad_x, max(tw1, tw2) + 46)
    bh = (86 if not is_vertical else 98)
    draw.rounded_rectangle([pad_x - 16, y0 - 12, pad_x - 16 + bw, y0 - 12 + bh],
                           radius=14, fill=(6, 10, 20, 185), outline=(148, 163, 184, 75), width=2)
    # Accent bar on left
    draw.rounded_rectangle([pad_x - 16, y0 - 12, pad_x - 8, y0 - 12 + bh], radius=4, fill=accent)
    draw.text((pad_x + 8, y0), subtitle, fill=(148, 163, 184, 240), font=f_sub)
    draw.text((pad_x + 8, y0 + (28 if not is_vertical else 32)), title, fill=(248, 250, 252, 255), font=f_tit)


def active_caption(t: float) -> str:
    for a, b, txt in CAPTIONS:
        if a <= t <= b:
            return txt
    return ""


def draw_caption(draw: ImageDraw.ImageDraw, W: int, H: int, txt: str, is_vertical: bool):
    if not txt:
        return
    size = 38 if not is_vertical else 44
    f = get_font("bold", size)
    max_w = int(W * 0.86)
    words = txt.split()
    lines = []
    cur = ""
    for w in words:
        test = (cur + " " + w).strip()
        if draw.textbbox((0, 0), test, font=f)[2] <= max_w or not cur:
            cur = test
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)

    line_h = int(size * 1.24)
    total_h = len(lines) * line_h
    pad_x, pad_y = 28, 14
    max_lw = max(draw.textbbox((0, 0), ln, font=f)[2] for ln in lines)
    y_base = (H - total_h - 68) if not is_vertical else (H - total_h - 240)
    bx0 = (W - max_lw) // 2 - pad_x
    bx1 = (W + max_lw) // 2 + pad_x
    by0 = y_base - pad_y
    by1 = y_base + total_h + pad_y - 4
    draw.rounded_rectangle([bx0, by0, bx1, by1], radius=16, fill=(7, 11, 22, 210), outline=(148, 163, 184, 90), width=2)
    for i, ln in enumerate(lines):
        lw = draw.textbbox((0, 0), ln, font=f)[2]
        draw.text(((W - lw) // 2, y_base + i * line_h), ln, fill=(248, 250, 252, 255), font=f)


def render_main_frame(args: tuple[int, int, int, float, bool]) -> bytes:
    """Render one frame of the 27.00s main cinema video (16:9 or 9:16)."""
    load_assets()
    fidx, W, H, t, is_vertical = args
    img = Image.new("RGB", (W, H), (5, 8, 16))

    # =========================================================================
    # SHOT 1 & 2 (0.00s - 9.70s): Continuous Zoom from Real Roman Starfield into W2-LRD-02
    # =========================================================================
    if t < 9.70:
        wf = _CACHE["wf"]
        wf_w, wf_h = wf.size
        cx, cy = wf_w / 2.0, wf_h / 2.0
        # Smooth exponential zoom from 1.0x (full 2.2' starfield) -> 16.0x (8.5" close-up on W2-LRD-02)
        if t < 5.5:
            u = ease_in_out_cubic(t / 5.5)
            zoom = 1.0 * (2.0 ** u)
        else:
            u = ease_in_out_cubic((t - 5.5) / 4.2)
            zoom = 2.0 * (5.2 ** u)  # reaches crisp ~10.4x!

        aspect = W / H
        if aspect >= 1.0:
            half_w = (wf_w / 2.0) / zoom
            half_h = half_w / aspect
        else:
            half_h = (wf_h / 2.0) / zoom
            half_w = half_h * aspect
        img = crop_zoom(wf, cx, cy, half_w, half_h, W, H)
        draw = ImageDraw.Draw(img, "RGBA")

        if t < 6.0:
            draw_hud_header(
                draw, W,
                "NASA Roman Space Telescope",
                "PROGRAM 1400 • 60 SKYCELLS • 132,285 OBJECTS • REAL PIXELS",
                is_vertical,
                accent=(56, 189, 248, 255),
            )
        else:
            # Target lock onto W2-LRD-02
            alpha = smoothstep((t - 6.0) / 0.8)
            pulse = 1.0 + 0.08 * math.sin((t - 6.0) * 6.0)
            rad = int((46 if not is_vertical else 58) * pulse)
            col = (248, 81, 73, int(240 * alpha))
            draw_reticle(draw, W // 2, H // 2, rad, col, width=4)
            draw_hud_header(
                draw, W,
                "11 Tiny Red Dots Found (W2-LRD-02)",
                "TRUE 3-BAND INFRARED RGB • F087 / F146 / F213 • REAL PIXELS",
                is_vertical,
                accent=(239, 68, 68, 255),
            )
            # Small badge next to target
            if alpha > 0.2:
                f_b = get_font("mono", 22 if not is_vertical else 24)
                lbl = "W2-LRD-02  |  1 OF 11 VERIFIED"
                lw = draw.textbbox((0, 0), lbl, font=f_b)[2]
                tx = W // 2 - lw // 2
                ty = H // 2 + rad + 22
                draw.rounded_rectangle([tx - 14, ty - 8, tx + lw + 14, ty + 34], radius=10,
                                       fill=(12, 16, 28, int(215 * alpha)), outline=(239, 68, 68, int(220 * alpha)), width=2)
                draw.text((tx, ty), lbl, fill=(254, 202, 202, int(255 * alpha)), font=f_b)

    # =========================================================================
    # SHOT 3 (9.70s - 14.50s): Side-by-Side Blink Reveal (0.87 um -> 2.13 um)
    #   W2-LRD-04 (F087 dropout -> blazing red dot) vs Normal Field Star
    # =========================================================================
    elif t < 14.50:
        u = (t - 9.70) / 4.80  # 0..1
        # First half (9.70 - 11.85): 0.87 um (F087) -> LRD vanishes, star bright
        # Transition (11.85 - 12.65): smooth crossfade to 2.13 um (F213)
        # Late (13.30 - 14.50): blend into vivid 3-band RGB
        p_f213 = smoothstep((t - 11.75) / 0.85)
        p_rgb = smoothstep((t - 13.30) / 0.85)
        zoom = 1.55 + 0.35 * u

        if not is_vertical:
            # 16:9 side-by-side full-bleed split
            pw, ph = W // 2 - 4, H
            lrd_a = zoom_cutout(_CACHE["W2-LRD-04_f087"], zoom, pw, ph)
            lrd_b = zoom_cutout(_CACHE["W2-LRD-04_f213"], zoom, pw, ph)
            lrd_c = zoom_cutout(_CACHE["W2-LRD-04_rgb"], zoom, pw, ph)
            lrd_pan = blend_imgs(blend_imgs(lrd_a, lrd_b, p_f213), lrd_c, p_rgb)

            st_a = zoom_cutout(_CACHE["NORMAL-STAR_f087"], zoom, pw, ph)
            st_b = zoom_cutout(_CACHE["NORMAL-STAR_f213"], zoom, pw, ph)
            st_c = zoom_cutout(_CACHE["NORMAL-STAR_rgb"], zoom, pw, ph)
            st_pan = blend_imgs(blend_imgs(st_a, st_b, p_f213), st_c, p_rgb)

            img.paste(lrd_pan, (0, 0))
            img.paste(st_pan, (W // 2 + 4, 0))
            draw = ImageDraw.Draw(img, "RGBA")
            draw.rectangle([W // 2 - 4, 0, W // 2 + 4, H], fill=(15, 23, 42, 255))

            c1 = (pw // 2, H // 2)
            c2 = (W // 2 + 4 + pw // 2, H // 2)
            r_col = (239, 68, 68, 220) if p_f213 > 0.3 else (56, 189, 248, 210)
            draw_reticle(draw, c1[0], c1[1], 56, r_col, width=3)
            draw_reticle(draw, c2[0], c2[1], 56, (226, 232, 240, 210), width=3)

            # Panel labels
            f_pl = get_font("bold", 30)
            f_ps = get_font("mono", 22)
            for (cx, title, sub, col) in [
                (c1[0], "TINY RED DOT (W2-LRD-04)", "INVISIBLE AT 0.87 um" if p_f213 < 0.5 else "BLAZING BRIGHT AT 2.13 um",
                 (252, 165, 165, 255) if p_f213 >= 0.5 else (125, 211, 252, 255)),
                (c2[0], "NORMAL FIELD STAR", "BRIGHT IN ALL BANDS", (226, 232, 240, 255)),
            ]:
                tw = max(draw.textbbox((0, 0), title, font=f_pl)[2], draw.textbbox((0, 0), sub, font=f_ps)[2])
                bx0, bx1 = cx - tw // 2 - 22, cx + tw // 2 + 22
                by0, by1 = 158, 246
                draw.rounded_rectangle([bx0, by0, bx1, by1], radius=12, fill=(6, 10, 20, 205), outline=col, width=2)
                lw1 = draw.textbbox((0, 0), title, font=f_pl)[2]
                lw2 = draw.textbbox((0, 0), sub, font=f_ps)[2]
                draw.text((cx - lw1 // 2, by0 + 10), title, fill=(248, 250, 252, 255), font=f_pl)
                draw.text((cx - lw2 // 2, by0 + 50), sub, fill=col, font=f_ps)
        else:
            # 9:16 stacked top/bottom full-bleed split (100% vertical fill!)
            pw, ph = W, H // 2 - 4
            lrd_a = zoom_cutout(_CACHE["W2-LRD-04_f087"], zoom, pw, ph)
            lrd_b = zoom_cutout(_CACHE["W2-LRD-04_f213"], zoom, pw, ph)
            lrd_c = zoom_cutout(_CACHE["W2-LRD-04_rgb"], zoom, pw, ph)
            lrd_pan = blend_imgs(blend_imgs(lrd_a, lrd_b, p_f213), lrd_c, p_rgb)

            st_a = zoom_cutout(_CACHE["NORMAL-STAR_f087"], zoom, pw, ph)
            st_b = zoom_cutout(_CACHE["NORMAL-STAR_f213"], zoom, pw, ph)
            st_c = zoom_cutout(_CACHE["NORMAL-STAR_rgb"], zoom, pw, ph)
            st_pan = blend_imgs(blend_imgs(st_a, st_b, p_f213), st_c, p_rgb)

            img.paste(lrd_pan, (0, 0))
            img.paste(st_pan, (0, H // 2 + 4))
            draw = ImageDraw.Draw(img, "RGBA")
            draw.rectangle([0, H // 2 - 4, W, H // 2 + 4], fill=(15, 23, 42, 255))

            c1 = (W // 2, ph // 2)
            c2 = (W // 2, H // 2 + 4 + ph // 2)
            r_col = (239, 68, 68, 230) if p_f213 > 0.3 else (56, 189, 248, 220)
            draw_reticle(draw, c1[0], c1[1], 68, r_col, width=4)
            draw_reticle(draw, c2[0], c2[1], 68, (226, 232, 240, 220), width=4)

            f_pl = get_font("bold", 34)
            f_ps = get_font("mono", 24)
            for (y_tag, title, sub, col) in [
                (235, "TINY RED DOT (W2-LRD-04)", "VANISHES AT 0.87 um" if p_f213 < 0.5 else "BLAZING AT 2.13 um",
                 (252, 165, 165, 255) if p_f213 >= 0.5 else (125, 211, 252, 255)),
                (H // 2 + 28, "NORMAL FIELD STAR", "BRIGHT IN ALL BANDS", (226, 232, 240, 255)),
            ]:
                tw = max(draw.textbbox((0, 0), title, font=f_pl)[2], draw.textbbox((0, 0), sub, font=f_ps)[2])
                bx0, bx1 = W // 2 - tw // 2 - 24, W // 2 + tw // 2 + 24
                draw.rounded_rectangle([bx0, y_tag, bx1, y_tag + 88], radius=12, fill=(6, 10, 20, 210), outline=col, width=2)
                lw1 = draw.textbbox((0, 0), title, font=f_pl)[2]
                lw2 = draw.textbbox((0, 0), sub, font=f_ps)[2]
                draw.text((W // 2 - lw1 // 2, y_tag + 10), title, fill=(248, 250, 252, 255), font=f_pl)
                draw.text((W // 2 - lw2 // 2, y_tag + 52), sub, fill=col, font=f_ps)

        band_title = "Shorter Light (0.87 um)" if p_f213 < 0.5 else ("Deeper Infrared (2.13 um)" if p_rgb < 0.5 else "True 3-Band Infrared RGB")
        accent = (56, 189, 248, 255) if p_f213 < 0.5 else (239, 68, 68, 255)
        draw_hud_header(draw, W, band_title, "SAME TELESCOPE • SAME EXPOSURE • REAL PIXELS", is_vertical, accent=accent)

    # =========================================================================
    # SHOT 4 (14.50s - 20.90s): Pixel-by-Pixel Rigor (3 Verified LRDs -> 1 Rejected Glitch)
    # =========================================================================
    elif t < 20.90:
        if t < 17.90:
            # 3-up real-pixel verified showcase: W2-LRD-02, W2-LRD-04, W2-LRD-08
            u = (t - 14.50) / 3.40
            zoom = 1.65 + 0.45 * u
            cards = [
                ("W2-LRD-02", "F146-F213 = +1.95", "VERIFIED REAL"),
                ("W2-LRD-04", "F087 DROPOUT  +1.90", "VERIFIED REAL"),
                ("W2-LRD-08", "F146-F213 = +1.76", "VERIFIED REAL"),
            ]
            if not is_vertical:
                pw = W // 3
                for idx, (lid, stat, badge) in enumerate(cards):
                    pan = zoom_cutout(_CACHE[f"{lid}_rgb"], zoom, pw, H)
                    img.paste(pan, (idx * pw, 0))
                draw = ImageDraw.Draw(img, "RGBA")
                draw.rectangle([pw - 3, 0, pw + 3, H], fill=(15, 23, 42, 255))
                draw.rectangle([2 * pw - 3, 0, 2 * pw + 3, H], fill=(15, 23, 42, 255))
                for idx, (lid, stat, badge) in enumerate(cards):
                    cx = idx * pw + pw // 2
                    draw_reticle(draw, cx, H // 2, 48, (34, 197, 94, 220), width=3)
                    f1 = get_font("bold", 28)
                    f2 = get_font("mono", 20)
                    y_box = H // 2 + 86
                    tw = max(draw.textbbox((0, 0), lid, font=f1)[2], draw.textbbox((0, 0), stat, font=f2)[2]) + 36
                    draw.rounded_rectangle([cx - tw // 2, y_box, cx + tw // 2, y_box + 80], radius=12,
                                           fill=(6, 10, 20, 215), outline=(34, 197, 94, 210), width=2)
                    lw1 = draw.textbbox((0, 0), lid, font=f1)[2]
                    lw2 = draw.textbbox((0, 0), stat, font=f2)[2]
                    draw.text((cx - lw1 // 2, y_box + 10), lid, fill=(248, 250, 252, 255), font=f1)
                    draw.text((cx - lw2 // 2, y_box + 46), stat, fill=(134, 239, 172, 255), font=f2)
            else:
                ph = H // 3
                for idx, (lid, stat, badge) in enumerate(cards):
                    pan = zoom_cutout(_CACHE[f"{lid}_rgb"], zoom, W, ph)
                    img.paste(pan, (0, idx * ph))
                draw = ImageDraw.Draw(img, "RGBA")
                draw.rectangle([0, ph - 3, W, ph + 3], fill=(15, 23, 42, 255))
                draw.rectangle([0, 2 * ph - 3, W, 2 * ph + 3], fill=(15, 23, 42, 255))
                for idx, (lid, stat, badge) in enumerate(cards):
                    cy = idx * ph + ph // 2
                    draw_reticle(draw, W // 2, cy, 56, (34, 197, 94, 225), width=4)
                    f1 = get_font("bold", 30)
                    f2 = get_font("mono", 22)
                    bx0, by0 = 36, idx * ph + ph - 108 if idx < 2 else idx * ph + 28
                    if idx == 0:
                        by0 = idx * ph + ph - 108
                    tw = max(draw.textbbox((0, 0), lid, font=f1)[2], draw.textbbox((0, 0), stat, font=f2)[2]) + 34
                    draw.rounded_rectangle([bx0, by0, bx0 + tw, by0 + 82], radius=12,
                                           fill=(6, 10, 20, 215), outline=(34, 197, 94, 210), width=2)
                    draw.text((bx0 + 16, by0 + 10), lid, fill=(248, 250, 252, 255), font=f1)
                    draw.text((bx0 + 16, by0 + 48), stat, fill=(134, 239, 172, 255), font=f2)

            draw_hud_header(draw, W, "11 / 12 Passed Pixel Verification", "REAL TELESCOPE OPTICS • MATCHES STAR SHAPE", is_vertical, accent=(34, 197, 94, 255))
        else:
            # 17.90s - 20.90s: REJECTED ANOMALY W2-LRD-01 vs REAL LRD-02
            u = (t - 17.90) / 3.00
            zoom = 2.40 + 0.60 * u
            if not is_vertical:
                pw = W // 2 - 4
                pan_bad = zoom_cutout(_CACHE["W2-LRD-01_f213"], zoom, pw, H)
                pan_ok = zoom_cutout(_CACHE["W2-LRD-02_f213"], zoom, pw, H)
                img.paste(pan_bad, (0, 0))
                img.paste(pan_ok, (W // 2 + 4, 0))
                draw = ImageDraw.Draw(img, "RGBA")
                draw.rectangle([W // 2 - 4, 0, W // 2 + 4, H], fill=(15, 23, 42, 255))
                draw_reticle(draw, pw // 2, H // 2, 54, (245, 158, 11, 240), width=4)
                draw_reticle(draw, W // 2 + 4 + pw // 2, H // 2, 54, (34, 197, 94, 230), width=4)
                f1 = get_font("bold", 32)
                f2 = get_font("mono", 22)
                for (cx, tit, sub, col) in [
                    (pw // 2, "W2-LRD-01  •  REJECTED", "SHARPER THAN OPTICS (+8 sigma GLITCH)", (251, 191, 36, 255)),
                    (W // 2 + 4 + pw // 2, "W2-LRD-02  •  VERIFIED", "MATCHES REAL TELESCOPE STAR SHAPE", (134, 239, 172, 255)),
                ]:
                    tw = max(draw.textbbox((0, 0), tit, font=f1)[2], draw.textbbox((0, 0), sub, font=f2)[2]) + 44
                    by0 = 158
                    draw.rounded_rectangle([cx - tw // 2, by0, cx + tw // 2, by0 + 90], radius=12,
                                           fill=(6, 10, 20, 220), outline=col, width=3)
                    lw1 = draw.textbbox((0, 0), tit, font=f1)[2]
                    lw2 = draw.textbbox((0, 0), sub, font=f2)[2]
                    draw.text((cx - lw1 // 2, by0 + 10), tit, fill=(248, 250, 252, 255), font=f1)
                    draw.text((cx - lw2 // 2, by0 + 52), sub, fill=col, font=f2)
            else:
                ph = H // 2 - 4
                pan_bad = zoom_cutout(_CACHE["W2-LRD-01_f213"], zoom, W, ph)
                pan_ok = zoom_cutout(_CACHE["W2-LRD-02_f213"], zoom, W, ph)
                img.paste(pan_bad, (0, 0))
                img.paste(pan_ok, (0, H // 2 + 4))
                draw = ImageDraw.Draw(img, "RGBA")
                draw.rectangle([0, H // 2 - 4, W, H // 2 + 4], fill=(15, 23, 42, 255))
                draw_reticle(draw, W // 2, ph // 2, 64, (245, 158, 11, 240), width=4)
                draw_reticle(draw, W // 2, H // 2 + 4 + ph // 2, 64, (34, 197, 94, 230), width=4)
                f1 = get_font("bold", 34)
                f2 = get_font("mono", 22)
                for (y_tag, tit, sub, col) in [
                    (235, "W2-LRD-01  •  REJECTED", "SHARPER THAN OPTICS (+8 sigma GLITCH)", (251, 191, 36, 255)),
                    (H // 2 + 28, "W2-LRD-02  •  VERIFIED", "MATCHES REAL TELESCOPE STAR SHAPE", (134, 239, 172, 255)),
                ]:
                    tw = max(draw.textbbox((0, 0), tit, font=f1)[2], draw.textbbox((0, 0), sub, font=f2)[2]) + 44
                    draw.rounded_rectangle([W // 2 - tw // 2, y_tag, W // 2 + tw // 2, y_tag + 90], radius=12,
                                           fill=(6, 10, 20, 220), outline=col, width=3)
                    lw1 = draw.textbbox((0, 0), tit, font=f1)[2]
                    lw2 = draw.textbbox((0, 0), sub, font=f2)[2]
                    draw.text((W // 2 - lw1 // 2, y_tag + 10), tit, fill=(248, 250, 252, 255), font=f1)
                    draw.text((W // 2 - lw2 // 2, y_tag + 52), sub, fill=col, font=f2)

            draw_hud_header(draw, W, "1 Sharp Glitch Caught & Rejected", "DIRECT PIXEL AUDIT • ZERO HYPE • REAL DATA", is_vertical, accent=(245, 158, 11, 255))

    # =========================================================================
    # SHOT 5 (20.90s - 27.00s): REAL MOVING KUIPER BELT OBJECT (XMM35B) OVER 82 HOURS
    # =========================================================================
    else:
        u = clamp((t - 20.90) / 6.10)
        eps = _META["kbo"]["epochs"]
        # Cycle smoothly across all 4 real epochs so viewer watches the real dot jump/glide across background stars!
        seg = u * (len(eps) - 1)
        i0 = min(len(eps) - 2, int(seg))
        i1 = i0 + 1
        frac = seg - i0
        # Crossfade between real Roman epochs on the exact same pixel grid (035m03x47y32)
        ep0, ep1 = eps[i0], eps[i1]
        im0, im1 = _CACHE[f"kbo_{ep0['idx']}"], _CACHE[f"kbo_{ep1['idx']}"]
        blended = blend_imgs(im0, im1, smoothstep(frac))

        # Camera gently follows the moving KBO across the real 2300x1210 starfield!
        cur_kx = ep0["kx"] + (ep1["kx"] - ep0["kx"]) * frac
        cur_ky = ep0["ky"] + (ep1["ky"] - ep0["ky"]) * frac
        src_w, src_h = blended.size

        if not is_vertical:
            # Show almost the entire 2300x1210 field so the full track across stationary stars is crystal clear!
            view_w = 2150.0
            view_h = view_w * (H / W)
            cam_x = clamp(src_w * 0.50 + (cur_kx - src_w * 0.50) * 0.12, view_w / 2, src_w - view_w / 2)
            cam_y = clamp(src_h * 0.50 + (cur_ky - src_h * 0.50) * 0.12, view_h / 2, src_h - view_h / 2)
        else:
            # On 9:16 vertical, pan smoothly with the KBO at crisp zoom so full 1080x1920 is 100% real Roman stars!
            view_h = 1200.0
            view_w = view_h * (W / H)
            cam_x = clamp(cur_kx, view_w / 2, src_w - view_w / 2)
            cam_y = clamp(src_h / 2.0, view_h / 2, src_h - view_h / 2)

        x0_c = cam_x - view_w / 2.0
        y0_c = cam_y - view_h / 2.0
        img = blended.crop((x0_c, y0_c, x0_c + view_w, y0_c + view_h)).resize((W, H), Image.Resampling.BICUBIC)
        draw = ImageDraw.Draw(img, "RGBA")

        def to_screen(px: float, py: float) -> tuple[int, int]:
            sx = int((px - x0_c) / view_w * W)
            sy = int((py - y0_c) / view_h * H)
            return sx, sy

        # Draw glowing trail through visited real epochs + current interpolated position
        pts = [to_screen(ep["kx"], ep["ky"]) for ep in eps[:i0 + 1]]
        cur_sc = to_screen(cur_kx, cur_ky)
        pts.append(cur_sc)
        if len(pts) >= 2:
            draw.line(pts, fill=(56, 189, 248, 175), width=5)
        for j in range(i0 + 1):
            px, py = to_screen(eps[j]["kx"], eps[j]["ky"])
            draw.ellipse([px - 7, py - 7, px + 7, py + 7], fill=(56, 189, 248, 220), outline=(255, 255, 255, 230), width=2)

        # Crisp pulsing reticle on the real moving KBO
        draw_reticle(draw, cur_sc[0], cur_sc[1], 36 if not is_vertical else 44, (250, 204, 21, 245), width=4)

        # Live UTC clock + elapsed hours badge
        cur_dt_h = ep0["dt_h"] + (ep1["dt_h"] - ep0["dt_h"]) * frac
        # Scale display to show full 82.5h Roman recovery arc (4 passes)
        f_clk = get_font("mono", 24 if not is_vertical else 26)
        clk_txt = f"EPOCH: {ep1['label'] if frac > 0.5 else ep0['label']}  |  +{cur_dt_h:4.1f}h (FULL ARC: 82.5h)"
        cw = draw.textbbox((0, 0), clk_txt, font=f_clk)[2]
        cx_b = (W - cw) // 2
        cy_b = 148 if not is_vertical else 220
        draw.rounded_rectangle([cx_b - 18, cy_b - 10, cx_b + cw + 18, cy_b + 38], radius=10,
                               fill=(6, 10, 20, 215), outline=(250, 204, 21, 220), width=2)
        draw.text((cx_b, cy_b), clk_txt, fill=(254, 240, 138, 255), font=f_clk)

        draw_hud_header(
            draw, W,
            "Moving Kuiper Belt Object (XMM35B)",
            "BONUS RECOVERY • 2 ICY WORLDS • 1.58\"/HR ACROSS REAL ROMAN STARS",
            is_vertical,
            accent=(250, 204, 21, 255),
        )

    # Global overlays: crisp captions + subtle watermark
    cap = active_caption(t)
    draw_caption(draw, W, H, cap, is_vertical)
    draw_watermark(draw, W, H, is_vertical)
    return img.tobytes()


def render_loop_frame(args: tuple[int, int, int, float]) -> bytes:
    """
    Render one frame of the hypnotic 12.00s seamless loop (16:9, 30fps, 360 frames):
      - 0.0 - 2.4s: W2-LRD-02 (0.87 um -> 2.13 um -> RGB smooth blink + zoom)
      - 2.4 - 4.8s: W2-LRD-03 (Wave 1 brightest LRD, SNR 128)
      - 4.8 - 7.2s: W2-LRD-04 (pure 0.87 um dropout -> blazing 2.13 um red dot)
      - 7.2 - 9.6s: W2-LRD-08 (compact red core)
      - 9.6 - 12.0s: Moving Kuiper Belt Object XMM35B gliding across real Roman stars,
                     with seamless 0.35s crossfade back into frame 0!
    """
    load_assets()
    fidx, W, H, t = args
    dur = 12.0

    def render_lrd_slide(lid: str, subtitle: str, u: float) -> Image.Image:
        # u in [0, 1] over 2.4s: blink 0.87 um -> 2.13 um -> RGB with smooth zoom
        zoom = 1.45 + 0.55 * smoothstep(u)
        pw = W // 2 - 4
        # Left panel: real 3-band RGB zoom; Right panel: live 0.87 um <-> 2.13 um blink!
        left = zoom_cutout(_CACHE[f"{lid}_rgb"], zoom, pw, H)
        blink = 0.5 - 0.5 * math.cos(2.0 * math.pi * u)  # 0 -> 1 -> 0 smoothly!
        r_a = zoom_cutout(_CACHE[f"{lid}_f087"], zoom, pw, H)
        r_b = zoom_cutout(_CACHE[f"{lid}_f213"], zoom, pw, H)
        right = blend_imgs(r_a, r_b, smoothstep(blink))

        canvas = Image.new("RGB", (W, H), (5, 8, 16))
        canvas.paste(left, (0, 0))
        canvas.paste(right, (W // 2 + 4, 0))
        draw = ImageDraw.Draw(canvas, "RGBA")
        draw.rectangle([W // 2 - 4, 0, W // 2 + 4, H], fill=(15, 23, 42, 255))

        draw_reticle(draw, pw // 2, H // 2, 52, (239, 68, 68, 220), width=3)
        r_col = (239, 68, 68, 230) if blink > 0.45 else (56, 189, 248, 220)
        draw_reticle(draw, W // 2 + 4 + pw // 2, H // 2, 52, r_col, width=3)

        draw_hud_header(draw, W, f"NASA Roman • {lid}", subtitle, False, accent=(239, 68, 68, 255))
        f_p = get_font("mono", 24)
        for cx, txt, col in [
            (pw // 2, "TRUE 3-BAND INFRARED RGB", (248, 250, 252, 255)),
            (W // 2 + 4 + pw // 2, "BLINK: 2.13 um (DEEP RED)" if blink > 0.45 else "BLINK: 0.87 um (SHORT IR)", col := r_col),
        ]:
            tw = draw.textbbox((0, 0), txt, font=f_p)[2]
            draw.rounded_rectangle([cx - tw // 2 - 18, H - 94, cx + tw // 2 + 18, H - 46], radius=10,
                                   fill=(6, 10, 20, 210), outline=col, width=2)
            draw.text((cx - tw // 2, H - 84), txt, fill=(248, 250, 252, 255), font=f_p)
        draw_watermark(draw, W, H, False)
        return canvas

    def render_kbo_slide(u: float) -> Image.Image:
        eps = _META["kbo"]["epochs"]
        seg = u * (len(eps) - 1)
        i0 = min(len(eps) - 2, int(seg))
        i1 = i0 + 1
        frac = seg - i0
        ep0, ep1 = eps[i0], eps[i1]
        blended = blend_imgs(_CACHE[f"kbo_{ep0['idx']}"], _CACHE[f"kbo_{ep1['idx']}"], smoothstep(frac))
        cur_kx = ep0["kx"] + (ep1["kx"] - ep0["kx"]) * frac
        cur_ky = ep0["ky"] + (ep1["ky"] - ep0["ky"]) * frac
        src_w, src_h = blended.size
        view_w = 2150.0
        view_h = view_w * (H / W)
        x0_c = (src_w - view_w) / 2.0
        y0_c = (src_h - view_h) / 2.0
        canvas = blended.crop((x0_c, y0_c, x0_c + view_w, y0_c + view_h)).resize((W, H), Image.Resampling.BICUBIC)
        draw = ImageDraw.Draw(canvas, "RGBA")

        def to_s(px, py):
            return int((px - x0_c) / view_w * W), int((py - y0_c) / view_h * H)

        pts = [to_s(ep["kx"], ep["ky"]) for ep in eps[:i0 + 1]] + [to_s(cur_kx, cur_ky)]
        if len(pts) >= 2:
            draw.line(pts, fill=(56, 189, 248, 185), width=5)
        sc = to_s(cur_kx, cur_ky)
        draw_reticle(draw, sc[0], sc[1], 36, (250, 204, 21, 245), width=4)
        draw_hud_header(draw, W, "Moving Kuiper Belt Object • XMM35B", "REAL MULTI-EPOCH ROMAN PIXELS • 82.5-HOUR ARC", False, accent=(250, 204, 21, 255))
        draw_watermark(draw, W, H, False)
        return canvas

    slides = [
        ("W2-LRD-02", "VERIFIED LITTLE RED DOT • F146-F213 = +1.95 • 100% REAL PIXELS"),
        ("W2-LRD-03", "VERIFIED LITTLE RED DOT • SNR 128 AT 2.13 um • 100% REAL PIXELS"),
        ("W2-LRD-04", "VERIFIED LITTLE RED DOT • 0.87 um DROPOUT • 100% REAL PIXELS"),
        ("W2-LRD-08", "VERIFIED LITTLE RED DOT • F146-F213 = +1.76 • 100% REAL PIXELS"),
    ]
    seg_len = 2.4
    idx = int(t // seg_len) % 5
    u = (t % seg_len) / seg_len

    def get_slide(s_idx: int, s_u: float) -> Image.Image:
        if s_idx < 4:
            return render_lrd_slide(slides[s_idx][0], slides[s_idx][1], s_u)
        return render_kbo_slide(s_u)

    cur_img = get_slide(idx, u)
    # Seamless 0.25s crossfade into next slide (and from slide 4 seamlessly back to slide 0!)
    fade_u = 0.25 / seg_len
    if u > 1.0 - fade_u:
        alpha = smoothstep((u - (1.0 - fade_u)) / fade_u)
        nxt_img = get_slide((idx + 1) % 5, 0.0)
        cur_img = blend_imgs(cur_img, nxt_img, alpha)
    return cur_img.tobytes()


def encode_video(out_path: Path, W: int, H: int, frame_bytes_iter, audio_path: Path | None):
    cmd = [
        "ffmpeg", "-y", "-v", "error",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-pix_fmt", "rgb24", "-s", f"{W}x{H}", "-r", str(FPS),
        "-i", "pipe:0",
    ]
    if audio_path is not None:
        cmd += ["-i", str(audio_path), "-c:a", "aac", "-b:a", "192k", "-shortest"]
    cmd += [
        "-c:v", "libx264", "-preset", "medium", "-crf", "20",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        str(out_path),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    assert proc.stdin is not None
    for fb in frame_bytes_iter:
        proc.stdin.write(fb)
    proc.stdin.close()
    ret = proc.wait()
    if ret != 0:
        raise RuntimeError(f"ffmpeg failed with {ret} for {out_path}")


def main():
    dur = float(subprocess.check_output(
        ["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "default=noprint_wrappers=1:nokey=1", str(AUDIO_M4A)],
        text=True
    ).strip())
    n_main = int(round(dur * FPS))
    print(f"Rendering main 16:9 & 9:16 cinema videos ({dur:.3f}s, {n_main} frames @ {FPS}fps)...", flush=True)

    with ProcessPoolExecutor(max_workers=8) as ex:
        # 1. 16:9 Cinema (1920x1080)
        out_16x9 = FIG / "roman_program1400_wave2_cinema_16x9.mp4"
        tasks_16 = [(i, 1920, 1080, i / FPS, False) for i in range(n_main)]
        encode_video(out_16x9, 1920, 1080, ex.map(render_main_frame, tasks_16, chunksize=8), AUDIO_M4A)
        print(f"  [OK] {out_16x9} ({out_16x9.stat().st_size / 1e6:.2f} MB)", flush=True)

        # 2. 9:16 Reels/TikTok Cinema (1080x1920)
        out_9x16 = FIG / "roman_program1400_wave2_cinema_9x16.mp4"
        tasks_9 = [(i, 1080, 1920, i / FPS, True) for i in range(n_main)]
        encode_video(out_9x16, 1080, 1920, ex.map(render_main_frame, tasks_9, chunksize=8), AUDIO_M4A)
        print(f"  [OK] {out_9x16} ({out_9x16.stat().st_size / 1e6:.2f} MB)", flush=True)

        # 3. 12.00s Seamless Loop (1920x1080, 360 frames, silent)
        out_loop = FIG / "roman_wave2_lrd_blink_loop_16x9.mp4"
        n_loop = 12 * FPS
        tasks_loop = [(i, 1920, 1080, i / FPS) for i in range(n_loop)]
        encode_video(out_loop, 1920, 1080, ex.map(render_loop_frame, tasks_loop, chunksize=8), None)
        print(f"  [OK] {out_loop} ({out_loop.stat().st_size / 1e6:.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
