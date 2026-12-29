#!/usr/bin/env python3
"""
Compose BOTH Christopher Nolan IMAX-grade General Relativity cinema cuts:
  1) figures/interstellar_nolan_vs_real_16x9.mp4  (1920x1080, 30 fps, <= 30s, X / desktop)
  2) figures/interstellar_bh_reel_v1_9x16.mp4     (1080x1920, 30 fps, <= 30s, IG Reels / TikTok)

100% real Kerr Boyer-Lindquist & Painleve-Gullstrand C ray-traced frames (scripts/nolan_kerr_cinema.c)
+ warm-white #FFFFFF editorial survival scorecard tonal flip
+ 1.0x natural Charon VO + procedural Zimmer-style sub-bass drone & 1 Hz tick.
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"
WORK = Path("/tmp/interstellar_reel")
BEATS = json.loads((WORK / "beats.json").read_text(encoding="utf-8"))
AUDIO_M4A = WORK / "audio_final.m4a"

FPS = 30
DURATION = float(BEATS["duration_s"])
TOTAL_FRAMES = int(round(DURATION * FPS))

N_SHOT1 = 257   # 0.00s - 8.57s: Shot 1 (Hollywood Gargantua, a*=0.60, Doppler OFF)
N_SHOT2 = 133   # 8.57s - 13.00s: Shot 2 (Real Physics Gargantua, a*=0.999, g^4 ON)
N_PLUNGE = 128  # 13.00s - 17.27s: Shot 2B (Painleve-Gullstrand Horizon Plunge)
# Remaining frames (518 .. TOTAL_FRAMES-1): Warm-White #FFFFFF Tonal Flip Scorecard

FONT_AVENIR = "/System/Library/Fonts/Avenir Next.ttc"
FONT_MONO = "/System/Library/Fonts/Menlo.ttc"

# Synced captions matching 76-word Charon VO segments in beats.json
CAPTIONS = [
    (0.10, 2.75, "I ray-traced real black hole data"),
    (2.75, 5.38, "from the Event Horizon Telescope and LIGO."),
    (5.45, 8.52, "Nolan turned off light-beaming so Gargantua looked neat."),
    (8.60, 10.90, "Real physics makes one side over 100x brighter"),
    (10.90, 12.95, "with a flat D-shaped shadow."),
    (13.02, 15.10, "Falling straight in, a black abyss"),
    (15.10, 17.20, "swallows the sky into a bright blue ring."),
    (17.28, 21.92, "Small LIGO black holes shred you 6,534 km outside."),
    (22.00, 25.42, "Milky Way Sgr A* gives you 10 to 28 seconds."),
    (25.50, 29.15, "Giant M87* lets you live 4 to 12 HOURS inside."),
]

_FONTS: dict[tuple[str, int], ImageFont.FreeTypeFont] = {}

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

def ease_out(t: float) -> float:
    t = clamp(t)
    return 1.0 - (1.0 - t) ** 3

def plunge_r_M(idx: int, n_plunge: int) -> float:
    """Exact Painleve-Gullstrand r(tau) from r_start=10M to r_end=0.30M matching nolan_kerr_cinema.c."""
    u = idx / max(1, n_plunge - 1)
    r0, r1 = 10.0, 0.30
    tau_tot = (2.0 / (3.0 * math.sqrt(2.0))) * (r0 ** 1.5 - r1 ** 1.5)
    tau = tau_tot * (u ** 0.85)
    r32 = max(r1 ** 1.5, r0 ** 1.5 - tau * (3.0 * math.sqrt(2.0) / 2.0))
    return r32 ** (2.0 / 3.0)

def active_caption(t: float) -> str:
    for a, b, txt in CAPTIONS:
        if a <= t <= b:
            return txt
    return ""

def draw_centered_caption(draw: ImageDraw.ImageDraw, W: int, y: int, txt: str, size: int, dark_bg: bool):
    if not txt:
        return
    f = get_font("bold", size)
    # Wrap cleanly if needed
    max_w = int(W * 0.88)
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

    line_h = int(size * 1.26)
    total_h = len(lines) * line_h
    pad_x, pad_y = 26, 14
    max_lw = max(draw.textbbox((0, 0), ln, font=f)[2] for ln in lines)
    bx0 = (W - max_lw) // 2 - pad_x
    bx1 = (W + max_lw) // 2 + pad_x
    by0 = y - pad_y
    by1 = y + total_h + pad_y - 4
    pill_fill = (8, 12, 24, 195) if dark_bg else (15, 23, 42, 235)
    pill_out = (148, 163, 184, 95) if dark_bg else (30, 41, 59, 255)
    draw.rounded_rectangle([bx0, by0, bx1, by1], radius=16, fill=pill_fill, outline=pill_out, width=2)
    for i, ln in enumerate(lines):
        lw = draw.textbbox((0, 0), ln, font=f)[2]
        draw.text(((W - lw) // 2, y + i * line_h), ln, fill=(248, 250, 252, 255), font=f)

def render_scorecard_frame(W: int, H: int, t: float, is_vertical: bool) -> Image.Image:
    """Warm-white #FFFFFF tonal-flip real-data survival scorecard synced to Charon VO."""
    BG = (255, 255, 255)
    INK = (15, 23, 42)
    MUTED = (71, 85, 105)
    BORDER = (226, 232, 240)
    RED = (185, 28, 28)
    RED_BG = (254, 242, 242)
    GREEN = (21, 128, 61)
    GREEN_BG = (236, 253, 245)
    BLUE = (29, 78, 216)
    BLUE_BG = (239, 246, 255)

    img = Image.new("RGB", (W, H), BG)
    draw = ImageDraw.Draw(img, "RGBA")

    # Progressive reveal synced to exact Charon timestamps:
    # Row 0 (LIGO GW150914): 17.25s, Row 1 (Sgr A*): 21.95s, Row 2 (M87*): 25.45s
    r_prog = [
        ease_out((t - 17.25) / 0.45),
        ease_out((t - 21.95) / 0.45),
        ease_out((t - 25.45) / 0.45),
    ]
    active_idx = 0 if t < 21.95 else (1 if t < 25.45 else 2)

    rows = [
        {
            "title": "LIGO GW150914",
            "sub": "61.5 Suns  |  Real gravitational-wave black hole",
            "verdict": "FAILS",
            "ok": False,
            "kpi": "Shredded 6,534 km OUTSIDE",
            "detail": "768,000 g stretch at the edge  |  100% of 340 LIGO black holes fail",
        },
        {
            "title": "Milky Way Sgr A*",
            "sub": "4.3 Million Suns  |  Event Horizon Telescope data",
            "verdict": "SURVIVES",
            "ok": True,
            "kpi": "9.5 to 28 sec inside",
            "detail": "0.0003 g stretch at the edge  |  Smooth crossing, fast end",
        },
        {
            "title": "Giant M87*",
            "sub": "6.5 Billion Suns  |  Event Horizon Telescope data",
            "verdict": "SURVIVES",
            "ok": True,
            "kpi": "4 to 12 HOURS alive inside",
            "detail": "0.0000000001 g stretch at the edge  |  Hours left on your watch",
            "highlight": True,
        },
    ]

    if is_vertical:
        # 1080x1920 vertical full-bleed layout
        pad = 54
        # Top-right safe watermark
        wm = "@rpinho_sci"
        wb = draw.textbbox((0, 0), wm, font=get_font("bold", 26))
        draw.text((W - 44 - (wb[2] - wb[0]), 86), wm, fill=(100, 116, 139, 225), font=get_font("bold", 26))

        # Eyebrow & title
        draw.text((pad, 140), "REAL-DATA SURVIVAL SCORECARD", fill=BLUE, font=get_font("bold", 24))
        draw.text((pad, 178), "Do You Survive", fill=INK, font=get_font("bold", 62))
        draw.text((pad, 248), "Falling In?", fill=INK, font=get_font("bold", 62))
        draw.text(
            (pad, 330),
            "Bigger black holes have gentler gravity stretch at the edge.",
            fill=MUTED,
            font=get_font("medium", 28),
        )
        draw.line([(pad, 382), (W - pad, 382)], fill=(203, 213, 225), width=3)

        card_y = 418
        card_h = 310
        card_gap = 34
        for idx, row in enumerate(rows):
            p = r_prog[idx]
            if p <= 0.01:
                continue
            y0 = card_y + idx * (card_h + card_gap) + int((1.0 - p) * 28)
            is_act = (idx == active_idx)
            bg = (BLUE_BG if row.get("highlight") else (GREEN_BG if row["ok"] else RED_BG)) if is_act else (248, 250, 252)
            out_col = (BLUE if row.get("highlight") else (GREEN if row["ok"] else RED)) if is_act else BORDER
            w_out = 4 if is_act else 2
            draw.rounded_rectangle([pad, y0, W - pad, y0 + card_h], radius=24, fill=bg, outline=out_col, width=w_out)

            # Title + verdict pill
            draw.text((pad + 32, y0 + 26), row["title"], fill=INK, font=get_font("bold", 40))
            pill_bg = GREEN_BG if row["ok"] else RED_BG
            pill_fg = GREEN if row["ok"] else RED
            px1 = W - pad - 30
            px0 = px1 - 210
            draw.rounded_rectangle([px0, y0 + 24, px1, y0 + 78], radius=24, fill=pill_bg, outline=pill_fg, width=3)
            vb = draw.textbbox((0, 0), row["verdict"], font=get_font("bold", 28))
            draw.text((px0 + (210 - (vb[2] - vb[0])) // 2, y0 + 34), row["verdict"], fill=pill_fg, font=get_font("bold", 28))

            draw.text((pad + 32, y0 + 82), row["sub"], fill=MUTED, font=get_font("medium", 24))
            kpi_col = BLUE if row.get("highlight") else (GREEN if row["ok"] else RED)
            draw.text((pad + 32, y0 + 136), row["kpi"], fill=kpi_col, font=get_font("bold", 44))
            draw.text((pad + 32, y0 + 216), row["detail"], fill=MUTED, font=get_font("medium", 23))

        # Source footer above bottom UI
        draw.text(
            (pad, 1435),
            "Data: EHT 2019/2022 VLBI (M87*, Sgr A*), LIGO GWOSC (340 BBHs), James & Thorne (2015).",
            fill=MUTED,
            font=get_font("regular", 21),
        )
        # Synced caption
        draw_centered_caption(draw, W, 1510, active_caption(t), 36, dark_bg=False)
    else:
        # 1920x1080 horizontal IMAX scorecard
        pad = 84
        draw.text((pad, 52), "REAL-DATA SURVIVAL SCORECARD  |  EHT & LIGO", fill=BLUE, font=get_font("bold", 24))
        draw.text((pad, 88), "Would You Survive Crossing the Event Horizon?", fill=INK, font=get_font("bold", 54))
        draw.text(
            (pad, 158),
            "Bigger black holes have gentler gravity stretch at the edge. Below ~13,800 Suns, tides shred you outside.",
            fill=MUTED,
            font=get_font("medium", 25),
        )
        draw.line([(pad, 206), (W - pad, 206)], fill=(203, 213, 225), width=3)

        card_y = 236
        card_h = 205
        card_gap = 26
        for idx, row in enumerate(rows):
            p = r_prog[idx]
            if p <= 0.01:
                continue
            y0 = card_y + idx * (card_h + card_gap) + int((1.0 - p) * 24)
            is_act = (idx == active_idx)
            bg = (BLUE_BG if row.get("highlight") else (GREEN_BG if row["ok"] else RED_BG)) if is_act else (248, 250, 252)
            out_col = (BLUE if row.get("highlight") else (GREEN if row["ok"] else RED)) if is_act else BORDER
            draw.rounded_rectangle([pad, y0, W - pad, y0 + card_h], radius=22, fill=bg, outline=out_col, width=4 if is_act else 2)

            draw.text((pad + 36, y0 + 26), row["title"], fill=INK, font=get_font("bold", 38))
            draw.text((pad + 36, y0 + 78), row["sub"], fill=MUTED, font=get_font("medium", 23))
            draw.text((pad + 36, y0 + 132), row["detail"], fill=MUTED, font=get_font("medium", 22))

            # Right-side KPI + Verdict pill
            pill_bg = GREEN_BG if row["ok"] else RED_BG
            pill_fg = GREEN if row["ok"] else RED
            px1 = W - pad - 36
            px0 = px1 - 210
            draw.rounded_rectangle([px0, y0 + 28, px1, y0 + 84], radius=24, fill=pill_bg, outline=pill_fg, width=3)
            vb = draw.textbbox((0, 0), row["verdict"], font=get_font("bold", 28))
            draw.text((px0 + (210 - (vb[2] - vb[0])) // 2, y0 + 39), row["verdict"], fill=pill_fg, font=get_font("bold", 28))

            kpi_col = BLUE if row.get("highlight") else (GREEN if row["ok"] else RED)
            kb = draw.textbbox((0, 0), row["kpi"], font=get_font("bold", 40))
            draw.text((W - pad - 36 - (kb[2] - kb[0]), y0 + 112), row["kpi"], fill=kpi_col, font=get_font("bold", 40))

        draw.text(
            (pad, H - 58),
            "Primary data: EHT 2019/2022 VLBI (M87*, Sgr A*), LIGO GWOSC (340 BBHs), James & Thorne (2015). 100% GR ray-traced (zero AI).",
            fill=MUTED,
            font=get_font("regular", 20),
        )
        wm = "@rpinho_sci"
        wb = draw.textbbox((0, 0), wm, font=get_font("bold", 24))
        draw.text((W - pad - (wb[2] - wb[0]), H - 62), wm, fill=(100, 116, 139, 235), font=get_font("bold", 24))

    return img

def render_one_frame(args: tuple[int, str]) -> tuple[int, bytes]:
    f_idx, mode = args
    is_vert = (mode == "9x16")
    W, H = (1080, 1920) if is_vert else (1920, 1080)
    src_dir = WORK / ("vertical" if is_vert else "wide")
    t = f_idx / FPS

    n_ray = N_SHOT1 + N_SHOT2 + N_PLUNGE
    if f_idx >= n_ray:
        img = render_scorecard_frame(W, H, t, is_vert)
        # Smooth 0.25s tonal-flip crossfade from last plunge frame into warm-white scorecard
        if f_idx < n_ray + 8:
            alpha = (f_idx - n_ray + 1) / 8.0
            last_ray = Image.open(src_dir / f"frame_{n_ray - 1:04d}.ppm").convert("RGB").resize((W, H), Image.Resampling.LANCZOS)
            img = Image.blend(last_ray, img, alpha)
        return f_idx, img.tobytes()

    # Load C ray-traced frame and upscale cleanly 1.5x to full 1080p/1920p
    im = Image.open(src_dir / f"frame_{f_idx:04d}.ppm").convert("RGB").resize((W, H), Image.Resampling.LANCZOS)

    # Smooth 0.30s match-cut blend at Shot 1 -> Shot 2 transition
    if N_SHOT1 <= f_idx < N_SHOT1 + 9:
        alpha = (f_idx - N_SHOT1 + 1) / 9.0
        prev_im = Image.open(src_dir / f"frame_{N_SHOT1 - 1:04d}.ppm").convert("RGB").resize((W, H), Image.Resampling.LANCZOS)
        im = Image.blend(prev_im, im, alpha)
    # Smooth 0.25s blend at Shot 2 -> Plunge transition
    elif (N_SHOT1 + N_SHOT2) <= f_idx < (N_SHOT1 + N_SHOT2 + 7):
        alpha = (f_idx - (N_SHOT1 + N_SHOT2) + 1) / 7.0
        prev_im = Image.open(src_dir / f"frame_{N_SHOT1 + N_SHOT2 - 1:04d}.ppm").convert("RGB").resize((W, H), Image.Resampling.LANCZOS)
        im = Image.blend(prev_im, im, alpha)

    draw = ImageDraw.Draw(im, "RGBA")

    # Subtle top gradient for crisp IMAX title/HUD
    grad_h = 260 if is_vert else 150
    for y in range(grad_h):
        a = int(175 * (1.0 - y / grad_h) ** 1.5)
        draw.line([(0, y), (W, y)], fill=(6, 10, 20, a))

    # Determine act label
    if f_idx < N_SHOT1:
        tag = "SHOT 1  |  INTERSTELLAR (HOLLYWOOD COMPROMISE)"
        sub = "Spin slowed to a* = 0.60   |   Doppler light-beaming OFF"
        accent = (252, 211, 77, 255)
        border_c = (245, 158, 11, 200)
    elif f_idx < N_SHOT1 + N_SHOT2:
        tag = "SHOT 2  |  REAL PHYSICS (KERR a* = 0.999)"
        sub = "Exact g^4 Doppler beaming ON   |   >100x brighter approaching limb"
        accent = (147, 197, 253, 255)
        border_c = (96, 165, 250, 210)
    else:
        p_idx = f_idx - (N_SHOT1 + N_SHOT2)
        r_m = plunge_r_M(p_idx, N_PLUNGE)
        r_rs = r_m / 2.0
        if r_m > 2.08:
            status = "FALLING TOWARD EVENT HORIZON"
            accent = (252, 211, 77, 255)
            border_c = (245, 158, 11, 200)
        elif r_m >= 1.85:
            status = "CROSSING EVENT HORIZON"
            accent = (248, 113, 113, 255)
            border_c = (239, 68, 68, 230)
        else:
            status = "INSIDE EVENT HORIZON"
            accent = (125, 211, 252, 255)
            border_c = (56, 189, 248, 220)
        tag = f"EXACT GR PLUNGE  |  {status}"
        sub = f"Radius: {r_rs:4.2f} x r_s  ({r_m:4.2f} M)   |   Painleve-Gullstrand free-fall"

    if is_vert:
        # Top-right safe watermark (y=86, away from TikTok/IG right-side icons)
        wm = "@rpinho_sci"
        wb = draw.textbbox((0, 0), wm, font=get_font("bold", 26))
        draw.text((W - 44 - (wb[2] - wb[0]), 86), wm, fill=(226, 232, 240, 215), font=get_font("bold", 26))

        # Top-left IMAX cinema banner
        draw.rounded_rectangle([44, 146, W - 44, 266], radius=18, fill=(10, 15, 28, 185), outline=border_c, width=2)
        draw.text((70, 164), tag, fill=accent, font=get_font("bold", 27))
        draw.text((70, 210), sub, fill=(226, 232, 240, 245), font=get_font("medium", 23))

        # Synced bottom captions in safe zone
        draw_centered_caption(draw, W, 1500, active_caption(t), 38, dark_bg=True)
    else:
        # 16:9 IMAX widescreen HUD
        draw.rounded_rectangle([48, 36, 940, 134], radius=14, fill=(10, 15, 28, 175), outline=border_c, width=2)
        draw.text((72, 50), tag, fill=accent, font=get_font("bold", 27))
        draw.text((72, 90), sub, fill=(226, 232, 240, 245), font=get_font("medium", 22))

        # Bottom subtle label + @rpinho_sci watermark
        draw.text((48, H - 52), "100% Real General Relativity Ray-Tracing (Zero AI Imagery)", fill=(148, 163, 184, 215), font=get_font("medium", 20))
        wm = "@rpinho_sci"
        wb = draw.textbbox((0, 0), wm, font=get_font("bold", 24))
        draw.text((W - 48 - (wb[2] - wb[0]), H - 54), wm, fill=(226, 232, 240, 215), font=get_font("bold", 24))

        # Crisp bottom-center subtitle for mute-proof X viewing
        draw_centered_caption(draw, W, H - 150, active_caption(t), 34, dark_bg=True)

    return f_idx, im.tobytes()

def build_cut(mode: str, out_mp4: Path, qc_dir: Path):
    is_vert = (mode == "9x16")
    W, H = (1080, 1920) if is_vert else (1920, 1080)
    qc_dir.mkdir(parents=True, exist_ok=True)
    qc_indices = {
        "kf1_hollywood": 90,
        "kf2_hollywood_close": 240,
        "kf3_real_kerr": N_SHOT1 + 65,
        "kf4_plunge_horizon": N_SHOT1 + N_SHOT2 + 78,
        "kf5_plunge_inside": N_SHOT1 + N_SHOT2 + 120,
        "kf6_scorecard": TOTAL_FRAMES - 35,
    }
    qc_by_idx = {v: k for k, v in qc_indices.items()}

    cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{W}x{H}", "-r", str(FPS), "-i", "-",
        "-i", str(AUDIO_M4A),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "17", "-preset", "medium",
        "-c:a", "copy", "-shortest", "-movflags", "+faststart",
        str(out_mp4),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    assert proc.stdin is not None

    tasks = [(i, mode) for i in range(TOTAL_FRAMES)]
    with ProcessPoolExecutor(max_workers=12) as ex:
        for f_idx, raw in ex.map(render_one_frame, tasks, chunksize=8):
            proc.stdin.write(raw)
            if f_idx in qc_by_idx:
                Image.frombytes("RGB", (W, H), raw).save(qc_dir / f"{qc_by_idx[f_idx]}.png")
    proc.stdin.close()
    err = proc.stderr.read().decode("utf-8", errors="ignore")
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"ffmpeg failed ({rc}): {err[-500:]}")
    print(f"[DONE {mode}] {out_mp4} ({out_mp4.stat().st_size:,} bytes, {TOTAL_FRAMES} frames @ {FPS}fps = {TOTAL_FRAMES/FPS:.2f}s)")

if __name__ == "__main__":
    modes = sys.argv[1:] or ["16x9", "9x16"]
    for m in modes:
        if m == "16x9":
            build_cut("16x9", FIG / "interstellar_nolan_vs_real_16x9.mp4", WORK / "qc_16x9")
        elif m == "9x16":
            build_cut("9x16", FIG / "interstellar_bh_reel_v1_9x16.mp4", WORK / "qc_9x16")
