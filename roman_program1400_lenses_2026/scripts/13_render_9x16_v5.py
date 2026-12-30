#!/usr/bin/env python3
"""
Render v5 9:16 (1080x1920, IG Reels / TikTok) real-pixel Roman strong-lens video
reusing the exact verified 30.32s plain Charon audio (results/vo_charon_v4.wav),
with wrapped 2-line titles/captions and strict >=70px left/right margins (max_w=940px)
so ZERO letters clip or approach the canvas edge!
"""
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import make_lupton_rgb

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "raw_sources"
RES = ROOT / "results"
FIG = ROOT / "figures"

FPS = 30
WAV_PATH = RES / "vo_charon_v4.wav"
AUDIO_DUR = float(subprocess.check_output([
    "ffprobe", "-v", "error", "-show_entries", "format=duration",
    "-of", "default=noprint_wrappers=1:nokey=1", str(WAV_PATH)
], text=True).strip())
DUR = AUDIO_DUR + 0.10
N_FRAMES = int(round(DUR * FPS))

def get_font(size, bold=False):
    candidates = [
        "/System/Library/Fonts/Helvetica.ttc",
        "/System/Library/Fonts/SFNSDisplay.ttf",
        "/Library/Fonts/Arial Bold.ttf" if bold else "/Library/Fonts/Arial.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
    ]
    for p in candidates:
        if Path(p).exists():
            try:
                return ImageFont.truetype(p, size)
            except Exception:
                pass
    return ImageFont.load_default()

def draw_wrapped_centered(draw, text, font, cx, y_top, max_w, fill, line_gap=10):
    words = text.split()
    lines = []
    cur = ""
    for w in words:
        test = f"{cur} {w}".strip()
        bbox = draw.textbbox((0, 0), test, font=font)
        if (bbox[2] - bbox[0]) <= max_w or not cur:
            cur = test
        else:
            lines.append(cur)
            cur = w
    if cur:
        lines.append(cur)
    y = y_top
    for ln in lines:
        bbox = draw.textbbox((0, 0), ln, font=font)
        lh = bbox[3] - bbox[1]
        draw.text((cx, y), ln, fill=fill, font=font, anchor="mt")
        y += lh + line_gap
    return y

def load_rgb_pair(orig_id, crop_half=42):
    npz = np.load(RES / f"cutout_{orig_id}.npz")
    cb, cg, cr = npz["cb"], npz["cg"], npz["cr"]
    b_res, g_res, r_res = npz["b_res"], npz["g_res"], npz["r_res"]
    half = cb.shape[0] // 2
    rgb_nat = make_lupton_rgb(cb, cg, cr, half, stretch=0.38, Q=8.5)
    rgb_sub = make_lupton_rgb(b_res, g_res, r_res, half, stretch=0.20, Q=6.5)
    c0, c1 = half - crop_half, half + crop_half + 1
    nat_u8 = (np.flipud(rgb_nat[c0:c1, c0:c1]) * 255).astype(np.uint8)
    sub_u8 = (np.flipud(rgb_sub[c0:c1, c0:c1]) * 255).astype(np.uint8)
    return Image.fromarray(nat_u8), Image.fromarray(sub_u8)

ctrl_nat, ctrl_sub = load_rgb_pair("CTRL-SL2S", 42)
r1_nat, r1_sub = load_rgb_pair("R1-07", 42)
r2_nat, r2_sub = load_rgb_pair("B2-02", 38)
r3_nat, r3_sub = load_rgb_pair("B2-10", 38)
r4_nat, r4_sub = load_rgb_pair("R1-24", 38)
r5_nat, r5_sub = load_rgb_pair("R1-39", 38)

ls_raw = Image.open(RAW / "lsdr10_R1-07.jpg").convert("RGB")
mw = ls_raw.width // 2
ls_r1 = ls_raw.crop((mw - 15, mw - 15, mw + 15, mw + 15))

def zoom_crop(im, zoom, out_size, resample=Image.Resampling.NEAREST):
    w, h = im.size
    cw, ch = max(4, int(round(w / zoom))), max(4, int(round(h / zoom)))
    x0, y0 = (w - cw) // 2, (h - ch) // 2
    return im.crop((x0, y0, x0 + cw, y0 + ch)).resize((out_size, out_size), resample)

def smoothstep(x):
    x = np.clip(x, 0.0, 1.0)
    return float(x * x * (3.0 - 2.0 * x))

T1 = AUDIO_DUR * 0.37
T2 = AUDIO_DUR * 0.65
T3 = AUDIO_DUR * 0.80

W, H = 1080, 1920
MAX_W = W - 140  # Strict >= 70px margin on left and right!
out_mp4 = FIG / "roman_lenses_9x16_v5.mp4"

f_title = get_font(44, bold=True)
f_tag = get_font(25, bold=True)
f_sub = get_font(28, bold=False)
f_wm = get_font(24, bold=True)

cmd = [
    "ffmpeg", "-y",
    "-f", "rawvideo", "-vcodec", "rawvideo",
    "-s", f"{W}x{H}", "-pix_fmt", "rgb24", "-r", str(FPS),
    "-i", "-",
    "-i", str(WAV_PATH),
    "-c:v", "libx264", "-preset", "medium", "-crf", "18", "-pix_fmt", "yuv420p",
    "-c:a", "aac", "-b:a", "192k", "-shortest",
    str(out_mp4),
]
proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

box = 780
bx = (W - box) // 2
by = 540

for fi in range(N_FRAMES):
    t = fi / FPS
    canvas = Image.new("RGB", (W, H), (11, 14, 20))
    draw = ImageDraw.Draw(canvas)

    if t < T1:
        u = t / T1
        z = 1.0 + 0.26 * smoothstep(u)
        im_a = zoom_crop(ctrl_nat, z, box, Image.Resampling.NEAREST)
        im_b = zoom_crop(ctrl_sub, z, box, Image.Resampling.NEAREST)
        t_mid = T1 * 0.58
        if t < t_mid:
            frame_box = im_a
            badge = "COSMIC MAGNIFYING GLASS: KNOWN EINSTEIN ARC (SL2S)"
            cap = "NASA Roman Space Telescope  |  0.055\"/px space image"
        else:
            alpha = smoothstep((t - t_mid) / 1.1)
            frame_box = Image.blend(im_a, im_b, alpha)
            badge = "CALIBRATION CONTROL: FOREGROUND SUBTRACTED"
            cap = "Blue Einstein arc at 1.42\" radius  |  3,426 extended galaxies scanned"
        canvas.paste(frame_box, (bx, by))
        draw.rectangle([bx - 3, by - 3, bx + box + 3, by + box + 3], outline=(100, 116, 139), width=3)
        hdr = "Hunting New Gravitational Lenses in NASA Roman"

    elif t < T2:
        seg_d = T2 - T1
        u = (t - T1) / seg_d
        z = 1.0 + 0.24 * smoothstep(u)
        im_g = zoom_crop(ls_r1, z, box, Image.Resampling.BILINEAR)
        im_r = zoom_crop(r1_nat, z, box, Image.Resampling.NEAREST)
        im_s = zoom_crop(r1_sub, z, box, Image.Resampling.NEAREST)
        if u < 0.26:
            frame_box = im_g
            badge = "LEAD CANDIDATE: RLENS-01 (GROUND TELESCOPE)"
            cap = "Legacy Surveys DR10: blurry orange smudge (missed)"
            bcol = (148, 163, 184)
        elif u < 0.62:
            w_frac = smoothstep((u - 0.26) / 0.22)
            split_x = int(round(box * w_frac))
            frame_box = im_g.copy()
            if split_x > 0:
                frame_box.paste(im_r.crop((0, 0, split_x, box)), (0, 0))
            d_b = ImageDraw.Draw(frame_box)
            if 2 < split_x < box - 2:
                d_b.line([(split_x, 0), (split_x, box)], fill=(56, 189, 248), width=4)
            badge = "LEAD CANDIDATE: RLENS-01 (GRADE B+ | 0/12 CATALOGS)"
            cap = "NASA Roman resolves a detached blue arc (1.62\")"
            bcol = (56, 189, 248)
        else:
            alpha = smoothstep((u - 0.62) / 0.18)
            frame_box = Image.blend(im_r, im_s, alpha)
            badge = "RLENS-01: FOREGROUND SUBTRACTED (1.62\" RADIUS)"
            cap = "Clean dark gap between red elliptical & blue arc (0/12 catalogs)"
            bcol = (56, 189, 248)
        canvas.paste(frame_box, (bx, by))
        draw.rectangle([bx - 3, by - 3, bx + box + 3, by + box + 3], outline=bcol, width=4)
        hdr = "RLENS-01: Unresolved From Ground, Sharp in Roman"

    elif t < T3:
        seg_d = T3 - T2
        t_half = T2 + 0.5 * seg_d
        if t < t_half:
            u = (t - T2) / (0.5 * seg_d)
            z = 1.06 + 0.18 * smoothstep(u)
            im_a = zoom_crop(r2_nat, z, box, Image.Resampling.NEAREST)
            im_b = zoom_crop(r2_sub, z, box, Image.Resampling.NEAREST)
            alpha = smoothstep((u - 0.38) / 0.28)
            frame_box = Image.blend(im_a, im_b, alpha)
            badge = "CANDIDATE #2: RLENS-02 (GRADE B | 0.64\" SW ARC)"
            cap = "Compact blue arc deblended cleanly below ground blur limits"
        else:
            u = (t - t_half) / (0.5 * seg_d)
            z = 1.06 + 0.18 * smoothstep(u)
            im_a = zoom_crop(r3_nat, z, box, Image.Resampling.NEAREST)
            im_b = zoom_crop(r3_sub, z, box, Image.Resampling.NEAREST)
            alpha = smoothstep((u - 0.38) / 0.28)
            frame_box = Image.blend(im_a, im_b, alpha)
            badge = "CANDIDATE #3: RLENS-03 (GRADE C+ | 0.87\" EXCESS)"
            cap = "Round red elliptical with compact blue excess below ground seeing"
        canvas.paste(frame_box, (bx, by))
        draw.rectangle([bx - 3, by - 3, bx + box + 3, by + box + 3], outline=(56, 189, 248), width=4)
        hdr = "Sub-Arcsecond Candidates Below Ground Seeing"

    else:
        hdr = "5 Roman Gravitational Lens Candidates"
        badge = "0/12 XMM-LSS LENS CATALOGS | AWAITING SPECTROSCOPY"
        cap = "Scanned 3,426 extended galaxies across 22 deep tiles (0.11 sq deg)"
        stamps = [
            ("RLENS-01 (B+)", r1_nat, r1_sub, (56, 189, 248)),
            ("RLENS-02 (B)", r2_nat, r2_sub, (56, 189, 248)),
            ("RLENS-03 (C+)", r3_nat, r3_sub, (251, 191, 36)),
            ("RLENS-04 (C)", r4_nat, r4_sub, (251, 191, 36)),
            ("RLENS-05 (C)", r5_nat, r5_sub, (251, 191, 36)),
        ]
        alpha = smoothstep((t - (T3 + 1.6)) / 1.4)
        s_sz = 290
        gap = 36
        coords = [
            (W // 2 - s_sz - gap - s_sz // 2, 560),
            (W // 2 - s_sz // 2, 560),
            (W // 2 + s_sz // 2 + gap, 560),
            (W // 2 - s_sz - gap // 2, 970),
            (W // 2 + gap // 2, 970),
        ]
        for (lbl, im_a, im_b, col), (sx, sy) in zip(stamps, coords):
            bl = Image.blend(im_a.resize((s_sz, s_sz), Image.Resampling.NEAREST),
                             im_b.resize((s_sz, s_sz), Image.Resampling.NEAREST), alpha)
            canvas.paste(bl, (sx, sy))
            draw.rectangle([sx - 3, sy - 3, sx + s_sz + 3, sy + s_sz + 3], outline=col, width=3)
            draw.text((sx + s_sz // 2, sy + s_sz + 14), lbl, fill=col, font=f_tag, anchor="mt")

    # Top-right safe corner watermark
    draw.text((W - 54, 76), "@rpinho_sci", fill=(148, 163, 184), font=f_wm, anchor="rt")
    # Wrapped 2-line header + badge with >=70px left/right margins
    y_after_hdr = draw_wrapped_centered(draw, hdr, f_title, W // 2, 165, MAX_W, (248, 250, 252), line_gap=12)
    draw_wrapped_centered(draw, badge, f_tag, W // 2, y_after_hdr + 14, MAX_W, (56, 189, 248), line_gap=8)
    # Wrapped bottom caption with >=70px left/right margins
    draw_wrapped_centered(draw, cap, f_sub, W // 2, H - 360, MAX_W, (203, 213, 225), line_gap=10)

    proc.stdin.write(canvas.tobytes())

proc.stdin.close()
proc.wait()
if proc.returncode != 0:
    raise RuntimeError("ffmpeg failed")
print(f"Rendered {out_mp4} ({out_mp4.stat().st_size/1e6:.2f} MB)", flush=True)

prov = {
    "video_16x9": "figures/roman_lenses_16x9_v4.mp4",
    "video_9x16": "figures/roman_lenses_9x16_v5.mp4",
    "ai_broll_used": False,
    "sources": [
        {"kind": "real_telescope_data", "description": "NASA Roman Space Telescope WFI Program 1400 calibrated skycell coadds (F087, F146, F213) via STScI MAST", "ai_generated": False},
        {"kind": "real_telescope_data", "description": "Legacy Surveys DR10 ground-based optical cutout (RLENS-01) via legacysurvey.org", "ai_generated": False},
    ],
    "narration": {
        "engine": "gemini-3.8-flash-tts",
        "voice": "Charon",
        "style_override": None,
        "atempo": 1.07,
        "script_path": "results/vo_script_v4.txt",
    },
}
(RES / "provenance_v5.json").write_text(json.dumps(prov, indent=2))

for ts in [0, 12, 24]:
    subprocess.run([
        "ffmpeg", "-y", "-ss", str(ts), "-i", str(out_mp4), "-vframes", "1",
        str(FIG / f"_kf_9x16_v5_{ts:02d}s.png")
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("Extracted v5 QC frames at 00s, 12s, 24s!", flush=True)
