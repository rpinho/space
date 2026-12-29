#!/usr/bin/env python3
"""
Render 16:9 (1920x1080, X) and 9:16 (1080x1920, IG Reels / TikTok) real-pixel
zoom-in cinema videos synced to results/vo_charon.wav (33.5s, plain Charon).
100% real NASA Roman WFI + Legacy Surveys DR10 pixels, zero AI b-roll!
Writes results/provenance.json and extracts verification keyframes.
"""
import json
import subprocess
import sys
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import make_lupton_rgb

ROOT = Path(".")
RAW = ROOT / "raw_sources"
RES = ROOT / "results"
FIG = ROOT / "figures"

FPS = 30
DUR = 33.8
N_FRAMES = int(round(DUR * FPS))

# Load fonts (macOS Helvetica / Arial / DejaVu fallback)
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

def load_rgb_pair(orig_id, crop_half=42):
    npz = np.load(RES / f"cutout_{orig_id}.npz")
    cb, cg, cr = npz["cb"], npz["cg"], npz["cr"]
    b_res, g_res, r_res = npz["b_res"], npz["g_res"], npz["r_res"]
    half = cb.shape[0] // 2
    rgb_nat = make_lupton_rgb(cb, cg, cr, half, stretch=0.38, Q=8.5)
    rgb_sub = make_lupton_rgb(b_res, g_res, r_res, half, stretch=0.20, Q=6.5)
    c0, c1 = half - crop_half, half + crop_half + 1
    # Flip vertically so origin='lower' matches astronomical North-up orientation
    nat_u8 = (np.flipud(rgb_nat[c0:c1, c0:c1]) * 255).astype(np.uint8)
    sub_u8 = (np.flipud(rgb_sub[c0:c1, c0:c1]) * 255).astype(np.uint8)
    return Image.fromarray(nat_u8), Image.fromarray(sub_u8)

ctrl_nat, ctrl_sub = load_rgb_pair("CTRL-SL2S", 42)
r1_nat, r1_sub = load_rgb_pair("R1-07", 42)
r2_nat, r2_sub = load_rgb_pair("B2-02", 38)
r3_nat, r3_sub = load_rgb_pair("B2-10", 38)
r4_nat, r4_sub = load_rgb_pair("R1-24", 38)
r5_nat, r5_sub = load_rgb_pair("R1-39", 38)

# Ground-based Legacy DR10 cutout for RLENS-01 matched to 4.6"x4.6"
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

def render_video(out_mp4, W, H, is_vertical=False):
    f_title = get_font(54 if not is_vertical else 48, bold=True)
    f_sub = get_font(30 if not is_vertical else 28, bold=False)
    f_tag = get_font(26 if not is_vertical else 26, bold=True)
    f_wm = get_font(24, bold=True)
    f_sm = get_font(22, bold=False)

    cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-vcodec", "rawvideo",
        "-s", f"{W}x{H}", "-pix_fmt", "rgb24", "-r", str(FPS),
        "-i", "-",
        "-i", str(RES / "vo_charon_v2.wav"),
        "-c:v", "libx264", "-preset", "medium", "-crf", "18", "-pix_fmt", "yuv420p",
        "-c:a", "aac", "-b:a", "192k", "-shortest",
        str(out_mp4),
    ]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    box = 680 if not is_vertical else 780
    bx = (W - box) // 2
    by = (H - box) // 2 + (30 if not is_vertical else 20)

    for fi in range(N_FRAMES):
        t = fi / FPS
        canvas = Image.new("RGB", (W, H), (11, 14, 20))
        draw = ImageDraw.Draw(canvas)

        if t < 8.5:
            # Scene 1: Calibration Control (SL2S J021737-051329)
            u = t / 8.5
            z = 1.0 + 0.25 * smoothstep(u)
            im_a = zoom_crop(ctrl_nat, z, box, Image.Resampling.NEAREST)
            im_b = zoom_crop(ctrl_sub, z, box, Image.Resampling.NEAREST)
            if t < 4.5:
                frame_box = im_a
                badge = "CALIBRATION CONTROL: KNOWN EINSTEIN ARC (SL2S)"
                cap = "NASA Roman Space Telescope  |  Native 0.055\"/px space image"
            else:
                alpha = smoothstep((t - 4.5) / 1.5)
                frame_box = Image.blend(im_a, im_b, alpha)
                badge = "CALIBRATION CONTROL: FOREGROUND GALAXY SUBTRACTED"
                cap = "Blue Einstein arc recovered at 1.42\" radius  |  3,426 extended galaxies scanned"
            canvas.paste(frame_box, (bx, by))
            draw.rectangle([bx - 3, by - 3, bx + box + 3, by + box + 3], outline=(100, 116, 139), width=3)
            hdr = "Hunting New Gravitational Lenses in NASA Roman"

        elif t < 18.5:
            # Scene 2: HERO RLENS-01 (Ground -> Wipe to Roman -> Blend to Subtracted)
            u = (t - 8.5) / 10.0
            z = 1.0 + 0.22 * smoothstep(u)
            im_g = zoom_crop(ls_r1, z, box, Image.Resampling.BILINEAR)
            im_r = zoom_crop(r1_nat, z, box, Image.Resampling.NEAREST)
            im_s = zoom_crop(r1_sub, z, box, Image.Resampling.NEAREST)
            if t < 11.2:
                frame_box = im_g
                badge = "LEAD CANDIDATE: RLENS-01 (GROUND TELESCOPE)"
                cap = "Legacy Surveys DR10: blurry orange smudge (completely missed)"
                bcol = (148, 163, 184)
            elif t < 14.2:
                w_frac = smoothstep((t - 11.2) / 1.8)
                split_x = int(round(box * w_frac))
                frame_box = im_g.copy()
                if split_x > 0:
                    frame_box.paste(im_r.crop((0, 0, split_x, box)), (0, 0))
                d_b = ImageDraw.Draw(frame_box)
                if 2 < split_x < box - 2:
                    d_b.line([(split_x, 0), (split_x, box)], fill=(56, 189, 248), width=4)
                badge = "LEAD CANDIDATE: RLENS-01 (GRADE B+  |  0/12 CATALOGS)"
                cap = "NASA Roman Space Telescope resolves a detached blue arc (1.6\")"
                bcol = (56, 189, 248)
            else:
                alpha = smoothstep((t - 14.2) / 1.6)
                frame_box = Image.blend(im_r, im_s, alpha)
                badge = "RLENS-01: FOREGROUND SUBTRACTED (1.6\" ARC RADIUS)"
                cap = "Clean dark gap between red elliptical & blue arc  |  0/12 XMM-LSS catalogs"
                bcol = (56, 189, 248)
            canvas.paste(frame_box, (bx, by))
            draw.rectangle([bx - 3, by - 3, bx + box + 3, by + box + 3], outline=bcol, width=4)
            hdr = "RLENS-01: Unresolved From Ground, Sharp in Roman"

        elif t < 26.5:
            # Scene 3: Compact Sub-Arcsecond Pair (RLENS-02 & RLENS-03)
            if t < 22.5:
                u = (t - 18.5) / 4.0
                z = 1.05 + 0.2 * smoothstep(u)
                im_a = zoom_crop(r2_nat, z, box, Image.Resampling.NEAREST)
                im_b = zoom_crop(r2_sub, z, box, Image.Resampling.NEAREST)
                alpha = smoothstep((t - 20.3) / 1.2)
                frame_box = Image.blend(im_a, im_b, alpha)
                badge = "CANDIDATE #2: RLENS-02 (GRADE B  |  0.64\" SW ARC)"
                cap = "Compact blue arc deblended cleanly below ground seeing"
            else:
                u = (t - 22.5) / 4.0
                z = 1.05 + 0.2 * smoothstep(u)
                im_a = zoom_crop(r3_nat, z, box, Image.Resampling.NEAREST)
                im_b = zoom_crop(r3_sub, z, box, Image.Resampling.NEAREST)
                alpha = smoothstep((t - 24.3) / 1.2)
                frame_box = Image.blend(im_a, im_b, alpha)
                badge = "CANDIDATE #3: RLENS-03 (GRADE C+  |  0.87\" EXCESS)"
                cap = "Round red elliptical with compact blue excess below ground seeing"
            canvas.paste(frame_box, (bx, by))
            draw.rectangle([bx - 3, by - 3, bx + box + 3, by + box + 3], outline=(56, 189, 248), width=4)
            hdr = "Sub-Arcsecond Candidates Below Ground Seeing"

        else:
            # Scene 4: 5-Candidate Summary Gallery
            hdr = "5 Roman Gravitational Lens Candidates"
            badge = "0/12 XMM-LSS LENS CATALOGS  |  AWAITING SPECTROSCOPY"
            cap = "Scanned 3,426 galaxies across 22 deep Program 1400 tiles (0.11 sq deg)"
            stamps = [
                ("RLENS-01 (B+)", r1_nat, r1_sub, (56, 189, 248)),
                ("RLENS-02 (B)", r2_nat, r2_sub, (56, 189, 248)),
                ("RLENS-03 (C+)", r3_nat, r3_sub, (251, 191, 36)),
                ("RLENS-04 (C)", r4_nat, r4_sub, (251, 191, 36)),
                ("RLENS-05 (C)", r5_nat, r5_sub, (251, 191, 36)),
            ]
            alpha = smoothstep((t - 29.0) / 1.8)
            if not is_vertical:
                s_sz = 310
                gap = 42
                total_w = 5 * s_sz + 4 * gap
                x0 = (W - total_w) // 2
                y0 = (H - s_sz) // 2 + 20
                for k, (lbl, im_a, im_b, col) in enumerate(stamps):
                    sx = x0 + k * (s_sz + gap)
                    bl = Image.blend(im_a.resize((s_sz, s_sz), Image.Resampling.NEAREST),
                                     im_b.resize((s_sz, s_sz), Image.Resampling.NEAREST), alpha)
                    canvas.paste(bl, (sx, y0))
                    draw.rectangle([sx - 3, y0 - 3, sx + s_sz + 3, y0 + s_sz + 3], outline=col, width=3)
                    draw.text((sx + s_sz // 2, y0 + s_sz + 18), lbl, fill=col, font=f_tag, anchor="mt")
            else:
                # 2 rows (3 + 2) for 9:16 vertical
                s_sz = 290
                gap = 36
                coords = [
                    (W // 2 - s_sz - gap - s_sz // 2, 520),
                    (W // 2 - s_sz // 2, 520),
                    (W // 2 + s_sz // 2 + gap, 520),
                    (W // 2 - s_sz - gap // 2, 930),
                    (W // 2 + gap // 2, 930),
                ]
                for (lbl, im_a, im_b, col), (sx, sy) in zip(stamps, coords):
                    bl = Image.blend(im_a.resize((s_sz, s_sz), Image.Resampling.NEAREST),
                                     im_b.resize((s_sz, s_sz), Image.Resampling.NEAREST), alpha)
                    canvas.paste(bl, (sx, sy))
                    draw.rectangle([sx - 3, sy - 3, sx + s_sz + 3, sy + s_sz + 3], outline=col, width=3)
                    draw.text((sx + s_sz // 2, sy + s_sz + 14), lbl, fill=col, font=f_tag, anchor="mt")

        # Draw Header, Badge, Caption, and subtle @rpinho_sci watermark
        if not is_vertical:
            draw.text((W // 2, 48), hdr, fill=(248, 250, 252), font=f_title, anchor="mt")
            draw.text((W // 2, 118), badge, fill=(56, 189, 248), font=f_tag, anchor="mt")
            draw.text((W // 2, H - 72), cap, fill=(203, 213, 225), font=f_sub, anchor="mt")
            # Bottom-right watermark for 16:9
            draw.text((W - 36, H - 30), "@rpinho_sci", fill=(148, 163, 184), font=f_wm, anchor="rb")
        else:
            # Top-right safe corner watermark for 9:16 (above UI overlays!)
            draw.text((W - 42, 72), "@rpinho_sci", fill=(148, 163, 184), font=f_wm, anchor="rt")
            draw.text((W // 2, 165), hdr, fill=(248, 250, 252), font=f_title, anchor="mt")
            draw.text((W // 2, 245), badge, fill=(56, 189, 248), font=f_tag, anchor="mt")
            draw.text((W // 2, H - 340), cap, fill=(203, 213, 225), font=f_sub, anchor="mt")

        proc.stdin.write(canvas.tobytes())

    proc.stdin.close()
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"ffmpeg failed for {out_mp4}")
    print(f"Rendered {out_mp4} ({out_mp4.stat().st_size/1e6:.2f} MB)", flush=True)

# Write provenance.json (100% real telescope pixels, zero AI b-roll)
prov = {
    "video_16x9": str(FIG / "roman_lenses_16x9_v2.mp4"),
    "video_9x16": str(FIG / "roman_lenses_9x16_v2.mp4"),
    "ai_broll_used": False,
    "sources": [
        {"kind": "real_telescope_data", "description": "NASA Roman Space Telescope WFI Program 1400 calibrated skycell coadds (F087, F146, F213) via STScI MAST", "ai_generated": False},
        {"kind": "real_telescope_data", "description": "Legacy Surveys DR10 ground-based optical cutout (RLENS-01) via legacysurvey.org", "ai_generated": False},
    ],
    "narration": {
        "engine": "gemini-3.8-flash-tts",
        "voice": "Charon",
        "style_override": None,
        "script_path": str(RES / "vo_script_v2.txt"),
    },
}
(RES / "provenance.json").write_text(json.dumps(prov, indent=2))

render_video(FIG / "roman_lenses_16x9_v2.mp4", 1920, 1080, is_vertical=False)
render_video(FIG / "roman_lenses_9x16_v2.mp4", 1080, 1920, is_vertical=True)

# Extract keyframes at t=3s, 13s, 21s, 30s for visual inspection
for tag, mp4 in [("16x9", FIG / "roman_lenses_16x9_v2.mp4"), ("9x16", FIG / "roman_lenses_9x16_v2.mp4")]:
    for ts in [3, 13, 21, 30]:
        subprocess.run([
            "ffmpeg", "-y", "-ss", str(ts), "-i", str(mp4), "-vframes", "1",
            str(FIG / f"_kf_{tag}_{ts}s.png")
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
print("Extracted verification keyframes!", flush=True)
