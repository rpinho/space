#!/usr/bin/env python3
"""
Add natural 1.0x Charon TTS narration (verified clean v4b take, zero glitches),
subtle -23 dB ambient space pad, and synced burned-in captions to the v4 16:9 and 9:16
3D Keplerian loops for WDS 21179+2630 AB.
"""
import json
import math
import subprocess
import wave
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"
RES = ROOT / "results"

RAW_WAV = RES / "wds21179_charon_raw_v4b.wav"
PADDED_WAV = RES / "wds21179_charon_padded_v4.wav"
PAD_WAV = RES / "wds21179_ambient_pad_v4.wav"
MIX_WAV = RES / "wds21179_narrated_mix_v4.wav"

SRC_16X9 = FIG / "_wds21179_base_16x9_v4.mp4"
SRC_9X16 = FIG / "_wds21179_base_9x16_v4.mp4"
OUT_16X9 = FIG / "wds21179_6star_sextuple_narrated_16x9_v4.mp4"
OUT_9X16 = FIG / "wds21179_6star_sextuple_narrated_9x16_v4.mp4"
ASS_16X9 = RES / "wds21179_captions_16x9_v4.ass"
ASS_9X16 = RES / "wds21179_captions_9x16_v4.ass"


def read_wav_mono(path: Path):
    with wave.open(str(path), "rb") as wf:
        sr = wf.getframerate()
        nch = wf.getnchannels()
        sw = wf.getsampwidth()
        raw = wf.readframes(wf.getnframes())
    assert sw == 2, f"Expected 16-bit PCM, got {sw * 8}-bit"
    data = np.frombuffer(raw, dtype=np.int16).astype(np.float32) / 32768.0
    if nch > 1:
        data = data.reshape(-1, nch).mean(axis=1)
    return sr, data


def write_wav_mono(path: Path, sr: int, samples: np.ndarray):
    clipped = np.clip(samples, -1.0, 1.0)
    pcm = (clipped * 32767.0).astype(np.int16)
    with wave.open(str(path), "wb") as wf:
        wf.setnchannels(1)
        wf.setsampwidth(2)
        wf.setframerate(sr)
        wf.writeframes(pcm.tobytes())


def pad_clean_voice(wav_path: Path, out_wav: Path, lead_s: float = 0.20, tail_s: float = 1.50):
    """Keep 100% untouched natural 1.0x Charon speech (zero mid-word cuts) + clean lead/tail."""
    sr, data = read_wav_mono(wav_path)
    lead = np.zeros(int(lead_s * sr), dtype=np.float32)
    tail = np.zeros(int(tail_s * sr), dtype=np.float32)
    out = np.concatenate([lead, data, tail])
    write_wav_mono(out_wav, sr, out)
    return sr, len(out) / sr, lead_s


def build_ambient_pad(out_wav: Path, duration: float, sr: int = 48000):
    n = int(math.ceil(duration * sr))
    t = np.arange(n, dtype=np.float64) / sr
    lfo1 = 0.85 + 0.15 * np.sin(2 * np.pi * 0.11 * t)
    lfo2 = 0.85 + 0.15 * np.sin(2 * np.pi * 0.07 * t + 1.2)
    pad = (
        0.45 * np.sin(2 * np.pi * 65.41 * t) * lfo1
        + 0.30 * np.sin(2 * np.pi * 98.00 * t) * lfo2
        + 0.18 * np.sin(2 * np.pi * 130.81 * t) * lfo1
        + 0.09 * np.sin(2 * np.pi * 196.00 * t) * lfo2
    )
    rms = np.sqrt(np.mean(pad ** 2)) + 1e-12
    target_rms = 10 ** (-39.0 / 20.0)
    pad = (pad / rms) * target_rms
    fi = min(int(0.8 * sr), n // 4)
    fo = min(int(1.4 * sr), n // 4)
    pad[:fi] *= np.linspace(0.0, 1.0, fi)
    pad[-fo:] *= np.linspace(1.0, 0.0, fo)
    write_wav_mono(out_wav, sr, pad.astype(np.float32))


def mix_audio(voice_wav: Path, pad_wav: Path, out_wav: Path):
    cmd = [
        "ffmpeg", "-y",
        "-i", str(voice_wav),
        "-i", str(pad_wav),
        "-filter_complex",
        "[0:a]aresample=48000,highpass=f=70,loudnorm=I=-16:TP=-1.5:LRA=9[v];"
        "[1:a]aresample=48000[p];"
        "[v][p]amix=inputs=2:duration=first:dropout_transition=0:normalize=0,pan=stereo|c0=c0|c1=c0[aout]",
        "-map", "[aout]",
        "-c:a", "pcm_s16le",
        str(out_wav),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def fmt_ass_time(sec: float) -> str:
    sec = max(0.0, sec)
    h = int(sec // 3600)
    m = int((sec % 3600) // 60)
    s = int(sec % 60)
    cs = int(round((sec - int(sec)) * 100))
    if cs == 100:
        s += 1
        cs = 0
    return f"{h}:{m:02d}:{s:02d}.{cs:02d}"


def write_ass(path: Path, cues, width: int, height: int, fontsize: int, margin_v: int, margin_h: int):
    header = f"""[Script Info]
ScriptType: v4.00+
PlayResX: {width}
PlayResY: {height}
WrapStyle: 2
ScaledBorderAndShadow: yes

[V4+ Styles]
Format: Name, Fontname, Fontsize, PrimaryColour, SecondaryColour, OutlineColour, BackColour, Bold, Italic, Underline, StrikeOut, ScaleX, ScaleY, Spacing, Angle, BorderStyle, Outline, Shadow, Alignment, MarginL, MarginR, MarginV, Encoding
Style: Cap,DejaVu Sans,{fontsize},&H00FFFFFF,&H00FFFFFF,&H99060913,&H99060913,-1,0,0,0,100,100,0.4,0,3,12,0,2,{margin_h},{margin_h},{margin_v},1

[Events]
Format: Layer, Start, End, Style, Name, MarginL, MarginR, MarginV, Effect, Text
"""
    lines = [header]
    for start, end, text in cues:
        lines.append(f"Dialogue: 0,{fmt_ass_time(start)},{fmt_ass_time(end)},Cap,,0,0,0,,{text}\n")
    path.write_text("".join(lines), encoding="utf-8")


def render_narrated_video(src_mp4: Path, mix_wav: Path, ass_path: Path, out_mp4: Path, duration: float):
    ass_esc = str(ass_path).replace("\\", "\\\\").replace(":", "\\:")
    cmd = [
        "ffmpeg", "-y",
        "-stream_loop", "-1",
        "-i", str(src_mp4),
        "-i", str(mix_wav),
        "-t", f"{duration:.3f}",
        "-vf", f"ass='{ass_esc}'",
        "-map", "0:v:0",
        "-map", "1:a:0",
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-preset", "medium",
        "-c:a", "aac", "-b:a", "192k", "-ar", "48000",
        "-movflags", "+faststart",
        "-shortest",
        str(out_mp4),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def main():
    sr, dur, off = pad_clean_voice(RAW_WAV, PADDED_WAV, lead_s=0.20, tail_s=1.50)
    print(f"Padded Charon v4 WAV: {dur:.3f}s (lead={off:.2f}s, untouched natural 1.0x speech)")

    # Exact silencedetect-verified timestamps from wds21179_charon_raw_v4b.wav (+ off):
    # 0.00 -> 1.29: "Remember that 5-star system?"
    # 1.81 -> 5.35: "I just scanned 12,422 star systems in Gaia's brand-new data"
    # 5.55 -> 8.55: "and found a candidate 6-star system 540 light-years away."
    # 8.84 -> 11.01: "Thought to be two stars since 1897,"
    # 11.20 -> 13.42: "Subsystem B is a confirmed 3-star triple."
    # 13.99 -> 18.03: "Subsystem A has an unexplained wobble 991 times too strong for its partner,"
    # 18.31 -> 19.69: "pointing to a hidden sixth body."
    # 20.04 -> 21.95: "Zero random hits in a thousand sky shuffles."

    cues_16x9 = [
        (off + 0.00, off + 1.55, "Remember that 5-star system?"),
        (off + 1.75, off + 5.45, "I just scanned 12,422 star systems in Gaia's brand-new data"),
        (off + 5.48, off + 8.68, "and found a candidate 6-star system 540 light-years away."),
        (off + 8.78, off + 11.10, "Thought to be two stars since 1897,"),
        (off + 11.15, off + 13.70, "Subsystem B is a confirmed 3-star triple."),
        (off + 13.92, off + 18.18, "Subsystem A has an unexplained wobble 991x too strong for its partner,"),
        (off + 18.24, off + 19.88, "pointing to a hidden 6th body."),
        (off + 19.96, dur - 0.15, "Zero random hits in a thousand sky shuffles."),
    ]

    cues_9x16 = [
        (off + 0.00, off + 1.55, "Remember that 5-star system?"),
        (off + 1.75, off + 5.45, "I just scanned 12,422 star systems\\Nin Gaia's brand-new data"),
        (off + 5.48, off + 8.68, "and found a candidate 6-star system\\N540 light-years away."),
        (off + 8.78, off + 11.10, "Thought to be two stars since 1897,"),
        (off + 11.15, off + 13.70, "Subsystem B is a confirmed\\N3-star triple."),
        (off + 13.92, off + 18.18, "Subsystem A has a 991x unexplained\\Nwobble too strong for its partner,"),
        (off + 18.24, off + 19.88, "pointing to a hidden 6th body."),
        (off + 19.96, dur - 0.15, "Zero random hits in a\\Nthousand sky shuffles."),
    ]

    write_ass(ASS_16X9, cues_16x9, width=1920, height=1080, fontsize=44, margin_v=84, margin_h=120)
    write_ass(ASS_9X16, cues_9x16, width=1080, height=1920, fontsize=46, margin_v=145, margin_h=72)

    build_ambient_pad(PAD_WAV, duration=dur, sr=48000)
    mix_audio(PADDED_WAV, PAD_WAV, MIX_WAV)

    render_narrated_video(SRC_16X9, MIX_WAV, ASS_16X9, OUT_16X9, duration=dur)
    render_narrated_video(SRC_9X16, MIX_WAV, ASS_9X16, OUT_9X16, duration=dur)

    prov = {
        "project": "WDS 21179+2630 AB Candidate 6-Star Sextuple (Gaia DR4)",
        "sources": [
            "ESA Gaia DR4 public archive (nss_multiple_orbits, nss_masses, gaia_source)",
            "Pure Python/Matplotlib 3D Keplerian orbital solver (scripts/14_render_base_loops_v4.py)",
            "Charon voice narration via gemini-3.8-flash-tts (untouched 1.0x take, audio-verified)",
            "Procedural harmonic sine ambient pad via numpy/ffmpeg (-23 dB below narration)",
            "Burned-in ASS captions via ffmpeg libass",
        ],
    }
    (FIG / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

    # Extract QC keyframes at 17.5s (leftmost Ac excursion where H clipped in v3!) and 21.5s (final caption)
    subprocess.run([
        "ffmpeg", "-y", "-ss", "17.5", "-i", str(OUT_16X9),
        "-frames:v", "1", str(FIG / "_qc_narrated_16x9_v4.png"),
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([
        "ffmpeg", "-y", "-ss", "17.5", "-i", str(OUT_9X16),
        "-frames:v", "1", str(FIG / "_qc_narrated_9x16_v4.png"),
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    # Extract final mixed audio track from 16:9 MP4 to verify end-to-end rendered audio!
    subprocess.run([
        "ffmpeg", "-y", "-i", str(OUT_16X9),
        "-vn", "-acodec", "pcm_s16le", "-ar", "24000", "-ac", "1",
        str(RES / "_qc_final_audio_v4.wav"),
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    print("Rendered v4:")
    print(f"  16:9 -> {OUT_16X9} ({OUT_16X9.stat().st_size:,} bytes)")
    print(f"  9:16 -> {OUT_9X16} ({OUT_9X16.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
