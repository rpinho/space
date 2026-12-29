#!/usr/bin/env python3
"""
Add natural 1.0x Charon TTS narration (silencedetect-trimmed), subtle -23 dB ambient space pad,
and synced burned-in captions to the 16:9 and 9:16 3D Keplerian orbital loops for WDS 21179+2630 AB.
"""
import json
import math
import re
import subprocess
import wave
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"
RES = ROOT / "results"

RAW_WAV = RES / "wds21179_charon_raw.wav"
TRIM_WAV = RES / "wds21179_charon_trimmed.wav"
PAD_WAV = RES / "wds21179_ambient_pad.wav"
MIX_WAV = RES / "wds21179_narrated_mix.wav"
SCRIPT_TXT = RES / "wds21179_6star_vo_script.txt"
RECEIPT_JSON = RES / "x_benchmark_receipt.json"

SRC_16X9 = FIG / "wds21179_6star_sextuple_16x9_v1.mp4"
SRC_9X16 = FIG / "wds21179_6star_sextuple_9x16_v1.mp4"
OUT_16X9 = FIG / "wds21179_6star_sextuple_narrated_16x9_v2.mp4"
OUT_9X16 = FIG / "wds21179_6star_sextuple_narrated_9x16_v2.mp4"
ASS_16X9 = RES / "wds21179_captions_16x9.ass"
ASS_9X16 = RES / "wds21179_captions_9x16.ass"


def detect_silences(wav_path: Path, noise_db: float = -38.0, min_dur: float = 0.18):
    cmd = [
        "ffmpeg", "-i", str(wav_path),
        "-af", f"silencedetect=noise={noise_db}dB:d={min_dur}",
        "-f", "null", "-",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    silences = []
    cur_start = None
    for line in proc.stderr.splitlines():
        m_start = re.search(r"silence_start:\s*([0-9.]+)", line)
        if m_start:
            cur_start = float(m_start.group(1))
        m_end = re.search(r"silence_end:\s*([0-9.]+)", line)
        if m_end and cur_start is not None:
            silences.append((cur_start, float(m_end.group(1))))
            cur_start = None
    return silences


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


def trim_silences_and_get_chunks(wav_path: Path, out_wav: Path, max_gap: float = 0.19):
    """Trim leading/trailing silence and tighten internal pauses > max_gap while keeping 1.0x speed."""
    sr, data = read_wav_mono(wav_path)
    total_dur = len(data) / sr
    silences = detect_silences(wav_path, noise_db=-38.0, min_dur=0.18)

    # Merge tiny consecutive silences separated by <0.15s breath/click
    merged = []
    for s, e in silences:
        if merged and s - merged[-1][1] < 0.15:
            merged[-1] = (merged[-1][0], e)
        else:
            merged.append((s, e))

    # Build speech intervals
    speech = []
    pos = 0.0
    for s, e in merged:
        if s > pos + 0.05:
            speech.append((pos, s))
        pos = e
    if total_dur > pos + 0.05:
        speech.append((pos, total_dur))

    # Trim leading/trailing near-silence on first/last speech chunk
    thresh = 10 ** (-40.0 / 20.0)
    if speech:
        s0, e0 = speech[0]
        seg = data[int(s0 * sr):int(e0 * sr)]
        nz = np.where(np.abs(seg) > thresh)[0]
        if len(nz):
            speech[0] = (s0 + max(0, nz[0] - int(0.02 * sr)) / sr, e0)
        sn, en = speech[-1]
        seg = data[int(sn * sr):int(en * sr)]
        nz = np.where(np.abs(seg) > thresh)[0]
        if len(nz):
            speech[-1] = (sn, sn + min(len(seg), nz[-1] + int(0.06 * sr)) / sr)

    fade_n = int(0.008 * sr)
    lead_pad = np.zeros(int(0.08 * sr), dtype=np.float32)
    tail_pad = np.zeros(int(0.32 * sr), dtype=np.float32)

    pieces = [lead_pad]
    t_cursor = len(lead_pad) / sr
    mapped_chunks = []

    for i, (s, e) in enumerate(speech):
        seg = data[int(s * sr):int(e * sr)].copy()
        if len(seg) > 2 * fade_n:
            ramp = np.linspace(0.0, 1.0, fade_n, dtype=np.float32)
            seg[:fade_n] *= ramp
            seg[-fade_n:] *= ramp[::-1]
        c_start = t_cursor
        c_end = t_cursor + len(seg) / sr
        mapped_chunks.append((c_start, c_end))
        pieces.append(seg)
        t_cursor = c_end
        if i < len(speech) - 1:
            orig_gap = speech[i + 1][0] - e
            new_gap = min(orig_gap, max_gap)
            gap_arr = np.zeros(int(new_gap * sr), dtype=np.float32)
            pieces.append(gap_arr)
            t_cursor += len(gap_arr) / sr

    pieces.append(tail_pad)
    out = np.concatenate(pieces)
    write_wav_mono(out_wav, sr, out)
    return sr, len(out) / sr, mapped_chunks


def build_ambient_pad(out_wav: Path, duration: float, sr: int = 48000):
    """Synthesize a clean, warm space ambient pad (C2-G2-C3-G3 soft harmonic drone)."""
    n = int(math.ceil(duration * sr))
    t = np.arange(n, dtype=np.float64) / sr
    # Warm low cosmic fifths with gentle slow breathing LFO
    lfo1 = 0.85 + 0.15 * np.sin(2 * np.pi * 0.11 * t)
    lfo2 = 0.85 + 0.15 * np.sin(2 * np.pi * 0.07 * t + 1.2)
    pad = (
        0.45 * np.sin(2 * np.pi * 65.41 * t) * lfo1
        + 0.30 * np.sin(2 * np.pi * 98.00 * t) * lfo2
        + 0.18 * np.sin(2 * np.pi * 130.81 * t) * lfo1
        + 0.09 * np.sin(2 * np.pi * 196.00 * t) * lfo2
    )
    # Normalize to RMS = 1.0 first, then scale precisely to -23 dB below speech (-16 dBFS -> -39 dBFS)
    # Actually let's set pad RMS to -39 dBFS (~ -23 dB relative to -16 dBFS speech)
    rms = np.sqrt(np.mean(pad ** 2)) + 1e-12
    target_rms = 10 ** (-39.0 / 20.0)
    pad = (pad / rms) * target_rms

    # Smooth 0.8s fade-in and 1.2s fade-out
    fi = min(int(0.8 * sr), n // 4)
    fo = min(int(1.2 * sr), n // 4)
    pad[:fi] *= np.linspace(0.0, 1.0, fi)
    pad[-fo:] *= np.linspace(1.0, 0.0, fo)
    write_wav_mono(out_wav, sr, pad.astype(np.float32))


def mix_audio(voice_wav: Path, pad_wav: Path, out_wav: Path):
    """Normalize Charon voice to -16 LUFS, mix with -23 dB ambient pad, output 48kHz stereo WAV."""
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
    # Escape path for ffmpeg ass filter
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
    sr, dur, chunks = trim_silences_and_get_chunks(RAW_WAV, TRIM_WAV, max_gap=0.19)
    print(f"Trimmed Charon WAV: {dur:.3f}s, {len(chunks)} speech chunks")
    for idx, (s, e) in enumerate(chunks):
        print(f"  chunk[{idx}]: {s:.2f}s -> {e:.2f}s ({e - s:.2f}s)")

    # Build synced caption cues matching the 8 speech chunks
    # Expected chunks:
    # 0: "Remember that 5-star system?"
    # 1: "I just scanned 12,422 star systems in Gaia's brand-new data and found a candidate 6-star system 540 light-years away."
    # 2: "Thought to be two stars since 1897,"
    # 3: "Subsystem B is a confirmed 3-star triple."
    # 4: "Subsystem A has an unexplained wobble 991 times too strong for its partner,"
    # 5: "pointing to a hidden sixth body."
    # 6: "Zero false matches in 1,000 sky shuffles."
    # 7: "Full code and DOI on GitHub."
    assert len(chunks) == 8, f"Expected 8 chunks, got {len(chunks)}"

    c0_s, c0_e = chunks[0]
    c1_s, c1_e = chunks[1]
    c1_mid = c1_s + (c1_e - c1_s) * 0.54
    c2_s, c2_e = chunks[2]
    c3_s, c3_e = chunks[3]
    c4_s, c4_e = chunks[4]
    c5_s, c5_e = chunks[5]
    c6_s, c6_e = chunks[6]
    c7_s, c7_e = chunks[7]

    cues_16x9 = [
        (c0_s, c0_e + 0.10, "Remember that 5-star system?"),
        (c1_s, c1_mid, "I just scanned 12,422 star systems in Gaia's brand-new data"),
        (c1_mid, c1_e + 0.10, "and found a candidate 6-star system 540 light-years away."),
        (c2_s, c2_e + 0.08, "Thought to be two stars since 1897,"),
        (c3_s, c3_e + 0.10, "Subsystem B is a confirmed 3-star triple."),
        (c4_s, c4_e + 0.08, "Subsystem A has an unexplained wobble 991x too strong for its partner,"),
        (c5_s, c5_e + 0.10, "pointing to a hidden 6th body."),
        (c6_s, c6_e + 0.10, "Zero false matches in 1,000 sky shuffles."),
        (c7_s, min(dur - 0.05, c7_e + 0.22), "Full code and DOI on GitHub."),
    ]

    cues_9x16 = [
        (c0_s, c0_e + 0.10, "Remember that 5-star system?"),
        (c1_s, c1_mid, "I just scanned 12,422 star systems\\Nin Gaia's brand-new data"),
        (c1_mid, c1_e + 0.10, "and found a candidate 6-star system\\N540 light-years away."),
        (c2_s, c2_e + 0.08, "Thought to be two stars since 1897,"),
        (c3_s, c3_e + 0.10, "Subsystem B is a confirmed\\N3-star triple."),
        (c4_s, c4_e + 0.08, "Subsystem A has a 991x unexplained\\Nwobble too strong for its partner,"),
        (c5_s, c5_e + 0.10, "pointing to a hidden 6th body."),
        (c6_s, c6_e + 0.10, "Zero false matches in\\N1,000 sky shuffles."),
        (c7_s, min(dur - 0.05, c7_e + 0.22), "Full code and DOI on GitHub."),
    ]

    write_ass(ASS_16X9, cues_16x9, width=1920, height=1080, fontsize=44, margin_v=96, margin_h=120)
    write_ass(ASS_9X16, cues_9x16, width=1080, height=1920, fontsize=46, margin_v=165, margin_h=72)

    build_ambient_pad(PAD_WAV, duration=dur, sr=48000)
    mix_audio(TRIM_WAV, PAD_WAV, MIX_WAV)

    render_narrated_video(SRC_16X9, MIX_WAV, ASS_16X9, OUT_16X9, duration=dur)
    render_narrated_video(SRC_9X16, MIX_WAV, ASS_9X16, OUT_9X16, duration=dur)

    # Write clean provenance.json (zero AI b-roll)
    prov = {
        "project": "WDS 21179+2630 AB Candidate 6-Star Sextuple (Gaia DR4)",
        "sources": [
            "ESA Gaia DR4 public archive (nss_multiple_orbits, nss_masses, gaia_source)",
            "Pure Python/Matplotlib 3D Keplerian orbital solver (scripts/07_render_sextuple_animations_and_card.py)",
            "Charon voice narration via gemini-3.8-flash-tts + ffmpeg silencedetect trim",
            "Procedural harmonic sine ambient pad via numpy/ffmpeg (-23 dB below narration)",
            "Burned-in ASS captions via ffmpeg libass",
        ],
    }
    (FIG / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n", encoding="utf-8")

    # Extract 2 QC keyframes during active captions (around 18.0s - Subsystem A wobble caption)
    subprocess.run([
        "ffmpeg", "-y", "-ss", "18.0", "-i", str(OUT_16X9),
        "-frames:v", "1", str(FIG / "_qc_narrated_16x9_v2.png"),
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    subprocess.run([
        "ffmpeg", "-y", "-ss", "18.0", "-i", str(OUT_9X16),
        "-frames:v", "1", str(FIG / "_qc_narrated_9x16_v2.png"),
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    print("Rendered:")
    print(f"  16:9 -> {OUT_16X9} ({OUT_16X9.stat().st_size:,} bytes)")
    print(f"  9:16 -> {OUT_9X16} ({OUT_9X16.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
