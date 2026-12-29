#!/usr/bin/env python3
"""
Extract 100% real calibrated NASA Roman Space Telescope Program 1400 pixels
from downloaded 5000x5000 *_coadd.asdf images for the 16:9 + 9:16 cinema animation
and 12-second seamless loop.

Zero AI imagery. Every pixel comes directly from STScI MAST calibrated ASDF coadds.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
import asdf
from scipy.ndimage import median_filter
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
W1_IMG = ROOT.parent / "roman_program1400_discovery_2026/raw_sources/images_lrd"
IMG_DIR = ROOT / "raw_sources/images"
KBO_DIR = ROOT / "raw_sources/images_kbo"
CAT_DIR = ROOT / "raw_sources/catalogs"
RES_DIR = ROOT / "results"
OUT_DIR = ROOT / "video_work/assets"
OUT_DIR.mkdir(parents=True, exist_ok=True)

MASTER = pd.read_csv(RES_DIR / "wave2_lrd_master_table.csv")


def find_asdf(skycell: str, band: str) -> Path:
    b = band.lower()
    hits = sorted(IMG_DIR.glob(f"*_{skycell}_{b}_coadd.asdf"))
    if hits:
        return hits[0]
    hits = sorted(W1_IMG.glob(f"*_{skycell}_{b}_coadd.asdf"))
    if hits:
        return hits[0]
    raise FileNotFoundError(f"No ASDF for {skycell} {band}")


def clean_nans(arr: np.ndarray) -> np.ndarray:
    """Replace NaN/Inf/bad-zero detector pixels with local 5x5 median (preserves all real flux)."""
    out = np.array(arr, dtype=np.float32)
    bad = ~np.isfinite(out)
    if np.any(bad):
        med_all = float(np.nanmedian(out[~bad])) if np.any(~bad) else 0.0
        filled = np.where(bad, med_all, out)
        local_med = median_filter(filled, size=5)
        out[bad] = local_med[bad]
    return out


def bg_sub_and_sigma(arr: np.ndarray) -> tuple[np.ndarray, float]:
    """Subtract robust sky background and return (sub, mad_sigma)."""
    med = float(np.median(arr))
    sub = arr - med
    # Clip high outliers for sky sigma
    lo, hi = np.percentile(sub, [5, 80])
    sky = sub[(sub >= lo) & (sub <= hi)]
    mad = float(1.4826 * np.median(np.abs(sky - np.median(sky)))) if sky.size > 10 else float(np.std(sub))
    return sub, max(mad, 1e-6)


def lupton_rgb(r_sub: np.ndarray, g_sub: np.ndarray, b_sub: np.ndarray,
               r_sig: float, g_sig: float, b_sig: float,
               softening: float = 0.22, clip_sig: float = 1.0) -> np.ndarray:
    """
    STScI-style physically-calibrated Lupton asinh RGB composite with clean black-point floor.
    Suppresses <1.6-sigma per-band sky read-noise so empty space is deep obsidian while
    every real galaxy, star, and Little Red Dot (SNR 15-128) glows crisply.
    """
    scale = max(r_sig * 12.0, 0.22)
    # Clean astronomical black-point floor (1.65*sigma) removes F213 red-noise confetti
    R = np.maximum(r_sub - 1.65 * r_sig, 0.0) / scale
    G = np.maximum(g_sub - 1.65 * g_sig, 0.0) / scale * 0.92
    B = np.maximum(b_sub - 1.65 * b_sig, 0.0) / scale * 1.15

    I = (R + G + B) / 3.0
    f = np.arcsinh(I / softening) / np.arcsinh(1.0 / softening)
    ratio = np.divide(f, I, out=np.zeros_like(I), where=I > 1e-8)
    rgb = np.stack([R * ratio, G * ratio, B * ratio], axis=-1)
    max_c = np.max(rgb, axis=-1, keepdims=True)
    rgb = np.divide(rgb, max_c, out=rgb.copy(), where=max_c > 1.0)
    rgb = np.clip(rgb, 0.0, 1.0)
    # Deep obsidian space floor (#04070F) + smooth gamma
    rgb = np.power(rgb, 0.85)
    bg = np.array([4.0 / 255.0, 7.0 / 255.0, 15.0 / 255.0], dtype=np.float32)
    rgb = np.clip(bg + rgb * (1.0 - bg), 0.0, 1.0)
    return (rgb * 255.0 + 0.5).astype(np.uint8)


def band_mono_rgb(sub: np.ndarray, sig: float, tint: tuple[float, float, float],
                  scale_ref: float | None = None, softening: float = 0.20,
                  floor_sig: float = 1.75) -> np.ndarray:
    """Single-band calibrated asinh image with clean astronomical black-point floor."""
    sc = scale_ref if scale_ref is not None else max(sig * 11.0, 0.18)
    v = np.maximum(sub - floor_sig * sig, 0.0) / sc
    s = np.arcsinh(v / softening) / np.arcsinh(1.0 / softening)
    s = np.clip(s, 0.0, 1.0)
    s = np.power(s, 0.84)
    out = np.zeros((*s.shape, 3), dtype=np.float32)
    core = np.clip((s - 0.65) / 0.35, 0.0, 1.0) ** 1.35
    bg = (4.0 / 255.0, 7.0 / 255.0, 15.0 / 255.0)
    for c in range(3):
        val = np.clip(s * tint[c] + core * (1.0 - tint[c]) * 0.88, 0.0, 1.0)
        out[..., c] = np.clip(bg[c] + val * (1.0 - bg[c]), 0.0, 1.0)
    return (out * 255.0 + 0.5).astype(np.uint8)


def extract_cutout(data: np.ndarray, cx: float, cy: float, half: int) -> np.ndarray:
    ix, iy = int(round(cx)), int(round(cy))
    H, W = data.shape
    y0, y1 = iy - half, iy + half + 1
    x0, x1 = ix - half, ix + half + 1
    out = np.full((2 * half + 1, 2 * half + 1), np.nan, dtype=np.float32)
    sy0, sy1 = max(0, y0), min(H, y1)
    sx0, sx1 = max(0, x0), min(W, x1)
    out[sy0 - y0:sy1 - y0, sx0 - x0:sx1 - x0] = data[sy0:sy1, sx0:sx1]
    return clean_nans(out)


def main():
    targets = ["W2-LRD-01", "W2-LRD-02", "W2-LRD-03", "W2-LRD-04", "W2-LRD-08"]
    meta = {"targets": {}, "widefield": {}, "kbo": {}}

    # 1. Extract wide-field 2400x2400 real NASA Roman starfield centered on W2-LRD-02 (035m03x47y38)
    print("Extracting wide-field 2400x2400 real Roman RGB centered on W2-LRD-02 (035m03x47y38)...", flush=True)
    row_lrd2 = MASTER[MASTER["lrd_id"] == "W2-LRD-02"].iloc[0]
    sc_wf = row_lrd2["skycell"]
    wf_half = 1200  # 2401 x 2401 px (~2.2 arcmin x 2.2 arcmin!)
    wf_bands = {}
    wf_sigs = {}
    wf_center = {}
    for band in ["F087", "F146", "F213"]:
        p = find_asdf(sc_wf, band)
        with asdf.open(p, memmap=True) as af:
            data = af["roman"]["data"]
            wcs = af["roman"]["meta"]["wcs"]
            cx, cy = wcs.world_to_pixel_values(float(row_lrd2["ra"]), float(row_lrd2["dec"]))
            wf_center[band] = (float(cx), float(cy))
            cut = extract_cutout(data, float(cx), float(cy), wf_half)
            sub, sig = bg_sub_and_sigma(cut)
            wf_bands[band] = sub
            wf_sigs[band] = sig
            print(f"  {sc_wf} {band}: center=({cx:.1f},{cy:.1f}), sky_sig={sig:.4f} MJy/sr", flush=True)

    # Also find a clean bright normal field star on 035m03x47y38 for side-by-side comparison!
    cat_f213 = sorted(CAT_DIR.glob(f"*_{sc_wf}_f213_cat.parquet"))[0]
    fc = pd.read_parquet(cat_f213)
    stars = fc[
        (~fc["is_extended"].fillna(True))
        & (fc["kron_abmag"] > 21.8) & (fc["kron_abmag"] < 22.8)
        & (fc["warning_flags"] == 0) & (fc["psf_flags"] == 0)
        & (fc["ellipticity"] < 0.10)
        & (fc["x_centroid"] > 1200) & (fc["x_centroid"] < 3800)
        & (fc["y_centroid"] > 1200) & (fc["y_centroid"] < 3800)
    ].copy()
    star_row = stars.iloc[0]
    star_ra, star_dec = float(star_row["ra_centroid"]), float(star_row["dec_centroid"])
    print(f"  Selected clean normal field star: mag={star_row['kron_abmag']:.2f} at RA={star_ra:.5f}, Dec={star_dec:.5f}", flush=True)

    wf_rgb = lupton_rgb(
        wf_bands["F213"], wf_bands["F146"], wf_bands["F087"],
        wf_sigs["F213"], wf_sigs["F146"], wf_sigs["F087"],
        softening=0.18,
    )
    Image.fromarray(wf_rgb).save(OUT_DIR / "widefield_x47y38_rgb.png")
    meta["widefield"] = {
        "skycell": sc_wf,
        "center_lrd": "W2-LRD-02",
        "size_px": wf_rgb.shape[0],
        "pix_scale_arcsec": 0.05499,
        "file": str(OUT_DIR / "widefield_x47y38_rgb.png"),
    }

    # 2. Extract 161x161 px (8.85" x 8.85") cutouts for the 5 key LRDs + 1 normal field star
    half = 80
    extract_list = []
    for lid in targets:
        r = MASTER[MASTER["lrd_id"] == lid].iloc[0]
        extract_list.append({
            "id": lid,
            "skycell": r["skycell"],
            "ra": float(r["ra"]),
            "dec": float(r["dec"]),
            "status": str(r["pixel_status"]),
            "c_146_213_kron": float(r["c_146_213"]),
            "c_146_213_ap030": float(r["ap030_c_146_213"]),
            "f087_ap030": float(r["ap030_F087"]),
            "f213_ap030": float(r["ap030_F213"]),
            "f213_c_z": float(r["F213_C_z_clean"]),
            "f213_c": float(r["F213_C_15_30"]),
        })
    extract_list.append({
        "id": "NORMAL-STAR",
        "skycell": sc_wf,
        "ra": star_ra,
        "dec": star_dec,
        "status": "NORMAL_FIELD_STAR",
        "c_146_213_kron": 0.0,
        "c_146_213_ap030": 0.0,
        "f087_ap030": float(star_row["kron_abmag"]),
        "f213_ap030": float(star_row["kron_abmag"]),
        "f213_c_z": 0.0,
        "f213_c": 0.62,
    })

    for item in extract_list:
        lid = item["id"]
        sc = item["skycell"]
        bands_sub = {}
        bands_sig = {}
        for band in ["F087", "F146", "F213"]:
            p = find_asdf(sc, band)
            with asdf.open(p, memmap=True) as af:
                data = af["roman"]["data"]
                wcs = af["roman"]["meta"]["wcs"]
                cx, cy = wcs.world_to_pixel_values(item["ra"], item["dec"])
                cut = extract_cutout(data, float(cx), float(cy), half)
                sub, sig = bg_sub_and_sigma(cut)
                bands_sub[band] = sub
                bands_sig[band] = sig

        # Use common physical flux scale across F087 & F213 so blink shows TRUE brightness jump!
        common_scale = max(bands_sig["F213"] * 10.5, 0.20)
        rgb = lupton_rgb(
            bands_sub["F213"], bands_sub["F146"], bands_sub["F087"],
            bands_sig["F213"], bands_sig["F146"], bands_sig["F087"],
            softening=0.14,
        )
        # F087 (0.87 um): cool icy blue-cyan tint; F213 (2.13 um): blazing crimson-orange tint
        f087_img = band_mono_rgb(bands_sub["F087"], bands_sig["F087"], (0.35, 0.78, 1.00), scale_ref=common_scale, softening=0.14, floor_sig=1.8)
        f146_img = band_mono_rgb(bands_sub["F146"], bands_sig["F146"], (0.45, 0.95, 0.68), scale_ref=common_scale, softening=0.14, floor_sig=1.8)
        f213_img = band_mono_rgb(bands_sub["F213"], bands_sig["F213"], (1.00, 0.26, 0.18), scale_ref=common_scale, softening=0.14, floor_sig=1.8)

        Image.fromarray(rgb).save(OUT_DIR / f"{lid}_rgb.png")
        Image.fromarray(f087_img).save(OUT_DIR / f"{lid}_f087.png")
        Image.fromarray(f146_img).save(OUT_DIR / f"{lid}_f146.png")
        Image.fromarray(f213_img).save(OUT_DIR / f"{lid}_f213.png")
        meta["targets"][lid] = item
        print(f"  Saved {lid} ({sc}): RGB + F087/F146/F213 cutouts", flush=True)

    # 3. Extract real KBO (XMM35B / R1400-K003) multi-epoch starfield on 035m03x47y32!
    kbo_epochs = [
        ("2026-12-23 06:16 UT", 0.0,  "F087", "r01400_p_v01061001001019_035m03x47y32_f087_coadd.asdf", 2696.75, 4195.77),
        ("2026-12-23 10:53 UT", 4.6,  "F146", "r01400_p_v01061001002003_035m03x47y32_f146_coadd.asdf", 2831.73, 4240.23),
        ("2026-12-25 01:44 UT", 43.5, "F129", "r01400_p_v01072001001030_035m03x47y32_f129_coadd.asdf", 3937.68, 4642.70),
        ("2026-12-25 22:01 UT", 63.7, "F106", "r01400_p_v01073001002004_035m03x47y32_f106_coadd.asdf", 4484.50, 4867.22),
    ]
    # Crop box covering all 4 epochs cleanly: x in [2450, 4750] (w=2300), y in [3780, 4990] (h=1210)
    x0, x1 = 2450, 4750
    y0, y1 = 3780, 4990
    saved_kbo = []
    for idx, (label, dt_h, band, fname, kx, ky) in enumerate(kbo_epochs):
        p = KBO_DIR / fname
        if not p.exists():
            print(f"  [WARN] Missing KBO epoch {fname}, skipping", flush=True)
            continue
        with asdf.open(p, memmap=True) as af:
            data = af["roman"]["data"]
            crop = clean_nans(np.array(data[y0:y1, x0:x1], dtype=np.float32))
            sub, sig = bg_sub_and_sigma(crop)
            # Crisp deep-space silver-blue starfield rendering
            img_arr = band_mono_rgb(sub, sig, (0.72, 0.86, 1.00), scale_ref=max(sig * 7.5, 0.08), softening=0.14, floor_sig=1.55)
            out_p = OUT_DIR / f"kbo_epoch_{idx}.png"
            Image.fromarray(img_arr).save(out_p)
            saved_kbo.append({
                "idx": idx,
                "label": label,
                "dt_h": dt_h,
                "band": band,
                "file": str(out_p),
                "kx": kx - x0,
                "ky": ky - y0,
                "w": x1 - x0,
                "h": y1 - y0,
            })
            print(f"  Saved KBO epoch {idx} ({label}, {band}): dot at ({kx-x0:.1f}, {ky-y0:.1f})", flush=True)
    meta["kbo"] = {
        "object": "XMM35B (R1400-K003)",
        "full_arc_hr": 82.53,
        "skycell": "035m03x47y32",
        "epochs": saved_kbo,
    }

    (OUT_DIR / "assets_meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"All real NASA Roman assets saved to {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
