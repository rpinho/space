#!/usr/bin/env python3
"""
Step 11: Archived positive-control trace for R1400-S059 (98au-object) in Track B
Pass 61 (035m06x43y53) and Pass 63 (both 035m06x43y53 and overlapping 035m06x43y54).
"""
import json
from pathlib import Path
import asdf
import numpy as np
import pandas as pd
from scipy.ndimage import binary_dilation, gaussian_filter

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
IMG = ROOT / "raw_sources/images"
CAT = ROOT / "raw_sources/catalogs"

manifest = pd.read_parquet(RES / "core4_asdf_manifest.parquet")

def measure_cell_s059(cell, ra_t, dec_t):
    r1 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == "F146") & (manifest["pass"].astype(str) == "61")]["fileSetName"].iloc[0]
    r2 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == "F146") & (manifest["pass"].astype(str) == "63")]["fileSetName"].iloc[0]
    with asdf.open(IMG / f"{r1}_coadd.asdf", lazy_load=True) as a1, asdf.open(IMG / f"{r2}_coadd.asdf", lazy_load=True) as a2:
        d1 = np.array(a1["roman"]["data"], dtype=np.float32)
        w1 = np.array(a1["roman"]["weight"], dtype=np.float32)
        d2 = np.array(a2["roman"]["data"], dtype=np.float32)
        w2 = np.array(a2["roman"]["weight"], dtype=np.float32)
        wcs = a1["roman"]["meta"]["wcs"]
    w1_med = float(np.median(w1[w1 > 0][::20]))
    w2_med = float(np.median(w2[w2 > 0][::20]))
    gap_raw = (w1 < 0.50 * w1_med) | (w2 < 0.50 * w2_med) | (~np.isfinite(d1)) | (~np.isfinite(d2))
    gap_dil = binary_dilation(gap_raw, iterations=6)
    bg1, bg2 = float(np.nanmedian(d1[::10, ::10])), float(np.nanmedian(d2[::10, ::10]))
    e1, e2 = np.nan_to_num(d1 - bg1, nan=0.0), np.nan_to_num(d2 - bg2, nan=0.0)
    diff = e2 - e1
    mf_d = gaussian_filter(diff, sigma=1.66)
    mf_e1 = gaussian_filter(e1, sigma=1.66)
    mf_e2 = gaussian_filter(e2, sigma=1.66)
    sd = float(1.4826 * np.median(np.abs(mf_d[100:-100:10, 100:-100:10])))
    se1 = float(1.4826 * np.median(np.abs(mf_e1[100:-100:10, 100:-100:10])))
    se2 = float(1.4826 * np.median(np.abs(mf_e2[100:-100:10, 100:-100:10])))
    xc, yc = wcs.world_to_pixel_values(ra_t, dec_t)
    xi, yi = int(round(float(xc))), int(round(float(yc)))
    # Local extremum within 5 px
    p = mf_d[yi - 5:yi + 6, xi - 5:xi + 6] / sd
    iy, ix = np.unravel_index(np.argmax(np.abs(p)), p.shape)
    py, px = yi - 5 + int(iy), xi - 5 + int(ix)
    sgn = 1.0 if mf_d[py, px] > 0 else -1.0
    yy, xx = np.mgrid[-10:11, -10:11]; rr = np.hypot(xx, yy)
    dcut = sgn * diff[py - 10:py + 11, px - 10:px + 11]
    sub = dcut - float(np.median(dcut[(rr >= 7.5) & (rr <= 10.0)]))
    fi, fo = float(np.sum(sub[rr <= 2.73])), float(np.sum(sub[rr <= 5.45]))
    comp = fi / fo if fo > 0 else float("nan")
    opp = float(np.max(-sgn * mf_d[py - 10:py + 11, px - 10:px + 11][(rr >= 1.5) & (rr <= 8.5)] / sd))
    return {
        "cell": cell, "ra_deg": ra_t, "dec_deg": dec_t,
        "peak_x": px, "peak_y": py,
        "w1_ratio": round(float(w1[py, px] / w1_med), 3),
        "w2_ratio": round(float(w2[py, px] / w2_med), 3),
        "in_gap_raw": bool(gap_raw[py, px]),
        "in_gap_dilated_6px": bool(gap_dil[py, px]),
        "snr_diff_global_mad": round(float(mf_d[py, px] / sd), 2),
        "snr_e1_global_mad": round(float(mf_e1[py, px] / se1), 2),
        "snr_e2_global_mad": round(float(mf_e2[py, px] / se2), 2),
        "comp": round(comp, 3),
        "z_comp_vs_c0p667_mad0p025": round((comp - 0.667) / 0.025, 3),
        "opp_peak_global_mad": round(opp, 2),
    }

out = {
    "pass61_x43y53": measure_cell_s059("035m06x43y53", 35.1375, -5.6358),
    "pass63_x43y53": measure_cell_s059("035m06x43y53", 35.1187, -5.6294),
    "pass63_x43y54_D571": measure_cell_s059("035m06x43y54", 35.1187, -5.6294),
}
(RES / "s059_positive_control_trace.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
