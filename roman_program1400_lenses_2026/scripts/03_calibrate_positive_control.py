#!/usr/bin/env python3
"""
Step 1 Calibration (Positive Control):
Extract native-resolution (0.055"/px) Roman WFI cutouts (F087, F146, F213)
of SL2S J021737-051329 (RA=34.4048, Dec=-5.2248) from skycell 035m06x53y59,
run our smooth elliptical deflector subtraction + color-difference + tangential
arc scorer, and render a calibration diagnostic figure.
"""
import glob
import sys
from pathlib import Path
import numpy as np
import asdf

sys.path.insert(0, str(Path(__file__).parent))
from lens_utils import score_lens_candidate, render_contact_sheet, make_lupton_rgb

ROOT = Path(".")
IMG = ROOT / "raw_sources/images"
FIG = ROOT / "figures"

ra, dec = 34.4048, -5.2248
half = 80

paths = {}
for band in ("f087", "f146", "f213"):
    m = sorted(IMG.glob(f"*035m06x53y59_{band}_coadd.asdf"))
    if not m:
        raise FileNotFoundError(f"Missing {band} for 035m06x53y59")
    paths[band.upper()] = m[0]

cuts = {}
for band, p in paths.items():
    with asdf.open(p, memmap=True) as af:
        dat = af["roman"]["data"]
        wcs = af["roman"]["meta"]["wcs"]
        cx, cy = wcs.world_to_pixel_values(ra, dec)
        ix, iy = int(round(float(cx))), int(round(float(cy)))
        cuts[band] = np.array(dat[iy - half:iy + half + 1, ix - half:ix + half + 1], dtype=np.float32)
        print(f"  {band}: pixel=({cx:.2f}, {cy:.2f}), peak={np.nanmax(cuts[band]):.2f} MJy/sr", flush=True)

m = score_lens_candidate(cuts["F087"], cuts["F146"], cuts["F213"], half)
print("\nPositive Control Calibration Metrics — SL2S J021737-051329:")
for k in ["arc_score", "theta_e_arcsec", "arc_span_deg", "ring_span_deg", "tang_ratio", "peak_snr", "col_contrast", "has_counter", "deflector_q", "alpha_br"]:
    print(f"  {k}: {m[k]}")

item = {
    "label": "SL2S J021737-051329 (CONTROL)",
    "ra": ra,
    "dec": dec,
    "cut_b": cuts["F087"],
    "cut_g": cuts["F146"],
    "cut_r": cuts["F213"],
    "metrics": m,
}
render_contact_sheet([item], FIG / "control_SL2S_J021737.png", title="Positive Control: SL2S J021737-051329 (Roman WFI 0.055\"/px F087/F146/F213)", half=half, ncols=1)
print("Saved figures/control_SL2S_J021737.png", flush=True)
