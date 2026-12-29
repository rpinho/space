#!/usr/bin/env python3
"""
Track 2: Wide-Field Little Red Dots (LRDs) Census across 60 contiguous 5-band
strictly-dithered (>=350s) Roman Program 1400 skycells (~0.35 deg^2).
Selection:
  - Strictly dithered coadds (exposure_time >= 350s)
  - Interior (50 < x,y < 4950), warning_flags == 0
  - PSF-compact: ext_frac < 0.35, fwhm_med < 0.40"
  - Multi-epoch verified: n_F213 >= 2, SNR_F213 >= 15, n_F146 >= 2
  - Red break: F146 - F213 > 1.3 (Kron mag)
"""
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.time import Time

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
RES_DIR = ROOT / "results"
t0 = time.time()

meta = pd.read_parquet(RES_DIR / "wave2_dithered_epochs.parquet")
meta["cat_path"] = meta["fileSetName"].apply(lambda fs: str(CAT_DIR / f"{fs}_cat.parquet"))
meta = meta[meta["cat_path"].apply(lambda p: Path(p).exists())].copy().reset_index(drop=True)
print(f"Track 2: Loading {len(meta)} dithered catalogs across {meta['skycell_id'].nunique()} skycells...", flush=True)

frames = []
for _, row in meta.iterrows():
    try:
        c = pd.read_parquet(row["cat_path"], columns=[
            "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
            "fwhm", "ellipticity", "is_extended", "det_significance",
            "kron_abmag", "kron_abmag_err", "psf_flux", "aper04_flux",
            "warning_flags", "psf_flags"
        ])
    except Exception:
        c = pd.read_parquet(row["cat_path"])
        keep = [col for col in [
            "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
            "fwhm", "ellipticity", "is_extended", "det_significance",
            "kron_abmag", "kron_abmag_err", "psf_flux", "aper04_flux",
            "warning_flags", "psf_flags"
        ] if col in c.columns]
        c = c[keep]
    if len(c) == 0:
        continue
    m = (
        np.isfinite(c["ra"]) & np.isfinite(c["dec"])
        & (c["det_significance"] >= 6.0)
        & (c["warning_flags"] == 0)
        & (c["x_centroid"] > 50) & (c["x_centroid"] < 4950)
        & (c["y_centroid"] > 50) & (c["y_centroid"] < 4950)
    )
    c = c[m].copy()
    if len(c) == 0:
        continue
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    c["fileSetName"] = row["fileSetName"]
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    c["mjd"] = t_start.mjd + 0.5 * float(row["exp"]) / 86400.0
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])
print(f"Loaded {len(df):,} clean interior detections in {time.time()-t0:.1f}s", flush=True)

# Cluster into unique stationary objects (0.25" radius)
ra0, dec0 = df["ra_best"].mean(), df["dec_best"].mean()
cos_d = np.cos(np.deg2rad(dec0))
xi = (df["ra_best"].values - ra0) * cos_d * 3600.0
eta = (df["dec_best"].values - dec0) * 3600.0
tree = cKDTree(np.column_stack([xi, eta]))
pairs = tree.query_pairs(r=0.25, output_type="ndarray")

parent = np.arange(len(df), dtype=np.int32)
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x

for a, b in pairs:
    ra_id, rb_id = find(a), find(b)
    if ra_id != rb_id:
        parent[rb_id] = ra_id

# Path compression
obj_ids = np.array([find(i) for i in range(len(df))], dtype=np.int32)
df["obj_id"] = obj_ids

# Keep objects with >= 4 detections
counts = df["obj_id"].value_counts()
multi_ids = counts[counts >= 4].index
dm = df[df["obj_id"].isin(multi_ids)].copy()
n_unique = dm["obj_id"].nunique()
print(f"Unique stationary interior objects (>=4 detections): {n_unique:,} ({time.time()-t0:.1f}s)", flush=True)

# Aggregate 5-band photometry
piv = dm.groupby(["obj_id", "filter"]).agg(
    mag=("kron_abmag", "median"),
    snr=("det_significance", "median"),
    n=("mjd", "count"),
).reset_index()

mag_w = piv.pivot(index="obj_id", columns="filter", values="mag")
snr_w = piv.pivot(index="obj_id", columns="filter", values="snr")
n_w = piv.pivot(index="obj_id", columns="filter", values="n").fillna(0).astype(int)

base = dm.groupby("obj_id").agg(
    ra=("ra_best", "median"),
    dec=("dec_best", "median"),
    ra_std_arcsec=("ra_best", lambda s: float(np.std(s) * cos_d * 3600.0)),
    dec_std_arcsec=("dec_best", lambda s: float(np.std(s) * 3600.0)),
    ext_frac=("is_extended", "mean"),
    fwhm_med=("fwhm", "median"),
    ellip_med=("ellipticity", "median"),
    n_tot=("mjd", "count"),
    skycell=("skycell_id", "first"),
    x_med=("x_centroid", "median"),
    y_med=("y_centroid", "median"),
)
cat5 = base.join(mag_w.add_prefix("mag_")).join(snr_w.add_prefix("snr_")).join(n_w.add_prefix("n_"))
for b in ["F087", "F106", "F129", "F146", "F213"]:
    for pre in ["mag_", "snr_", "n_"]:
        if f"{pre}{b}" not in cat5.columns:
            cat5[f"{pre}{b}"] = 0 if pre == "n_" else np.nan

cat5["c_146_213"] = cat5["mag_F146"] - cat5["mag_F213"]
cat5["c_087_146"] = cat5["mag_F087"] - cat5["mag_F146"]
cat5["c_129_213"] = cat5["mag_F129"] - cat5["mag_F213"]
cat5["astrom_rms_arcsec"] = np.hypot(cat5["ra_std_arcsec"], cat5["dec_std_arcsec"])

# Primary LRD selection: F146 - F213 > 1.3, PSF-compact (ext_frac < 0.35, fwhm_med < 0.40"),
# SNR_F213 >= 15, n_F213 >= 2, n_F146 >= 2, astrometric stability < 0.08"
lrds = cat5[
    (cat5["ext_frac"] < 0.35)
    & (cat5["fwhm_med"] < 0.40)
    & (cat5["snr_F213"] >= 15.0) & (cat5["n_F213"] >= 2)
    & (cat5["n_F146"] >= 2)
    & (cat5["c_146_213"] > 1.3)
    & (cat5["astrom_rms_arcsec"] < 0.08)
].copy().sort_values("c_146_213", ascending=False).reset_index()

lrds.insert(0, "lrd_id", [f"W2-LRD-{i+1:02d}" for i in range(len(lrds))])

print(f"\n=== WIDE-FIELD LRD CENSUS (60 skycells, {n_unique:,} stationary sources) ===", flush=True)
print(f"Total PSF-compact LRD candidates (F146-F213 > 1.3, SNR_F213 >= 15, n_F213>=2, n_F146>=2): {len(lrds)}", flush=True)
print(f"  Extreme red (F146-F213 > 1.5): {(lrds['c_146_213'] > 1.5).sum()}", flush=True)
print(f"  Ultra-red   (F146-F213 > 1.8): {(lrds['c_146_213'] > 1.8).sum()}", flush=True)
print(f"  Unique skycells hosting LRDs:  {lrds['skycell'].nunique()}", flush=True)

cols = ["lrd_id", "ra", "dec", "mag_F087", "mag_F106", "mag_F129", "mag_F146", "mag_F213",
        "c_146_213", "snr_F213", "fwhm_med", "ext_frac", "astrom_rms_arcsec", "skycell"]
print(lrds[cols].head(30).to_string(index=False), flush=True)

# Save summary stats + full LRD catalog
summary = {
    "n_skycells": int(meta["skycell_id"].nunique()),
    "n_catalogs_dithered": int(len(meta)),
    "n_raw_detections_clean": int(len(df)),
    "n_unique_stationary_sources": int(n_unique),
    "n_lrd_candidates_gt13": int(len(lrds)),
    "n_lrd_candidates_gt15": int((lrds["c_146_213"] > 1.5).sum()),
    "n_lrd_candidates_gt18": int((lrds["c_146_213"] > 1.8).sum()),
}
import json
with open(RES_DIR / "track2_summary.json", "w") as f:
    json.dump(summary, f, indent=2)

lrds.to_parquet(RES_DIR / "wave2_lrd_catalog.parquet", index=False)
lrds.to_csv(RES_DIR / "wave2_lrd_catalog.csv", index=False)
print(f"\nSaved {RES_DIR / 'wave2_lrd_catalog.csv'} ({time.time()-t0:.1f}s)", flush=True)
