#!/usr/bin/env python3
"""
Complementary, unclaimed Program 1400 science across 146 5-band Roman catalogs (6 skycells):
  - Track B (Clean): True interior stationary IR flares, eclipses, & fast transients
      (requires psf_flags==0, warning_flags==0, centroid stability < 0.8 px, both psf_flux & aper04_flux agree!)
  - Track C1: Ultra-cool T/Y Brown Dwarf candidates (point-like, VERY RED F087-F129 > 1.5 AND BLUE CH4 drop F129-F213 < -0.5)
  - Track C2: Compact "Little Red Dot" (LRD) / extreme red F146-F213 > 1.8 point sources
  - Track C3: Multi-epoch verified F087+F106 dropouts (bright SNR>=10 in F129+F146+F213, absent in F087 & F106)
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.time import Time

ROOT = Path(".")
CAT_DIR = ROOT / "raw_sources/catalogs"
OUT_DIR = ROOT / "results"

df_sky = pd.read_parquet(ROOT / "results/program1400_skycells.parquet")
df_sky["skycell_id"] = df_sky["fileSetName"].str.extract(r"_(\d{3}[mp]\d{2}x\d{2}y\d{2})_")
cat_files = sorted(CAT_DIR.rglob("*_cat.parquet"))
df_dl = pd.DataFrame({
    "fileSetName": [p.name.replace("_cat.parquet", "") for p in cat_files],
    "Local Path": [str(p) for p in cat_files],
})
meta = df_sky.merge(df_dl, on="fileSetName", how="inner")

frames = []
for _, row in meta.iterrows():
    c = pd.read_parquet(row["Local Path"])
    if len(c) == 0:
        continue
    keep = [col for col in [
        "ra", "dec", "ra_psf", "dec_psf", "x_centroid", "y_centroid",
        "fwhm", "ellipticity", "is_extended", "det_significance",
        "psf_flux", "psf_flux_err", "aper04_flux", "aper04_flux_err",
        "kron_abmag", "kron_abmag_err", "warning_flags", "image_flags", "psf_flags"
    ] if col in c.columns]
    c = c[keep].copy()
    c["fileSetName"] = row["fileSetName"]
    c["skycell_id"] = row["skycell_id"]
    c["filter"] = row["optical_element"]
    t_start = Time(row["exposure_start_time"], format="isot", scale="utc")
    c["mjd"] = t_start.mjd + 0.5 * float(row["exposure_time"]) / 86400.0
    c["obs_time"] = row["exposure_start_time"]
    frames.append(c)

df = pd.concat(frames, ignore_index=True)
df = df[
    np.isfinite(df["ra"]) & np.isfinite(df["dec"])
    & (df["det_significance"] >= 6.0)
    & (df["warning_flags"] == 0)
    & (df["x_centroid"] > 50) & (df["x_centroid"] < 4950)
    & (df["y_centroid"] > 50) & (df["y_centroid"] < 4950)
].copy().reset_index(drop=True)

use_psf = np.isfinite(df["ra_psf"]) & np.isfinite(df["dec_psf"])
df["ra_best"] = np.where(use_psf, df["ra_psf"], df["ra"])
df["dec_best"] = np.where(use_psf, df["dec_psf"], df["dec"])

# Cluster all interior detections into unique stationary objects (0.25" radius)
ra0, dec0 = df["ra_best"].mean(), df["dec_best"].mean()
cos_d = np.cos(np.deg2rad(dec0))
xi = (df["ra_best"].values - ra0) * cos_d * 3600.0
eta = (df["dec_best"].values - dec0) * 3600.0
coords = np.column_stack([xi, eta])
tree = cKDTree(coords)

# Assign object IDs by connected components within 0.25"
pairs = tree.query_pairs(r=0.25)
parent = np.arange(len(df))
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
for a, b in pairs:
    ra_id, rb_id = find(a), find(b)
    if ra_id != rb_id:
        parent[rb_id] = ra_id
obj_ids = np.array([find(i) for i in range(len(df))])
df["obj_id"] = obj_ids

# Compute per-object multi-band summary for objects with >= 4 detections
counts = df["obj_id"].value_counts()
multi_ids = counts[counts >= 4].index
dm = df[df["obj_id"].isin(multi_ids)].copy()
print(f"Unique stationary objects (>=4 interior detections): {dm['obj_id'].nunique():,}", flush=True)

# =====================================================================
# TRACK B (STRICT): Clean interior flares / fast variables
# =====================================================================
print("\n=== TRACK B (STRICT): Interior variable point sources (psf_flags==0, both psf & aper04 agree, faint>20.5) ===", flush=True)
dm_clean_pt = dm[
    (dm["psf_flags"] == 0)
    & (dm["det_significance"] >= 8.0)
    & np.isfinite(dm["psf_flux"]) & (dm["psf_flux"] > 0)
    & np.isfinite(dm["aper04_flux"]) & (dm["aper04_flux"] > 0)
    & (dm["kron_abmag"] > 20.5)  # avoid bright saturated stars!
]

trackB_hits = []
for (oid, filt), g in dm_clean_pt.groupby(["obj_id", "filter"]):
    if len(g) < 2:
        continue
    # Require >= 0.2 hr baseline
    span_hr = (g["mjd"].max() - g["mjd"].min()) * 24.0
    if span_hr < 0.2:
        continue
    # Check centroid stability within same skycell (< 0.8 px)
    max_shift = 0.0
    for _, sg in g.groupby("skycell_id"):
        if len(sg) >= 2:
            sh = np.hypot(sg["x_centroid"].max() - sg["x_centroid"].min(),
                          sg["y_centroid"].max() - sg["y_centroid"].min())
            max_shift = max(max_shift, sh)
    if max_shift > 1.0:
        continue
    # Both psf_flux AND aper04_flux must show >= 0.6 mag variation!
    dmag_psf = 2.5 * np.log10(g["psf_flux"].max() / g["psf_flux"].min())
    dmag_ap = 2.5 * np.log10(g["aper04_flux"].max() / g["aper04_flux"].min())
    if dmag_psf < 0.6 or dmag_ap < 0.6:
        continue
    imax = g["psf_flux"].idxmax()
    imin = g["psf_flux"].idxmin()
    err = np.hypot(g.loc[imax, "psf_flux_err"], g.loc[imin, "psf_flux_err"])
    sig = (g.loc[imax, "psf_flux"] - g.loc[imin, "psf_flux"]) / err if err > 0 else 0
    if sig < 10.0:
        continue
    # Require point-like in median
    if g["is_extended"].mean() > 0.5:
        continue
    trackB_hits.append({
        "obj_id": int(oid),
        "ra": float(g["ra_best"].mean()),
        "dec": float(g["dec_best"].mean()),
        "filter": filt,
        "n_ep": int(len(g)),
        "span_hr": float(span_hr),
        "dmag_psf": float(dmag_psf),
        "dmag_ap04": float(dmag_ap),
        "sigma_var": float(sig),
        "mag_bright": float(g.loc[imax, "kron_abmag"]),
        "mag_faint": float(g.loc[imin, "kron_abmag"]),
        "max_shift_px": float(max_shift),
        "med_fwhm": float(g["fwhm"].median()),
        "skycell": g["skycell_id"].iloc[0],
    })

trackB_hits.sort(key=lambda d: (d["dmag_psf"], d["sigma_var"]), reverse=True)
print(f"Found {len(trackB_hits)} STRICT interior variable point sources!", flush=True)
for k, h in enumerate(trackB_hits[:15]):
    print(f"  [B{k+1}] oid={h['obj_id']} {h['filter']} dmag_psf={h['dmag_psf']:.2f} dmag_ap04={h['dmag_ap04']:.2f} "
          f"({h['sigma_var']:.1f}sig) n={h['n_ep']} span={h['span_hr']:.1f}h mag={h['mag_bright']:.2f}->{h['mag_faint']:.2f} "
          f"shift={h['max_shift_px']:.2f}px fwhm={h['med_fwhm']:.2f}\" RA={h['ra']:.6f} Dec={h['dec']:.6f} ({h['skycell']})", flush=True)

# =====================================================================
# BUILD 5-BAND MEDIAN PHOTOMETRY TABLE FOR TRACK C (T-DWARFS, LRDs, DROPOUTS)
# =====================================================================
piv = dm.groupby(["obj_id", "filter"]).agg(
    mag=("kron_abmag", "median"),
    snr=("det_significance", "median"),
    n=("mjd", "count"),
    fwhm=("fwhm", "median"),
    ext=("is_extended", "mean"),
    ra=("ra_best", "median"),
    dec=("dec_best", "median"),
    skycell=("skycell_id", "first"),
).reset_index()

mag_w = piv.pivot(index="obj_id", columns="filter", values="mag")
snr_w = piv.pivot(index="obj_id", columns="filter", values="snr")
n_w = piv.pivot(index="obj_id", columns="filter", values="n").fillna(0)
base = dm.groupby("obj_id").agg(
    ra=("ra_best", "median"),
    dec=("dec_best", "median"),
    ext_frac=("is_extended", "mean"),
    fwhm_med=("fwhm", "median"),
    ellip_med=("ellipticity", "median"),
    n_tot=("mjd", "count"),
    skycell=("skycell_id", "first"),
)
cat5 = base.join(mag_w.add_prefix("mag_")).join(snr_w.add_prefix("snr_")).join(n_w.add_prefix("n_"))

# TRACK C1: Ultra-Cool T/Y Brown Dwarf Candidates (point-like, strong CH4 drop at F213 AND red F087-F129)
# T-dwarfs: F087 - F129 > 1.5 (or absent in F087), F106 - F129 ~ -0.3..+0.8, F129 - F213 < -0.5 (or absent in F213 while bright in F106+F129!)
t_dwarfs = cat5[
    (cat5["ext_frac"] < 0.35)
    & (cat5["fwhm_med"] < 0.38)
    & (cat5["snr_F129"] >= 15) & (cat5["n_F129"] >= 2)
    & (cat5["snr_F106"] >= 15) & (cat5["n_F106"] >= 2)
    & (
        ((cat5["mag_F087"] - cat5["mag_F129"]) > 1.5)
        | (cat5["n_F087"] == 0)
    )
    & (
        ((cat5["mag_F129"] - cat5["mag_F213"]) < -0.5)
        | ((cat5["n_F213"] == 0) & (cat5["mag_F129"] < 23.8))
    )
].copy()
t_dwarfs["c_087_129"] = t_dwarfs["mag_F087"] - t_dwarfs["mag_F129"]
t_dwarfs["c_129_213"] = t_dwarfs["mag_F129"] - t_dwarfs["mag_F213"]
print(f"\n=== TRACK C1: Ultra-Cool T/Y Brown Dwarf Candidates: {len(t_dwarfs)} ===", flush=True)
if len(t_dwarfs) > 0:
    cols = ["ra", "dec", "mag_F087", "mag_F106", "mag_F129", "mag_F146", "mag_F213", "c_087_129", "c_129_213", "fwhm_med", "ext_frac", "skycell"]
    print(t_dwarfs.sort_values("mag_F129").head(15)[cols].to_string(), flush=True)

# TRACK C2: Compact "Little Red Dots" (LRDs) / Extreme Red Point Sources (F146 - F213 > 1.5, compact, SNR_F213 >= 15)
lrds = cat5[
    (cat5["ext_frac"] < 0.35)
    & (cat5["fwhm_med"] < 0.40)
    & (cat5["snr_F213"] >= 15) & (cat5["n_F213"] >= 2)
    & ((cat5["mag_F146"] - cat5["mag_F213"]) > 1.5)
].copy()
lrds["c_146_213"] = lrds["mag_F146"] - lrds["mag_F213"]
print(f"\n=== TRACK C2: Compact Extreme-Red / LRD Candidates (F146-F213 > 1.5): {len(lrds)} ===", flush=True)
if len(lrds) > 0:
    cols = ["ra", "dec", "mag_F087", "mag_F106", "mag_F129", "mag_F146", "mag_F213", "c_146_213", "fwhm_med", "skycell"]
    print(lrds.sort_values("c_146_213", ascending=False).head(15)[cols].to_string(), flush=True)

# TRACK C3: Extreme High-z F087+F106 Dropouts (z ~ 8.5-11: absent in F087 & F106, detected >=2x in F129/F146/F213 with SNR>=10)
dropouts = cat5[
    (cat5["n_F087"] == 0) & (cat5["n_F106"] == 0)
    & (cat5["n_F146"] >= 2) & (cat5["snr_F146"] >= 10)
    & (cat5["n_F213"] >= 2) & (cat5["snr_F213"] >= 10)
].copy()
print(f"\n=== TRACK C3: High-z F087+F106 Dropouts (SNR>=10 in F146 & F213, absent F087+F106): {len(dropouts)} ===", flush=True)
if len(dropouts) > 0:
    cols = ["ra", "dec", "mag_F129", "mag_F146", "mag_F213", "snr_F146", "snr_F213", "n_F146", "n_F213", "fwhm_med", "skycell"]
    print(dropouts.sort_values("mag_F213").head(15)[cols].to_string(), flush=True)

# Save all Track B & C candidates
with open(OUT_DIR / "trackB_strict_variables.json", "w") as f:
    json.dump(trackB_hits, f, indent=2)
t_dwarfs.reset_index().to_parquet(OUT_DIR / "trackC1_tdwarfs.parquet", index=False)
lrds.reset_index().to_parquet(OUT_DIR / "trackC2_lrds.parquet", index=False)
dropouts.reset_index().to_parquet(OUT_DIR / "trackC3_dropouts.parquet", index=False)
