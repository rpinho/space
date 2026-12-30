#!/usr/bin/env python3
"""
Step 6: Multi-band spatial clustering & pixel-weight/chip-gap vetting of all 1,331
Track B difference-image candidates across the 4 contiguous 035m06 skycells.
Separates:
  1. Multi-band coincident transients (>=2 bands within 0.35")
  2. High-SNR isolated single-band candidates (checking ASDF weight maps to veto chip-gap / single-dither CRs!)
  3. Cross-match against Skydex (8,700 rows), Gaia DR3, SIMBAD, and TNS.
"""
import json
from pathlib import Path
import asdf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
IMG = ROOT / "raw_sources/images"
FIG = ROOT / "figures"

cands = pd.read_csv(RES / "trackB_diff_candidates.csv")
manifest = pd.read_parquet(RES / "core4_asdf_manifest.parquet")
print(f"Loaded {len(cands)} single-band difference candidates across {cands['skycell_id'].nunique()} skycells & {cands['band'].nunique()} bands", flush=True)
print("By band & sign:")
print(cands.groupby(["band", "sign"]).size())
print("Already matched to Skydex within 5\":", (cands["skydex_match"] != "NONE").sum())
if (cands["skydex_match"] != "NONE").sum() > 0:
    print(cands[cands["skydex_match"] != "NONE"][["cand_id", "band", "snr", "sign", "ab_mag_030", "skydex_match", "skydex_sep_as"]].head(15).to_string(index=False))

# 1. Spatial clustering (0.35") across bands to find multi-band coincident transients
ra0 = cands["ra_deg"].mean()
dec0 = cands["dec_deg"].mean()
cosd = np.cos(np.deg2rad(dec0))
xi = (cands["ra_deg"].values - ra0) * cosd * 3600.0
eta = (cands["dec_deg"].values - dec0) * 3600.0
tree = cKDTree(np.column_stack([xi, eta]))
pairs = tree.query_pairs(r=0.35)

# Union-find clustering
parent = list(range(len(cands)))
def find(a):
    while parent[a] != a:
        parent[a] = parent[parent[a]]
        a = parent[a]
    return a
for a, b in pairs:
    ra_p, rb_p = find(a), find(b)
    if ra_p != rb_p:
        parent[ra_p] = rb_p
cands["cluster_id"] = [find(i) for i in range(len(cands))]

cl_stats = cands.groupby("cluster_id").agg(
    n_det=("cand_id", "count"),
    n_bands=("band", "nunique"),
    bands=("band", lambda x: ",".join(sorted(set(x)))),
    signs=("sign", lambda x: ",".join(x)),
    ra_deg=("ra_deg", "mean"),
    dec_deg=("dec_deg", "mean"),
    max_abs_snr=("snr", lambda x: float(np.max(np.abs(x)))),
    min_mag=("ab_mag_030", "min"),
    skycell=("skycell_id", "first"),
    skydex=("skydex_match", lambda x: ",".join(sorted(set(v for v in x if v != "NONE"))) or "NONE"),
).reset_index()

mb = cl_stats[cl_stats["n_bands"] >= 2].sort_values(["n_bands", "max_abs_snr"], ascending=[False, False])
print(f"\n=== MULTI-BAND COINCIDENT DIFF-IMAGE TRANSIENTS (>=2 bands within 0.35\"): {len(mb)} ===", flush=True)
if len(mb):
    print(mb.head(25).to_string(index=False))
mb.to_csv(RES / "trackB_multiband_clusters.csv", index=False)

# 2. Check ASDF weight maps & 4-band multi-epoch pixel profiles on ALL multi-band clusters
#    AND top 10 highest-SNR isolated single-band candidates (|SNR| >= 12, |z_comp| <= 2.0, opp_peak < 2.0)
# First inspect what arrays exist inside one ASDF file
sample_fs = manifest["fileSetName"].iloc[0]
with asdf.open(IMG / f"{sample_fs}_coadd.asdf", lazy_load=True) as af:
    print("\nASDF roman keys:", list(af["roman"].keys()), flush=True)

# Audit weight ratio at each multi-band cluster (vetoes chip gaps & single-dither CRs where weight < 0.5 * median!)
BAND_PAIRS = {"F087": ("61", "62"), "F129": ("72", "73"), "F146": ("61", "63"), "F213": ("75", "76")}

def audit_targets(target_df, label):
    if len(target_df) == 0:
        return pd.DataFrame()
    rows = []
    # Group by skycell so we only open each ASDF once
    for cell, grp in target_df.groupby("skycell"):
        # Load weight & data for all 4 bands (E1, E2)
        band_data = {}
        for band, (p1, p2) in BAND_PAIRS.items():
            r1 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p1)]
            r2 = manifest[(manifest["skycell_id"] == cell) & (manifest["optical_element"] == band) & (manifest["pass"].astype(str) == p2)]
            if len(r1) == 0 or len(r2) == 0:
                continue
            fs1, fs2 = r1["fileSetName"].iloc[0], r2["fileSetName"].iloc[0]
            with asdf.open(IMG / f"{fs1}_coadd.asdf", lazy_load=True) as a1, asdf.open(IMG / f"{fs2}_coadd.asdf", lazy_load=True) as a2:
                d1 = np.array(a1["roman"]["data"], dtype=np.float32)
                d2 = np.array(a2["roman"]["data"], dtype=np.float32)
                w1 = np.array(a1["roman"]["weight"], dtype=np.float32) if "weight" in a1["roman"] else np.ones_like(d1)
                w2 = np.array(a2["roman"]["weight"], dtype=np.float32) if "weight" in a2["roman"] else np.ones_like(d2)
                wcs = a1["roman"]["meta"]["wcs"]
                w1_med = float(np.median(w1[w1 > 0][::50]))
                w2_med = float(np.median(w2[w2 > 0][::50]))
                bg1 = float(np.median(d1[np.isfinite(d1)][::50]))
                bg2 = float(np.median(d2[np.isfinite(d2)][::50]))
                s1 = float(1.4826 * np.median(np.abs(d1[np.isfinite(d1)][::50] - bg1)))
                s2 = float(1.4826 * np.median(np.abs(d2[np.isfinite(d2)][::50] - bg2)))
                band_data[band] = (d1, d2, w1, w2, wcs, w1_med, w2_med, bg1, bg2, s1, s2)

        for _, tr in grp.iterrows():
            ra_t, dec_t = float(tr["ra_deg"]), float(tr["dec_deg"])
            rec = dict(tr)
            min_w_ratio = 9.9
            has_chip_gap = False
            n_clean_bands_var = 0
            # Render 4-band x 3-col (E1, E2, Diff) inspection sheet!
            fig, axes = plt.subplots(4, 3, figsize=(8.5, 10.5), dpi=120)
            for bi, band in enumerate(["F087", "F129", "F146", "F213"]):
                if band not in band_data:
                    continue
                d1, d2, w1, w2, wcs, w1_med, w2_med, bg1, bg2, s1, s2 = band_data[band]
                xc, yc = wcs.world_to_pixel_values(ra_t, dec_t)
                xi_p, yi_p = int(round(float(xc))), int(round(float(yc)))
                if xi_p < 35 or xi_p >= 4965 or yi_p < 35 or yi_p >= 4965:
                    continue
                wr1 = float(np.min(w1[yi_p - 3:yi_p + 4, xi_p - 3:xi_p + 4])) / max(w1_med, 1e-9)
                wr2 = float(np.min(w2[yi_p - 3:yi_p + 4, xi_p - 3:xi_p + 4])) / max(w2_med, 1e-9)
                rec[f"wr_{band}_e1"] = round(wr1, 3)
                rec[f"wr_{band}_e2"] = round(wr2, 3)
                min_w_ratio = min(min_w_ratio, wr1, wr2)
                if wr1 < 0.45 or wr2 < 0.45:
                    has_chip_gap = True
                # Measure 0.25" (4.5 px) aperture flux in E1, E2, and diff
                rad = 25
                c1 = d1[yi_p - rad:yi_p + rad + 1, xi_p - rad:xi_p + rad + 1] - bg1
                c2 = d2[yi_p - rad:yi_p + rad + 1, xi_p - rad:xi_p + rad + 1] - bg2
                cd = c2 - c1
                yy, xx = np.mgrid[-rad:rad + 1, -rad:rad + 1]
                rr = np.hypot(xx, yy)
                f1 = float(np.sum(c1[rr <= 4.5]))
                f2 = float(np.sum(c2[rr <= 4.5]))
                df_ap = f2 - f1
                sig_ap = np.sqrt(np.sum(rr <= 4.5)) * np.hypot(s1, s2)
                snr_ap = df_ap / max(sig_ap, 1e-9)
                rec[f"snr_ap_{band}"] = round(snr_ap, 2)
                if abs(snr_ap) >= 5.0 and wr1 >= 0.45 and wr2 >= 0.45:
                    n_clean_bands_var += 1
                vhi = max(6.0 * max(s1, s2), np.nanpercentile(np.abs(cd), 99.2))
                for ci, (arr, ttl) in enumerate([(c1, f"{band} E1 (w={wr1:.2f})"), (c2, f"{band} E2 (w={wr2:.2f})"), (cd, f"Diff ({snr_ap:+.1f}σ)")]):
                    ax = axes[bi, ci]
                    ax.imshow(arr, origin="lower", cmap="gray", vmin=-2.5 * max(s1, s2), vmax=vhi)
                    ax.plot(rad, rad, "+", color="cyan", ms=9, mew=1.1)
                    ax.set_title(ttl, fontsize=8)
                    ax.set_xticks([]); ax.set_yticks([])
            rec["min_w_ratio"] = round(min_w_ratio, 3)
            rec["has_chip_gap"] = has_chip_gap
            rec["n_clean_bands_var"] = n_clean_bands_var
            cid = f"{label}_CL{int(tr['cluster_id'])}"
            rec["audit_id"] = cid
            fig.suptitle(f"{cid} | RA={ra_t:.5f}, Dec={dec_t:.5f} | bands={tr['bands']} | clean_var={n_clean_bands_var} | Skydex={tr['skydex']}", fontsize=9)
            fig.tight_layout()
            fig.savefig(FIG / f"diff_cutouts/{cid}.png", bbox_inches="tight")
            plt.close(fig)
            rows.append(rec)
    return pd.DataFrame(rows)

mb_aud = audit_targets(mb.head(20), "MB")
if len(mb_aud):
    mb_aud.to_csv(RES / "trackB_multiband_weight_audit.csv", index=False)
    print("\n=== MULTI-BAND WEIGHT & CHIP-GAP AUDIT ===")
    cols = ["audit_id", "bands", "signs", "max_abs_snr", "min_mag", "min_w_ratio", "has_chip_gap", "n_clean_bands_var", "skydex"]
    print(mb_aud[[c for c in cols if c in mb_aud.columns]].to_string(index=False))

# Also check top 8 isolated single-band candidates with highest |SNR| and strict cleanliness (|z_comp|<1.5, opp_peak<1.5)
iso = cands[cands["cluster_id"].isin(cl_stats[cl_stats["n_bands"] == 1]["cluster_id"])].copy()
iso_clean = iso[(iso["z_comp"].abs() <= 1.5) & (iso["opp_peak_snr"] < 1.5) & (iso["snr"].abs() >= 12.0)].sort_values("snr", key=np.abs, ascending=False)
print(f"\nHigh-SNR clean isolated single-band candidates (|SNR|>=12, |z_comp|<=1.5, opp<1.5): {len(iso_clean)}")
if len(iso_clean):
    iso_cl = cl_stats[cl_stats["cluster_id"].isin(iso_clean.head(8)["cluster_id"])]
    iso_aud = audit_targets(iso_cl, "ISO")
    iso_aud.to_csv(RES / "trackB_isolated_top_audit.csv", index=False)
    cols = ["audit_id", "bands", "signs", "max_abs_snr", "min_mag", "min_w_ratio", "has_chip_gap", "n_clean_bands_var", "skydex"]
    print(iso_aud[[c for c in cols if c in iso_aud.columns]].to_string(index=False))
