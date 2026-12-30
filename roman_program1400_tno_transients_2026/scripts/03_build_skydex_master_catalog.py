#!/usr/bin/env python3
"""
Step 3: Build a complete, airtight Skydex prior-art catalog of ALL existing findings
(frontmatter coords + all CSV object tables in findings/code/) overlapping XMM-LSS
(RA 33..39 deg, Dec -7.5..-2.0 deg) so we NEVER duplicate any already-claimed object.
"""
import re
from pathlib import Path
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parent.parent
SKYDEX = ROOT / "_skydex_ref"
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)

rows = []
# 1. Parse all findings/*.md YAML frontmatter
for md in sorted((SKYDEX / "findings").glob("*.md")):
    if md.name.startswith("_"):
        continue
    txt = md.read_text(errors="ignore")
    if not txt.startswith("---"):
        continue
    parts = txt.split("---", 2)
    if len(parts) < 3:
        continue
    try:
        meta = yaml.safe_load(parts[1]) or {}
    except Exception:
        continue
    coords = meta.get("coords") or {}
    ra = coords.get("ra_deg")
    dec = coords.get("dec_deg")
    if ra is not None and dec is not None:
        try:
            ra_f, dec_f = float(ra), float(dec)
            if 33.0 <= ra_f <= 39.0 and -7.5 <= dec_f <= -2.0:
                rows.append({
                    "source_file": md.name,
                    "object_id": str(meta.get("name", md.stem)),
                    "skydex_id": str(meta.get("id", md.stem)),
                    "kind": str(meta.get("kind", "")),
                    "moving": bool(meta.get("moving", False)),
                    "ra_deg": ra_f,
                    "dec_deg": dec_f,
                    "mjd": coords.get("epoch_mjd"),
                    "rate_ra_as_h": None,
                    "rate_dec_as_h": None,
                })
        except Exception:
            pass

# 2. Parse all CSVs in findings/code/ for any Roman/XMM-LSS object lists
for csv_path in sorted((SKYDEX / "findings/code").rglob("*.csv")):
    try:
        df = pd.read_csv(csv_path, nrows=5000)
    except Exception:
        continue
    cols = {c.lower(): c for c in df.columns}
    ra_col = next((cols[k] for k in ["ra_deg", "ra", "ra_icrs", "ra_j2000"] if k in cols), None)
    dec_col = next((cols[k] for k in ["dec_deg", "dec", "dec_icrs", "dec_j2000"] if k in cols), None)
    if not ra_col or not dec_col:
        continue
    ra_vals = pd.to_numeric(df[ra_col], errors="coerce")
    dec_vals = pd.to_numeric(df[dec_col], errors="coerce")
    mask = (ra_vals >= 33.0) & (ra_vals <= 39.0) & (dec_vals >= -7.5) & (dec_vals <= -2.0)
    sub = df[mask]
    if len(sub) == 0:
        continue
    id_col = next((cols[k] for k in ["id", "object_id", "name", "designation", "obj_id", "cand_id"] if k in cols), None)
    mjd_col = next((cols[k] for k in ["mjd_utc", "mjd", "epoch_mjd", "t_mjd"] if k in cols), None)
    vra_col = next((cols[k] for k in ["rate_ra_arcsec_h", "dra_dt", "v_ra", "mu_ra"] if k in cols), None)
    vdec_col = next((cols[k] for k in ["rate_dec_arcsec_h", "ddec_dt", "v_dec", "mu_dec"] if k in cols), None)
    rel = str(csv_path.relative_to(SKYDEX / "findings/code"))
    # Deduplicate per-object if it's a detections table
    if id_col and len(sub) > 300:
        sub = sub.drop_duplicates(subset=[id_col])
    for _, r in sub.iterrows():
        rows.append({
            "source_file": rel,
            "object_id": str(r[id_col]) if id_col else rel,
            "skydex_id": csv_path.parent.name,
            "kind": "csv_entry",
            "moving": True if (vra_col or "tno" in rel or "98au" in rel or "77au" in rel or "roman" in rel) else False,
            "ra_deg": float(r[ra_col]),
            "dec_deg": float(r[dec_col]),
            "mjd": float(r[mjd_col]) if (mjd_col and pd.notna(r[mjd_col])) else None,
            "rate_ra_as_h": float(r[vra_col]) if (vra_col and pd.notna(r[vra_col])) else None,
            "rate_dec_as_h": float(r[vdec_col]) if (vdec_col and pd.notna(r[vdec_col])) else None,
        })

out = pd.DataFrame(rows)
out.to_csv(RES / "skydex_xmmlss_master_prior_art.csv", index=False)
print(f"Built Skydex XMM-LSS master prior-art table: {len(out)} rows from {out['skydex_id'].nunique()} unique Skydex entries!", flush=True)
print("Top Skydex entries by row count:")
print(out["skydex_id"].value_counts().head(20).to_string())
