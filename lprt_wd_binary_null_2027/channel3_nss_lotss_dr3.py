#!/usr/bin/env python3
"""Channel 3: Cross-match all northern Gaia DR3 Non-Single-Star (NSS) binaries
with M_G > 8.0 and d < 300 pc against LoTSS DR3 (144 MHz, point-source & tight sep).
Zero assert statements (python3 -O safe).
"""
import io
import math
import os
import sys
import requests
import pandas as pd
import numpy as np
from astropy.table import Table

ASTRON_TAP = "https://vo.astron.nl/__system__/tap/run/tap/sync"
WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    sin_d = math.sin((d2 - d1) / 2.0)
    sin_r = math.sin((r2 - r1) / 2.0)
    a = sin_d * sin_d + math.cos(d1) * math.cos(d2) * sin_r * sin_r
    c = 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))
    return math.degrees(c) * 3600.0


def main():
    df = pd.read_csv(os.path.join(WORKDIR, "gaia3_nss_faint_300pc.csv"))
    df = df[df["dec"] > 0.0].copy().reset_index(drop=True)
    dt = 2020.0 - df["ref_epoch"].fillna(2016.0)
    pmra = df["pmra"].fillna(0.0)
    pmdec = df["pmdec"].fillna(0.0)
    cosd = np.clip(np.cos(np.radians(df["dec"])), 1e-6, 1.0)
    df["ra_2020"] = df["ra"] + (pmra * dt) / (3.6e6 * cosd)
    df["dec_2020"] = df["dec"] + (pmdec * dt) / 3.6e6
    df["d_pc"] = (1000.0 / df["parallax"]).round(2)
    df["M_G"] = (df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"] / 100.0)).round(3)
    print(f"Northern Gaia DR3 NSS binaries (M_G > 8, d < 300 pc): {len(df)}")

    all_hits = []
    chunk_size = 1000
    for start in range(0, len(df), chunk_size):
        sub = df.iloc[start : start + chunk_size][["source_id", "ra_2020", "dec_2020"]].copy()
        t = Table.from_pandas(sub)
        buf = io.BytesIO()
        t.write(buf, format="votable")
        adql = (
            "SELECT u.source_id, "
            "l.source_name, l.ra AS radio_ra, l.dec AS radio_dec, "
            "l.peak_flux, l.total_flux, l.e_total_flux, l.isl_rms, l.s_code, l.dc_maj "
            "FROM TAP_UPLOAD.nss AS u "
            "JOIN lotss_dr3.main_sources AS l "
            "  ON 1 = CONTAINS(POINT('ICRS', l.ra, l.dec), CIRCLE('ICRS', u.ra_2020, u.dec_2020, 0.000694))"
        )  # 2.5 arcsec cone
        try:
            r = requests.post(
                ASTRON_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "nss,param:nss_tbl", "QUERY": adql},
                files={"nss_tbl": ("nss.xml", buf.getvalue(), "application/x-votable+xml")},
                timeout=60,
            )
            if r.status_code == 200 and r.text.startswith("source_id,"):
                part = pd.read_csv(io.StringIO(r.text))
                if not part.empty:
                    all_hits.append(part)
            else:
                print(f"  Chunk {start} HTTP {r.status_code}: {r.text[:160]}", file=sys.stderr)
        except Exception as exc:
            print(f"  Chunk {start} ERR: {exc}", file=sys.stderr)

    if not all_hits:
        print("No LoTSS DR3 matches found.")
        return

    hits = pd.concat(all_hits, ignore_index=True).merge(df, on="source_id", how="left")
    hits["sep_arcsec"] = [
        round(angsep_arcsec(r["ra_2020"], r["dec_2020"], r["radio_ra"], r["radio_dec"]), 3)
        for _, r in hits.iterrows()
    ]
    hits["snr"] = (hits["peak_flux"] / hits["isl_rms"]).round(1)
    hits = hits.sort_values(["sep_arcsec", "snr"], ascending=[True, False])
    out_path = os.path.join(WORKDIR, "channel3_nss_lotss_dr3_hits.csv")
    hits.to_csv(out_path, index=False)
    print(f"Total NSS x LoTSS DR3 hits within 2.5'': {len(hits)} (saved to {out_path})")

    # Point-source (s_code == 'S' and dc_maj < 3.0) and tight sep <= 2.0'' and SNR >= 5
    pts = hits[(hits["sep_arcsec"] <= 2.0) & (hits["snr"] >= 5.0) & (hits["s_code"] == "S") & (hits["dc_maj"] < 3.0)]
    print(f"\n=== POINT-SOURCE LoTSS DR3 x Gaia DR3 NSS Binaries (sep<=2.0'', SNR>=5, dc_maj<3''): {len(pts)} ===")
    if not pts.empty:
        print(pts[["source_name", "source_id", "sep_arcsec", "peak_flux", "total_flux", "snr", "dc_maj", "d_pc", "phot_g_mean_mag", "bp_rp", "M_G", "ruwe", "non_single_star"]].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
