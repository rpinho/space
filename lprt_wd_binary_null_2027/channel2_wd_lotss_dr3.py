#!/usr/bin/env python3
"""Channel 2: Pull Gaia DR3 White Dwarfs & WD+M-dwarf bridge binaries (Dec > 0, d < 150 pc)
from IRSA TAP, propagate proper motion to epoch 2020.0, and cross-match server-side
against LoTSS DR3 (lotss_dr3.main_sources, 144 MHz, 88% of northern sky) via TAP_UPLOAD.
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

IRSA_TAP = "https://irsa.ipac.caltech.edu/TAP/sync"
ASTRON_TAP = "https://vo.astron.nl/__system__/tap/run/tap/sync"
WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    sin_d = math.sin((d2 - d1) / 2.0)
    sin_r = math.sin((r2 - r1) / 2.0)
    a = sin_d * sin_d + math.cos(d1) * math.cos(d2) * sin_r * sin_r
    c = 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))
    return math.degrees(c) * 3600.0


def fetch_wd_bridge_northern():
    # Select WDs + WD-MS bridge (includes AR Sco locus: M_G > 3*bp_rp + 5, M_G > 9, bp_rp < 2.2)
    # Use parallax > 6.67 (d < 150 pc) in northern sky (dec > 0)
    adql = (
        "SELECT source_id, ra, dec, ref_epoch, parallax, parallax_error, "
        "pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe, non_single_star, phot_variable_flag "
        "FROM gaia_dr3_source "
        "WHERE dec > 0.0 "
        "  AND parallax > 6.67 "
        "  AND parallax_over_error > 5.0 "
        "  AND bp_rp IS NOT NULL AND bp_rp < 2.2 "
        "  AND (phot_g_mean_mag + 5.0 * LOG(10, parallax / 100.0)) > 9.0 "
        "  AND (phot_g_mean_mag + 5.0 * LOG(10, parallax / 100.0)) > (3.0 * bp_rp + 5.0)"
    )
    print("Querying IRSA gaia_dr3_source for northern WD + WD-MS bridge (d < 150 pc)...")
    r = requests.post(
        IRSA_TAP,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
        timeout=60,
    )
    if r.status_code != 200 or not r.text.startswith("source_id,"):
        print(f"IRSA query failed HTTP {r.status_code}: {r.text[:300]}", file=sys.stderr)
        return pd.DataFrame()
    df = pd.read_csv(io.StringIO(r.text))
    print(f"Fetched {len(df)} northern Gaia DR3 WDs & WD-MS bridge stars (d < 150 pc).")
    return df


def main():
    df = fetch_wd_bridge_northern()
    if df.empty:
        return

    # Propagate proper motions to epoch 2020.0 (LoTSS DR3 mean epoch)
    dt = 2020.0 - df["ref_epoch"].fillna(2016.0)
    pmra = df["pmra"].fillna(0.0)
    pmdec = df["pmdec"].fillna(0.0)
    cosd = np.clip(np.cos(np.radians(df["dec"])), 1e-6, 1.0)
    df["ra_2020"] = df["ra"] + (pmra * dt) / (3.6e6 * cosd)
    df["dec_2020"] = df["dec"] + (pmdec * dt) / 3.6e6
    df["d_pc"] = 1000.0 / df["parallax"]
    df["M_G"] = df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"] / 100.0)
    df.to_csv(os.path.join(WORKDIR, "gaia3_north_wd_bridge_150pc.csv"), index=False)

    # Upload in chunks of 5000 to ASTRON VO TAP (lotss_dr3.main_sources)
    all_hits = []
    chunk_size = 5000
    for start in range(0, len(df), chunk_size):
        sub = df.iloc[start : start + chunk_size][
            ["source_id", "ra_2020", "dec_2020", "d_pc", "phot_g_mean_mag", "bp_rp", "M_G", "ruwe", "non_single_star"]
        ].copy()
        sub["non_single_star"] = sub["non_single_star"].fillna(0).astype(int)
        t = Table.from_pandas(sub)
        buf = io.BytesIO()
        t.write(buf, format="votable")
        adql = (
            "SELECT u.source_id, u.ra_2020, u.dec_2020, u.d_pc, u.phot_g_mean_mag, "
            "u.bp_rp, u.M_G, u.ruwe, u.non_single_star, "
            "l.source_name, l.ra AS lotss_ra, l.dec AS lotss_dec, "
            "l.peak_flux, l.total_flux, l.e_total_flux, l.isl_rms, l.s_code, l.dc_maj "
            "FROM TAP_UPLOAD.wds AS u "
            "JOIN lotss_dr3.main_sources AS l "
            "  ON 1 = CONTAINS(POINT('ICRS', l.ra, l.dec), CIRCLE('ICRS', u.ra_2020, u.dec_2020, 0.001111))"
        )  # 4.0 arcsec cone, then filter <= 2.5 arcsec
        r = requests.post(
            ASTRON_TAP,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "wds,param:wds_tbl", "QUERY": adql},
            files={"wds_tbl": ("wds.xml", buf.getvalue(), "application/x-votable+xml")},
            timeout=60,
        )
        if r.status_code == 200 and r.text.startswith("source_id,"):
            part = pd.read_csv(io.StringIO(r.text))
            print(f"  Chunk {start}-{start+len(sub)}: {len(part)} LoTSS DR3 hits within 4''")
            if not part.empty:
                all_hits.append(part)
        else:
            print(f"  Chunk {start} HTTP {r.status_code}: {r.text[:250]}", file=sys.stderr)

    if not all_hits:
        print("No LoTSS DR3 matches found.")
        return

    hits = pd.concat(all_hits, ignore_index=True)
    hits["sep_arcsec"] = [
        round(angsep_arcsec(r["ra_2020"], r["dec_2020"], r["lotss_ra"], r["lotss_dec"]), 3)
        for _, r in hits.iterrows()
    ]
    hits["snr"] = (hits["peak_flux"] / hits["isl_rms"]).round(1)
    hits = hits.sort_values(["sep_arcsec", "snr"], ascending=[True, False])
    out_path = os.path.join(WORKDIR, "channel2_wd_bridge_lotss_dr3_hits.csv")
    hits.to_csv(out_path, index=False)
    print(f"\nTotal LoTSS DR3 matches within 4.0'': {len(hits)} (saved to {out_path})")

    tight = hits[(hits["sep_arcsec"] <= 2.0) & (hits["snr"] >= 5.0)]
    print(f"\n=== TIGHT LoTSS DR3 x WD/Bridge Matches (sep <= 2.0'', SNR >= 5): {len(tight)} ===")
    if not tight.empty:
        print(tight[["source_name", "sep_arcsec", "peak_flux", "total_flux", "snr", "d_pc", "phot_g_mean_mag", "bp_rp", "M_G", "ruwe", "non_single_star"]].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
