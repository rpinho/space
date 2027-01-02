#!/usr/bin/env python3
"""Channel 2: Full cross-match of all 15,580 clean Gaia DR3 White Dwarfs & WD-MS bridge stars (d < 100 pc)
with exact proper-motion alignment against:
  (A) LoTSS DR3 (lotss_dr3.main_sources, 144 MHz, Dec > 0, N=6,635) via ASTRON VO TAP_UPLOAD
  (B) RACS-low2 (AS110.racs_low2_v02, 944 MHz, Dec < +40, N=12,703) via CASDA TAP_UPLOAD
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
CASDA_TAP = "https://casda.csiro.au/casda_vo_tools/tap/sync"
WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    sin_d = math.sin((d2 - d1) / 2.0)
    sin_r = math.sin((r2 - r1) / 2.0)
    a = sin_d * sin_d + math.cos(d1) * math.cos(d2) * sin_r * sin_r
    c = 2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))
    return math.degrees(c) * 3600.0


def propagate_pm(df, target_epoch):
    dt = target_epoch - df["ref_epoch"].fillna(2016.0)
    pmra = df["pmra"].fillna(0.0)
    pmdec = df["pmdec"].fillna(0.0)
    cosd = np.clip(np.cos(np.radians(df["dec"])), 1e-6, 1.0)
    ra_p = df["ra"] + (pmra * dt) / (3.6e6 * cosd)
    dec_p = df["dec"] + (pmdec * dt) / 3.6e6
    return ra_p, dec_p


def xmatch_lotss_dr3(df_north):
    all_hits = []
    chunk_size = 1000
    for start in range(0, len(df_north), chunk_size):
        sub = df_north.iloc[start : start + chunk_size][["source_id", "ra_2020", "dec_2020"]].copy()
        t = Table.from_pandas(sub)
        buf = io.BytesIO()
        t.write(buf, format="votable")
        adql = (
            "SELECT u.source_id, "
            "l.source_name, l.ra AS radio_ra, l.dec AS radio_dec, "
            "l.peak_flux, l.total_flux, l.e_total_flux, l.isl_rms, l.s_code, l.dc_maj "
            "FROM TAP_UPLOAD.wds AS u "
            "JOIN lotss_dr3.main_sources AS l "
            "  ON 1 = CONTAINS(POINT('ICRS', l.ra, l.dec), CIRCLE('ICRS', u.ra_2020, u.dec_2020, 0.000833))"
        )
        try:
            r = requests.post(
                ASTRON_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "wds,param:wds_tbl", "QUERY": adql},
                files={"wds_tbl": ("wds.xml", buf.getvalue(), "application/x-votable+xml")},
                timeout=60,
            )
            if r.status_code == 200 and r.text.startswith("source_id,"):
                part = pd.read_csv(io.StringIO(r.text))
                print(f"  [LoTSS DR3] {start:5d}-{start+len(sub):5d}: {len(part)} hits within 3''")
                if not part.empty:
                    all_hits.append(part)
            else:
                print(f"  [LoTSS DR3] {start} HTTP {r.status_code}: {r.text[:220]}", file=sys.stderr)
        except Exception as exc:
            print(f"  [LoTSS DR3] {start} ERR: {exc}", file=sys.stderr)

    if not all_hits:
        return pd.DataFrame()
    hits = pd.concat(all_hits, ignore_index=True).merge(df_north, on="source_id", how="left")
    hits["sep_arcsec"] = [
        round(angsep_arcsec(r["ra_2020"], r["dec_2020"], r["radio_ra"], r["radio_dec"]), 3)
        for _, r in hits.iterrows()
    ]
    hits["snr"] = (hits["peak_flux"] / hits["isl_rms"]).round(1)
    return hits.sort_values(["sep_arcsec", "snr"], ascending=[True, False])


def xmatch_racs_low2(df_south):
    all_hits = []
    chunk_size = 2000
    for start in range(0, len(df_south), chunk_size):
        sub = df_south.iloc[start : start + chunk_size][["source_id", "ra_20225", "dec_20225"]].copy()
        t = Table.from_pandas(sub)
        buf = io.BytesIO()
        t.write(buf, format="votable")
        adql = (
            "SELECT u.source_id, "
            "l.source_id AS radio_name, l.ra AS radio_ra, l.dec AS radio_dec, "
            "l.peak_flux, l.e_peak_flux, l.total_flux, l.e_total_flux "
            "FROM TAP_UPLOAD.wds AS u "
            "JOIN AS110.racs_low2_v02 AS l "
            "  ON 1 = CONTAINS(POINT('ICRS', l.ra, l.dec), CIRCLE('ICRS', u.ra_20225, u.dec_20225, 0.000833))"
        )
        try:
            r = requests.post(
                CASDA_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "UPLOAD": "wds,param:wds_tbl", "QUERY": adql},
                files={"wds_tbl": ("wds.xml", buf.getvalue(), "application/x-votable+xml")},
                timeout=60,
            )
            if r.status_code == 200 and r.text.startswith("source_id,"):
                part = pd.read_csv(io.StringIO(r.text))
                print(f"  [RACS-low2] {start:5d}-{start+len(sub):5d}: {len(part)} hits within 3''")
                if not part.empty:
                    all_hits.append(part)
            else:
                print(f"  [RACS-low2] {start} HTTP {r.status_code}: {r.text[:220]}", file=sys.stderr)
        except Exception as exc:
            print(f"  [RACS-low2] {start} ERR: {exc}", file=sys.stderr)

    if not all_hits:
        return pd.DataFrame()
    hits = pd.concat(all_hits, ignore_index=True).merge(df_south, on="source_id", how="left")
    hits["sep_arcsec"] = [
        round(angsep_arcsec(r["ra_20225"], r["dec_20225"], r["radio_ra"], r["radio_dec"]), 3)
        for _, r in hits.iterrows()
    ]
    hits["snr"] = (hits["peak_flux"] / hits["e_peak_flux"]).round(1)
    return hits.sort_values(["sep_arcsec", "snr"], ascending=[True, False])


def main():
    df = pd.read_csv(os.path.join(WORKDIR, "gaia3_allsky_wd_bridge_100pc.csv"))
    df = df[(df["parallax"] / df["parallax_error"] > 10.0) & (df["phot_g_mean_mag"] < 19.5)].copy()
    df["d_pc"] = (1000.0 / df["parallax"]).round(2)
    df["M_G"] = (df["phot_g_mean_mag"] + 5.0 * np.log10(df["parallax"] / 100.0)).round(3)
    df["ra_2020"], df["dec_2020"] = propagate_pm(df, 2020.0)
    df["ra_20225"], df["dec_20225"] = propagate_pm(df, 2022.5)
    print(f"Clean Gaia DR3 WD/Bridge (d<100pc, plx/err>10, G<19.5): {len(df)} (North: {(df['dec']>0).sum()}, South: {(df['dec']<40).sum()})")

    # (A) LoTSS DR3
    df_north = df[df["dec"] > 0.0].reset_index(drop=True)
    lotss_hits = xmatch_lotss_dr3(df_north)
    if not lotss_hits.empty:
        lotss_hits.to_csv(os.path.join(WORKDIR, "channel2_lotss_dr3_wd_hits.csv"), index=False)
        tight = lotss_hits[(lotss_hits["sep_arcsec"] <= 2.0) & (lotss_hits["snr"] >= 5.0)]
        print(f"\n=== LoTSS DR3 x Clean Gaia DR3 WD/Bridge (sep <= 2.0'', SNR >= 5): {len(tight)} ===")
        print(tight[["source_name", "source_id", "sep_arcsec", "peak_flux", "total_flux", "snr", "d_pc", "phot_g_mean_mag", "bp_rp", "M_G", "ruwe", "non_single_star"]].head(40).to_string(index=False))

    # (B) RACS-low2
    df_south = df[df["dec"] < 40.0].reset_index(drop=True)
    racs_hits = xmatch_racs_low2(df_south)
    if not racs_hits.empty:
        racs_hits.to_csv(os.path.join(WORKDIR, "channel2_racs_low2_wd_hits.csv"), index=False)
        tight_r = racs_hits[(racs_hits["sep_arcsec"] <= 2.0) & (racs_hits["snr"] >= 5.0)]
        print(f"\n=== RACS-low2 x Clean Gaia DR3 WD/Bridge (sep <= 2.0'', SNR >= 5): {len(tight_r)} ===")
        print(tight_r[["radio_name", "source_id", "sep_arcsec", "peak_flux", "total_flux", "snr", "d_pc", "phot_g_mean_mag", "bp_rp", "M_G", "ruwe", "non_single_star"]].head(40).to_string(index=False))


if __name__ == "__main__":
    main()
