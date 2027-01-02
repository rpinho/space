#!/usr/bin/env python3
"""Channel 1B: Fast indexed multi-epoch CASDA check (RACS-low2-I, RACS-low1, RACS-mid)
for all 221 RACS-low2 Stokes V circularly polarized sources, plus local cross-match
against our 69,662 Gaia DR3 WDs/bridge/NSS binaries.
Zero assert statements (python3 -O safe).
"""
import concurrent.futures
import io
import math
import os
import requests
import pandas as pd
import numpy as np

CASDA = "https://casda.csiro.au/casda_vo_tools/tap/sync"
WORKDIR = "/tmp/cosmic-hunt-7-lprt"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    a = math.sin((d2 - d1) / 2.0) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2.0) ** 2
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(max(0.0, a))))) * 3600.0


def query_casda_one(row):
    ra = float(row["ra"])
    dec = float(row["dec"])
    out = {
        "v_name": row["name"],
        "v_ra": ra,
        "v_dec": dec,
        "v_peak": float(row["peak_flux"]),
        "e_v_peak": float(row["e_peak_flux"]),
        "i2_peak": np.nan,
        "e_i2_peak": np.nan,
        "l1_peak": np.nan,
        "e_l1_peak": np.nan,
        "mid_peak": np.nan,
        "e_mid_peak": np.nan,
    }
    queries = [
        ("i2", "AS110.racs_low2_v02", "peak_flux, e_peak_flux"),
        ("l1", "AS110.racs_dr1_sources_galacticcut_v2021_08_v02", "peak_flux, e_peak_flux"),
        ("mid", "AS110.racs_mid_sources_v01", "peak_flux, e_peak_flux"),
    ]
    for prefix, tbl, cols in queries:
        q = f"SELECT TOP 1 {cols} FROM {tbl} WHERE 1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.6f}, {dec:.6f}, 0.0025))"
        try:
            r = requests.post(CASDA, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=15)
            if r.status_code == 200 and r.text.startswith("peak_flux,"):
                lines = r.text.strip().splitlines()
                if len(lines) > 1:
                    vals = lines[1].split(",")
                    out[f"{prefix}_peak"] = float(vals[0])
                    out[f"e_{prefix}_peak"] = float(vals[1])
        except Exception:
            pass
    return out


def main():
    racs = pd.read_csv(os.path.join(WORKDIR, "racs_low2_v.csv"))
    # Local cross-match against our 50k WDs/bridge + 19.6k NSS binaries first!
    for fname, label in [
        ("gaia3_allsky_wd_bridge_100pc.csv", "Gaia3 WD/Bridge (<100pc)"),
        ("gaia3_nss_faint_300pc.csv", "Gaia3 NSS Faint (<300pc)"),
    ]:
        gdf = pd.read_csv(os.path.join(WORKDIR, fname))
        dt = 2022.5 - gdf["ref_epoch"].fillna(2016.0)
        cosd = np.clip(np.cos(np.radians(gdf["dec"])), 1e-6, 1.0)
        gra = (gdf["ra"] + (gdf["pmra"].fillna(0.0) * dt) / (3.6e6 * cosd)).values
        gdec = (gdf["dec"] + (gdf["pmdec"].fillna(0.0) * dt) / 3.6e6).values
        hits = []
        for _, rv in racs.iterrows():
            rra, rdec = float(rv["ra"]), float(rv["dec"])
            mask = (np.abs(gdec - rdec) < 0.003) & (np.abs(gra - rra) < 0.006 / max(0.1, math.cos(math.radians(rdec))))
            for idx in np.where(mask)[0]:
                sep = angsep_arcsec(rra, rdec, gra[idx], gdec[idx])
                if sep <= 4.0:
                    g = gdf.iloc[idx]
                    d_pc = 1000.0 / g["parallax"]
                    mg = g["phot_g_mean_mag"] + 5.0 * math.log10(g["parallax"] / 100.0)
                    hits.append((rv["name"], int(g["source_id"]), round(sep, 3), round(rv["peak_flux"], 2), round(d_pc, 1), round(g["phot_g_mean_mag"], 2), round(g["bp_rp"], 2) if pd.notna(g["bp_rp"]) else np.nan, round(mg, 2), round(g["ruwe"], 2)))
        print(f"Local match RACS-low2-V (N=221) x {label} (N={len(gdf)}): {len(hits)} hits within 4''")
        for h in hits:
            print("  HIT:", h)

    # Now run parallel multi-epoch CASDA check on all 221 Stokes V sources
    print("\nQuerying CASDA multi-epoch (RACS-low2-I, RACS-low1, RACS-mid) for all 221 Stokes V sources...")
    rows = racs.to_dict(orient="records")
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=12) as ex:
        for res in ex.map(query_casda_one, rows):
            results.append(res)

    df = pd.DataFrame(results)
    df["v_frac_pct"] = (100.0 * df["v_peak"].abs() / df["i2_peak"]).round(1)
    df["sig_l2_l1"] = np.where(
        df["l1_peak"].notna() & df["i2_peak"].notna(),
        ((df["i2_peak"] - df["l1_peak"]) / np.sqrt(df["e_i2_peak"] ** 2 + df["e_l1_peak"] ** 2 + (0.07 * df["i2_peak"]) ** 2 + (0.07 * df["l1_peak"]) ** 2)).round(2),
        np.nan,
    )
    out_path = os.path.join(WORKDIR, "channel1_racsv_multiepoch.csv")
    df.to_csv(out_path, index=False)
    print(f"Saved {len(df)} multi-epoch Stokes V records to {out_path}")

    # High |V|/I (>= 20%) AND (transient: absent in RACS-low1 AND absent in RACS-mid, OR |sig_l2_l1| >= 5.0)
    hot = df[
        ((df["v_frac_pct"] >= 20.0) | df["i2_peak"].isna())
        & ((df["l1_peak"].isna() & df["mid_peak"].isna()) | (df["sig_l2_l1"].abs() >= 5.0))
    ].sort_values("v_peak", ascending=False)
    print(f"\n=== SMOKING-GUN CANDIDATES (|V|/I >= 20% AND Transient or >5-sigma Variable): {len(hot)} ===")
    if not hot.empty:
        print(hot[["v_name", "v_ra", "v_dec", "v_peak", "i2_peak", "v_frac_pct", "l1_peak", "mid_peak", "sig_l2_l1"]].head(35).to_string(index=False))


if __name__ == "__main__":
    main()
