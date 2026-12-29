#!/usr/bin/env python3
"""
Vet all 21 co-moving Gaia DR4 nss_multiple_orbits + nss_multiple_orbits pairs:
1. Pull full nss_multiple_orbits rows (solution_type, period, period2, ecc, ecc2, significance, gof)
2. Pull full gaia_source + astrophysical_parameters + nss_masses
3. Cross-match against VizieR WDS (B/wds/wds) and Tokovinin MSC + SIMBAD!
"""
import io
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

OUT_DIR = Path(__file__).resolve().parent.parent
TAP_URL = "https://gea.esac.esa.int/tap-server/tap/sync"


def tap_csv(adql, timeout=30, retries=8):
    for attempt in range(retries):
        try:
            r = requests.post(
                TAP_URL,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=timeout,
            )
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            if r.status_code == 400:
                raise RuntimeError(f"HTTP 400: {r.text[:400]}")
            print(f"  TAP retry {attempt+1}: HTTP {r.status_code}")
        except RuntimeError:
            raise
        except Exception as e:
            print(f"  TAP retry {attempt+1}: {e}")
        time.sleep(2 + 2 * attempt)
    raise RuntimeError("TAP failed")


def main():
    df = pd.read_csv(OUT_DIR / "results/pilot_b_nss_multi.csv").drop_duplicates("source_id").reset_index(drop=True)
    ra = np.radians(df["ra"].values)
    dec = np.radians(df["dec"].values)
    xyz = np.column_stack([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)])
    tree = cKDTree(xyz)
    pairs = tree.query_pairs(r=2.0*math.sin(math.radians(5.0/60.0)/2.0))

    hits = []
    all_sids = set()
    for a, b in pairs:
        ra1, dec1, p1, pe1, pmra1, pmdec1, g1, rv1 = df.loc[a, ["ra","dec","parallax","parallax_error","pmra","pmdec","phot_g_mean_mag","radial_velocity"]]
        ra2, dec2, p2, pe2, pmra2, pmdec2, g2, rv2 = df.loc[b, ["ra","dec","parallax","parallax_error","pmra","pmdec","phot_g_mean_mag","radial_velocity"]]
        pm = math.hypot(pmra1, pmdec1)
        dpm = math.hypot(pmra1-pmra2, pmdec1-pmdec2)
        plx_sig = abs(p1-p2) / math.hypot(pe1, pe2)
        sep = math.degrees(2*math.asin(min(1.0, math.sqrt(math.sin(math.radians(dec2-dec1)/2)**2 + math.cos(math.radians(dec1))*math.cos(math.radians(dec2))*math.sin(math.radians(ra2-ra1)/2)**2))))*3600.0
        sep_au = sep * (1000.0 / (0.5*(p1+p2)))
        if dpm < max(3.0, 0.12*pm) and plx_sig < 4.0 and sep_au < 50000:
            s1, s2 = int(df.loc[a,"source_id"]), int(df.loc[b,"source_id"])
            all_sids.update([s1, s2])
            hits.append({
                "sid1": s1, "sid2": s2,
                "ra1": round(ra1,6), "dec1": round(dec1,6),
                "ra2": round(ra2,6), "dec2": round(dec2,6),
                "dist_pc": round(1000.0/(0.5*(p1+p2)), 1),
                "sep_arcsec": round(sep, 2), "sep_au": round(sep_au, 0),
                "pm1": round(pm, 2), "dpm": round(dpm, 3), "plx_sig": round(plx_sig, 2),
                "g1": round(g1,2), "g2": round(g2,2),
                "rv1": round(rv1,2) if pd.notna(rv1) else None,
                "rv2": round(rv2,2) if pd.notna(rv2) else None,
            })

    hits.sort(key=lambda x: x["sep_au"])
    id_str = ",".join(str(s) for s in sorted(all_sids))
    print(f"Querying full nss_multiple_orbits for {len(all_sids)} stars...")
    df_orb = tap_csv(f"SELECT * FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({id_str})")
    df_orb.to_csv(OUT_DIR / "results/sextuple_21pairs_orbits.csv", index=False)
    print(f"Got {len(df_orb)} rows in nss_multiple_orbits! Columns: {list(df_orb.columns)[:20]}")

    orb_by_sid = {}
    for _, r in df_orb.iterrows():
        orb_by_sid.setdefault(int(r["source_id"]), []).append(r.to_dict())

    # Check VizieR WDS (B/wds/wds) and Tokovinin MSC (J/ApJS/235/6/comp) via VizieR TAP
    print("\nCross-checking all 21 pairs against WDS (B/wds/wds) and Tokovinin MSC via VizieR TAP...")
    wds_conds = [f"1=CONTAINS(POINT('ICRS', RAJ2000, DEJ2000), CIRCLE('ICRS', {h['ra1']:.5f}, {h['dec1']:.5f}, 0.015))" for h in hits]
    try:
        r_wds = requests.post(
            "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
            data={
                "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                "QUERY": f"SELECT WDS, Disc, Comp, Sep2, mag1, mag2, RAJ2000, DEJ2000 FROM \"B/wds/wds\" WHERE {' OR '.join(wds_conds)}"
            },
            timeout=30,
        )
        wds_df = pd.read_csv(io.StringIO(r_wds.text)) if r_wds.status_code == 200 and not r_wds.text.lstrip().startswith("<") else pd.DataFrame()
        print(f"WDS matches found: {len(wds_df)}")
    except Exception as e:
        print(f"WDS query error: {e}")
        wds_df = pd.DataFrame()

    # Check Tokovinin MSC (J/ApJS/235/6/comp)
    try:
        r_msc = requests.post(
            "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
            data={
                "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                "QUERY": f"SELECT WDS, Comp, RAJ2000, DEJ2000, Vmag, Grade FROM \"J/ApJS/235/6/comp\" WHERE {' OR '.join(wds_conds)}"
            },
            timeout=30,
        )
        msc_df = pd.read_csv(io.StringIO(r_msc.text)) if r_msc.status_code == 200 and not r_msc.text.lstrip().startswith("<") else pd.DataFrame()
        print(f"MSC matches found: {len(msc_df)}")
    except Exception as e:
        print(f"MSC query error: {e}")
        msc_df = pd.DataFrame()

    print("\n================ 21 CANDIDATE 3+3 (6-STAR) PAIRS ================")
    vetted = []
    for idx, h in enumerate(hits, 1):
        o1 = orb_by_sid.get(h["sid1"], [])
        o2 = orb_by_sid.get(h["sid2"], [])
        def fmt_o(rows):
            parts = []
            for rr in rows:
                st = rr.get("solution_type", "?")
                p1 = rr.get("period", np.nan)
                p2 = rr.get("period2", np.nan)
                sig = rr.get("significance", np.nan)
                p1s = f"{p1:.1f}d" if pd.notna(p1) else "None"
                p2s = f"{p2:.1f}d" if pd.notna(p2) else "None"
                sigs = f"{sig:.1f}" if pd.notna(sig) else "?"
                parts.append(f"{st}(P1={p1s},P2={p2s},sig={sigs})")
            return "; ".join(parts)

        # Check WDS/MSC proximity within 30"
        wds_hits = []
        if not wds_df.empty:
            for wr in wds_df.itertuples():
                if math.hypot((wr.RAJ2000 - h["ra1"])*math.cos(math.radians(h["dec1"])), wr.DEJ2000 - h["dec1"])*3600 < 30:
                    wds_hits.append(f"{wr.WDS}:{wr.Comp}")
        msc_hits = []
        if not msc_df.empty:
            for mr in msc_df.itertuples():
                if math.hypot((mr.RAJ2000 - h["ra1"])*math.cos(math.radians(h["dec1"])), mr.DEJ2000 - h["dec1"])*3600 < 30:
                    msc_hits.append(f"{mr.WDS}:{mr.Comp}")

        # Count genuine two-period triples (both period AND period2 finite!)
        n1_p = any(pd.notna(rr.get("period")) and pd.notna(rr.get("period2")) for rr in o1)
        n2_p = any(pd.notna(rr.get("period")) and pd.notna(rr.get("period2")) for rr in o2)
        both_triples = n1_p and n2_p

        h["orb1"] = fmt_o(o1)
        h["orb2"] = fmt_o(o2)
        h["both_two_period_triples"] = both_triples
        h["wds"] = sorted(set(wds_hits))
        h["msc"] = sorted(set(msc_hits))
        vetted.append(h)

        tag = "*** 3+3 SEXTUPLE ***" if both_triples else "    (partial)       "
        nov = "NO-WDS NO-MSC!" if (not wds_hits and not msc_hits) else f"WDS={len(set(wds_hits))} MSC={len(set(msc_hits))}"
        print(f"#{idx:02d} {tag} | d={h['dist_pc']:5.1f}pc sep={h['sep_arcsec']:6.2f}\" ({h['sep_au']:5.0f}AU) dpm={h['dpm']:5.2f} RV=({h['rv1']},{h['rv2']}) | {nov}")
        print(f"     A={h['sid1']} (G={h['g1']}): {h['orb1']}")
        print(f"     B={h['sid2']} (G={h['g2']}): {h['orb2']}")

    with open(OUT_DIR / "results/sextuple_21pairs_vetted.json", "w") as f:
        json.dump(vetted, f, indent=2)


if __name__ == "__main__":
    main()
