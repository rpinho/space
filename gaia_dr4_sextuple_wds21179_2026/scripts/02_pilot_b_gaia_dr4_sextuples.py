#!/usr/bin/env python3
"""
Track B Pilot (v2): Uses cached pilot_b_nss_multi.csv (12,422 nearby Gaia DR4
nss_multiple_orbits stars), fixes DR4 column name `solution_type`, scans top 400
nearby systems + searches for 6-star (sextuple) & compact 5-star systems!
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
                raise RuntimeError(f"HTTP 400 ADQL error: {r.text[:400]}")
            print(f"  TAP retry {attempt+1}: HTTP {r.status_code}")
        except RuntimeError:
            raise
        except Exception as e:
            print(f"  TAP retry {attempt+1}: {e}")
        time.sleep(2 + 2 * attempt)
    raise RuntimeError(f"TAP failed after {retries} tries")


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    sd = math.sin((d2 - d1) / 2.0)
    sr = math.sin((r2 - r1) / 2.0)
    a = sd * sd + math.cos(d1) * math.cos(d2) * sr * sr
    return math.degrees(2.0 * math.asin(min(1.0, math.sqrt(a)))) * 3600.0


def main():
    t0 = time.time()
    df_multi = pd.read_csv(OUT_DIR / "results/pilot_b_nss_multi.csv")
    df_multi["pm_tot"] = np.hypot(df_multi["pmra"], df_multi["pmdec"])
    # Sort by parallax descending, scan top 360 (18 batches of 20)
    df_multi = df_multi.sort_values("parallax", ascending=False).reset_index(drop=True)
    scan_df = df_multi.head(360)
    print(f"Loaded {len(df_multi)} cached nss_multiple_orbits; scanning top {len(scan_df)} nearby systems...")

    comoving_groups = []
    all_comp_sids = set()
    batch_size = 20

    for i in range(0, len(scan_df), batch_size):
        batch = scan_df.iloc[i:i+batch_size]
        conds = [
            f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r.ra:.6f}, {r.dec:.6f}, 0.05))"
            for r in batch.itertuples()
        ]
        q_nbr = (
            "SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmra_error, "
            "pmdec, pmdec_error, phot_g_mean_mag, bp_rp, radial_velocity, radial_velocity_error, ruwe "
            "FROM gaiadr4.gaia_source "
            f"WHERE ({' OR '.join(conds)}) AND parallax > 1.5 AND parallax_over_error > 5"
        )
        try:
            nbrs = tap_csv(q_nbr, timeout=30)
        except Exception as e:
            print(f"  Batch {i} failed: {e}")
            continue

        for r in batch.itertuples():
            sid0 = int(r.source_id)
            pm0 = math.hypot(r.pmra, r.pmdec)
            plx0, plxe0 = float(r.parallax), float(r.parallax_error)
            comps = []
            for n in nbrs.itertuples():
                if int(n.source_id) == sid0:
                    continue
                sep = ang_sep_arcsec(r.ra, r.dec, n.ra, n.dec)
                if sep > 180.0:
                    continue
                dpm = math.hypot(n.pmra - r.pmra, n.pmdec - r.pmdec)
                plx_sig = abs(n.parallax - plx0) / math.hypot(n.parallax_error, plxe0)
                if dpm < max(2.5, 0.12 * pm0) and plx_sig < 3.5:
                    sep_au = sep * (1000.0 / plx0)
                    if sep_au <= 40000.0:
                        comps.append({
                            "source_id": int(n.source_id),
                            "ra": float(n.ra), "dec": float(n.dec),
                            "sep_arcsec": round(sep, 2),
                            "sep_au": round(sep_au, 0),
                            "dpm": round(dpm, 3),
                            "plx_sig": round(plx_sig, 2),
                            "parallax": round(float(n.parallax), 4),
                            "pmra": round(float(n.pmra), 3),
                            "pmdec": round(float(n.pmdec), 3),
                            "gmag": round(float(n.phot_g_mean_mag), 2) if pd.notna(n.phot_g_mean_mag) else None,
                            "rv": round(float(n.radial_velocity), 2) if pd.notna(n.radial_velocity) else None,
                            "ruwe": round(float(n.ruwe), 2) if pd.notna(n.ruwe) else None,
                        })
                        all_comp_sids.add(int(n.source_id))
            if comps:
                comoving_groups.append({
                    "primary_sid": sid0,
                    "ra": float(r.ra), "dec": float(r.dec),
                    "parallax": round(plx0, 4),
                    "dist_pc": round(1000.0 / plx0, 1),
                    "pmra": round(float(r.pmra), 3),
                    "pmdec": round(float(r.pmdec), 3),
                    "pm_tot": round(pm0, 2),
                    "gmag": round(float(r.phot_g_mean_mag), 2),
                    "rv": round(float(r.radial_velocity), 2) if pd.notna(r.radial_velocity) else None,
                    "n_resolved_comps": len(comps),
                    "companions": comps,
                })
        print(f"  Scanned {min(i+batch_size, len(scan_df))}/{len(scan_df)} -> {len(comoving_groups)} systems")

    # Cross-match ALL companions + primaries against nss_two_body_orbit and nss_multiple_orbits
    # Note: DR4 uses `solution_type` (and `period`, `eccentricity`, `period2`, `eccentricity2`)
    nss2_map = {}
    nssm_map = {}
    if all_comp_sids:
        id_str = ",".join(str(x) for x in sorted(all_comp_sids))
        df_n2 = tap_csv(f"SELECT source_id, solution_type, period, eccentricity FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({id_str})")
        for r in df_n2.itertuples():
            nss2_map[int(r.source_id)] = {
                "type": r.solution_type,
                "period_d": float(r.period) if pd.notna(r.period) else None,
                "ecc": float(r.eccentricity) if pd.notna(r.eccentricity) else None,
            }
        df_nm = tap_csv(f"SELECT source_id, solution_type, period, period2 FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({id_str})")
        for r in df_nm.itertuples():
            nssm_map[int(r.source_id)] = {
                "type": r.solution_type,
                "p1": float(r.period) if pd.notna(r.period) else None,
                "p2": float(r.period2) if pd.notna(r.period2) else None,
            }

    prim_sids = sorted(set(g["primary_sid"] for g in comoving_groups))
    prim_info = {}
    if prim_sids:
        id_str = ",".join(str(x) for x in prim_sids)
        df_pm = tap_csv(f"SELECT source_id, solution_type, period, period2, eccentricity, eccentricity2, significance FROM gaiadr4.nss_multiple_orbits WHERE source_id IN ({id_str})")
        for r in df_pm.itertuples():
            prim_info[int(r.source_id)] = {
                "type": r.solution_type,
                "p1": float(r.period) if pd.notna(r.period) else None,
                "p2": float(r.period2) if pd.notna(r.period2) else None,
                "e1": float(r.eccentricity) if pd.notna(r.eccentricity) else None,
                "e2": float(r.eccentricity2) if pd.notna(r.eccentricity2) else None,
                "sig": float(r.significance) if pd.notna(r.significance) else None,
            }

    # Tally star counts: each nss_multiple_orbits row has 2 nested orbits = 3 stars!
    for g in comoving_groups:
        pinfo = prim_info.get(g["primary_sid"], {})
        g["primary_nss"] = pinfo
        n_stars = 3  # primary has 2 nested orbits in nss_multiple_orbits
        for c in g["companions"]:
            csid = c["source_id"]
            if csid in nssm_map:
                c["nss"] = f"MULTI(3*, P1={nssm_map[csid]['p1']:.1f}d, P2={nssm_map[csid]['p2']:.1f}d)"
                c["n_stars"] = 3
            elif csid in nss2_map:
                p_str = f"P={nss2_map[csid]['period_d']:.1f}d" if nss2_map[csid]["period_d"] else ""
                c["nss"] = f"BIN(2*, {nss2_map[csid]['type']}, {p_str})"
                c["n_stars"] = 2
            else:
                c["nss"] = "SINGLE(1*)"
                c["n_stars"] = 1
            n_stars += c["n_stars"]
        g["total_stars"] = n_stars

    # Deduplicate mutual pairs (e.g. A->B and B->A when both are in nss_multiple_orbits)
    seen_sets = set()
    unique_groups = []
    for g in sorted(comoving_groups, key=lambda x: (x["total_stars"], -min(c["sep_au"] for c in x["companions"])), reverse=True):
        members = frozenset([g["primary_sid"]] + [c["source_id"] for c in g["companions"]])
        if members in seen_sets:
            continue
        seen_sets.add(members)
        unique_groups.append(g)

    with open(OUT_DIR / "results/pilot_b1_multi_comoving.json", "w") as f:
        json.dump(unique_groups, f, indent=2)

    print(f"\n=== B1 RESULTS: {len(unique_groups)} unique hierarchical multi-star systems ===")
    for g in unique_groups[:25]:
        pinfo = g["primary_nss"]
        pstr = f"P1={pinfo.get('p1', 0):.1f}d,P2={pinfo.get('p2', 0):.1f}d" if pinfo.get("p1") else ""
        comp_str = " + ".join(f"{c['source_id']}[{c['nss']}, {c['sep_arcsec']}\"/{c['sep_au']:.0f}AU, dpm={c['dpm']}]" for c in g["companions"])
        print(f"  {g['total_stars']}-STAR | prim={g['primary_sid']} ({pstr}) d={g['dist_pc']}pc pm={g['pm_tot']} | {comp_str}")

    print(f"\nPilot B1 finished in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
