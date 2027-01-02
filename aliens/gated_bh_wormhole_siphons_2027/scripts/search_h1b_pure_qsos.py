#!/usr/bin/env python3
"""
Search H1b: Pure Point-Source Quasars (Host-Free Accretion Disks) + ZTF Follow-Up.

Complements H1a (239 nearby bright Seyferts/AGNs where host starlight dilutes
mid-IR variability) by screening 120 bright point-source Milliquas v8 Type 1
quasars (broad_type LIKE 'Q%', 0.15 < z < 0.60, 14.5 < r < 16.8) through
10-year IRSA NEOWISE-R and ZTF DR23/24, plus verifying the exact positive
control 1ES 1927+654 and top H1a faders (MARK 142, NPM 1G+07.0015, CGCG 408-1).
"""

from __future__ import annotations

import concurrent.futures
import json
from pathlib import Path
from typing import Any

from search_h1_gated_bh import (
    RAW_DIR,
    fetch_neowise_metrics,
    fetch_ztf_lightcurve,
    heasarc_tap_query,
    shakura_sunyaev_physics,
)


def fetch_pure_qsos(limit: int = 120) -> list[dict[str, Any]]:
    adql = (
        f"SELECT TOP {limit} name, ra, dec, broad_type, rmag, redshift, xray_name, radio_name "
        "FROM milliquas "
        "WHERE broad_type LIKE 'Q%' "
        "AND rmag > 14.5 AND rmag < 16.8 "
        "AND redshift > 0.15 AND redshift < 0.60 "
        "AND dec > -28.0 "
        "AND ABS(bii) > 20.0 "
        "ORDER BY rmag ASC"
    )
    fields, rows = heasarc_tap_query(adql, timeout=60)
    idx = {f: i for i, f in enumerate(fields)}
    out = []
    for row in rows:
        out.append(
            {
                "name": row[idx["name"]].strip(),
                "ra": float(row[idx["ra"]]),
                "dec": float(row[idx["dec"]]),
                "broad_type": row[idx["broad_type"]].strip(),
                "rmag": float(row[idx["rmag"]]),
                "redshift": float(row[idx["redshift"]]),
                "xray_name": row[idx["xray_name"]].strip(),
                "radio_name": row[idx["radio_name"]].strip(),
            }
        )
    return out


def lookup_1es1927() -> dict[str, Any]:
    adql = "SELECT TOP 3 name, ra, dec, broad_type, rmag, redshift FROM milliquas WHERE name LIKE '%1927+654%' OR (ra BETWEEN 291.80 AND 291.86 AND dec BETWEEN 65.54 AND 65.59)"
    fields, rows = heasarc_tap_query(adql, timeout=30)
    idx = {f: i for i, f in enumerate(fields)}
    if rows:
        r = rows[0]
        return {
            "name": "1ES 1927+654",
            "ra": float(r[idx["ra"]]),
            "dec": float(r[idx["dec"]]),
            "broad_type": "CTRL_CLAGN",
            "rmag": float(r[idx["rmag"]]) if r[idx["rmag"]] else 14.8,
            "redshift": float(r[idx["redshift"]]) if r[idx["redshift"]] else 0.019422,
        }
    return {
        "name": "1ES 1927+654",
        "ra": 291.831417,
        "dec": 65.565056,
        "broad_type": "CTRL_CLAGN",
        "rmag": 14.8,
        "redshift": 0.019422,
    }


def main() -> None:
    print("[H1b] Looking up exact 1ES 1927+654 coords and 120 pure Milliquas QSOs...")
    ctrl_1es = lookup_1es1927()
    print(f"[H1b] 1ES 1927+654 coords: RA={ctrl_1es['ra']:.6f}, Dec={ctrl_1es['dec']:.6f}")
    qsos = fetch_pure_qsos(limit=120)
    print(f"[H1b] Loaded {len(qsos)} pure Type 1 quasars (0.15 < z < 0.60, 14.5 < r < 16.8).")

    targets = [ctrl_1es] + qsos
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = [ex.submit(fetch_neowise_metrics, t) for t in targets]
        for idx, fut in enumerate(concurrent.futures.as_completed(futs), 1):
            results.append(fut.result())
            if idx % 25 == 0 or idx == len(targets):
                print(f"  H1b NEOWISE progress: {idx}/{len(targets)}", flush=True)

    ok_qsos = [r for r in results if r.get("status") == "ok" and r.get("broad_type") != "CTRL_CLAGN"]
    ctrl_res = [r for r in results if r.get("broad_type") == "CTRL_CLAGN"]
    print(f"[H1b] Clean >=12-epoch pure QSOs: {len(ok_qsos)}/{len(qsos)}")
    if ctrl_res:
        print("[H1b] 1ES 1927+654 NEOWISE status:", {k: ctrl_res[0].get(k) for k in ["status", "n_exp", "n_epochs", "d_w1_persist", "d_w2_persist", "d_w1_peak_drop", "d_col", "rho_w1"]})

    # Top persistent faders from H1b
    ok_qsos.sort(key=lambda x: x["d_w1_persist"], reverse=True)
    top_qso = ok_qsos[:15]

    # Also pull top 8 persistent faders from H1a (h1_neowise_summary.json) for ZTF follow-up
    h1a_raw = json.loads((RAW_DIR / "h1_neowise_summary.json").read_text())
    h1a_ok = [r for r in h1a_raw if r.get("status") == "ok" and r.get("broad_type") != "CTRL_CLAGN"]
    h1a_ok.sort(key=lambda x: x["d_w1_persist"], reverse=True)
    top_h1a = h1a_ok[:8]

    ztf_list = (ctrl_res if ctrl_res and ctrl_res[0].get("status") == "ok" else [ctrl_1es]) + top_qso + top_h1a
    print(f"[H1b] Querying IRSA ZTF optical light curves for {len(ztf_list)} top faders + 1ES 1927+654...")
    ztf_map: dict[str, dict[str, Any]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(fetch_ztf_lightcurve, t): t["name"] for t in ztf_list}
        for fut in concurrent.futures.as_completed(futs):
            res = fut.result()
            ztf_map[res["name"]] = res

    def enrich(rec: dict[str, Any]) -> dict[str, Any]:
        if rec.get("status") == "ok":
            return {**rec, "ztf": ztf_map.get(rec["name"], {}), "physics": shakura_sunyaev_physics(rec)}
        return {**rec, "ztf": ztf_map.get(rec["name"], {})}

    out = {
        "n_pure_qso_queried": len(qsos),
        "n_pure_qso_clean": len(ok_qsos),
        "n_combined_clean_survey": len(h1a_ok) + len(ok_qsos),
        "tier_counts_pure_qso": {
            "dW1_dW2_ge_050_rho_065": sum(1 for r in ok_qsos if r["d_w1_persist"] >= 0.50 and r["d_w2_persist"] >= 0.50 and r["rho_w1"] >= 0.65),
            "dW1_dW2_ge_080_rho_070": sum(1 for r in ok_qsos if r["d_w1_persist"] >= 0.80 and r["d_w2_persist"] >= 0.80 and r["rho_w1"] >= 0.70),
            "dW1_dW2_ge_100_rho_075": sum(1 for r in ok_qsos if r["d_w1_persist"] >= 1.00 and r["d_w2_persist"] >= 1.00 and r["rho_w1"] >= 0.75),
        },
        "control_1es1927": enrich(ctrl_res[0]) if ctrl_res else {},
        "top_pure_qso_faders": [enrich(r) for r in top_qso],
        "top_h1a_faders_with_ztf": [enrich(r) for r in top_h1a],
        "all_pure_qso_clean": ok_qsos,
    }
    out_path = RAW_DIR / "h1b_results.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"[H1b] Saved to {out_path}")

    print("\n--- TOP 10 PURE QSO PERSISTENT FADERS (H1b) ---")
    for c in out["top_pure_qso_faders"][:10]:
        p = c["physics"]
        z = c["ztf"]
        print(
            f"  {c['name']:24s} z={c['redshift']:.3f} r={c['rmag']:.1f} dW1={c['d_w1_persist']:+.3f} "
            f"dW2={c['d_w2_persist']:+.3f} dCol={c['d_col']:+.3f} peakDrop={c['d_w1_peak_drop']:.2f} "
            f"rho={c['rho_w1']:+.2f} ZTF_dg={z.get('d_zg_persist','NA')} ZTF_dr={z.get('d_zr_persist','NA')} "
            f"t_visc={p['t_visc_fid_yr']:.0f}yr S_visc={p['super_viscous_ratio']:.0f}x"
        )
    print("\n--- TOP 8 H1a SEYFERT/AGN FADERS WITH ZTF ---")
    for c in out["top_h1a_faders_with_ztf"]:
        p = c["physics"]
        z = c["ztf"]
        print(
            f"  {c['name']:24s} z={c['redshift']:.3f} r={c['rmag']:.1f} dW1={c['d_w1_persist']:+.3f} "
            f"dW2={c['d_w2_persist']:+.3f} dCol={c['d_col']:+.3f} peakDrop={c['d_w1_peak_drop']:.2f} "
            f"rho={c['rho_w1']:+.2f} ZTF_dg={z.get('d_zg_persist','NA')} ZTF_dr={z.get('d_zr_persist','NA')} "
            f"t_visc={p['t_visc_fid_yr']:.0f}yr S_visc={p['super_viscous_ratio']:.0f}x"
        )


if __name__ == "__main__":
    main()
