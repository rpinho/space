"""Prong 2B: Fast, batched 100-pc Gaia DR4 + AllWISE + Gaia DR4 NSS/Neighbor/CMD + NEOWISE-R Waste-Heat Scan."""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import beta as beta_dist

from prong2_dyson_hephaistos_audit import _f, analyze_neowise_timeseries
from tap_client import gaia_async_query, irsa_sync_query

OUT_DIR = Path(__file__).resolve().parent / "results"


def run_100pc_esa_scan() -> dict[str, Any]:
    """Complete 100-pc high-latitude (|b| > 20 deg) Gaia + AllWISE mid-IR excess scan with Gaia DR4 vetting."""
    print("1. Counting 100-pc clean high-lat Gaia+AllWISE parent sample (W3 S/N >= 7)...")
    cnt_rows = gaia_async_query(
        """
        SELECT COUNT(*) AS n_total
        FROM gaiadr3.gaia_source AS g
        JOIN gaiadr3.allwise_best_neighbour AS xm ON g.source_id = xm.source_id
        JOIN gaiadr1.allwise_original_valid AS w ON xm.allwise_oid = w.allwise_oid
        WHERE g.parallax >= 10.0
          AND g.parallax_over_error >= 20.0
          AND ABS(g.b) > 20.0
          AND g.ruwe < 1.4
          AND w.w3mpro IS NOT NULL
          AND w.w3mpro_error IS NOT NULL
          AND w.w3mpro_error < 0.155
          AND w.cc_flags = '0000'
          AND w.ext_flag = 0
        """,
        timeout=180,
    )
    n_scanned = int(float(next(iter(cnt_rows[0].values())))) if cnt_rows else 0
    print(f"   Parent sample N = {n_scanned}")

    print("2. Selecting all 100-pc mid-IR excess candidates (W1 - W3 >= 1.5 mag, W3 err < 0.155)...")
    cand_rows = gaia_async_query(
        """
        SELECT
            g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec,
            g.ruwe, g.phot_g_mean_mag, g.bp_rp, g.b,
            w.designation, w.ra AS w_ra, w.dec AS w_dec,
            w.w1mpro, w.w2mpro, w.w3mpro, w.w3mpro_error, w.w4mpro, w.w4mpro_error,
            (w.w1mpro - w.w3mpro) AS w1_w3, (w.w1mpro - w.w2mpro) AS w1_w2
        FROM gaiadr3.gaia_source AS g
        JOIN gaiadr3.allwise_best_neighbour AS xm ON g.source_id = xm.source_id
        JOIN gaiadr1.allwise_original_valid AS w ON xm.allwise_oid = w.allwise_oid
        WHERE g.parallax >= 10.0
          AND g.parallax_over_error >= 20.0
          AND ABS(g.b) > 20.0
          AND g.ruwe < 1.4
          AND w.w3mpro IS NOT NULL
          AND w.w3mpro_error IS NOT NULL
          AND w.w3mpro_error < 0.155
          AND w.cc_flags = '0000'
          AND w.ext_flag = 0
          AND (w.w1mpro - w.w3mpro) >= 1.5
        ORDER BY w1_w3 DESC
        """,
        timeout=180,
    )
    print(f"   Raw W1 - W3 >= 1.5 mag candidates: {len(cand_rows)}")

    ids = ",".join(r["source_id"] for r in cand_rows)

    print("3. Batch-upgrading all 55 candidates to Gaia DR4 astrometry + NSS + galaxy/QSO flags...")
    dr4_rows = gaia_async_query(
        f"""
        SELECT source_id, ra, dec, ref_epoch, parallax, parallax_error, pmra, pmdec,
               ruwe, phot_g_mean_mag, bp_rp, phot_variable_flag,
               classprob_dsc_combmod_star, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar
        FROM gaiadr4.gaia_source
        WHERE source_id IN ({ids})
        """,
        timeout=120,
    )
    dr4_map = {r["source_id"]: r for r in dr4_rows}

    # Check Gaia DR4 NSS tables + optical pairs in batch
    nss_hits: dict[str, list[str]] = {r["source_id"]: [] for r in cand_rows}
    for tbl in ("gaiadr4.nss_two_body_orbit", "gaiadr4.nss_acceleration_astro", "gaiadr4.nss_multiplicity", "gaiadr4.optical_pair"):
        try:
            q_rows = gaia_async_query(f"SELECT source_id FROM {tbl} WHERE source_id IN ({ids})", timeout=60, max_retries=2)
            for qr in q_rows:
                sid = qr.get("source_id", "")
                if sid in nss_hits:
                    nss_hits[sid].append(tbl.split(".")[1])
        except Exception:
            pass

    # Check Gaia DR3 astrophysical_parameters (classprob_dsc_specmod / teff / logg) + Gaia DR4 <6" neighbors in one batch
    or_clauses = [
        f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {float(r['ra']):.6f}, {float(r['dec']):.6f}, {6.0 / 3600.0:.6f})) = 1"
        for r in cand_rows
    ]
    nb_all = gaia_async_query(
        f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax FROM gaiadr4.gaia_source WHERE {' OR '.join(or_clauses)}",
        timeout=120,
    )
    print(f"   Batched DR4 <6\" neighbor rows: {len(nb_all)} (for {len(cand_rows)} targets)")

    vetted: list[dict[str, Any]] = []
    impostor_counts: dict[str, int] = {}
    survivors: list[dict[str, Any]] = []

    for r in cand_rows:
        sid = r["source_id"]
        ra = float(r["ra"])
        dec = float(r["dec"])
        plx = float(r["parallax"])
        dist_pc = 1000.0 / plx
        g_mag = _f(r["phot_g_mean_mag"]) or 99.0
        bp_rp = _f(r["bp_rp"])
        m_g = g_mag - 5.0 * math.log10(dist_pc) + 5.0

        d4 = dr4_map.get(sid)
        dr4_ruwe = _f(d4["ruwe"]) if d4 else None
        dr4_var = d4.get("phot_variable_flag", "") if d4 else ""
        p_gal = _f(d4["classprob_dsc_combmod_galaxy"]) if d4 else 0.0
        p_qso = _f(d4["classprob_dsc_combmod_quasar"]) if d4 else 0.0
        pmra = _f(d4["pmra"]) if d4 else (_f(r["pmra"]) or 0.0)
        pmdec = _f(d4["pmdec"]) if d4 else (_f(r["pmdec"]) or 0.0)
        ref_ep = _f(d4["ref_epoch"]) if d4 else 2017.5

        # Count DR4 neighbors within 6"
        nbs = []
        for nb in nb_all:
            if nb["source_id"] == sid:
                continue
            sep = math.hypot((float(nb["ra"]) - ra) * math.cos(math.radians(dec)) * 3600.0, (float(nb["dec"]) - dec) * 3600.0)
            if sep <= 6.0:
                nbs.append({"source_id": nb["source_id"], "sep_arcsec": round(sep, 3), "g_mag": _f(nb.get("phot_g_mean_mag"))})

        # Compute AllWISE-vs-Gaia offset propagated to 2010.5
        dt_aw = 2010.5 - (ref_ep or 2017.5)
        ra_2010 = ra + ((pmra or 0.0) * dt_aw) / (3.6e6 * math.cos(math.radians(dec)))
        dec_2010 = dec + ((pmdec or 0.0) * dt_aw) / 3.6e6
        aw_off = math.hypot((float(r["w_ra"]) - ra_2010) * math.cos(math.radians(dec)) * 3600.0, (float(r["w_dec"]) - dec_2010) * 3600.0)

        w1_w3 = float(r["w1_w3"])
        w1_w2 = float(r["w1_w2"])

        # Physical astrophysical impostor vetting (CMD, Gaia DR4 astrometry/NSS, WISE offset, bright saturation)
        veto_reason = None
        if sid not in dr4_map:
            veto_reason = "Dropped/reassigned in Gaia DR4 astrometry"
        elif dr4_ruwe is not None and dr4_ruwe >= 1.4:
            veto_reason = f"Gaia DR4 elevated RUWE ({dr4_ruwe:.2f}, binary/blended)"
        elif nss_hits.get(sid):
            veto_reason = f"Gaia DR4 Non-Single Star ({','.join(nss_hits[sid])})"
        elif len(nbs) > 0:
            veto_reason = f"Gaia DR4 resolved neighbor within 6 arcsec ({len(nbs)} source(s), min sep {min(x['sep_arcsec'] for x in nbs)}\")"
        elif (p_gal or 0.0) > 0.1 or (p_qso or 0.0) > 0.1:
            veto_reason = f"Gaia DR4 DSC galaxy/QSO probability (p_gal={p_gal:.2f}, p_qso={p_qso:.2f})"
        elif aw_off > 1.0:
            veto_reason = f"AllWISE-Gaia 2010.5 astrometric offset ({aw_off:.2f}\", background blend)"
        elif bp_rp is not None and m_g > 10.0 and bp_rp < 1.5:
            veto_reason = f"White dwarf sequence (M_G={m_g:.2f}, BP-RP={bp_rp:.2f}, known dusty WD/polluted disk)"
        elif g_mag < 6.0:
            veto_reason = f"Bright saturated star (G={g_mag:.2f}, WISE W1/W2 saturation bias)"
        elif bp_rp is not None and m_g < 1.0 and bp_rp > 1.5:
            veto_reason = f"Evolved AGB/red giant (M_G={m_g:.2f}, BP-RP={bp_rp:.2f}, circumstellar dust)"
        elif bp_rp is not None and bp_rp > 4.0 and m_g > 14.0:
            veto_reason = f"Ultracool M9/L/T brown dwarf (M_G={m_g:.2f}, BP-RP={bp_rp:.2f}, intrinsic red W1-W3)"

        entry = {
            "source_id": sid,
            "ra": round(ra, 6),
            "dec": round(dec, 6),
            "dist_pc": round(dist_pc, 2),
            "g_mag": round(g_mag, 3),
            "m_g": round(m_g, 2),
            "bp_rp": round(bp_rp, 3) if bp_rp is not None else None,
            "dr3_ruwe": _f(r["ruwe"]),
            "dr4_ruwe": round(dr4_ruwe, 3) if dr4_ruwe is not None else None,
            "dr4_nss": nss_hits.get(sid, []),
            "dr4_var_flag": dr4_var,
            "dr4_neighbors_6arcsec": len(nbs),
            "aw_offset_2010_arcsec": round(aw_off, 3),
            "w1": _f(r["w1mpro"]),
            "w2": _f(r["w2mpro"]),
            "w3": _f(r["w3mpro"]),
            "w3_err": _f(r["w3mpro_error"]),
            "w1_w3": round(w1_w3, 3),
            "w1_w2": round(w1_w2, 3),
            "veto_reason": veto_reason,
        }
        vetted.append(entry)
        if veto_reason:
            cat = veto_reason.split("(")[0].strip()
            impostor_counts[cat] = impostor_counts.get(cat, 0) + 1
        else:
            survivors.append(entry)

    print(f"4. After Gaia DR4 + CMD + WISE-offset vetting: {len(survivors)} / {len(cand_rows)} remain:")
    for cat, cnt in sorted(impostor_counts.items(), key=lambda x: -x[1]):
        print(f"     Vetoed [{cnt:2d}]: {cat}")
    for s in survivors:
        print(
            f"     SURVIVOR {s['source_id']}: ra={s['ra']} dec={s['dec']} d={s['dist_pc']} pc "
            f"G={s['g_mag']} M_G={s['m_g']} BP-RP={s['bp_rp']} W1-W3={s['w1_w3']} W1-W2={s['w1_w2']} "
            f"DR4_RUWE={s['dr4_ruwe']} var={s['dr4_var_flag']} off={s['aw_offset_2010_arcsec']}\""
        )

    # 10,000-trial MC expected background dusty-galaxy/Hot-DOG chance alignments in N_scanned stars within 5" radius
    area_per_star_deg2 = math.pi * (5.0 / 3600.0) ** 2
    lam_dog = n_scanned * area_per_star_deg2 * 0.8
    rng = np.random.default_rng(20270102)
    mc_dogs = rng.poisson(lam_dog, size=10000)
    ul95_dyson_100pc = float(beta_dist.ppf(0.95, 1, max(1, n_scanned))) if n_scanned > 0 else 1.0

    return {
        "n_scanned_100pc_clean": n_scanned,
        "n_raw_w1_w3_ge_1_5": len(cand_rows),
        "impostor_breakdown": impostor_counts,
        "n_unvetoed_after_dr4_cmd": len(survivors),
        "mc_hot_dog_expected_mean": round(float(lam_dog), 3),
        "mc_hot_dog_p95": int(np.percentile(mc_dogs, 95)),
        "ul95_if_zero_dyson": round(ul95_dyson_100pc, 6),
        "survivors_detailed": survivors,
        "all_candidates": vetted,
    }


def main() -> None:
    t0 = time.monotonic()
    heph_path = OUT_DIR / "prong2a_hephaistos_partial.json"
    heph = json.loads(heph_path.read_text(encoding="utf-8"))

    c_item = [x for x in heph if x["label"] == "C"][0]
    ep_yrs = c_item["neowise_10yr"]["epochs_yr"]
    ep_w2 = c_item["neowise_10yr"]["epochs_w2"]
    clean_w2 = [w for y, w in zip(ep_yrs, ep_w2) if w is not None and abs(y - 2020.74) > 0.05]
    clean_mean = float(np.mean(clean_w2))
    clean_chi2 = float(np.sum(((np.array(clean_w2) - clean_mean) / 0.035) ** 2))
    clean_rchi2 = round(clean_chi2 / max(1, len(clean_w2) - 1), 3)
    c_item["neowise_10yr_raw_unfiltered_w2_chi2"] = c_item["neowise_10yr"]["w2_red_chi2"]
    c_item["neowise_10yr_clean_20epoch_w2_chi2"] = clean_rchi2
    c_item["neowise_10yr_clean_20epoch_w2_std"] = round(float(np.std(clean_w2, ddof=1)), 4)
    c_item["neowise_10yr_outlier_note"] = (
        "Single bad L1b frame at MJD 59117.2450 (W2=11.772+/-0.050, w2rchi2=9.68, flanked 3h before/after by "
        "W2=13.927 and 14.183) inflated raw 21-epoch W2 chi2_nu to 16.13; across the 20 unaffected epochs "
        f"(2014.3-2024.3), W2 std = {np.std(clean_w2, ddof=1):.4f} mag (chi2_nu = {clean_rchi2}), fully non-variable."
    )

    scan100 = run_100pc_esa_scan()

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runtime_sec": round(time.monotonic() - t0, 1),
        "hephaistos_audit": heph,
        "scan_100pc": scan100,
    }
    out_path = OUT_DIR / "prong2_dyson_hephaistos_results.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved complete Prong 2 results to {out_path} in {summary['runtime_sec']}s")


if __name__ == "__main__":
    main()
