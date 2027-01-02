"""Prong 2: Project Hephaistos (Suazo+2024) Gaia DR4 + 10-Year NEOWISE-R Re-Audit
AND Fresh 100-pc Gaia DR4 + AllWISE + NEOWISE-R Waste-Heat Scan.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.stats import chi2

from tap_client import gaia_async_query, irsa_sync_query, simbad_cone_query

OUT_DIR = Path(__file__).resolve().parent / "results"

# Exact Table 5 from Suazo et al. (2024), MNRAS / arXiv:2405.02927
HEPHAISTOS_CANDIDATES = [
    {"label": "A", "dr3_id": "3496509309189181184", "suazo_dist_pc": 142.9, "suazo_ruwe": 1.03, "suazo_t_ds": 138, "suazo_gamma": 0.08, "ren2024_radio": "VLASS/RACS/NVSS radio detection (offset ~4.9 arcsec, Hot DOG)"},
    {"label": "B", "dr3_id": "4843191593270342656", "suazo_dist_pc": 211.6, "suazo_ruwe": 1.06, "suazo_t_ds": 275, "suazo_gamma": 0.06, "ren2024_radio": "VLASS/RACS radio detection (offset ~1.5 arcsec, Hot DOG)"},
    {"label": "C", "dr3_id": "4649396037451459712", "suazo_dist_pc": 219.4, "suazo_ruwe": 1.21, "suazo_t_ds": 187, "suazo_gamma": 0.14, "ren2024_radio": "No VLASS/RACS radio detection in Ren+2024"},
    {"label": "D", "dr3_id": "2660349163149053824", "suazo_dist_pc": 211.5, "suazo_ruwe": 0.96, "suazo_t_ds": 178, "suazo_gamma": 0.16, "ren2024_radio": "No VLASS/RACS radio detection in Ren+2024"},
    {"label": "E", "dr3_id": "3190232820489766656", "suazo_dist_pc": 274.7, "suazo_ruwe": 1.05, "suazo_t_ds": 180, "suazo_gamma": 0.08, "ren2024_radio": "No VLASS/RACS radio detection in Ren+2024"},
    {"label": "F", "dr3_id": "2956570141274256512", "suazo_dist_pc": 265.0, "suazo_ruwe": 1.01, "suazo_t_ds": 137, "suazo_gamma": 0.03, "ren2024_radio": "No VLASS/RACS radio detection in Ren+2024"},
    {"label": "G", "dr3_id": "2644370304260053376", "suazo_dist_pc": 249.9, "suazo_ruwe": 1.01, "suazo_t_ds": 100, "suazo_gamma": 0.13, "ren2024_radio": "VLASS/FIRST radio detection (offset ~5.0 arcsec, Hot DOG)"},
]


def _f(val: str | None) -> float | None:
    if val is None or val == "":
        return None
    try:
        x = float(val)
        return None if math.isnan(x) else x
    except ValueError:
        return None


def audit_hephaistos_gaia_dr4() -> list[dict[str, Any]]:
    """Query Gaia DR4 astrometry, NSS tables, optical pairs, and <6 arcsec neighbors for all 7 Hephaistos stars."""
    id_list = ",".join(c["dr3_id"] for c in HEPHAISTOS_CANDIDATES)

    # 1. Query gaiadr4.gaia_source directly by indexed source_id (fast primary-key lookup),
    #    and only fall back to dr3_neighbourhood if any DR3 ID was reassigned in DR4.
    adql_direct = f"""
    SELECT source_id AS dr3_source_id, source_id AS dr4_source_id,
           ra, dec, ref_epoch, parallax, parallax_error, parallax_over_error,
           pmra, pmra_error, pmdec, pmdec_error, ruwe,
           phot_g_mean_mag, bp_rp, phot_variable_flag,
           classprob_dsc_combmod_star, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar
    FROM gaiadr4.gaia_source
    WHERE source_id IN ({id_list})
    """
    print("  Querying gaiadr4.gaia_source for 7 Hephaistos IDs...")
    map_rows = gaia_async_query(adql_direct, timeout=90)
    print(f"  Direct DR4 primary-key matches: {len(map_rows)}/7")

    best_by_dr3: dict[str, dict[str, str]] = {}
    for row in map_rows:
        best_by_dr3[row["dr3_source_id"]] = row

    missing = [c["dr3_id"] for c in HEPHAISTOS_CANDIDATES if c["dr3_id"] not in best_by_dr3]
    if missing:
        print(f"  Falling back to DR3 coordinates + DR4 cone search for {len(missing)} reassigned ID(s)...")
        m_list = ",".join(missing)
        dr3_pos = irsa_sync_query(f"SELECT source_id, ra, dec FROM gaia_dr3_source WHERE source_id IN ({m_list})", timeout=60)
        for dp in dr3_pos:
            r0, d0 = float(dp["ra"]), float(dp["dec"])
            cone_rows = gaia_async_query(
                f"""
                SELECT TOP 1 '{dp['source_id']}' AS dr3_source_id, source_id AS dr4_source_id,
                       ra, dec, ref_epoch, parallax, parallax_error, parallax_over_error,
                       pmra, pmra_error, pmdec, pmdec_error, ruwe,
                       phot_g_mean_mag, bp_rp, phot_variable_flag,
                       classprob_dsc_combmod_star, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar,
                       DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {r0:.7f}, {d0:.7f})) * 3600.0 AS sep_arcsec
                FROM gaiadr4.gaia_source
                WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r0:.7f}, {d0:.7f}, {3.0 / 3600.0:.6f})) = 1
                ORDER BY sep_arcsec ASC
                """,
                timeout=60,
            )
            if cone_rows:
                best_by_dr3[dp["source_id"]] = cone_rows[0]

    dr4_ids = [best_by_dr3[c["dr3_id"]]["dr4_source_id"] for c in HEPHAISTOS_CANDIDATES if c["dr3_id"] in best_by_dr3]
    dr4_id_list = ",".join(dr4_ids)

    # 2. Check Gaia DR4 Non-Single-Star & Galaxy/QSO/Pair tables (parallelized)
    import concurrent.futures

    nss_hits: dict[str, list[str]] = {sid: [] for sid in dr4_ids}
    nss_tables = (
        "gaiadr4.nss_two_body_orbit",
        "gaiadr4.nss_acceleration_astro",
        "gaiadr4.nss_multiplicity",
        "gaiadr4.nss_resolved_pair",
        "gaiadr4.optical_pair",
        "gaiadr4.galaxy_candidates",
        "gaiadr4.qso_candidates",
    )

    def _check_tbl(tbl: str) -> tuple[str, list[str]]:
        try:
            q_rows = gaia_async_query(f"SELECT source_id FROM {tbl} WHERE source_id IN ({dr4_id_list})", timeout=45, max_retries=2)
            return tbl.split(".")[1], [qr.get("source_id", "") for qr in q_rows]
        except Exception:
            return tbl.split(".")[1], []

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        for tname, sids in pool.map(_check_tbl, nss_tables):
            for sid in sids:
                if sid in nss_hits:
                    nss_hits[sid].append(tname)

    # 3. Single batched Gaia DR4 <6" neighbor query for ALL 7 Hephaistos candidates
    or_clauses = []
    for cand in HEPHAISTOS_CANDIDATES:
        row = best_by_dr3.get(cand["dr3_id"])
        if row:
            r0, d0 = float(row["ra"]), float(row["dec"])
            or_clauses.append(f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r0:.7f}, {d0:.7f}, {6.0 / 3600.0:.6f})) = 1")
    nb_all = gaia_async_query(
        f"SELECT source_id, ra, dec, phot_g_mean_mag, parallax, ruwe FROM gaiadr4.gaia_source WHERE {' OR '.join(or_clauses)}",
        timeout=90,
    )
    print(f"  Batched Gaia DR4 <6\" neighbor rows returned: {len(nb_all)}")

    def _audit_one_cand(cand: dict[str, Any]) -> dict[str, Any]:
        d3 = cand["dr3_id"]
        row = best_by_dr3.get(d3)
        if not row:
            return {**cand, "dr4_found": False}
        dr4_id = row["dr4_source_id"]
        ra = float(row["ra"])
        dec = float(row["dec"])
        pmra = _f(row["pmra"]) or 0.0
        pmdec = _f(row["pmdec"]) or 0.0
        ref_ep = _f(row["ref_epoch"]) or 2017.5

        neighbors = []
        for nb in nb_all:
            if nb["source_id"] == dr4_id:
                continue
            dra = (float(nb["ra"]) - ra) * math.cos(math.radians(dec)) * 3600.0
            ddec = (float(nb["dec"]) - dec) * 3600.0
            sep = math.hypot(dra, ddec)
            if sep <= 6.0:
                neighbors.append({**nb, "sep_arcsec": sep})
        neighbors.sort(key=lambda x: x["sep_arcsec"])

        aw_adql = f"""
        SELECT designation, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, w3mpro, w3sigmpro, w3snr,
               w4mpro, w4sigmpro, w4snr, cc_flags, ext_flg, var_flg
        FROM allwise_p3as_psd
        WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {5.0 / 3600.0:.6f})) = 1
        """
        try:
            aw_rows = irsa_sync_query(aw_adql, timeout=60, max_retries=3)
            aw = aw_rows[0] if aw_rows else None
        except Exception as exc:
            print(f"  [WARN] AllWISE timeout for {cand['label']}: {exc}")
            aw = None

        neo_adql = f"""
        SELECT mjd, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, qi_fact, saa_sep, moon_masked
        FROM neowiser_p1bs_psd
        WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra:.7f}, {dec:.7f}, {4.0 / 3600.0:.6f})) = 1
          AND qual_frame > 0
          AND qi_fact > 0
          AND saa_sep > 5
        """
        try:
            neo_rows = irsa_sync_query(neo_adql, timeout=90, max_retries=3)
        except Exception as exc:
            print(f"  [WARN] NEOWISE-R timeout for {cand['label']}: {exc}")
            neo_rows = []
        neo_stats = analyze_neowise_timeseries(neo_rows, ra, dec, pmra, pmdec, ref_ep)
        sim = simbad_cone_query(ra, dec, radius_arcsec=6.0, timeout=20)

        aw_offset_2010 = None
        if aw:
            dt_aw = 2010.5 - ref_ep
            ra_2010 = ra + (pmra * dt_aw) / (3.6e6 * math.cos(math.radians(dec)))
            dec_2010 = dec + (pmdec * dt_aw) / 3.6e6
            dra_arcsec = (float(aw["ra"]) - ra_2010) * math.cos(math.radians(dec)) * 3600.0
            ddec_arcsec = (float(aw["dec"]) - dec_2010) * 3600.0
            aw_offset_2010 = round(math.hypot(dra_arcsec, ddec_arcsec), 3)

        res = {
            **cand,
            "dr4_found": True,
            "dr4_id": dr4_id,
            "dr4_ref_epoch": ref_ep,
            "ra": ra,
            "dec": dec,
            "dr4_parallax": _f(row["parallax"]),
            "dr4_parallax_err": _f(row["parallax_error"]),
            "dr4_dist_pc": round(1000.0 / float(row["parallax"]), 2) if _f(row["parallax"]) else None,
            "dr4_pmra": round(pmra, 3),
            "dr4_pmdec": round(pmdec, 3),
            "dr4_pm_total": round(math.hypot(pmra, pmdec), 3),
            "dr4_ruwe": _f(row["ruwe"]),
            "dr4_g_mag": _f(row["phot_g_mean_mag"]),
            "dr4_bp_rp": _f(row["bp_rp"]),
            "dr4_var_flag": row.get("phot_variable_flag", ""),
            "dr4_p_star": _f(row["classprob_dsc_combmod_star"]),
            "dr4_p_gal": _f(row["classprob_dsc_combmod_galaxy"]),
            "dr4_p_qso": _f(row["classprob_dsc_combmod_quasar"]),
            "dr4_nss_tables": nss_hits.get(dr4_id, []),
            "dr4_neighbors_within_6arcsec": len(neighbors),
            "dr4_neighbors": [
                {
                    "source_id": nb["source_id"],
                    "sep_arcsec": round(float(nb["sep_arcsec"]), 3),
                    "g_mag": _f(nb.get("phot_g_mean_mag")),
                    "parallax": _f(nb.get("parallax")),
                }
                for nb in neighbors[:5]
            ],
            "allwise": {
                "designation": aw["designation"],
                "w1": _f(aw["w1mpro"]),
                "w2": _f(aw["w2mpro"]),
                "w3": _f(aw["w3mpro"]),
                "w3snr": _f(aw["w3snr"]),
                "w4": _f(aw["w4mpro"]),
                "w4snr": _f(aw["w4snr"]),
                "cc_flags": aw["cc_flags"],
                "ext_flg": aw["ext_flg"],
                "offset_vs_dr4_2010_arcsec": aw_offset_2010,
            }
            if aw
            else None,
            "neowise_10yr": neo_stats,
            "simbad_top": sim[0] if sim else None,
        }
        print(
            f"  Hephaistos {cand['label']}: DR4 RUWE={row['ruwe']} (DR3 {cand['suazo_ruwe']}), "
            f"NSS={nss_hits.get(dr4_id, [])}, <6\" nb={len(neighbors)}, "
            f"NEOWISE n={neo_stats['n_exposures']}, W1 chi2_nu={neo_stats['w1_red_chi2']}, "
            f"W2 chi2_nu={neo_stats['w2_red_chi2']}, PM_ratio={neo_stats['pm_comoving_ratio']}"
        )
        return res

    # Polite concurrency=2 for IRSA NEOWISE-R to avoid rate throttling
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(_audit_one_cand, HEPHAISTOS_CANDIDATES))
    return results


def analyze_neowise_timeseries(
    rows: list[dict[str, str]],
    ra_gaia: float,
    dec_gaia: float,
    pmra_gaia: float,
    pmdec_gaia: float,
    ref_epoch: float,
) -> dict[str, Any]:
    """Analyze 10-year NEOWISE-R W1/W2 stability and astrometric proper-motion co-moving consistency."""
    if not rows:
        return {
            "n_exposures": 0,
            "n_epochs": 0,
            "w1_red_chi2": None,
            "w2_red_chi2": None,
            "w1_slope_mag_yr": None,
            "w2_slope_mag_yr": None,
            "pm_comoving_ratio": None,
        }

    mjds, ras, decs, w1s, w1es, w2s, w2es = [], [], [], [], [], [], []
    for r in rows:
        m = _f(r.get("mjd"))
        ra = _f(r.get("ra"))
        dec = _f(r.get("dec"))
        w1 = _f(r.get("w1mpro"))
        w1e = _f(r.get("w1sigmpro"))
        w2 = _f(r.get("w2mpro"))
        w2e = _f(r.get("w2sigmpro"))
        if m is None or ra is None or dec is None or w1 is None or w1e is None or w1e <= 0:
            continue
        mjds.append(m)
        ras.append(ra)
        decs.append(dec)
        w1s.append(w1)
        w1es.append(w1e)
        w2s.append(w2 if (w2 is not None and w2e is not None and w2e > 0) else np.nan)
        w2es.append(w2e if (w2 is not None and w2e is not None and w2e > 0) else np.nan)

    if len(mjds) < 10:
        return {
            "n_exposures": len(mjds),
            "n_epochs": 0,
            "w1_red_chi2": None,
            "w2_red_chi2": None,
            "w1_slope_mag_yr": None,
            "w2_slope_mag_yr": None,
            "pm_comoving_ratio": None,
        }

    mjds_a = np.array(mjds)
    yrs = 2000.0 + (mjds_a - 51544.5) / 365.25
    ras_a = np.array(ras)
    decs_a = np.array(decs)
    w1_a, w1e_a = np.array(w1s), np.array(w1es)
    w2_a, w2e_a = np.array(w2s), np.array(w2es)

    # Bin into 100-day NEOWISE-R visits (semi-annual sky passes)
    order = np.argsort(mjds_a)
    ep_yr, ep_w1, ep_w1e, ep_w2, ep_w2e, ep_dra, ep_ddec = [], [], [], [], [], [], []
    cos_d = math.cos(math.radians(dec_gaia))
    cluster = [order[0]]
    clusters = []
    for idx in order[1:]:
        if mjds_a[idx] - mjds_a[cluster[-1]] > 60.0:
            clusters.append(cluster)
            cluster = [idx]
        else:
            cluster.append(idx)
    clusters.append(cluster)

    for cl in clusters:
        if len(cl) < 3:
            continue
        c_idx = np.array(cl)
        ep_yr.append(float(np.median(yrs[c_idx])))
        # Inverse-variance weighted mean for W1
        wt1 = 1.0 / (w1e_a[c_idx] ** 2)
        m1 = float(np.sum(wt1 * w1_a[c_idx]) / np.sum(wt1))
        e1 = float(math.sqrt(1.0 / np.sum(wt1) + 0.015**2))  # include 0.015 mag NEOWISE systematic floor
        ep_w1.append(m1)
        ep_w1e.append(e1)

        valid2 = np.isfinite(w2_a[c_idx]) & np.isfinite(w2e_a[c_idx]) & (w2e_a[c_idx] > 0)
        if np.sum(valid2) >= 3:
            wt2 = 1.0 / (w2e_a[c_idx][valid2] ** 2)
            m2 = float(np.sum(wt2 * w2_a[c_idx][valid2]) / np.sum(wt2))
            e2 = float(math.sqrt(1.0 / np.sum(wt2) + 0.02**2))
            ep_w2.append(m2)
            ep_w2e.append(e2)
        else:
            ep_w2.append(np.nan)
            ep_w2e.append(np.nan)

        ep_dra.append(float(np.median((ras_a[c_idx] - ra_gaia) * cos_d * 3.6e6)))  # mas
        ep_ddec.append(float(np.median((decs_a[c_idx] - dec_gaia) * 3.6e6)))  # mas

    ep_yr_a = np.array(ep_yr)
    ep_w1_a, ep_w1e_a = np.array(ep_w1), np.array(ep_w1e)
    ep_w2_a, ep_w2e_a = np.array(ep_w2), np.array(ep_w2e)

    def _var_metrics(y: np.ndarray, ye: np.ndarray, t: np.ndarray) -> tuple[float | None, float | None, float | None]:
        mask = np.isfinite(y) & np.isfinite(ye) & (ye > 0)
        if np.sum(mask) < 4:
            return None, None, None
        ym, yem, tm = y[mask], ye[mask], t[mask]
        w = 1.0 / (yem**2)
        mean = float(np.sum(w * ym) / np.sum(w))
        chi2_val = float(np.sum(((ym - mean) / yem) ** 2))
        dof = int(len(ym) - 1)
        red_chi2 = chi2_val / dof
        pval = float(chi2.sf(chi2_val, dof))
        slope = float(np.polyfit(tm - np.mean(tm), ym, 1)[0])
        return round(red_chi2, 3), round(pval, 5), round(slope, 5)

    w1_rchi2, w1_p, w1_slope = _var_metrics(ep_w1_a, ep_w1e_a, ep_yr_a)
    w2_rchi2, w2_p, w2_slope = _var_metrics(ep_w2_a, ep_w2e_a, ep_yr_a)

    # NEOWISE-R astrometric proper motion fit vs Gaia DR4 proper motion
    pmra_neo = float(np.polyfit(ep_yr_a - ref_epoch, np.array(ep_dra), 1)[0]) if len(ep_yr_a) >= 4 else None
    pmdec_neo = float(np.polyfit(ep_yr_a - ref_epoch, np.array(ep_ddec), 1)[0]) if len(ep_yr_a) >= 4 else None
    pm_gaia_tot = math.hypot(pmra_gaia, pmdec_gaia)
    pm_ratio = None
    if pmra_neo is not None and pmdec_neo is not None and pm_gaia_tot > 10.0:
        # Projection of NEOWISE PM along Gaia PM unit vector (1.0 = fully co-moving, 0.0 = stationary background!)
        proj = (pmra_neo * pmra_gaia + pmdec_neo * pmdec_gaia) / (pm_gaia_tot**2)
        pm_ratio = round(proj, 3)

    return {
        "n_exposures": len(mjds),
        "n_epochs": len(ep_yr),
        "baseline_yr": round(float(np.max(yrs) - np.min(yrs)), 2),
        "w1_median": round(float(np.nanmedian(ep_w1_a)), 3),
        "w2_median": round(float(np.nanmedian(ep_w2_a)), 3) if np.any(np.isfinite(ep_w2_a)) else None,
        "w1_red_chi2": w1_rchi2,
        "w1_const_pval": w1_p,
        "w1_slope_mag_yr": w1_slope,
        "w2_red_chi2": w2_rchi2,
        "w2_const_pval": w2_p,
        "w2_slope_mag_yr": w2_slope,
        "pmra_neowise_mas_yr": round(pmra_neo, 2) if pmra_neo is not None else None,
        "pmdec_neowise_mas_yr": round(pmdec_neo, 2) if pmdec_neo is not None else None,
        "pm_comoving_ratio": pm_ratio,
        "epochs_yr": [round(x, 2) for x in ep_yr],
        "epochs_w1": [round(x, 3) for x in ep_w1],
        "epochs_w2": [round(x, 3) if np.isfinite(x) else None for x in ep_w2],
    }


def scan_100pc_waste_heat() -> dict[str, Any]:
    """Fresh 100-pc high-latitude Gaia DR3/DR4 + AllWISE mid-IR excess scan with impostor vetting."""
    # Use IRSA's pre-joined gaia_dr3_allwise_best_neighbour + allwise_p3as_psd + gaia_dr3_source for fast 100-pc scan,
    # then upgrade EVERY surviving candidate to Gaia DR4 + 10-yr NEOWISE-R + Simbad!
    print("\nRunning fresh 100-pc high-latitude (|b|>20 deg) mid-IR excess scan...")
    adql_count = """
    SELECT COUNT(*) AS n_total
    FROM gaia_dr3_source AS g
    JOIN gaia_dr3_allwise_best_neighbour AS xm ON g.source_id = xm.source_id
    JOIN allwise_p3as_psd AS w ON xm.original_ext_source_id = w.designation
    WHERE g.parallax >= 10.0
      AND g.parallax_over_error >= 20.0
      AND ABS(g.b) > 20.0
      AND g.ruwe < 1.4
      AND w.w3snr >= 7.0
      AND w.cc_flags = '0000'
      AND w.ext_flg = 0
    """
    cnt_rows = irsa_sync_query(adql_count, timeout=120)
    n_scanned = int(float(next(iter(cnt_rows[0].values())))) if cnt_rows else 0
    print(f"  100-pc clean high-lat Gaia+AllWISE parent sample: N = {n_scanned}")

    # Select strong mid-IR excess candidates: W1 - W3 > 1.5 mag (far redder than any bare photosphere, which has W1-W3 < 0.5)
    adql_cands = """
    SELECT TOP 100
        g.source_id, g.ra, g.dec, g.parallax, g.parallax_error, g.pmra, g.pmdec,
        g.ruwe, g.phot_g_mean_mag, g.bp_rp, g.b,
        w.designation, w.ra AS w_ra, w.dec AS w_dec,
        w.w1mpro, w.w2mpro, w.w3mpro, w.w3snr, w.w4mpro, w.w4snr,
        (w.w1mpro - w.w3mpro) AS w1_w3, (w.w1mpro - w.w2mpro) AS w1_w2
    FROM gaia_dr3_source AS g
    JOIN gaia_dr3_allwise_best_neighbour AS xm ON g.source_id = xm.source_id
    JOIN allwise_p3as_psd AS w ON xm.original_ext_source_id = w.designation
    WHERE g.parallax >= 10.0
      AND g.parallax_over_error >= 20.0
      AND ABS(g.b) > 20.0
      AND g.ruwe < 1.4
      AND w.w3snr >= 7.0
      AND w.cc_flags = '0000'
      AND w.ext_flg = 0
      AND (w.w1mpro - w.w3mpro) >= 1.5
    ORDER BY (w.w1mpro - w.w3mpro) DESC
    """
    cand_rows = irsa_sync_query(adql_cands, timeout=120)
    print(f"  Raw W1 - W3 >= 1.5 mag excess candidates within 100 pc: {len(cand_rows)}")

    # Vet every candidate with Simbad + Gaia DR4 RUWE/neighbors
    vetted: list[dict[str, Any]] = []
    impostor_counts: dict[str, int] = {}
    survivors: list[dict[str, Any]] = []

    for r in cand_rows:
        ra = float(r["ra"])
        dec = float(r["dec"])
        sim = simbad_cone_query(ra, dec, radius_arcsec=8.0)
        otype = sim[0].get("otype", "") if sim else "UNKNOWN"
        main_id = sim[0].get("main_id", "") if sim else ""

        # Classify known astrophysical impostors
        veto_reason = None
        if otype in ("Y*O", "TT*", "Or*", "pr*", "Y*?", "Ae*", "Be*", "HB*", "Em*"):
            veto_reason = f"Young stellar object / protoplanetary disk ({otype})"
        elif otype in ("WD*", "WD?", "LM*", "BD*", "BD?", "CV*", "No*"):
            veto_reason = f"White dwarf / brown dwarf / compact binary ({otype})"
        elif otype in ("Mi*", "LP*", "AB*", "C*", "S*", "OH*", "RG*", "AG?", "pA*"):
            veto_reason = f"Evolved / AGB / Mira dusty star ({otype})"
        elif otype in ("G", "GiG", "QSO", "AGN", "Sy1", "Sy2", "SyG", "LIN", "BiC"):
            veto_reason = f"Background galaxy / AGN ({otype})"
        elif otype in ("**", "SB*", "EB*", "RS*", "BY*"):
            veto_reason = f"Known binary / active variable ({otype})"
        elif "V*" in otype or "IR" in otype or "PM*" in otype:
            veto_reason = None  # needs Gaia DR4 + NEOWISE-R check!

        entry = {
            "dr3_id": r["source_id"],
            "ra": ra,
            "dec": dec,
            "dist_pc": round(1000.0 / float(r["parallax"]), 2),
            "g_mag": _f(r["phot_g_mean_mag"]),
            "bp_rp": _f(r["bp_rp"]),
            "w1": _f(r["w1mpro"]),
            "w2": _f(r["w2mpro"]),
            "w3": _f(r["w3mpro"]),
            "w3snr": _f(r["w3snr"]),
            "w1_w3": round(float(r["w1_w3"]), 3),
            "w1_w2": round(float(r["w1_w2"]), 3),
            "simbad_id": main_id,
            "simbad_otype": otype,
            "veto_reason": veto_reason,
        }
        vetted.append(entry)
        if veto_reason:
            cat = veto_reason.split("(")[0].strip()
            impostor_counts[cat] = impostor_counts.get(cat, 0) + 1
        else:
            survivors.append(entry)

    # Upgrade any unvetoed survivors to Gaia DR4 + NEOWISE-R
    print(f"  Unvetoed after Simbad: {len(survivors)}. Auditing with Gaia DR4 + 10-yr NEOWISE-R...")
    if survivors:
        s_ids = ",".join(s["dr3_id"] for s in survivors)
        dr4_rows = gaia_async_query(
            f"""
            SELECT source_id AS dr3_source_id, source_id AS dr4_source_id, ruwe, pmra, pmdec, ref_epoch,
                   phot_variable_flag, classprob_dsc_combmod_galaxy, classprob_dsc_combmod_quasar
            FROM gaiadr4.gaia_source
            WHERE source_id IN ({s_ids})
            """,
            timeout=90,
        )
        dr4_map = {}
        for row in dr4_rows:
            if row["dr3_source_id"] not in dr4_map:
                dr4_map[row["dr3_source_id"]] = row

        for s in survivors:
            d4 = dr4_map.get(s["dr3_id"])
            if d4:
                s["dr4_id"] = d4["dr4_source_id"]
                s["dr4_ruwe"] = _f(d4["ruwe"])
                s["dr4_var_flag"] = d4.get("phot_variable_flag", "")
                pmra = _f(d4["pmra"]) or 0.0
                pmdec = _f(d4["pmdec"]) or 0.0
                ref_ep = _f(d4["ref_epoch"]) or 2017.5
                # Check DR4 <6" neighbors
                nbs = gaia_async_query(
                    f"""
                    SELECT source_id, phot_g_mean_mag,
                           DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {s['ra']:.7f}, {s['dec']:.7f})) * 3600.0 AS sep_arcsec
                    FROM gaiadr4.gaia_source
                    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {s['ra']:.7f}, {s['dec']:.7f}, {6.0 / 3600.0:.6f})) = 1
                      AND source_id != {d4['dr4_source_id']}
                    """,
                    timeout=90,
                )
                s["dr4_neighbors_6arcsec"] = len(nbs)
                # NEOWISE-R check
                neo = irsa_sync_query(
                    f"""
                    SELECT mjd, ra, dec, w1mpro, w1sigmpro, w2mpro, w2sigmpro, qual_frame, qi_fact, saa_sep, moon_masked
                    FROM neowiser_p1bs_psd
                    WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {s['ra']:.7f}, {s['dec']:.7f}, {4.0 / 3600.0:.6f})) = 1
                      AND qual_frame > 0 AND qi_fact > 0 AND saa_sep > 5
                    """,
                    timeout=90,
                )
                s["neowise_10yr"] = analyze_neowise_timeseries(neo, s["ra"], s["dec"], pmra, pmdec, ref_ep)

    # 10,000-trial MC expected Hot-DOG chance alignments in N_scanned stars within 5" radius
    # Ren et al. (2024) / Eisenhardt et al. (2012) sky density of W3-bright Hot DOGs/dusty galaxies ~ 1-5 deg^-2;
    # conservative dusty IR galaxy density at W3 < 12 mag is ~ 0.8 deg^-2
    area_per_star_deg2 = math.pi * (5.0 / 3600.0) ** 2
    lam_dog = n_scanned * area_per_star_deg2 * 0.8
    rng = np.random.default_rng(20270102)
    mc_dogs = rng.poisson(lam_dog, size=10000)

    return {
        "n_scanned_100pc_clean": n_scanned,
        "n_raw_w1_w3_ge_1_5": len(cand_rows),
        "impostor_breakdown": impostor_counts,
        "n_unvetoed_after_simbad": len(survivors),
        "mc_hot_dog_expected_mean": round(float(lam_dog), 3),
        "mc_hot_dog_p95": int(np.percentile(mc_dogs, 95)),
        "survivors_detailed": survivors,
        "all_candidates_top30": vetted[:30],
    }


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()
    print("=== Prong 2A: Project Hephaistos (Suazo+2024) Gaia DR4 + 10-Year NEOWISE-R Audit ===")
    heph = audit_hephaistos_gaia_dr4()
    (OUT_DIR / "prong2a_hephaistos_partial.json").write_text(json.dumps(heph, indent=2), encoding="utf-8")

    print("\n=== Prong 2B: Fresh 100-pc Gaia DR4 + AllWISE + NEOWISE-R Waste-Heat Scan ===")
    scan100 = scan_100pc_waste_heat()

    summary = {
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "runtime_sec": round(time.monotonic() - t0, 1),
        "hephaistos_audit": heph,
        "scan_100pc": scan100,
    }
    out_path = OUT_DIR / "prong2_dyson_hephaistos_results.json"
    out_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nSaved Prong 2 results to {out_path} in {summary['runtime_sec']}s")


if __name__ == "__main__":
    main()
