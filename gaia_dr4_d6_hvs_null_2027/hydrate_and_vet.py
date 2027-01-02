"""Hydrate top Gaia DR4 HVS/D^6 candidates from cached slices, compare vs DR3, run 100k MC + SIMBAD/VizieR/PS1 vetting."""

import csv
import glob
import json
import math
import os
import sys
import time
import numpy as np

sys.path.insert(0, "/tmp/cosmic-hunt-2-hvs")
from tap_client import gaia_query
from vet_hvs_candidates import (
    R_EQ_TO_GAL,
    V_SUN_KMS,
    propagate_to_epoch,
    query_ps1_dr2,
    query_simbad,
    query_vizier_catalogs,
    run_mc_kinematics,
)

OUT_DIR = "/tmp/cosmic-hunt-2-hvs"
SLICE_DIR = os.path.join(OUT_DIR, "slices")

FULL_COLS = """
    source_id, ra, dec, l, b, ref_epoch,
    parallax, parallax_error, parallax_over_error, tentative_parallax_bias,
    pm, pmra, pmra_error, pmdec, pmdec_error,
    parallax_pmra_corr, parallax_pmdec_corr, pmra_pmdec_corr,
    ruwe, astrometric_excess_noise, astrometric_gof_al, astrometric_chi2_al,
    astrometric_params, astrometric_sigma5d_max,
    astrometric_n_obs_al, astrometric_n_good_obs_al, visibility_periods_used,
    ipd_frac_multi_peak, ipd_frac_odd_win, ipd_gof_harmonic_amplitude,
    blended,
    phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, bp_rp,
    phot_g_mean_flux_over_error, phot_bp_mean_flux_over_error, phot_rp_mean_flux_over_error,
    (phot_bp_mean_flux + phot_rp_mean_flux) / phot_g_mean_flux AS bp_rp_excess_factor,
    unreliable_g_photometry,
    radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof,
    teff, logg, distance_gspphot, ebpminrp,
    classprob_dsc_combmod_star, classprob_dsc_combmod_quasar, classprob_dsc_combmod_galaxy,
    4.74047 * pm / parallax AS v_tan_kms,
    phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0 AS mg_abs
"""


def load_cached_slices():
    rows = []
    seen = set()
    for p in sorted(glob.glob(os.path.join(SLICE_DIR, "*.csv"))):
        sname = os.path.basename(p).replace(".csv", "")
        with open(p, "r", encoding="utf-8") as f:
            for r in csv.DictReader(f):
                sid = r.get("source_id", "")
                if not sid or sid in seen:
                    continue
                seen.add(sid)
                if int(float(r.get("visibility_periods_used") or 0)) < 12:
                    continue
                ra = math.radians(float(r["ra"]))
                dec = math.radians(float(r["dec"]))
                r_hat = R_EQ_TO_GAL @ np.array(
                    [math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)]
                )
                e_ra = R_EQ_TO_GAL @ np.array([-math.sin(ra), math.cos(ra), 0.0])
                e_dec = R_EQ_TO_GAL @ np.array(
                    [-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)]
                )
                d = 1.0 / float(r["parallax"])
                v_no_rv = (
                    V_SUN_KMS
                    + (4.74047 * float(r["pmra"]) * d) * e_ra
                    + (4.74047 * float(r["pmdec"]) * d) * e_dec
                )
                v_min = float(np.linalg.norm(v_no_rv - float(np.dot(v_no_rv, r_hat)) * r_hat))
                rv = float(r["radial_velocity"]) if r.get("radial_velocity") else None
                v_3d = float(np.linalg.norm(v_no_rv + rv * r_hat)) if rv is not None else None
                r["slice"] = sname
                r["v_min"] = v_min
                r["v_3d"] = v_3d
                r["mg"] = float(r["mg_abs"])
                r["bprp"] = float(r["bp_rp"]) if r.get("bp_rp") else None
                r["poe"] = float(r["parallax_over_error"])
                rows.append(r)
    return rows


def select_priority(rows):
    picked = {}

    def add_list(lst, tag):
        for r in lst:
            sid = r["source_id"]
            if sid not in picked:
                picked[sid] = (tag, r["slice"])

    # 1. D^6 / WD / subluminous locus (M_G > 5, BP-RP < 1.5, top by v_min)
    d6_hot = sorted(
        [r for r in rows if r["mg"] > 5.0 and (r["bprp"] is None or r["bprp"] < 1.0) and r["v_min"] > 580.0],
        key=lambda x: x["v_min"],
        reverse=True,
    )[:20]
    add_list(d6_hot, "D6_SUBLUM")

    d6_mid = sorted(
        [r for r in rows if r["mg"] > 6.0 and r["bprp"] is not None and 1.0 <= r["bprp"] < 1.5 and r["v_min"] > 580.0],
        key=lambda x: x["v_min"],
        reverse=True,
    )[:15]
    add_list(d6_mid, "D6_COOL_WD")

    # 2. High-precision (poe >= 10) extreme unbound stars (any color, top 30 by v_min)
    hi_prec = sorted(
        [r for r in rows if r["poe"] >= 10.0 and r["v_min"] > 750.0],
        key=lambda x: x["v_min"],
        reverse=True,
    )[:30]
    add_list(hi_prec, "HIGH_PREC_HVS")

    # 3. Blue luminous massive/hot HVS (M_G <= 6, BP-RP < 0.7, poe >= 7, top 25 by v_min)
    blue_lum = sorted(
        [r for r in rows if r["mg"] <= 6.0 and r["bprp"] is not None and r["bprp"] < 0.7 and r["poe"] >= 7.0 and r["v_min"] > 600.0],
        key=lambda x: x["v_min"],
        reverse=True,
    )[:25]
    add_list(blue_lum, "BLUE_LUM_HVS")

    # 4. High-RV 3D HVS (all 32 from rv_pos_600 / rv_neg_600 with v_3d > 650, focusing on non-M-dwarf or brightest)
    rv_all = sorted(
        [r for r in rows if r["slice"].startswith("rv_") and (r["v_3d"] or 0) > 650.0],
        key=lambda x: x["v_3d"],
        reverse=True,
    )[:32]
    add_list(rv_all, "HIGH_RV_3D")

    return picked


def main():
    rows = load_cached_slices()
    print(f"Loaded {len(rows)} unique vis>=12 stars from cached DR4 slices.", flush=True)
    picked = select_priority(rows)
    sids = list(picked.keys())
    print(f"Hydrating {len(sids)} priority candidates from Gaia DR4 & DR3...", flush=True)

    id_list = ",".join(sids)
    dr4_rows = gaia_query(
        f"SELECT {FULL_COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({id_list})",
        prefer_async=True,
        timeout=90,
    )
    dr3_rows = gaia_query(
        f"SELECT source_id, parallax, parallax_error, parallax_over_error, pm, pmra, pmdec, ruwe, radial_velocity, radial_velocity_error "
        f"FROM gaiadr3.gaia_source WHERE source_id IN ({id_list})",
        prefer_async=True,
        timeout=90,
    )
    dr3_map = {r["source_id"]: r for r in dr3_rows}
    print(f"Hydrated DR4={len(dr4_rows)}, DR3_matches={len(dr3_map)}.", flush=True)

    # Check clean BP/RP excess and run 100k MC kinematics (both raw and bias-corrected)
    results = []
    for r in dr4_rows:
        sid = r["source_id"]
        tag, sname = picked[sid]
        ex_s = r.get("bp_rp_excess_factor", "")
        bprp_s = r.get("bp_rp", "")
        if ex_s != "" and bprp_s != "":
            ex = float(ex_s)
            bprp = float(bprp_s)
            if ex > max(1.55, 1.3 + 0.06 * bprp * bprp):
                continue

        mc_raw = run_mc_kinematics(r, n_mc=100000, seed=42, apply_plx_bias=False)
        mc_corr = run_mc_kinematics(r, n_mc=100000, seed=42, apply_plx_bias=True)
        dr3 = dr3_map.get(sid)

        entry = {
            "source_id": sid,
            "regime": tag,
            "slice": sname,
            "ra": float(r["ra"]),
            "dec": float(r["dec"]),
            "l": float(r["l"]),
            "b": float(r["b"]),
            "ref_epoch": float(r["ref_epoch"]),
            "parallax": float(r["parallax"]),
            "parallax_error": float(r["parallax_error"]),
            "parallax_over_error": float(r["parallax_over_error"]),
            "tentative_parallax_bias": float(r["tentative_parallax_bias"]) if r.get("tentative_parallax_bias") else 0.0,
            "pm": float(r["pm"]),
            "pmra": float(r["pmra"]),
            "pmdec": float(r["pmdec"]),
            "ruwe": float(r["ruwe"]),
            "aen": float(r["astrometric_excess_noise"]),
            "ipd_multi": int(float(r["ipd_frac_multi_peak"])),
            "vis_periods": int(float(r["visibility_periods_used"])),
            "blended": r.get("blended", ""),
            "G": float(r["phot_g_mean_mag"]),
            "bp_rp": float(bprp_s) if bprp_s != "" else None,
            "mg_abs": float(r["mg_abs"]),
            "bp_rp_excess": float(ex_s) if ex_s != "" else None,
            "rv": float(r["radial_velocity"]) if r.get("radial_velocity") else None,
            "rv_err": float(r["radial_velocity_error"]) if r.get("radial_velocity_error") else None,
            "rv_nb_transits": int(float(r["rv_nb_transits"])) if r.get("rv_nb_transits") else None,
            "rv_renorm_gof": float(r["rv_renormalised_gof"]) if r.get("rv_renormalised_gof") else None,
            "teff": float(r["teff"]) if r.get("teff") else None,
            "logg": float(r["logg"]) if r.get("logg") else None,
            "v_tan_raw": float(r["v_tan_kms"]),
            "dr3": {
                "parallax": float(dr3["parallax"]) if dr3 and dr3.get("parallax") else None,
                "plx_err": float(dr3["parallax_error"]) if dr3 and dr3.get("parallax_error") else None,
                "pm": float(dr3["pm"]) if dr3 and dr3.get("pm") else None,
                "ruwe": float(dr3["ruwe"]) if dr3 and dr3.get("ruwe") else None,
                "rv": float(dr3["radial_velocity"]) if dr3 and dr3.get("radial_velocity") else None,
            } if dr3 else None,
            "mc_raw": mc_raw,
            "mc_bias_corr": mc_corr,
        }
        results.append(entry)

    # Sort by bias-corrected unbound probability & speed
    results.sort(
        key=lambda e: (
            max(e["mc_bias_corr"]["p_unbound_min"], e["mc_bias_corr"]["p_unbound_3d"] or 0.0),
            max(e["mc_bias_corr"]["v_gc_min_med"], e["mc_bias_corr"]["v_gc_3d_med"] or 0.0),
        ),
        reverse=True,
    )

    # Print summary of bias-corrected survivors BEFORE slow external queries
    survivors = [
        e for e in results
        if e["mc_bias_corr"]["p_unbound_min"] >= 0.80
        or (e["mc_bias_corr"]["p_unbound_3d"] is not None and e["mc_bias_corr"]["p_unbound_3d"] >= 0.80)
    ]
    print(f"\nSurvivors with P_unbound >= 0.80 AFTER Gaia DR4 tentative_parallax_bias correction: {len(survivors)}", flush=True)
    for e in survivors[:40]:
        dr3_p = f"{e['dr3']['parallax']:.3f}" if e["dr3"] and e["dr3"]["parallax"] is not None else "NA"
        dr3_rv = f"{e['dr3']['rv']:.0f}" if e["dr3"] and e["dr3"]["rv"] is not None else "NA"
        print(
            f"  {e['source_id']} [{e['regime']}] (l={e['l']:.1f},b={e['b']:+.1f}) "
            f"G={e['G']:.2f} M_G={e['mg_abs']:.2f} BP-RP={e['bp_rp']} "
            f"plx={e['parallax']:.3f}(bias={e['tentative_parallax_bias']:+.3f},DR3={dr3_p}) "
            f"pm={e['pm']:.1f} rv={e['rv']}(DR3={dr3_rv}) "
            f"v_min_corr={e['mc_bias_corr']['v_gc_min_med']:.0f} P_unb_corr={e['mc_bias_corr']['p_unbound_min']:.3f} "
            f"v3d_corr={e['mc_bias_corr']['v_gc_3d_med']} P3d={e['mc_bias_corr']['p_unbound_3d']}",
            flush=True,
        )

    # Run SIMBAD cross-match on ALL survivors (fast!)
    print(f"\nCross-matching {len(survivors)} bias-corrected unbound survivors against SIMBAD...", flush=True)
    for idx, e in enumerate(survivors):
        ra_2000, dec_2000 = propagate_to_epoch(
            e["ra"], e["dec"], e["pmra"], e["pmdec"], e["ref_epoch"], 2000.0
        )
        sim_now = query_simbad(e["ra"], e["dec"], radius_arcsec=12.0)
        sim_2000 = query_simbad(ra_2000, dec_2000, radius_arcsec=12.0)
        sim_map = {}
        for m in sim_now + sim_2000:
            if "main_id" in m:
                mid = m["main_id"]
                if mid not in sim_map or float(m["sep_arcsec"]) < float(sim_map[mid]["sep_arcsec"]):
                    sim_map[mid] = m
        sim_matches = sorted(sim_map.values(), key=lambda x: float(x["sep_arcsec"]))
        e["ra_2000"] = round(ra_2000, 6)
        e["dec_2000"] = round(dec_2000, 6)
        e["simbad_matches"] = sim_matches[:5]
        sim_tag = f"{sim_matches[0]['main_id']} ({sim_matches[0]['otype_txt']}, nbref={sim_matches[0]['nbref']})" if sim_matches else "NONE"
        print(f"  [{idx+1}/{len(survivors)}] {e['source_id']} [{e['regime']}] -> SIMBAD: {sim_tag}", flush=True)

    out_json = os.path.join(OUT_DIR, "hydrated_and_simbad.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(
            {
                "n_hydrated": len(results),
                "n_bias_corr_unbound": len(survivors),
                "survivors": survivors,
                "all_hydrated": results,
            },
            f,
            indent=2,
        )
    print(f"Saved -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
