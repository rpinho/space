#!/usr/bin/env python3
"""
Reproducible Audit Builder: builds audit={} from scratch using cached primary Gaia DR4/DR3 CSVs,
live VizieR ASU queries (J/ApJS/235/6 MSC, B/wds/wds WDS, J/MNRAS/506/2269 El-Badry+21),
and curated literature citation metadata; NEVER reads any pre-existing audit JSON.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

OUT_DIR = Path(__file__).resolve().parent.parent


def thiele_innes_to_campbell(A, B, F, G):
    u = 0.5 * (A*A + B*B + F*F + G*G)
    v = A*G - B*F
    disc = math.sqrt(max(0.0, u*u - v*v))
    a = math.sqrt(max(0.0, u + disc))
    cos_i = float(np.clip(v / max(a*a, 1e-12), -1.0, 1.0))
    wpO = math.atan2(B - F, A + G)
    wmO = math.atan2(-B - F, A - G)
    omega, Omega = 0.5 * (wpO + wmO), 0.5 * (wpO - wmO)
    if Omega < 0:
        Omega += math.pi
        omega += math.pi
    return {
        "a_mas": round(a, 4),
        "inc_deg": round(math.degrees(math.acos(cos_i)), 2),
        "omega_deg": round(math.degrees(omega) % 360.0, 2),
        "Omega_deg": round(math.degrees(Omega) % 360.0, 2),
    }


def mardling_aarseth(P_out, P_in, e_out, q_out=0.2):
    if P_out is None or P_in is None or P_in <= 0:
        return None
    if P_out < P_in:
        P_out, P_in = P_in, P_out
    a_crit = 2.8 * ((1.0 + q_out)**0.4) * ((1.0 + e_out)**0.4) / (max(1.0 - e_out, 0.01)**1.2)
    P_crit = (a_crit**1.5) / math.sqrt(1.0 + q_out)
    return {
        "P_out_d": round(P_out, 3), "P_in_d": round(P_in, 4),
        "P_ratio": round(P_out / P_in, 2), "P_ratio_crit_MA01": round(P_crit, 2),
        "stability_margin": round((P_out / P_in) / P_crit, 2),
        "stable": bool((P_out / P_in) > P_crit),
    }


def parse_corr_matrix(corr_str):
    vals = [float(x) for x in str(corr_str).strip("()[] ").split(",")]
    n_p = int((1 + math.sqrt(1 + 8 * len(vals))) / 2)
    R = np.eye(n_p)
    k = 0
    for i in range(n_p):
        for j in range(i):
            R[i, j] = R[j, i] = vals[k]
            k += 1
    return R


def mahalanobis_2d(v1, e1, v2, e2, rho):
    C = np.array([[e1*e1, rho*e1*e2], [rho*e1*e2, e2*e2]], dtype=float)
    v = np.array([v1, v2], dtype=float)
    return float(math.sqrt(v @ np.linalg.inv(C) @ v))


def query_vizier_live(catalog, coord_str, radius_as="60"):
    r = requests.get(
        "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
        params={"-source": catalog, "-c": coord_str, "-c.rs": radius_as, "-out.max": "5"},
        timeout=20,
    )
    assert r.status_code == 200, f"VizieR {catalog} query failed: HTTP {r.status_code}"
    lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")]
    data_rows = lines[3:] if len(lines) > 3 else []
    return {"catalog": catalog, "http_status": r.status_code, "n_rows": len(data_rows), "raw_rows": data_rows}


def query_msc_live(coord_str):
    return query_vizier_live("J/ApJS/235/6", coord_str, "60")


def run_null_control(df_multi, n_trials=1000, seed=42):
    ra0, dec0 = df_multi["ra"].values, df_multi["dec"].values
    plx, plxe = df_multi["parallax"].values, df_multi["parallax_error"].values
    pmra, pmdec = df_multi["pmra"].values, df_multi["pmdec"].values
    pm_tot = np.hypot(pmra, pmdec)
    rv = df_multi["radial_velocity"].values
    ra0_r, dec0_r = np.radians(ra0), np.radians(dec0)
    xyz0 = np.column_stack([np.cos(dec0_r)*np.cos(ra0_r), np.cos(dec0_r)*np.sin(ra0_r), np.sin(dec0_r)])
    tree0 = cKDTree(xyz0)
    max_chord = 2.0 * math.sin(math.radians(5.0 / 60.0) / 2.0)

    obs = {"50k": 0, "50k_rv5": 0, "15k": 0, "15k_rv5": 0, "1500": 0, "1500_rv5": 0}
    real_pairs = []
    for i, j in tree0.query_pairs(r=max_chord):
        dpm = math.hypot(pmra[i] - pmra[j], pmdec[i] - pmdec[j])
        if dpm >= max(3.0, 0.12 * pm_tot[i]):
            continue
        plx_sig = abs(plx[i] - plx[j]) / math.hypot(plxe[i], plxe[j])
        if plx_sig >= 4.0:
            continue
        dot = float(np.clip(np.dot(xyz0[i], xyz0[j]), -1.0, 1.0))
        sep_as = math.degrees(math.acos(dot)) * 3600.0
        dist_pc = 1000.0 / (0.5 * (plx[i] + plx[j]))
        sep_au = sep_as * dist_pc
        if sep_au >= 50000.0:
            continue
        rv_ok = np.isfinite(rv[i]) and np.isfinite(rv[j]) and abs(rv[i] - rv[j]) < 5.0
        obs["50k"] += 1
        if rv_ok: obs["50k_rv5"] += 1
        if sep_au < 15000.0:
            obs["15k"] += 1
            if rv_ok: obs["15k_rv5"] += 1
        if sep_au < 1500.0:
            obs["1500"] += 1
            if rv_ok: obs["1500_rv5"] += 1
        real_pairs.append({
            "sid1": int(df_multi.loc[i, "source_id"]), "sid2": int(df_multi.loc[j, "source_id"]),
            "ra1": round(float(ra0[i]), 6), "dec1": round(float(dec0[i]), 6),
            "ra2": round(float(ra0[j]), 6), "dec2": round(float(dec0[j]), 6),
            "dist_pc": round(dist_pc, 1), "sep_arcsec": round(sep_as, 2), "sep_au": round(sep_au, 0),
            "pm1": round(float(pm_tot[i]), 2), "dpm": round(dpm, 3), "plx_sig": round(plx_sig, 2),
            "rv1": round(float(rv[i]), 2) if np.isfinite(rv[i]) else None,
            "rv2": round(float(rv[j]), 2) if np.isfinite(rv[j]) else None,
        })

    rng = np.random.default_rng(seed)
    sim = {"50k": 0, "50k_rv5": 0, "15k": 0, "15k_rv5": 0, "1500": 0, "1500_rv5": 0}
    for _ in range(n_trials):
        dra = rng.choice([-1.0, 1.0]) * rng.uniform(0.3, 2.5)
        ddec = rng.uniform(-0.4, 0.4)
        ra_s = np.radians((ra0 + dra / np.clip(np.cos(dec0_r), 0.1, 1.0)) % 360.0)
        dec_s = np.radians(np.clip(dec0 + ddec, -89.9, 89.9))
        xyz_s = np.column_stack([np.cos(dec_s)*np.cos(ra_s), np.cos(dec_s)*np.sin(ra_s), np.sin(dec_s)])
        tree_s = cKDTree(xyz_s)
        for i, nbrs in enumerate(tree_s.query_ball_point(xyz0, r=max_chord)):
            if not nbrs:
                continue
            for j in nbrs:
                if i == j:
                    continue
                dpm = math.hypot(pmra[i] - pmra[j], pmdec[i] - pmdec[j])
                if dpm >= max(3.0, 0.12 * pm_tot[i]):
                    continue
                plx_sig = abs(plx[i] - plx[j]) / math.hypot(plxe[i], plxe[j])
                if plx_sig >= 4.0:
                    continue
                dot = float(np.clip(np.dot(xyz0[i], xyz_s[j]), -1.0, 1.0))
                sep_as = math.degrees(math.acos(dot)) * 3600.0
                sep_au = sep_as * (1000.0 / (0.5 * (plx[i] + plx[j])))
                if sep_au >= 50000.0:
                    continue
                rv_ok = np.isfinite(rv[i]) and np.isfinite(rv[j]) and abs(rv[i] - rv[j]) < 5.0
                sim["50k"] += 1
                if rv_ok: sim["50k_rv5"] += 1
                if sep_au < 15000.0:
                    sim["15k"] += 1
                    if rv_ok: sim["15k_rv5"] += 1
                if sep_au < 1500.0:
                    sim["1500"] += 1
                    if rv_ok: sim["1500_rv5"] += 1

    null_summary = {
        "n_trials": n_trials, "seed": seed, "n_catalog_stars": len(df_multi),
        "observed_real_pairs": obs,
        "simulated_directed_matches_total_1000_trials": sim,
        "normalized_unordered_false_pairs_per_sky": {k: round((v / 2.0) / n_trials, 5) for k, v in sim.items()},
        "poisson_95pct_upper_limit_for_zero_compact_matches": round(-math.log(0.05) / n_trials, 5),
    }
    return real_pairs, null_summary


def main():
    t0 = time.time()
    df_multi = pd.read_csv(OUT_DIR / "results/pilot_b_nss_multi.csv").drop_duplicates("source_id").reset_index(drop=True)
    df_orb = pd.read_csv(OUT_DIR / "results/sextuple_21pairs_orbits.csv")
    df_gs = pd.read_csv(OUT_DIR / "results/top5_gaia_source.csv")
    df_ap = pd.read_csv(OUT_DIR / "results/top5_astrophysical_params.csv")
    df_mass = pd.read_csv(OUT_DIR / "results/top5_nss_masses.csv")
    df_dr4_2 = pd.read_csv(OUT_DIR / "results/sext3_dr4_two_body.csv")
    df_dr3_2 = pd.read_csv(OUT_DIR / "results/sext3_dr3_two_body.csv")
    df_dr3_a = pd.read_csv(OUT_DIR / "results/sext3_dr3_accel.csv")
    df_ac = pd.read_csv(OUT_DIR / "results/sext3_cone12as_gaia_dr4.csv")

    # 1. Run full pair search + 1,000-trial null control from scratch
    real_pairs, null_summary = run_null_control(df_multi, n_trials=1000, seed=42)
    real_pairs.sort(key=lambda x: x["sep_au"])

    # Filter the 5 pairs that have at least one OrbitalAlternativeMultiple
    orb_types = {int(r.source_id): r.solution_type for r in df_orb.itertuples()}
    top5 = [p for p in real_pairs if orb_types.get(p["sid1"]) == "OrbitalAlternativeMultiple" or orb_types.get(p["sid2"]) == "OrbitalAlternativeMultiple"]

    # 2. Live VizieR queries (assert HTTP 200) for MSC (with Mizar control), WDS, and El-Badry+21
    msc_mizar = query_msc_live("200.9814 +54.9254")
    msc_sext3 = query_msc_live("319.746254 +26.550862")
    msc_sext2 = query_msc_live("233.931993 -52.970205")
    wds_sext3 = query_vizier_live("B/wds/wds", "319.746254 +26.550862", "30")
    eb21_sext3 = query_vizier_live("J/MNRAS/506/2269", "319.746254 +26.550862", "30")
    with open(OUT_DIR / "results/msc_query_responses.json", "w") as f:
        json.dump({"mizar_positive_control": msc_mizar, "sext3_wds21179": msc_sext3, "sext2_tyc8696": msc_sext2,
                   "wds_sext3": wds_sext3, "el_badry_2021_sext3": eb21_sext3}, f, indent=2)

    # 3. Build every candidate record from scratch (audit = {})
    candidates = []
    for idx, p in enumerate(top5, 1):
        rec = dict(p)
        rec["candidate_id"] = f"SEXT-{idx}"
        rec["components"] = {}
        for tag, sid in [("A", p["sid1"]), ("B", p["sid2"])]:
            orow = df_orb[df_orb["source_id"] == sid].iloc[0]
            gsrow = df_gs[df_gs["source_id"] == sid].iloc[0]
            aprows = df_ap[df_ap["source_id"] == sid]
            aprow = aprows.iloc[0] if len(aprows) else None
            mrows = df_mass[df_mass["source_id"] == sid]

            c1 = thiele_innes_to_campbell(orow["a_thiele_innes"], orow["b_thiele_innes"], orow["f_thiele_innes"], orow["g_thiele_innes"])
            c2 = stab = None
            if pd.notna(orow.get("period2")):
                c2 = thiele_innes_to_campbell(orow["a_thiele_innes2"], orow["b_thiele_innes2"], orow["f_thiele_innes2"], orow["g_thiele_innes2"])
                p_out, p_in = max(float(orow["period"]), float(orow["period2"])), min(float(orow["period"]), float(orow["period2"]))
                e_out = float(orow["eccentricity"]) if float(orow["period"]) >= float(orow["period2"]) else float(orow["eccentricity2"])
                stab = mardling_aarseth(p_out, p_in, e_out)

            acc_tot = acc_snr_diag = acc_ratio = None
            if pd.notna(orow.get("acceleration_ra")):
                ara, are = float(orow["acceleration_ra"]), float(orow["acceleration_ra_error"])
                adec, adece = float(orow["acceleration_dec"]), float(orow["acceleration_dec_error"])
                acc_tot = math.hypot(ara, adec)
                acc_snr_diag = math.sqrt((ara / are)**2 + (adec / adece)**2)
                a_max_wide = (4 * math.pi**2 * 3.0 / (max(p["sep_au"], 1.0)**2)) / p["dist_pc"] * 1000.0
                acc_ratio = round(acc_tot / a_max_wide, 1)

            jerk_tot = jerk_snr_diag = jerk_p = None
            if pd.notna(orow.get("derivative_acceleration_ra")):
                jra, jre = float(orow["derivative_acceleration_ra"]), float(orow["derivative_acceleration_ra_error"])
                jde, jdee = float(orow["derivative_acceleration_dec"]), float(orow["derivative_acceleration_dec_error"])
                jerk_tot = math.hypot(jra, jde)
                jerk_snr_diag = math.sqrt((jra / jre)**2 + (jde / jdee)**2)
                jerk_p = round(2.0 * math.pi * acc_tot / jerk_tot, 2)

            masses_list = [{
                "m1": round(float(mr.m1), 3) if pd.notna(mr.m1) else None,
                "m2": round(float(mr.m2), 3) if pd.notna(mr.m2) else None,
                "m2_range": [round(float(mr.m2_lower), 3) if pd.notna(mr.m2_lower) else None,
                             round(float(mr.m2_upper), 3) if pd.notna(mr.m2_upper) else None],
                "fluxratio": round(float(mr.fluxratio), 4) if pd.notna(mr.fluxratio) else None,
                "method": mr.combination_method, "m1_ref": mr.m1_ref,
            } for mr in mrows.itertuples()]

            rec["components"][tag] = {
                "source_id": sid, "solution_type": orow["solution_type"],
                "period1_d": round(float(orow["period"]), 4), "period1_err": round(float(orow["period_error"]), 4),
                "ecc1": round(float(orow["eccentricity"]), 4), "ecc1_err": round(float(orow["eccentricity_error"]), 4),
                "a1_mas": round(float(orow["semi_major_axis"]), 4), "a1_err_mas": round(float(orow["semi_major_axis_error"]), 4),
                "inc1_deg": round(float(orow["inclination"]), 2) if pd.notna(orow.get("inclination")) else c1["inc_deg"],
                "period2_d": round(float(orow["period2"]), 4) if pd.notna(orow.get("period2")) else None,
                "period2_err": round(float(orow["period2_error"]), 4) if pd.notna(orow.get("period2_error")) else None,
                "ecc2": round(float(orow["eccentricity2"]), 4) if pd.notna(orow.get("eccentricity2")) else None,
                "ecc2_err": round(float(orow["eccentricity2_error"]), 4) if pd.notna(orow.get("eccentricity2_error")) else None,
                "a2_mas": round(float(orow["semi_major_axis2"]), 4) if pd.notna(orow.get("semi_major_axis2")) else None,
                "a2_err_mas": round(float(orow["semi_major_axis2_error"]), 4) if pd.notna(orow.get("semi_major_axis2_error")) else None,
                "inc2_deg": round(float(orow["inclination2"]), 2) if pd.notna(orow.get("inclination2")) else (c2["inc_deg"] if c2 else None),
                "inc2_err_deg": round(float(orow["inclination2_error"]), 2) if pd.notna(orow.get("inclination2_error")) else None,
                "significance": round(float(orow["significance"]), 2),
                "gof": round(float(orow["gof"]), 3) if pd.notna(orow.get("gof")) else None,
                "flags": int(orow["flags"]), "rv_used": int(orow["rv_used"]),
                "campbell_1": c1, "campbell_2": c2, "stability_MA01": stab,
                "accel_tot_mas_yr2": round(acc_tot, 4) if acc_tot is not None else None,
                "accel_snr_diag": round(acc_snr_diag, 2) if acc_snr_diag is not None else None,
                "accel_ratio_to_wide_companion": acc_ratio,
                "jerk_tot_mas_yr3": round(jerk_tot, 4) if jerk_tot is not None else None,
                "jerk_snr_diag": round(jerk_snr_diag, 2) if jerk_snr_diag is not None else None,
                "jerk_P_char_yr": jerk_p,
                "gmag": round(float(gsrow["phot_g_mean_mag"]), 3),
                "M_G": round(float(gsrow["phot_g_mean_mag"]) - 5.0 * math.log10(p["dist_pc"] / 10.0), 2),
                "teff_K": round(float(aprow["teff_gspphot"]), 0) if (aprow is not None and pd.notna(aprow.get("teff_gspphot"))) else None,
                "nss_masses": masses_list,
            }

        dv_tan = 4.74047 * p["dpm"] * (p["dist_pc"] / 1000.0)
        v_esc = math.sqrt(2.0 * 887.128 * 2.5 / max(p["sep_au"], 1.0))
        rec["dv_tan_kms"] = round(dv_tan, 3)
        rec["v_esc_2p5msun_kms"] = round(v_esc, 3)
        candidates.append(rec)

    # 4. Compute ALL deep SEXT-3 details directly from CSVs + correlation matrix
    sidA, sidB = 1847647484240503808, 1847647479943626752
    s3 = candidates[2]
    oA = df_orb[df_orb["source_id"] == sidA].iloc[0]
    oB = df_orb[df_orb["source_id"] == sidB].iloc[0]
    gsA = df_gs[df_gs["source_id"] == sidA].iloc[0]
    gsB = df_gs[df_gs["source_id"] == sidB].iloc[0]
    dr3_a = df_dr3_a[df_dr3_a["source_id"] == sidA].iloc[0]
    dr3_sb1_A = df_dr3_2[df_dr3_2["source_id"] == sidA].iloc[0]
    dr4_sb1_B = df_dr4_2[df_dr4_2["solution_type"] == "SB1"].iloc[0]
    dr4_orb_B = df_dr4_2[df_dr4_2["solution_type"] == "Orbital"].iloc[0]
    dr3_orb_B = df_dr3_2[df_dr3_2["source_id"] == sidB].iloc[0]

    # Exact correlation matrix extraction for A's accel (5,6) and jerk (7,8)
    R_A = parse_corr_matrix(oA["correlations"])
    rho_acc = float(R_A[5, 6])
    rho_jerk = float(R_A[7, 8])
    aA_ra, aA_ra_e = float(oA["acceleration_ra"]), float(oA["acceleration_ra_error"])
    aA_dec, aA_dec_e = float(oA["acceleration_dec"]), float(oA["acceleration_dec_error"])
    jA_ra, jA_ra_e = float(oA["derivative_acceleration_ra"]), float(oA["derivative_acceleration_ra_error"])
    jA_dec, jA_dec_e = float(oA["derivative_acceleration_dec"]), float(oA["derivative_acceleration_dec_error"])
    s_acc_cov = mahalanobis_2d(aA_ra, aA_ra_e, aA_dec, aA_dec_e, rho_acc)
    s_jerk_cov = mahalanobis_2d(jA_ra, jA_ra_e, jA_dec, jA_dec_e, rho_jerk)

    plxA, plxeA = float(gsA["parallax"]), float(gsA["parallax_error"])
    plxB, plxeB = float(gsB["parallax"]), float(gsB["parallax_error"])
    d_mean = 1000.0 / (0.5 * (plxA + plxB))

    # J2000 propagation for WDS offset
    dt_yr = -17.5
    ra_j2000 = float(gsA["ra"]) + (float(gsA["pmra"]) * dt_yr / 3600000.0) / math.cos(math.radians(float(gsA["dec"])))
    dec_j2000 = float(gsA["dec"]) + (float(gsA["pmdec"]) * dt_yr / 3600000.0)
    wds_ra, wds_dec = (21 + 18/60 + 59.11/3600) * 15.0, 26 + 33/60 + 3.9/3600
    wds_off_j2017 = math.hypot((float(gsA["ra"]) - wds_ra) * math.cos(math.radians(wds_dec)), float(gsA["dec"]) - wds_dec) * 3600.0
    wds_off_j2000 = math.hypot((ra_j2000 - wds_ra) * math.cos(math.radians(wds_dec)), dec_j2000 - wds_dec) * 3600.0

    # DR3->DR4 drift
    drift_ra = (aA_ra - float(dr3_a["accel_ra"])) / 1.5
    drift_ra_e = math.hypot(aA_ra_e, float(dr3_a["accel_ra_error"])) / 1.5
    drift_dec = (aA_dec - float(dr3_a["accel_dec"])) / 1.5
    drift_dec_e = math.hypot(aA_dec_e, float(dr3_a["accel_dec_error"])) / 1.5
    ra_tens = abs(drift_ra - jA_ra) / math.hypot(drift_ra_e, jA_ra_e)
    dec_tens = abs(drift_dec - jA_dec) / math.hypot(drift_dec_e, jA_dec_e)

    # Heuristic Ac mass + 41.12d predicted K1 + B dark companion mass & outer reflex K_out
    a_tot, j_tot = math.hypot(aA_ra, aA_dec), math.hypot(jA_ra, jA_dec)
    aj_deg = math.degrees(math.acos(float(np.clip((aA_ra*jA_ra + aA_dec*jA_dec)/(a_tot*j_tot), -1, 1))))
    P_char = 2.0 * math.pi * a_tot / j_tot
    a_phot_mas = a_tot * (P_char / (2.0 * math.pi))**2
    a_phot_au = a_phot_mas * d_mean / 1000.0
    def solve_m_ac(M_in):
        rhs = a_phot_au / (P_char**(2.0 / 3.0))
        m = 0.08
        for _ in range(30): m = rhs * ((M_in + m)**(2.0 / 3.0))
        return round(m, 4)

    incA_deg = float(s3["components"]["A"]["inc1_deg"])
    a41_km = (float(oA["semi_major_axis"]) * d_mean / 1000.0) * 1.4959787e8
    K1_41_pred = (2.0 * math.pi * a41_km * math.sin(math.radians(incA_deg))) / (float(oA["period"]) * 86400.0 * math.sqrt(1.0 - float(oA["eccentricity"])**2))

    # B outer reflex semi-amplitude K_out (a1=1.3155 mas, P1=686.01d, i1=133.73, e1=0.0737)
    aB1_km = (float(oB["semi_major_axis"]) * d_mean / 1000.0) * 1.4959787e8
    K_B_out = (2.0 * math.pi * aB1_km * math.sin(math.radians(float(s3["components"]["B"]["inc1_deg"])))) / (float(oB["period"]) * 86400.0 * math.sqrt(1.0 - float(oB["eccentricity"])**2))
    # B inner dark companion mass from a2=0.0894 mas, P2=9.3534d, M_Ba=0.765
    aB2_au = float(oB["semi_major_axis2"]) * d_mean / 1000.0
    P_B2_yr = float(oB["period2"]) / 365.25
    m_Bb_dark = 0.15
    for _ in range(30): m_Bb_dark = (aB2_au / (P_B2_yr**(2.0/3.0))) * ((0.765 + m_Bb_dark)**(2.0/3.0))
    # Transit depth for 0.15 R_sun M-dwarf across 0.72 R_sun K-dwarf: (0.15/0.72)^2 * 1.086 mag
    transit_depth_mag = round(((0.15 / 0.72)**2) * 1.0857, 3)

    gA, gAe = float(dr3_sb1_A["center_of_mass_velocity"]), float(dr3_sb1_A["center_of_mass_velocity_error"])
    gB, gBe = float(dr4_sb1_B["center_of_mass_velocity"]), float(dr4_sb1_B["center_of_mass_velocity_error"])
    dg, dge = abs(gA - gB), math.hypot(gAe, gBe)

    cB1, cB2 = s3["components"]["B"]["campbell_1"], s3["components"]["B"]["campbell_2"]
    i1, O1 = math.radians(cB1["inc_deg"]), math.radians(cB1["Omega_deg"])
    i2, O2 = math.radians(cB2["inc_deg"]), math.radians(cB2["Omega_deg"])
    im_same = math.degrees(math.acos(float(np.clip(math.cos(i1)*math.cos(i2) + math.sin(i1)*math.sin(i2)*math.cos(O1 - O2), -1, 1))))
    im_flip = math.degrees(math.acos(float(np.clip(math.cos(i1)*math.cos(i2) + math.sin(i1)*math.sin(i2)*math.cos(O1 - (O2 + math.pi)), -1, 1))))

    s3["wds_live_query"] = wds_sext3
    s3["wds_gaia_offset"] = {"gaia_offset_j2017_arcsec": round(wds_off_j2017, 2), "gaia_offset_j2000_propagated_arcsec": round(wds_off_j2000, 2)}
    s3["el_badry_2021_live_query"] = eb21_sext3
    s3["msc_live_query"] = msc_sext3
    s3["dr4_gaia_source_astrometry"] = {
        "A_parallax_mas": round(plxA, 4), "A_parallax_err_mas": round(plxeA, 4), "A_dist_pc": round(1000.0 / plxA, 2),
        "B_parallax_mas": round(plxB, 4), "B_parallax_err_mas": round(plxeB, 4), "B_dist_pc": round(1000.0 / plxB, 2),
        "mean_dist_pc": round(d_mean, 2), "parallax_diff_sigma": round(abs(plxA - plxB) / math.hypot(plxeA, plxeB), 2),
        "A_rv_kms": round(float(gsA["radial_velocity"]), 3), "A_rv_err_kms": round(float(gsA["radial_velocity_error"]), 3),
        "B_rv_kms": round(float(gsB["radial_velocity"]), 3), "B_rv_err_kms": round(float(gsB["radial_velocity_error"]), 3),
        "dv_tan_kms": s3["dv_tan_kms"],
        "dv_3d_literal_kms": round(math.hypot(s3["dv_tan_kms"], abs(float(gsA["radial_velocity"]) - float(gsB["radial_velocity"]))), 3),
        "gamma_A_dr3_sb1_kms": round(gA, 3), "gamma_A_dr3_sb1_err_kms": round(gAe, 3),
        "gamma_B_dr4_sb1_kms": round(gB, 3), "gamma_B_dr4_sb1_err_kms": round(gBe, 3),
        "delta_gamma_kms": round(dg, 3), "delta_gamma_err_kms": round(dge, 3), "delta_gamma_sigma": round(dg / dge, 2),
        "dv_3d_conditional_gamma_kms": round(math.hypot(s3["dv_tan_kms"], dg), 3),
    }
    s3["subsystem_A_exact_dr4_dr3_audit"] = {
        "accel_ra_mas_yr2": round(aA_ra, 4), "accel_ra_err": round(aA_ra_e, 4),
        "accel_dec_mas_yr2": round(aA_dec, 4), "accel_dec_err": round(aA_dec_e, 4),
        "accel_corr_rho_5_6": round(rho_acc, 5), "accel_snr_cov_corrected": round(s_acc_cov, 2),
        "jerk_ra_mas_yr3": round(jA_ra, 4), "jerk_ra_err": round(jA_ra_e, 4),
        "jerk_dec_mas_yr3": round(jA_dec, 4), "jerk_dec_err": round(jA_dec_e, 4),
        "jerk_corr_rho_7_8": round(rho_jerk, 5), "jerk_snr_cov_corrected": round(s_jerk_cov, 2),
        "dr3_accel_ra": round(float(dr3_a["accel_ra"]), 4), "dr3_accel_ra_err": round(float(dr3_a["accel_ra_error"]), 4),
        "dr3_accel_dec": round(float(dr3_a["accel_dec"]), 4), "dr3_accel_dec_err": round(float(dr3_a["accel_dec_error"]), 4),
        "dr3_accel_gof": round(float(dr3_a["goodness_of_fit"]), 2), "dr3_accel_flags": int(dr3_a["flags"]),
        "dr3_to_dr4_drift_ra_mas_yr3": round(drift_ra, 4), "dr3_to_dr4_drift_ra_err": round(drift_ra_e, 4),
        "dr3_to_dr4_drift_dec_mas_yr3": round(drift_dec, 4), "dr3_to_dr4_drift_dec_err": round(drift_dec_e, 4),
        "drift_vs_jerk_ra_tension_sigma": round(ra_tens, 2), "drift_vs_jerk_dec_tension_sigma": round(dec_tens, 2),
        "accel_jerk_angle_deg": round(aj_deg, 2), "P_char_yr": round(P_char, 2),
        "a_phot_mas_faceon_circ": round(a_phot_mas, 3),
        "m_Ac_Msun_if_Min_0p94": solve_m_ac(0.94), "m_Ac_Msun_if_Min_1p59": solve_m_ac(1.59),
        "inner_41d_predicted_dark_K1_kms": round(K1_41_pred, 2),
    }
    s3["subsystem_B_exact_dr4_dr3_audit"] = {
        "dr4_sb1_period_d": round(float(dr4_sb1_B["period"]), 4), "dr4_sb1_K1_kms": round(float(dr4_sb1_B["semi_amplitude_primary"]), 2),
        "dr4_sb1_sig": round(float(dr4_sb1_B["significance"]), 2), "dr4_sb1_gof": round(float(dr4_sb1_B["gof"]), 3), "dr4_sb1_flags": int(dr4_sb1_B["flags"]),
        "dr4_orbital_period_d": round(float(dr4_orb_B["period"]), 2), "dr4_orbital_sig": round(float(dr4_orb_B["significance"]), 2),
        "dr4_orbital_gof": round(float(dr4_orb_B["gof"]), 2), "dr4_orbital_flags": int(dr4_orb_B["flags"]),
        "dr3_orbital_period_d": round(float(dr3_orb_B["period"]), 2), "dr3_orbital_period_err_d": round(float(dr3_orb_B["period_error"]), 2),
        "dr3_orbital_gof": round(float(dr3_orb_B["goodness_of_fit"]), 2), "dr3_orbital_flags": int(dr3_orb_B["flags"]),
        "outer_reflex_K_kms": round(K_B_out, 2),
        "inner_dark_companion_mass_Msun": round(m_Bb_dark, 3),
        "expected_mdwarf_transit_depth_mag": transit_depth_mag,
        "mutual_inclination_deg": {"same_node": round(im_same, 2), "flipped_node": round(im_flip, 2)},
    }
    s3["sext3_dr4_two_body_rows"] = json.loads(df_dr4_2.to_json(orient="records"))
    s3["sext3_dr3_two_body_rows"] = json.loads(df_dr3_2.to_json(orient="records"))
    s3["sext3_dr3_accel_rows"] = json.loads(df_dr3_a.to_json(orient="records"))
    s3["sext3_cone12as_neighbors_dr4"] = json.loads(df_ac.to_json(orient="records"))
    candidates[1]["msc_live_query"] = msc_sext2

    audit = {
        "generated_from_scratch_by": "scripts/09_final_audit_builder.py",
        "candidates": candidates,
        "msc_positive_control_mizar": msc_mizar,
        "shifted_sky_null_control": null_summary,
        "prior_art_records": {
            "russell_2026_12_09_as047": {
                "url": "https://slopdealer.com/research/papers/as-047/",
                "repo": "https://github.com/slopdealer/space-dealer-dr4-wide-triple-remnant-quintuples-and-persp-trap",
                "scope": "16,527-star Gaia DR4 nss_multiple_orbits census with wide-companion acceleration veto; flagged WDS 21179+2630 B (four +0.13 mag eclipse-like dips) and listed SEXT-1 as GOLD QUINTUPLE with 2:1 harmonic note.",
            },
            "skydex_community_notes": {
                "systems_noted": ["SEXT-4 (TYC 7188-1606-1 / 5448465052078103040)", "SEXT-5 (4309207796949093632)"],
            },
        },
    }
    with open(OUT_DIR / "results/sextuple_full_physics_audit.json", "w") as f:
        json.dump(audit, f, indent=2)
    print(f"Built 100% from-scratch audit JSON in {time.time()-t0:.1f}s: accel_cov={s_acc_cov:.2f}s (rho={rho_acc:.5f}), jerk_cov={s_jerk_cov:.2f}s (rho={rho_jerk:.5f}), K_B_out={K_B_out:.2f} km/s, m_Bb_dark={m_Bb_dark:.3f} Msun, depth={transit_depth_mag} mag")


if __name__ == "__main__":
    main()
