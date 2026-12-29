#!/usr/bin/env python3
"""
100% local (cached Gaia DR4 CSVs) full physics audit, Campbell elements,
Mardling-Aarseth stability, jerk timescale estimate, and 1,000-trial shifted-sky
Monte Carlo null control across all 12,422 nearby Gaia DR4 nss_multiple_orbits stars.
"""
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

OUT_DIR = Path(__file__).resolve().parent.parent


def thiele_innes_to_campbell(A, B, F, G):
    u = 0.5 * (A*A + B*B + F*F + G*G)
    v = A*G - B*F
    disc = math.sqrt(max(0.0, u*u - v*v))
    a = math.sqrt(max(0.0, u + disc))
    cos_i = float(np.clip(v / max(a*a, 1e-12), -1.0, 1.0))
    inc_deg = math.degrees(math.acos(cos_i))
    wpO = math.atan2(B - F, A + G)
    wmO = math.atan2(-B - F, A - G)
    omega = 0.5 * (wpO + wmO)
    Omega = 0.5 * (wpO - wmO)
    if Omega < 0:
        Omega += math.pi
        omega += math.pi
    return {
        "a_mas": round(a, 4),
        "inc_deg": round(inc_deg, 2),
        "omega_deg": round(math.degrees(omega) % 360.0, 2),
        "Omega_deg": round(math.degrees(Omega) % 360.0, 2),
    }


def mardling_aarseth_stability(P_out, P_in, e_out, q_out=0.2):
    if P_out is None or P_in is None or P_in <= 0:
        return None
    if P_out < P_in:
        P_out, P_in = P_in, P_out
    a_ratio_crit = 2.8 * ((1.0 + q_out)**0.4) * ((1.0 + e_out)**0.4) / (max(1.0 - e_out, 0.01)**1.2)
    P_ratio_crit = (a_ratio_crit**1.5) / math.sqrt(1.0 + q_out)
    P_ratio = P_out / P_in
    return {
        "P_out_d": round(P_out, 3),
        "P_in_d": round(P_in, 4),
        "P_ratio": round(P_ratio, 2),
        "P_ratio_crit_MA01": round(P_ratio_crit, 2),
        "stability_margin": round(P_ratio / P_ratio_crit, 2),
        "stable": bool(P_ratio > P_ratio_crit),
    }


def run_shifted_sky_null_control(df_multi, n_trials=1000, seed=42):
    rng = np.random.default_rng(seed)
    N = len(df_multi)
    ra0 = df_multi["ra"].values
    dec0 = df_multi["dec"].values
    plx = df_multi["parallax"].values
    plxe = df_multi["parallax_error"].values
    pmra = df_multi["pmra"].values
    pmdec = df_multi["pmdec"].values
    pm_tot = np.hypot(pmra, pmdec)
    rv = df_multi["radial_velocity"].values
    max_chord = 2.0 * math.sin(math.radians(5.0 / 60.0) / 2.0)

    ra0_r, dec0_r = np.radians(ra0), np.radians(dec0)
    xyz0 = np.column_stack([np.cos(dec0_r)*np.cos(ra0_r), np.cos(dec0_r)*np.sin(ra0_r), np.sin(dec0_r)])

    tot_15k = 0.0
    tot_15k_rv5 = 0.0
    tot_1500_compact = 0.0
    tot_1500_rv5 = 0.0

    for _ in range(n_trials):
        dra = rng.choice([-1.0, 1.0]) * rng.uniform(0.3, 2.5)
        ddec = rng.uniform(-0.4, 0.4)
        ra_s = np.radians((ra0 + dra / np.clip(np.cos(dec0_r), 0.1, 1.0)) % 360.0)
        dec_s = np.radians(np.clip(dec0 + ddec, -89.9, 89.9))
        xyz_s = np.column_stack([np.cos(dec_s)*np.cos(ra_s), np.cos(dec_s)*np.sin(ra_s), np.sin(dec_s)])
        tree_s = cKDTree(xyz_s)
        hits = tree_s.query_ball_point(xyz0, r=max_chord)
        n15, n15rv, nc, ncrv = 0, 0, 0, 0
        for i, nbrs in enumerate(hits):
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
                if sep_au >= 15000.0:
                    continue
                n15 += 1
                rv_ok = np.isfinite(rv[i]) and np.isfinite(rv[j]) and abs(rv[i] - rv[j]) < 5.0
                if rv_ok:
                    n15rv += 1
                if sep_au < 1500.0:
                    nc += 1
                    if rv_ok:
                        ncrv += 1
        tot_15k += n15 / 2.0
        tot_15k_rv5 += n15rv / 2.0
        tot_1500_compact += nc / 2.0
        tot_1500_rv5 += ncrv / 2.0

    return {
        "n_trials": n_trials,
        "n_catalog_stars": N,
        "false_pairs_per_sky_15kAU_astrom": round(tot_15k / n_trials, 5),
        "false_pairs_per_sky_15kAU_astrom_rv5": round(tot_15k_rv5 / n_trials, 5),
        "false_pairs_per_sky_1500AU_compact": round(tot_1500_compact / n_trials, 5),
        "false_pairs_per_sky_1500AU_compact_rv5": round(tot_1500_rv5 / n_trials, 5),
        "raw_total_false_15kAU_in_1000_trials": round(tot_15k, 1),
        "raw_total_false_15kAU_rv5_in_1000_trials": round(tot_15k_rv5, 1),
        "raw_total_false_1500AU_in_1000_trials": round(tot_1500_compact, 1),
        "raw_total_false_1500AU_rv5_in_1000_trials": round(tot_1500_rv5, 1),
    }


def main():
    t0 = time.time()
    df_multi = pd.read_csv(OUT_DIR / "results/pilot_b_nss_multi.csv").drop_duplicates("source_id").reset_index(drop=True)
    df_orb = pd.read_csv(OUT_DIR / "results/sextuple_21pairs_orbits.csv")
    df_gs = pd.read_csv(OUT_DIR / "results/top5_gaia_source.csv")
    df_ap = pd.read_csv(OUT_DIR / "results/top5_astrophysical_params.csv")
    df_mass = pd.read_csv(OUT_DIR / "results/top5_nss_masses.csv")
    with open(OUT_DIR / "results/sextuple_21pairs_vetted.json") as f:
        pairs = json.load(f)

    top5 = [p for p in pairs if "OrbitalAlternativeMultiple" in p["orb1"] or "OrbitalAlternativeMultiple" in p["orb2"]]
    audit_records = []

    for idx, p in enumerate(top5, 1):
        rec = dict(p)
        rec["candidate_id"] = f"SEXT-{idx}"
        rec["components"] = {}
        for tag, sid in [("A", p["sid1"]), ("B", p["sid2"])]:
            orow = df_orb[df_orb["source_id"] == sid].iloc[0].to_dict()
            gsrow = df_gs[df_gs["source_id"] == sid].iloc[0].to_dict()
            aprows = df_ap[df_ap["source_id"] == sid]
            aprow = aprows.iloc[0].to_dict() if len(aprows) else {}
            mrows = df_mass[df_mass["source_id"] == sid]

            camp1 = thiele_innes_to_campbell(orow["a_thiele_innes"], orow["b_thiele_innes"], orow["f_thiele_innes"], orow["g_thiele_innes"])
            camp2 = None
            stab = None
            if pd.notna(orow.get("period2")):
                camp2 = thiele_innes_to_campbell(orow["a_thiele_innes2"], orow["b_thiele_innes2"], orow["f_thiele_innes2"], orow["g_thiele_innes2"])
                p_out, p_in = max(orow["period"], orow["period2"]), min(orow["period"], orow["period2"])
                e_out = orow["eccentricity"] if orow["period"] >= orow["period2"] else orow["eccentricity2"]
                stab = mardling_aarseth_stability(p_out, p_in, e_out)

            acc_tot = acc_snr = acc_ratio = None
            if pd.notna(orow.get("acceleration_ra")):
                ara, ar_e = float(orow["acceleration_ra"]), float(orow["acceleration_ra_error"])
                adec, ad_e = float(orow["acceleration_dec"]), float(orow["acceleration_dec_error"])
                acc_tot = math.hypot(ara, adec)
                acc_snr = math.sqrt((ara / ar_e)**2 + (adec / ad_e)**2)
                a_max_wide = (4 * math.pi**2 * 3.0 / (max(p["sep_au"], 1.0)**2)) / p["dist_pc"] * 1000.0
                acc_ratio = round(acc_tot / a_max_wide, 1)

            jerk_tot = jerk_snr = jerk_period_yr = None
            if pd.notna(orow.get("derivative_acceleration_ra")):
                jra, jre = float(orow["derivative_acceleration_ra"]), float(orow["derivative_acceleration_ra_error"])
                jde, jde_e = float(orow["derivative_acceleration_dec"]), float(orow["derivative_acceleration_dec_error"])
                jerk_tot = math.hypot(jra, jde)
                jerk_snr = round(math.sqrt((jra / jre)**2 + (jde / jde_e)**2), 1)
                if acc_tot and jerk_tot > 0:
                    # Characteristic circular orbital period P ~ 2*pi * |a| / |da/dt|
                    jerk_period_yr = round(2.0 * math.pi * acc_tot / jerk_tot, 2)

            m_g = float(gsrow["phot_g_mean_mag"]) - 5.0 * math.log10(p["dist_pc"] / 10.0)
            masses_list = []
            for mr in mrows.itertuples():
                masses_list.append({
                    "m1": round(float(mr.m1), 3) if pd.notna(mr.m1) else None,
                    "m2": round(float(mr.m2), 3) if pd.notna(mr.m2) else None,
                    "m2_range": [round(float(mr.m2_lower), 3) if pd.notna(mr.m2_lower) else None,
                                 round(float(mr.m2_upper), 3) if pd.notna(mr.m2_upper) else None],
                    "method": mr.combination_method,
                    "m1_ref": mr.m1_ref,
                })

            rec["components"][tag] = {
                "source_id": sid,
                "solution_type": orow["solution_type"],
                "period1_d": round(float(orow["period"]), 4),
                "period1_err": round(float(orow["period_error"]), 4),
                "ecc1": round(float(orow["eccentricity"]), 4),
                "inc1_dr4_deg": round(float(orow["inclination"]), 2) if pd.notna(orow.get("inclination")) else camp1["inc_deg"],
                "period2_d": round(float(orow["period2"]), 4) if pd.notna(orow.get("period2")) else None,
                "period2_err": round(float(orow["period2_error"]), 4) if pd.notna(orow.get("period2_error")) else None,
                "ecc2": round(float(orow["eccentricity2"]), 4) if pd.notna(orow.get("eccentricity2")) else None,
                "inc2_dr4_deg": round(float(orow["inclination2"]), 2) if pd.notna(orow.get("inclination2")) else (camp2["inc_deg"] if camp2 else None),
                "significance": round(float(orow["significance"]), 2),
                "gof": round(float(orow["gof"]), 3) if pd.notna(orow.get("gof")) else None,
                "flags": int(orow["flags"]),
                "rv_used": int(orow["rv_used"]),
                "n_obs_al": int(orow["astrometric_n_good_obs_al"]) if pd.notna(orow.get("astrometric_n_good_obs_al")) else None,
                "campbell_1": camp1,
                "campbell_2": camp2,
                "stability_MA01": stab,
                "accel_tot_mas_yr2": round(acc_tot, 4) if acc_tot is not None else None,
                "accel_snr": round(acc_snr, 1) if acc_snr is not None else None,
                "accel_ratio_to_wide_companion": acc_ratio,
                "jerk_tot_mas_yr3": round(jerk_tot, 4) if jerk_tot is not None else None,
                "jerk_snr": jerk_snr,
                "jerk_est_period_yr": jerk_period_yr,
                "gmag": round(float(gsrow["phot_g_mean_mag"]), 3),
                "M_G": round(m_g, 2),
                "bp_rp": round(float(gsrow["bp_rp"]), 3) if pd.notna(gsrow.get("bp_rp")) else None,
                "teff_K": round(float(aprow["teff_gspphot"]), 0) if pd.notna(aprow.get("teff_gspphot")) else None,
                "ruwe": round(float(gsrow["ruwe"]), 2) if pd.notna(gsrow.get("ruwe")) else None,
                "nss_masses": masses_list,
            }

        dv_tan = 4.74047 * p["dpm"] * (p["dist_pc"] / 1000.0)
        # Estimate total mass ~ 2.5 M_sun (conservative for K/M stars!)
        v_esc_2p5 = math.sqrt(2.0 * 887.128 * 2.5 / max(p["sep_au"], 1.0))
        rec["dv_tan_kms"] = round(dv_tan, 3)
        rec["v_esc_2p5msun_kms"] = round(v_esc_2p5, 3)
        rec["sub_escape_2p5msun"] = bool(dv_tan < v_esc_2p5)
        audit_records.append(rec)

        sA, sB = rec["components"]["A"], rec["components"]["B"]
        stab_obj = sA["stability_MA01"] or sB["stability_MA01"]
        print(f"\n=== {rec['candidate_id']} (d={p['dist_pc']}pc, sep={p['sep_au']:.0f}AU, RV={p['rv1']}/{p['rv2']}) ===")
        print(f"  dv_tan={rec['dv_tan_kms']} vs v_esc(2.5Msun)={rec['v_esc_2p5msun_kms']} km/s (bound={rec['sub_escape_2p5msun']}) | MA01={stab_obj}")
        for t, s in [("A", sA), ("B", sB)]:
            print(f"  {t} ({s['source_id']}): {s['solution_type']} P1={s['period1_d']}d(e={s['ecc1']},i={s['inc1_dr4_deg']}deg) P2={s['period2_d']}d(e={s['ecc2']},i={s['inc2_dr4_deg']}deg) sig={s['significance']} acc={s['accel_tot_mas_yr2']}({s['accel_snr']}s, {s['accel_ratio_to_wide_companion']}x) jerk={s['jerk_tot_mas_yr3']}({s['jerk_snr']}s, P_est={s['jerk_est_period_yr']}yr) M_G={s['M_G']} Teff={s['teff_K']}K masses={s['nss_masses']}")

    print("\n=== Running 1,000-Trial Shifted-Sky Monte Carlo Null Control ===")
    null_res = run_shifted_sky_null_control(df_multi, n_trials=1000, seed=42)
    print(json.dumps(null_res, indent=2))

    out = {"candidates": audit_records, "shifted_sky_null_control": null_res}
    with open(OUT_DIR / "results/sextuple_full_physics_audit.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDone in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
