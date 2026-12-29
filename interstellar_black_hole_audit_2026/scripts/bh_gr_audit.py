#!/usr/bin/env python3
"""
Exact General Relativity Audit: Interstellar's Gargantua vs Real Observed Black Holes
Anchors all observational inputs to primary files in raw_sources/:
  - LIGO/Virgo/KAGRA GWOSC GWTC catalog (gwosc_gwtc.json, gw150914_gwtc1_v3.json, gw150914_gwtc21_v4.json)
  - Event Horizon Telescope (EHT) M87* 2017 calibrated 229.1 GHz Stokes I visibilities & Paper VI (arXiv:1906.11243)
  - Event Horizon Telescope (EHT) Sgr A* 2017 calibrated 228.2 GHz Stokes I visibilities & Paper I (arXiv:2311.08680)
  - James, von Tunzelmann, Franklin & Thorne (2015), Class. Quantum Grav. 32, 065001 (arXiv:1502.03808)
"""

import json
import math
from pathlib import Path
import numpy as np
from scipy import integrate

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "raw_sources"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

# Exact CODATA 2018 / IAU 2015 nominal physical constants
C = 299792458.0                  # m/s (exact)
GM_SUN = 1.3271244e20            # m^3/s^2 (IAU 2015 nominal solar mass parameter)
G_EARTH = 9.80665                # m/s^2 (standard gravity)
PC_M = 3.0856775814913673e16     # m per parsec
RAD_TO_UAS = (180.0 / math.pi) * 3600.0 * 1e6

L_HUMAN = 1.80                   # m (astronaut head-to-toe height)
A_SPAGH_10G = 10.0 * G_EARTH     # 98.0665 m/s^2
A_SPAGH_100G = 100.0 * G_EARTH   # 980.665 m/s^2


def rg_m(M_sun: float) -> float:
    return (GM_SUN * M_sun) / (C * C)


def tg_s(M_sun: float) -> float:
    return (GM_SUN * M_sun) / (C ** 3)


def kerr_horizons(a_star: float):
    disc = math.sqrt(max(0.0, 1.0 - a_star * a_star))
    return 1.0 + disc, 1.0 - disc


def kerr_isco_prograde(a_star: float) -> float:
    a = min(max(a_star, -1.0), 1.0)
    z1 = 1.0 + ((1.0 - a * a) ** (1.0 / 3.0)) * (((1.0 + a) ** (1.0 / 3.0)) + ((1.0 - a) ** (1.0 / 3.0)))
    z2 = math.sqrt(3.0 * a * a + z1 * z1)
    sign = -1.0 if a >= 0.0 else 1.0
    return 3.0 + z2 + sign * math.sqrt(max(0.0, (3.0 - z1) * (3.0 + z1 + 2.0 * z2)))


def spaghettification_radius_m(M_sun: float, a_thresh: float, L: float = L_HUMAN) -> float:
    return ((2.0 * GM_SUN * M_sun * L) / a_thresh) ** (1.0 / 3.0)


def tidal_g_at_radius(M_sun: float, r_m: float, L: float = L_HUMAN) -> float:
    return (2.0 * GM_SUN * M_sun * L / (r_m ** 3)) / G_EARTH


def proper_time_schwarzschild_s(M_sun: float, r1_rg: float, r2_rg: float) -> float:
    """Exact Schwarzschild (a*=0) radial free-fall from rest at infinity (E=1): dr/dtau = -sqrt(2/r)."""
    if r1_rg <= r2_rg:
        return 0.0
    return (2.0 / (3.0 * math.sqrt(2.0))) * tg_s(M_sun) * ((r1_rg ** 1.5) - (r2_rg ** 1.5))


def proper_time_kerr_k0_s(M_sun: float, a_star: float, r1_rg: float, r2_rg: float) -> float:
    """
    Exact Kerr equatorial infall with E=1, K=(L_z - aE)^2 = 0 (i.e. L_z = a):
      (dr/dtau)^2 = 2/r - a^2/r^2
    Note: This geodesic has the exact Weyl tidal eigenvalue a_tidal = (2GM/r^3)*L.
    It turns around at r_turn = a^2/2 < r_-, so it is defined for r2 >= r_- (never reaches r=0 for a > 0).
    """
    if r1_rg <= r2_rg:
        return 0.0
    a2 = a_star * a_star
    val, _ = integrate.quad(lambda r: 1.0 / math.sqrt(2.0 / r - a2 / (r * r)), r2_rg, r1_rg, epsabs=1e-13, epsrel=1e-13)
    return val * tg_s(M_sun)


def proper_time_kerr_lz0_s(M_sun: float, a_star: float, r1_rg: float, r2_rg: float) -> float:
    """
    Exact Kerr equatorial zero-angular-momentum infall (E=1, L_z=0, K=a^2):
      (dr/dtau)^2 = (2/r) * (1 + a^2/r^2)
    Reaches r = 0 in finite proper time.
    """
    if r1_rg <= r2_rg:
        return 0.0
    a2 = a_star * a_star
    val, _ = integrate.quad(lambda r: 1.0 / math.sqrt((2.0 / r) * (1.0 + a2 / (r * r))), r2_rg, r1_rg, epsabs=1e-13, epsrel=1e-13)
    return val * tg_s(M_sun)


def analyze_eht_csv(path: Path, name: str):
    """Parse real EHT calibrated Stokes I visibility CSV and locate minima in 2.0-4.4 and 2.0-7.2 G-lambda bins."""
    u_glam, amp_jy = [], []
    freq_ghz = None
    with open(path, "r") as f:
        for line in f:
            if line.startswith("#"):
                if "FREQ:" in line:
                    try:
                        freq_ghz = float(line.split("FREQ:")[1].split("GHz")[0].strip())
                    except Exception:
                        pass
                continue
            parts = line.strip().split(",")
            if len(parts) < 8:
                continue
            u, v, amp = float(parts[3]), float(parts[4]), float(parts[5])
            u_glam.append(math.hypot(u, v) / 1e9)
            amp_jy.append(amp)
    u_arr, a_arr = np.array(u_glam), np.array(amp_jy)
    short_mask = u_arr < 0.1
    zero_flux = float(np.median(a_arr[short_mask])) if np.any(short_mask) else float(np.max(a_arr))
    bins = np.arange(2.0, 7.21, 0.2)
    min_amp, null_u = 1e9, None
    for b0, b1 in zip(bins[:-1], bins[1:]):
        m = (u_arr >= b0) & (u_arr < b1)
        if np.sum(m) >= 5:
            med = float(np.median(a_arr[m]))
            if med < min_amp:
                min_amp = med
                null_u = 0.5 * (b0 + b1)
    # Also check first-null window [2.0, 4.4] specifically for M87*
    bins_first = np.arange(2.0, 4.41, 0.2)
    min_amp_first, null_u_first = 1e9, None
    for b0, b1 in zip(bins_first[:-1], bins_first[1:]):
        m = (u_arr >= b0) & (u_arr < b1)
        if np.sum(m) >= 5:
            med = float(np.median(a_arr[m]))
            if med < min_amp_first:
                min_amp_first = med
                null_u_first = 0.5 * (b0 + b1)
    d_ring_uas = (2.4048255577 / (math.pi * null_u_first * 1e9)) * RAD_TO_UAS if null_u_first else None
    has_2p5_3p0_coverage = int(np.sum((u_arr >= 2.5) & (u_arr <= 3.0)))
    return {
        "source": name,
        "file": path.name,
        "n_visibilities": int(len(u_arr)),
        "freq_ghz": freq_ghz,
        "max_baseline_glambda": float(np.max(u_arr)),
        "short_baseline_flux_jy": zero_flux,
        "n_vis_in_2p5_to_3p0_glambda": has_2p5_3p0_coverage,
        "binned_min_2_to_4p4_glambda": null_u_first,
        "binned_min_2_to_4p4_amp_jy": min_amp_first,
        "binned_min_2_to_7p2_glambda": null_u,
        "binned_min_2_to_7p2_amp_jy": min_amp,
        "bessel_j0_ring_diameter_2_to_4p4_uas": d_ring_uas,
    }


def analyze_gwosc():
    """Extract verified GW150914, GW190521, and full GWTC BBH catalog statistics (GWTC-1 through GWTC-6.0)."""
    gwtc = json.load(open(RAW / "gwosc_gwtc.json"))
    gw150914_v3 = list(json.load(open(RAW / "gw150914_gwtc1_v3.json"))["events"].values())[0]
    gw150914_v4 = list(json.load(open(RAW / "gw150914_gwtc21_v4.json"))["events"].values())[0]

    unique_bbh = {}
    unique_nsbh_or_low_m2 = {}
    n_non_marginal_missing_mf = 0
    catalogs_seen = set()
    for key, ev in gwtc.get("events", {}).items():
        cat = ev.get("catalog.shortName", "")
        if "marginal" in cat.lower():
            continue
        mf = ev.get("final_mass_source")
        m1 = ev.get("mass_1_source")
        m2 = ev.get("mass_2_source")
        cname = ev.get("commonName")
        if mf is None:
            n_non_marginal_missing_mf += 1
            continue
        if cname:
            catalogs_seen.add(cat)
            rec = {
                "final_mass_source": mf,
                "mass_1_source": m1,
                "mass_2_source": m2,
                "chi_eff": ev.get("chi_eff"),
                "luminosity_distance_mpc": ev.get("luminosity_distance"),
                "catalog": cat,
            }
            if m1 is not None and m2 is not None and m1 >= 3.0 and m2 >= 3.0:
                unique_bbh[cname] = rec
            else:
                unique_nsbh_or_low_m2[cname] = rec
    masses = sorted([(v["final_mass_source"], k, v["catalog"]) for k, v in unique_bbh.items()])
    return {
        "total_gwtc_entries": len(gwtc.get("events", {})),
        "catalogs_represented": sorted(catalogs_seen),
        "non_marginal_entries_without_final_mass": n_non_marginal_missing_mf,
        "unique_bbh_m1_m2_ge_3msun": len(unique_bbh),
        "excluded_low_secondary_or_nsbh_events": sorted(unique_nsbh_or_low_m2.keys()),
        "bbh_final_mass_min_msun": masses[0][0] if masses else None,
        "bbh_final_mass_median_msun": float(np.median([x[0] for x in masses])) if masses else None,
        "bbh_final_mass_max_msun": masses[-1][0] if masses else None,
        "heaviest_bbh_event": {"name": masses[-1][1], "final_mass_msun": masses[-1][0], "catalog": masses[-1][2]} if masses else None,
        "gw150914_gwtc1_v3": {
            "final_mass_msun": gw150914_v3.get("final_mass_source"),
            "final_mass_upper": gw150914_v3.get("final_mass_source_upper"),
            "final_mass_lower": gw150914_v3.get("final_mass_source_lower"),
            "m1_msun": gw150914_v3.get("mass_1_source"),
            "m2_msun": gw150914_v3.get("mass_2_source"),
            "dist_mpc": gw150914_v3.get("luminosity_distance"),
        },
        "gw150914_gwtc21_v4": {
            "final_mass_msun": gw150914_v4.get("final_mass_source"),
            "final_mass_upper": gw150914_v4.get("final_mass_source_upper"),
            "final_mass_lower": gw150914_v4.get("final_mass_source_lower"),
            "m1_msun": gw150914_v4.get("mass_1_source"),
            "m2_msun": gw150914_v4.get("mass_2_source"),
            "dist_mpc": gw150914_v4.get("luminosity_distance"),
        },
        "gw190521": unique_bbh.get("GW190521"),
    }


def audit_black_hole(name, category, M_sun, a_star, inc_deg, angular_dist_m, source_ref, notes=""):
    rg = rg_m(M_sun)
    tg = tg_s(M_sun)
    r_plus_rg, r_minus_rg = kerr_horizons(a_star)
    r_plus_m = r_plus_rg * rg
    r_minus_m = r_minus_rg * rg
    r_s_m = 2.0 * rg
    r_isco_rg = kerr_isco_prograde(a_star)

    r_spagh_10g_m = spaghettification_radius_m(M_sun, A_SPAGH_10G)
    r_spagh_100g_m = spaghettification_radius_m(M_sun, A_SPAGH_100G)

    tidal_at_rplus_g = tidal_g_at_radius(M_sun, r_plus_m)
    tidal_at_rs_g = tidal_g_at_radius(M_sun, r_s_m)

    survives_10g = r_spagh_10g_m < r_plus_m
    survives_100g = r_spagh_100g_m < r_plus_m
    outside_horizon_10g_km = max(0.0, (r_spagh_10g_m - r_plus_m) / 1e3)

    # Exact proper times:
    #   (1) Schwarzschild (a*=0) r_s -> 0
    #   (2) Kerr equatorial K=0 (L_z=a, consistent with 2M/r^3 tidal eigenvalue): r_+ -> r_-
    #   (3) Kerr equatorial L_z=0 (K=a^2): r_+ -> r_- and r_+ -> 0
    tau_schw_rs_to_0 = proper_time_schwarzschild_s(M_sun, 2.0, 0.0)
    tau_kerr_k0_rplus_to_rminus = proper_time_kerr_k0_s(M_sun, a_star, r_plus_rg, r_minus_rg)
    tau_kerr_lz0_rplus_to_rminus = proper_time_kerr_lz0_s(M_sun, a_star, r_plus_rg, r_minus_rg)
    tau_kerr_lz0_rplus_to_0 = proper_time_kerr_lz0_s(M_sun, a_star, r_plus_rg, 0.0)

    theta_g_uas = (rg / angular_dist_m) * RAD_TO_UAS if angular_dist_m else None
    theta_shadow_schw_uas = (2.0 * math.sqrt(27.0) * theta_g_uas) if theta_g_uas else None

    return {
        "name": name,
        "category": category,
        "source_ref": source_ref,
        "notes": notes,
        "M_sun": M_sun,
        "a_star": a_star,
        "inclination_deg": inc_deg,
        "r_g_km": rg / 1e3,
        "t_g_s": tg,
        "r_schwarzschild_km": r_s_m / 1e3,
        "r_plus_rg": r_plus_rg,
        "r_plus_km": r_plus_m / 1e3,
        "r_minus_rg": r_minus_rg,
        "r_minus_km": r_minus_m / 1e3,
        "r_isco_rg": r_isco_rg,
        "theta_g_uas": theta_g_uas,
        "theta_shadow_schw_uas": theta_shadow_schw_uas,
        "tidal_at_rplus_g": tidal_at_rplus_g,
        "tidal_at_rs_g": tidal_at_rs_g,
        "r_spagh_10g_km": r_spagh_10g_m / 1e3,
        "r_spagh_10g_outside_horizon_km": outside_horizon_10g_km,
        "r_spagh_100g_km": r_spagh_100g_m / 1e3,
        "survives_horizon_10g": survives_10g,
        "survives_horizon_100g": survives_100g,
        "tau_schw_rs_to_0_s": tau_schw_rs_to_0,
        "tau_kerr_k0_rplus_to_rminus_s": tau_kerr_k0_rplus_to_rminus,
        "tau_kerr_lz0_rplus_to_rminus_s": tau_kerr_lz0_rplus_to_rminus,
        "tau_kerr_lz0_rplus_to_0_s": tau_kerr_lz0_rplus_to_0,
    }


def main():
    eht_m87_vis = analyze_eht_csv(RAW / "eht_m87_2017_095_hi_StokesI.csv", "M87*")
    eht_sgra_vis = analyze_eht_csv(RAW / "eht_sgra_2017_hi_StokesI.csv", "Sgr A*")
    gwosc = analyze_gwosc()

    # Exact critical masses where r_spagh == r_+
    # For r_+ = k * r_g, a_tidal(r_+) = 2 c^6 L / (k^3 G^2 M^2) => M_crit ~ k^(-3/2).
    # Schwarzschild (k=2) vs extremal Kerr (k=1) scales by 2^(3/2) = 2*sqrt(2)!
    m_crit_10g_schw = (C ** 3 / (2.0 * GM_SUN)) * math.sqrt(L_HUMAN / A_SPAGH_10G)
    m_crit_100g_schw = (C ** 3 / (2.0 * GM_SUN)) * math.sqrt(L_HUMAN / A_SPAGH_100G)
    m_crit_10g_ext_kerr = (2.0 * math.sqrt(2.0)) * m_crit_10g_schw

    # Read raytrace diagnostics programmatically from C binary output
    rt_diag_path = RESULTS / "raytrace_diagnostics.json"
    rt_diag = json.load(open(rt_diag_path)) if rt_diag_path.exists() else {}

    objects = [
        audit_black_hole(
            name="LIGO GW150914 (Remnant)",
            category="Observed Stellar-Mass BBH (LIGO)",
            M_sun=gwosc["gw150914_gwtc21_v4"]["final_mass_msun"],  # 61.5 M_sun (GWTC-2.1)
            a_star=0.68,  # Paired GWTC-2.1 final spin
            inc_deg=85.0,
            angular_dist_m=None,
            source_ref="GWOSC GWTC-2.1 GW150914-v4 (paired M_f=61.5 M_sun, a*=0.68; GWTC-1 v3: 63.1 M_sun, a*=0.69)",
            notes="10g spaghettification strikes 6,534 km outside the event horizon (r_spagh = 6,691.5 km vs r_+ = 157.4 km)."
        ),
        audit_black_hole(
            name="LIGO GW190521 (Remnant)",
            category="Observed Intermediate-Mass BBH (LIGO)",
            M_sun=gwosc["gw190521"]["final_mass_source"],  # 147.4 M_sun (GWTC-2.1)
            a_star=0.62,  # Paired GWTC-2.1 final spin
            inc_deg=85.0,
            angular_dist_m=None,
            source_ref="GWOSC GWTC-2.1 GW190521_030229-v4 (paired M_f=147.4 M_sun, a*=0.62)",
            notes="10g spaghettification strikes 8,567 km outside the event horizon (r_spagh = 8,955 km vs r_+ = 388.4 km)."
        ),
        audit_black_hole(
            name="EHT Sagittarius A*",
            category="Observed Milky Way SMBH (EHT + VLTI GRAVITY)",
            M_sun=4.297e6,  # Exact paired VLTI GRAVITY 2022 mass for D=8.277 kpc (EHT Paper I Table 1)
            a_star=0.90,
            inc_deg=30.0,
            angular_dist_m=8.277e3 * PC_M,
            source_ref="EHT 2022 Paper I Table 1 (arXiv:2311.08680, ring 51.8 +/- 2.3 uas; paired VLTI M=4.297e6 M_sun, D=8.277 kpc)",
            notes="Survives horizon cleanly (tidal 2.77e-4 g at r_+); 17.3 s (K=0, r_+->r_-) to 28.2 s (a*=0) inside."
        ),
        audit_black_hole(
            name="Interstellar Gargantua (Movie Visual)",
            category="Hollywood Film Compromise (Nolan / DNGR)",
            M_sun=1.0e8,
            a_star=0.60,
            inc_deg=86.56,
            angular_dist_m=None,
            source_ref="James, von Tunzelmann, Franklin & Thorne (2015), CQG 32, 065001 (pp. 24-28)",
            notes="Nolan slowed visual spin to a*=0.60 and turned OFF Doppler beaming & color shift for symmetry."
        ),
        audit_black_hole(
            name="Interstellar Gargantua (Real Physics)",
            category="Fast-Spinning Kerr (James et al. 2015 / Thorne 2014)",
            M_sun=1.0e8,
            a_star=0.999,
            inc_deg=86.56,
            angular_dist_m=None,
            source_ref="James et al. (2015) Sec. 3-4 (a*=0.999); Miller's planet 1-a* ~ 1.33e-14 from Thorne (2014) / ISCO derivation here",
            notes="Equatorial g^4 Doppler beaming >100x on approaching vs receding inner disk; inner Cauchy horizon r_- sits 44.0 s (K=0) beneath r_+."
        ),
        audit_black_hole(
            name="EHT M87* (Fiducial Spin a*=0.90)",
            category="Observed Supermassive BH (EHT)",
            M_sun=6.5e9,
            a_star=0.90,
            inc_deg=17.0,
            angular_dist_m=16.8e6 * PC_M,
            source_ref="EHT 2019 Paper VI (arXiv:1906.11243, M=6.5e9 M_sun, D=16.8 Mpc, ring 42 +/- 3 uas, i=17 deg)",
            notes="Gentle 1.21e-10 g tide at r_+; 7.26 hr (K=0, r_+->r_-), 4.01 hr (L_z=0, r_+->r_-), or 11.86 hr (a*=0, r_s->0)."
        ),
    ]

    output = {
        "audit_title": "Falling Into a Black Hole: Interstellar's Gargantua vs Real Observed Black Holes",
        "constants": {
            "c_m_s": C,
            "GM_sun_m3_s2": GM_SUN,
            "g_earth_m_s2": G_EARTH,
            "astronaut_height_m": L_HUMAN,
            "critical_mass_10g_schwarzschild_msun": m_crit_10g_schw,
            "critical_mass_100g_schwarzschild_msun": m_crit_100g_schw,
            "critical_mass_10g_extremal_kerr_msun": m_crit_10g_ext_kerr,
        },
        "primary_eht_visibility_checks": {
            "M87_star": eht_m87_vis,
            "Sgr_A_star": eht_sgra_vis,
        },
        "primary_gwosc_catalog": gwosc,
        "exact_kerr_raytrace_diagnostics": rt_diag,
        "black_holes": objects,
    }

    out_path = RESULTS / "bh_plunge_real_data_audit.json"
    with open(out_path, "w") as f:
        json.dump(output, f, indent=2)

    print(f"Critical mass (10g): Schw={m_crit_10g_schw:,.1f} M_sun | Extremal Kerr={m_crit_10g_ext_kerr:,.1f} M_sun")
    print(f"GWOSC all-catalog unique BBHs (m1,m2>=3 M_sun): {gwosc['unique_bbh_m1_m2_ge_3msun']} "
          f"(range {gwosc['bbh_final_mass_min_msun']}-{gwosc['bbh_final_mass_max_msun']} M_sun, heaviest={gwosc['heaviest_bbh_event']})")
    for b in objects:
        print(f"  {b['name']:36s} | tide={b['tidal_at_rplus_g']:.2e} g | out_r+={b['r_spagh_10g_outside_horizon_km']:7.1f} km | "
              f"Schw={b['tau_schw_rs_to_0_s']:.4g}s | K=0(r+->r-)={b['tau_kerr_k0_rplus_to_rminus_s']:.4g}s | "
              f"Lz=0(r+->0)={b['tau_kerr_lz0_rplus_to_0_s']:.4g}s")


if __name__ == "__main__":
    main()
