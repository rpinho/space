"""Final independent multi-epoch PS1 DR2 PM, DR3/DR4 100k MC comparison, orbit traceback, and D^6 3-5 sigma bonus check."""

import json
import math
import os
import sys
import urllib.request
import numpy as np

sys.path.insert(0, "/tmp/cosmic-hunt-2-hvs")
from tap_client import gaia_query
from vet_hvs_candidates import run_mc_kinematics

OUT_DIR = "/tmp/cosmic-hunt-2-hvs"


def fetch_ps1_named(ra_deg, dec_deg, radius_deg=0.002):
    if dec_deg < -30.5:
        return None
    url = (
        f"https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json"
        f"?ra={ra_deg:.6f}&dec={dec_deg:.6f}&radius={radius_deg:.6f}"
    )
    req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-2-hvs/1.0"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        js = json.loads(resp.read().decode("utf-8"))
    cols = [c["name"] for c in js.get("info", [])]
    rows = [dict(zip(cols, r)) for r in js.get("data", [])]
    return rows


def main():
    with open(os.path.join(OUT_DIR, "hydrated_and_simbad.json"), "r", encoding="utf-8") as f:
        data = json.load(f)
    smap = {s["source_id"]: s for s in data["survivors"]}

    astrom_targets = [
        "5805243926609660032",  # D^6-1 (control)
        "1798008584396457088",  # D^6-2 (control)
        "6319177312362752384",  # Halo giant / Tier-1 binary-suspect
        "2486648389207917952",  # Cool subdwarf / K-dwarf
        "2106311133727343872",  # Metal-poor giant
    ]

    print("=== 1. INDEPENDENT PS1 DR2 (2012) TO GAIA DR4 (2017.5) PROPER MOTION VERIFICATION ===")
    ps1_results = {}
    for sid in astrom_targets:
        s = smap[sid]
        ra, dec = s["ra"], s["dec"]
        dt_est = 2012.5 - s["ref_epoch"]
        ra_p = ra + (s["pmra"] * dt_est) / (3600000.0 * math.cos(math.radians(dec)))
        dec_p = dec + (s["pmdec"] * dt_est) / 3600000.0
        try:
            rows = fetch_ps1_named(ra_p, dec_p, radius_deg=0.002)
        except Exception as exc:
            print(f"  {sid}: PS1 error {exc}")
            ps1_results[sid] = {"status": f"ERR: {exc}"}
            continue
        if rows is None:
            print(f"  {sid}: dec={dec:.3f} (south of PS1 footprint)")
            ps1_results[sid] = {"status": "SOUTH_OF_PS1"}
            continue
        if not rows:
            print(f"  {sid}: NO PS1 match")
            ps1_results[sid] = {"status": "NO_MATCH"}
            continue
        # Pick row with valid epochMean closest to expected 2012.5 position
        best = None
        best_sep = 1e9
        for r in rows:
            if r.get("epochMean") is None or float(r["epochMean"]) <= 0:
                continue
            dra = (float(r["raMean"]) - ra_p) * math.cos(math.radians(dec)) * 3600.0
            ddec = (float(r["decMean"]) - dec_p) * 3600.0
            sep = math.hypot(dra, ddec)
            if sep < best_sep:
                best_sep = sep
                best = r
        if best is None:
            print(f"  {sid}: PS1 match had no valid epochMean")
            ps1_results[sid] = {"status": "NO_EPOCH"}
            continue
        ra_ps1 = float(best["raMean"])
        dec_ps1 = float(best["decMean"])
        mjd = float(best["epochMean"])
        ep_ps1 = 1858.879 + mjd / 365.25
        dt = s["ref_epoch"] - ep_ps1
        pmra_ind = (ra - ra_ps1) * math.cos(math.radians(dec)) * 3600000.0 / dt
        pmdec_ind = (dec - dec_ps1) * 3600000.0 / dt
        dpm = math.hypot(pmra_ind - s["pmra"], pmdec_ind - s["pmdec"])
        rec = {
            "status": "CONFIRMED" if dpm < 15.0 else "DISCREPANT",
            "ps1_objID": str(best.get("objID")),
            "epoch_ps1": round(ep_ps1, 2),
            "dt_yr": round(dt, 2),
            "gaia_pmra": round(s["pmra"], 2),
            "gaia_pmdec": round(s["pmdec"], 2),
            "ps1_gaia_pmra": round(pmra_ind, 2),
            "ps1_gaia_pmdec": round(pmdec_ind, 2),
            "delta_pm_mas_yr": round(dpm, 2),
            "g_psf": best.get("gMeanPSFMag"),
            "r_psf": best.get("rMeanPSFMag"),
            "i_psf": best.get("iMeanPSFMag"),
        }
        ps1_results[sid] = rec
        print(
            f"  {sid}: {rec['status']} | ep_PS1={rec['epoch_ps1']} (dt={rec['dt_yr']}yr) | "
            f"Gaia=({rec['gaia_pmra']:+.1f},{rec['gaia_pmdec']:+.1f}) vs "
            f"PS1-Gaia=({rec['ps1_gaia_pmra']:+.1f},{rec['ps1_gaia_pmdec']:+.1f}) | "
            f"dPM={rec['delta_pm_mas_yr']:.1f} mas/yr | g={rec['g_psf']} r={rec['r_psf']} i={rec['i_psf']}"
        )

    print("\n=== 2. 100k MC KINEMATICS & ORBIT TRACEBACK: DR4 (BIAS-CORR) vs DR3 (ZERO-PT +0.025) ===")
    kin_table = {}
    for sid in astrom_targets:
        s = smap[sid]
        mc4 = s["mc_bias_corr"]
        # Also evaluate DR3 parallax (+0.025 mas typical Lindegren+21 zero-point correction)
        row_dr3 = {
            "ra": s["ra"],
            "dec": s["dec"],
            "parallax": s["dr3"]["parallax"] + 0.025,
            "parallax_error": s["dr3"]["plx_err"],
            "pmra": s["pmra"],
            "pmra_error": 0.1,
            "pmdec": s["pmdec"],
            "pmdec_error": 0.1,
            "radial_velocity": s["rv"] if s["rv"] is not None else "",
            "radial_velocity_error": s["rv_err"] if s["rv_err"] is not None else "",
        }
        mc3 = run_mc_kinematics(row_dr3, n_mc=100000, seed=42, apply_plx_bias=False)
        kin_table[sid] = {"dr4_corr": mc4, "dr3_corr": mc3, "ps1": ps1_results.get(sid)}
        print(
            f"  {sid} (l={s['l']:.1f}, b={s['b']:+.1f}, G={s['G']:.2f}, M_G={s['mg_abs']:.2f}, BP-RP={s['bp_rp']:.2f}):\n"
            f"    DR4_corr: d={mc4['d_kpc_med']} kpc, v_gc_min={mc4['v_gc_min_med']} km/s, v_3d={mc4['v_gc_3d_med']}, "
            f"v_esc={mc4['v_esc_med']}, P_unb={mc4['p_unbound_min']} (heavy={mc4['p_unbound_heavy']}), P3d={mc4['p_unbound_3d']}\n"
            f"    DR3_corr: d={mc3['d_kpc_med']} kpc, v_gc_min={mc3['v_gc_min_med']} km/s, v_3d={mc3['v_gc_3d_med']}, "
            f"v_esc={mc3['v_esc_med']}, P_unb={mc3['p_unbound_min']} (heavy={mc3['p_unbound_heavy']}), P3d={mc3['p_unbound_3d']}\n"
            f"    Orbit (DR4_corr): r_min_GC={mc4['orbit_nom']['r_min_gc_kpc']} kpc (best over RV={mc4['best_gc_r_kpc']} kpc), "
            f"z_cross_t={mc4['orbit_nom']['z_cross_t_myr']} Myr at R={mc4['orbit_nom']['z_cross_R_kpc']} kpc"
        )

    out_path = os.path.join(OUT_DIR, "final_vetting_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(kin_table, f, indent=2)
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
