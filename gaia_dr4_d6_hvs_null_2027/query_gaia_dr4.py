"""Checkpointed two-stage indexed scan of ESA Gaia DR4 TAP for hypervelocity D^6 WDs and unbound luminous HVSs."""

import csv
import math
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
import numpy as np

sys.path.insert(0, "/tmp/cosmic-hunt-2-hvs")
from tap_client import gaia_query

OUT_DIR = "/tmp/cosmic-hunt-2-hvs"
SLICE_DIR = os.path.join(OUT_DIR, "slices")
os.makedirs(SLICE_DIR, exist_ok=True)

R_EQ_TO_GAL = np.array(
    [
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
    ],
    dtype=np.float64,
)
V_SUN_KMS = np.array([11.1, 248.0, 7.25], dtype=np.float64)

FAST_COLS = """
    source_id, ra, dec, parallax, parallax_error, parallax_over_error,
    pm, pmra, pmdec, ruwe,
    astrometric_excess_noise, ipd_frac_multi_peak, visibility_periods_used,
    phot_g_mean_mag, bp_rp, radial_velocity, radial_velocity_error,
    4.74047 * pm / parallax AS v_tan_kms,
    phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0 AS mg_abs
"""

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
    radial_velocity, radial_velocity_error,
    teff, logg, distance_gspphot, ebpminrp,
    classprob_dsc_combmod_star, classprob_dsc_combmod_quasar, classprob_dsc_combmod_galaxy,
    4.74047 * pm / parallax AS v_tan_kms,
    phot_g_mean_mag + 5.0 * LOG10(parallax) - 10.0 AS mg_abs
"""

QUALITY_FAST = """
    parallax > 0
    AND parallax_over_error > 5.0
    AND ruwe < 1.4
    AND astrometric_excess_noise < 1.0
    AND ipd_frac_multi_peak <= 2
"""

SLICES = [
    ("pm_400_plus", "pm >= 400.0 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_250_400", "pm >= 250.0 AND pm < 400.0 AND parallax < 3.2 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_160_250", "pm >= 160.0 AND pm < 250.0 AND parallax < 2.0 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_110_160", "pm >= 110.0 AND pm < 160.0 AND parallax < 1.3 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_75_110", "pm >= 75.0 AND pm < 110.0 AND parallax < 0.88 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_50_75", "pm >= 50.0 AND pm < 75.0 AND parallax < 0.60 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_32_50", "pm >= 32.0 AND pm < 50.0 AND parallax < 0.40 AND 4.74047 * pm / parallax > 600.0"),
    ("pm_18_32", "pm >= 18.0 AND pm < 32.0 AND parallax < 0.26 AND 4.74047 * pm / parallax > 600.0"),
    (
        "rv_pos_600",
        "radial_velocity > 600.0 AND radial_velocity_error < 20.0 AND rv_nb_transits >= 5 AND rv_expected_sig_to_noise > 5.0 AND SQRT(POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2)) > 800.0",
    ),
    (
        "rv_neg_600",
        "radial_velocity < -600.0 AND radial_velocity_error < 20.0 AND rv_nb_transits >= 5 AND rv_expected_sig_to_noise > 5.0 AND SQRT(POWER(4.74047 * pm / parallax, 2) + POWER(radial_velocity, 2)) > 800.0",
    ),
]


def quick_vgc(ra_deg, dec_deg, plx, pmra, pmdec, rv=None):
    """Exact nominal Galactocentric v_gc_min (RV-independent) and v_gc_3d (if RV given)."""
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    r_hat = R_EQ_TO_GAL @ np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
    e_ra = R_EQ_TO_GAL @ np.array([-math.sin(ra), math.cos(ra), 0.0])
    e_dec = R_EQ_TO_GAL @ np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])
    d = 1.0 / plx
    v_no_rv = V_SUN_KMS + (4.74047 * pmra * d) * e_ra + (4.74047 * pmdec * d) * e_dec
    v_perp = v_no_rv - float(np.dot(v_no_rv, r_hat)) * r_hat
    v_min = float(np.linalg.norm(v_perp))
    v_3d = float(np.linalg.norm(v_no_rv + rv * r_hat)) if rv is not None else None
    return v_min, v_3d


def run_slice(name, cond):
    cache_path = os.path.join(SLICE_DIR, f"{name}.csv")
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 0:
        with open(cache_path, "r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        print(f"  [CACHE] {name}: {len(rows)} rows", flush=True)
        return name, rows

    q = f"SELECT {FAST_COLS} FROM gaiadr4.gaia_source WHERE {QUALITY_FAST} AND {cond}"
    for attempt in range(3):
        t0 = time.time()
        try:
            rows = gaia_query(q, prefer_async=True, timeout=120)
            if rows:
                with open(cache_path, "w", newline="", encoding="utf-8") as f:
                    writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                    writer.writeheader()
                    writer.writerows(rows)
            else:
                with open(cache_path, "w", encoding="utf-8") as f:
                    f.write("source_id\n")
            print(f"  [OK] {name}: {len(rows)} rows in {time.time()-t0:.1f}s", flush=True)
            return name, rows
        except Exception as exc:
            print(f"  [RETRY {attempt+1}] {name}: {str(exc)[:180]}", flush=True)
            time.sleep(5 * (attempt + 1))
    print(f"  [FAIL] {name}", flush=True)
    return name, []


def fetch_full_details(source_ids):
    all_full = []
    chunk_size = 200
    for i in range(0, len(source_ids), chunk_size):
        chunk = source_ids[i : i + chunk_size]
        id_list = ",".join(str(x) for x in chunk)
        q = f"SELECT {FULL_COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({id_list})"
        rows = gaia_query(q, prefer_async=True, timeout=90)
        all_full.extend(rows)
    return all_full


def main():
    slice_map = {}
    fast_rows = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_slice, n, c) for n, c in SLICES]
        for fut in futs:
            name, rows = fut.result()
            for r in rows:
                sid = r.get("source_id", "")
                if sid and sid not in slice_map:
                    slice_map[sid] = name
                    fast_rows.append(r)

    print(f"Stage 1 complete: {len(fast_rows)} unique raw hits across all slices.", flush=True)

    # Pre-filter in Galactocentric frame before Stage 2 hydration:
    # Keep ALL D^6 / WD locus candidates (M_G > 6, bp_rp < 1.5, vis >= 12)
    # Keep ALL genuinely unbound (v_gc_min > 550 or v_gc_3d > 600) luminous HVSs & high-RV stars
    selected_ids = []
    cat_map = {}
    for r in fast_rows:
        sid = r["source_id"]
        vis = int(float(r.get("visibility_periods_used") or 0))
        if vis < 12:
            continue
        mg = float(r["mg_abs"])
        bprp_s = r.get("bp_rp", "")
        bprp = float(bprp_s) if bprp_s != "" else None
        rv_s = r.get("radial_velocity", "")
        rv = float(rv_s) if rv_s != "" else None
        v_min, v_3d = quick_vgc(
            float(r["ra"]), float(r["dec"]), float(r["parallax"]),
            float(r["pmra"]), float(r["pmdec"]), rv,
        )
        is_d6 = mg > 6.0 and (bprp is None or bprp < 1.5)
        is_unbound = v_min > 550.0 or (v_3d is not None and v_3d > 600.0)
        if is_d6:
            cat = "D6_WD"
        elif is_unbound and slice_map[sid].startswith("rv_"):
            cat = "HIGH_RV_3D"
        elif is_unbound and mg <= 6.0:
            cat = "LUMINOUS_HVS"
        elif v_min > 650.0:
            cat = "EXTREME_OTHER"
        else:
            continue
        selected_ids.append(sid)
        cat_map[sid] = cat

    print(f"Selected {len(selected_ids)} priority candidates for Stage 2 full DR4 hydration.", flush=True)
    if not selected_ids:
        return

    full_rows = fetch_full_details(selected_ids)
    clean_rows = []
    for r in full_rows:
        sid = r["source_id"]
        ex_s = r.get("bp_rp_excess_factor", "")
        bprp_s = r.get("bp_rp", "")
        if ex_s != "" and bprp_s != "":
            ex = float(ex_s)
            bprp = float(bprp_s)
            if ex > max(1.55, 1.3 + 0.06 * bprp * bprp):
                continue
        r["search_slice"] = slice_map.get(sid, "")
        r["search_category"] = cat_map.get(sid, "")
        clean_rows.append(r)

    clean_rows.sort(key=lambda r: float(r.get("v_tan_kms") or 0.0), reverse=True)
    out_path = os.path.join(OUT_DIR, "gaia_dr4_raw_candidates.csv")
    if clean_rows:
        with open(out_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(clean_rows[0].keys()))
            writer.writeheader()
            writer.writerows(clean_rows)
    print(f"Saved {len(clean_rows)} clean Gaia DR4 candidates -> {out_path}", flush=True)
    for cat in ("D6_WD", "LUMINOUS_HVS", "HIGH_RV_3D", "EXTREME_OTHER"):
        n = sum(1 for r in clean_rows if r["search_category"] == cat)
        print(f"  {cat}: {n}")


if __name__ == "__main__":
    main()
