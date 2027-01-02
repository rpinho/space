#!/usr/bin/env python3
"""
Fetch live public astronomical catalogs for Search G2 (Star-Engineering / Star-Lifting /
Shkadov & Caplan Thrusters) within 50 pc:
  1. ESA Gaia DR4 (async TAP): <50 pc FGK main-sequence stars, 66-month astrometric
     accelerations (nss_acceleration_astro), two-body orbits (nss_two_body_orbit),
     and Gaia DR4 exoplanet candidates (gaia_exoplanet_candidates).
  2. NOIRLab Data Lab (sync TAP): <50 pc FGK main-sequence stars joined to AllWISE
     (2010), CatWISE2020 (2014-2018 NEOWISE-R coadd), and Gaia DR3 GSP-Spec chemistry
     (astrophysical_parameters) for mid-IR excess, secular W1/W2 dimming/brightening,
     and refractory-element abundance anomalies.
"""

from __future__ import annotations

import concurrent.futures
import time
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent
RAW_DIR = ROOT / "raw_sources"
RAW_DIR.mkdir(parents=True, exist_ok=True)

ESA_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"
NOIRLAB_SYNC = "https://datalab.noirlab.edu/tap/sync"


def run_esa_async(name: str, query: str, out_path: Path, max_wait: int = 120) -> str:
    if out_path.exists() and out_path.stat().st_size > 200:
        return f"{name}: cached ({out_path.stat().st_size} B)"
    r = requests.post(
        ESA_ASYNC,
        data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": query},
        timeout=30,
        allow_redirects=False,
    )
    if r.status_code not in (200, 303):
        raise RuntimeError(f"{name} submit failed: {r.status_code} {r.text[:200]}")
    job_url = r.headers["Location"]
    t0 = time.time()
    while time.time() - t0 < max_wait:
        pr = requests.get(job_url + "/phase", timeout=20)
        phase = pr.text.strip()
        if phase == "COMPLETED":
            res = requests.get(job_url + "/results/result", timeout=60)
            res.raise_for_status()
            out_path.write_bytes(res.content)
            n_lines = res.text.count("\n")
            return f"{name}: OK ({n_lines} lines, {len(res.content)} B)"
        if phase in ("ERROR", "ABORTED"):
            err = requests.get(job_url + "/error", timeout=15).text[:300]
            raise RuntimeError(f"{name} job {phase}: {err}")
        time.sleep(2.5)
    raise TimeoutError(f"{name} timed out after {max_wait}s")


def run_noirlab_sync(name: str, query: str, out_path: Path, timeout: int = 60) -> str:
    if out_path.exists() and out_path.stat().st_size > 200:
        return f"{name}: cached ({out_path.stat().st_size} B)"
    r = requests.get(
        NOIRLAB_SYNC,
        params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
        timeout=timeout,
    )
    r.raise_for_status()
    out_path.write_bytes(r.content)
    n_lines = r.text.count("\n")
    return f"{name}: OK ({n_lines} lines, {len(r.content)} B)"


# FGK main-sequence selection within 50 pc:
# parallax > 20 mas (d < 50 pc), parallax_over_error > 10, 0.5 <= bp_rp <= 1.5,
# M_G = phot_g_mean_mag + 5*log10(parallax/100) between 2.5 and 8.5.
Q_DR4_MS = """
SELECT
  source_id, ra, dec, parallax, parallax_error,
  pmra, pmra_error, pmdec, pmdec_error,
  radial_velocity, radial_velocity_error,
  ruwe, phot_g_mean_mag, bp_rp,
  non_single_star, phot_variable_flag,
  astrometric_excess_noise, ipd_frac_multi_peak
FROM gaiadr4.gaia_source
WHERE parallax > 20.0
  AND parallax_over_error > 10.0
  AND bp_rp BETWEEN 0.5 AND 1.5
  AND (phot_g_mean_mag + 5.0 * LOG10(parallax / 100.0)) BETWEEN 2.5 AND 8.5
"""

Q_DR4_ACCEL = """
SELECT
  a.source_id, a.solution_type, a.ruwe AS accel_ruwe,
  a.acceleration_ra, a.acceleration_ra_error,
  a.acceleration_dec, a.acceleration_dec_error,
  a.derivative_acceleration_ra, a.derivative_acceleration_dec,
  g.parallax, g.ruwe AS base_ruwe, g.phot_g_mean_mag, g.bp_rp,
  g.pmra, g.pmdec, g.radial_velocity, g.non_single_star
FROM gaiadr4.nss_acceleration_astro AS a
JOIN gaiadr4.gaia_source AS g ON a.source_id = g.source_id
WHERE g.parallax > 20.0
  AND g.parallax_over_error > 10.0
  AND g.bp_rp BETWEEN 0.5 AND 1.5
  AND (g.phot_g_mean_mag + 5.0 * LOG10(g.parallax / 100.0)) BETWEEN 2.5 AND 8.5
"""

Q_DR4_EXO = """
SELECT
  e.source_id, g.ra, g.dec, g.parallax, g.ruwe, g.phot_g_mean_mag, g.bp_rp
FROM gaiadr4.gaia_exoplanet_candidates AS e
JOIN gaiadr4.gaia_source AS g ON e.source_id = g.source_id
WHERE g.parallax > 20.0
"""

Q_NOIRLAB_WISE = """
SELECT
  g.source_id, g.ra, g.dec, g.parallax, g.parallax_over_error,
  g.pmra, g.pmdec, g.radial_velocity, g.ruwe,
  g.phot_g_mean_mag, g.bp_rp, g.non_single_star,
  w.w1mpro, w.w1sigmpro, w.w2mpro, w.w2sigmpro,
  w.w3mpro, w.w3sigmpro, w.w4mpro, w.w4sigmpro,
  w.cc_flags, w.ext_flg, w.ph_qual,
  c.w1mpro_pm AS cw_w1, c.w1sigmpro_pm AS cw_w1err,
  c.w2mpro_pm AS cw_w2, c.w2sigmpro_pm AS cw_w2err,
  c.ab_flags AS cw_ab_flags
FROM gaia_dr3.gaia_source AS g
JOIN gaia_dr3.x1p5__gaia_source__allwise__source AS xw ON g.source_id = xw.id1
JOIN allwise.source AS w ON xw.id2 = w.source_id
LEFT JOIN gaia_dr3.x1p5__gaia_source__catwise2020__main AS xc ON g.source_id = xc.id1
LEFT JOIN catwise2020.main AS c ON xc.id2 = c.source_id
WHERE g.parallax > 20.0
  AND g.parallax_over_error > 10.0
  AND g.bp_rp BETWEEN 0.5 AND 1.5
  AND (g.phot_g_mean_mag + 5.0 * LOG10(g.parallax / 100.0)) BETWEEN 2.5 AND 8.5
"""

Q_NOIRLAB_CHEM = """
SELECT
  g.source_id, g.ra, g.dec, g.parallax, g.pmra, g.pmdec,
  g.radial_velocity, g.ruwe, g.phot_g_mean_mag, g.bp_rp, g.non_single_star,
  ap.teff_gspspec, ap.logg_gspspec, ap.mh_gspspec, ap.alphafe_gspspec,
  ap.fem_gspspec, ap.mgfe_gspspec, ap.sife_gspspec, ap.cafe_gspspec,
  ap.tife_gspspec, ap.crfe_gspspec, ap.nife_gspspec, ap.age_flame,
  ap.flags_gspspec
FROM gaia_dr3.gaia_source AS g
JOIN gaia_dr3.astrophysical_parameters AS ap ON g.source_id = ap.source_id
WHERE g.parallax > 20.0
  AND g.parallax_over_error > 10.0
  AND g.bp_rp BETWEEN 0.5 AND 1.5
  AND (g.phot_g_mean_mag + 5.0 * LOG10(g.parallax / 100.0)) BETWEEN 2.5 AND 8.5
  AND ap.mh_gspspec IS NOT NULL
"""


def main() -> None:
    tasks = [
        ("dr4_ms", run_esa_async, ("dr4_ms", Q_DR4_MS, RAW_DIR / "gaiadr4_50pc_ms.csv")),
        ("dr4_accel", run_esa_async, ("dr4_accel", Q_DR4_ACCEL, RAW_DIR / "gaiadr4_50pc_accel.csv")),
        ("dr4_exo", run_esa_async, ("dr4_exo", Q_DR4_EXO, RAW_DIR / "gaiadr4_50pc_exoplanets.csv")),
        ("noirlab_wise", run_noirlab_sync, ("noirlab_wise", Q_NOIRLAB_WISE, RAW_DIR / "noirlab_50pc_wise.csv")),
        ("noirlab_chem", run_noirlab_sync, ("noirlab_chem", Q_NOIRLAB_CHEM, RAW_DIR / "noirlab_50pc_chem.csv")),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as ex:
        futs = {ex.submit(fn, *args): name for name, fn, args in tasks}
        for fut in concurrent.futures.as_completed(futs):
            name = futs[fut]
            try:
                print(fut.result())
            except Exception as exc:
                print(f"{name}: ERROR {exc}")


if __name__ == "__main__":
    main()
