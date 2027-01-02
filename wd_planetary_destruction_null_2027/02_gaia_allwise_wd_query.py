#!/usr/bin/env python3
"""
Phase 2: All-Sky Gaia DR3 White Dwarf x AllWISE Mid-IR Excess Cross-Match
Uses Gaia ESA ASYNC TAP (/tap-server/tap/async) to avoid sync-queue 503 limits.
Queries Gaia DR3 white dwarfs in the ZTF footprint (Dec > -28 deg, G < 18.5,
RUWE < 1.4, parallax_over_error > 5, M_G > 5.0*(BP-RP) + 9.8, BP-RP in [-0.6, 0.65])
cross-matched to AllWISE (angular_distance < 2.5 arcsec) with significant warm
mid-IR excess: (G - W1) > 0.9*(BP-RP) + 0.25 AND (W1 - W2) >= 0.25.
"""

import io
import os
import time
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import requests

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
os.makedirs(OUTDIR, exist_ok=True)
GAIA_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"


def run_gaia_async(adql: str, poll_timeout: int = 240) -> pd.DataFrame:
    # 1. Submit async job with PHASE=RUN
    for attempt in range(4):
        resp = requests.post(
            GAIA_ASYNC,
            data={
                "REQUEST": "doQuery",
                "LANG": "ADQL",
                "FORMAT": "csv",
                "PHASE": "RUN",
                "QUERY": adql,
            },
            allow_redirects=False,
            timeout=30,
        )
        if resp.status_code in (303, 302, 200):
            job_url = resp.headers.get("Location")
            if not job_url and resp.status_code == 200:
                # Parse jobId from XML
                root = ET.fromstring(resp.text)
                for el in root.iter():
                    if el.tag.endswith("jobId"):
                        job_url = f"{GAIA_ASYNC}/{el.text.strip()}"
                        break
            if job_url:
                print(f"  Submitted async job: {job_url}")
                break
        print(f"  Submit attempt {attempt+1}: status={resp.status_code} {resp.text[:200]}")
        time.sleep(3 * (attempt + 1))
    else:
        raise RuntimeError("Failed to submit Gaia async TAP job")

    # 2. Poll phase
    t0 = time.time()
    while time.time() - t0 < poll_timeout:
        r = requests.get(f"{job_url}/phase", timeout=20)
        phase = r.text.strip()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            err = requests.get(f"{job_url}/error", timeout=20).text
            raise RuntimeError(f"Gaia async job {phase}: {err[:500]}")
        time.sleep(2.5)
    else:
        raise TimeoutError(f"Gaia async job timed out after {poll_timeout}s")

    # 3. Fetch CSV result
    res = requests.get(f"{job_url}/results/result", timeout=60)
    res.raise_for_status()
    return pd.read_csv(io.StringIO(res.text.strip()))


def main():
    adql = """
    SELECT TOP 2500
      g.source_id, g.ra, g.dec, g.parallax, g.parallax_over_error,
      g.pmra, g.pmdec, g.phot_g_mean_mag, g.bp_rp, g.ruwe,
      g.phot_g_n_obs, g.phot_g_mean_flux_over_error,
      g.phot_g_mean_mag + 5 * LOG10(g.parallax / 1000.0) + 5 AS mg,
      x.angular_distance, x.original_ext_source_id AS allwise_id,
      w.w1mpro, w.w1mpro_error, w.w2mpro, w.w2mpro_error,
      w.w3mpro, w.w3mpro_error, w.cc_flags, w.ext_flag,
      (g.phot_g_mean_mag - w.w1mpro) AS g_minus_w1,
      (w.w1mpro - w.w2mpro) AS w1_minus_w2
    FROM gaiadr3.gaia_source AS g
    JOIN gaiadr3.allwise_best_neighbour AS x ON g.source_id = x.source_id
    JOIN gaiadr1.allwise_original_valid AS w ON x.allwise_oid = w.allwise_oid
    WHERE g.dec > -28.0
      AND g.phot_g_mean_mag < 18.5
      AND g.parallax > 1.0
      AND g.parallax_over_error > 5.0
      AND g.ruwe < 1.4
      AND g.bp_rp BETWEEN -0.6 AND 0.65
      AND (g.phot_g_mean_mag + 5 * LOG10(g.parallax / 1000.0) + 5) > (5.0 * g.bp_rp + 9.8)
      AND (g.phot_g_mean_mag + 5 * LOG10(g.parallax / 1000.0) + 5) < 16.5
      AND x.angular_distance < 2.5
      AND w.w1mpro IS NOT NULL AND w.w2mpro IS NOT NULL
      AND w.w1mpro_error < 0.22
      AND w.w2mpro_error < 0.35
      AND (g.phot_g_mean_mag - w.w1mpro) > (0.9 * g.bp_rp + 0.25)
      AND (w.w1mpro - w.w2mpro) >= 0.25
    ORDER BY w1_minus_w2 DESC
    """
    print("Submitting all-sky Gaia DR3 x AllWISE IR-excess white dwarf query (async)...")
    df = run_gaia_async(adql)
    print(f"Retrieved {len(df)} IR-excess Gaia DR3 white dwarfs!")
    if not df.empty:
        df["gaia_excess_scatter"] = np.sqrt(df["phot_g_n_obs"]) / df["phot_g_mean_flux_over_error"]
        for name, sid in [("WD 1145+017", 3796414192429498880), ("ZTF J0328-1219", 5161807767825276928)]:
            hit = df[df["source_id"] == sid]
            print(f"  Positive control {name}: {'RECOVERED IN BLIND QUERY!' if not hit.empty else 'not in sample'}")
        df["cc_clean"] = df["cc_flags"].astype(str).str.startswith("00")
        print(f"  Clean cc_flags ('00*'): {int(df['cc_clean'].sum())} / {len(df)}")
        print(f"  Point-source ext_flag==0: {int((df['ext_flag'] == 0).sum())} / {len(df)}")
        out_csv = os.path.join(OUTDIR, "gaia_allwise_wd_excess.csv")
        df.to_csv(out_csv, index=False)
        print(f"Saved to {out_csv}")
        clean = df[df["cc_clean"] & (df["ext_flag"] == 0)].sort_values("gaia_excess_scatter", ascending=False)
        cols = ["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "mg", "g_minus_w1", "w1_minus_w2", "gaia_excess_scatter"]
        print("\nTop 20 by Gaia photometric scatter among clean IR-excess WDs:")
        print(clean[cols].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
