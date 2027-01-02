#!/usr/bin/env python3
"""
Phase 6:
  1. Quick vetting of the 3 borderline positive-skew high-chi2 IR-excess WDs
     (1249384550225817856, 4418372534027715968, 3150708057532318208).
  2. Blind Gaia DR3 high-variability white dwarf query (NO AllWISE pre-cut!)
     to catch post-2010 planetary disruptions or AllWISE-faint debris WDs.
"""

import io
import os
import time
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import requests

OUTDIR = "/tmp/cosmic-hunt-5-wd-debris"
GAIA_ASYNC = "https://gea.esac.esa.int/tap-server/tap/async"


def run_gaia_async(adql: str, poll_timeout: int = 240) -> pd.DataFrame:
    for attempt in range(4):
        resp = requests.post(
            GAIA_ASYNC,
            data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "PHASE": "RUN", "QUERY": adql},
            allow_redirects=False,
            timeout=30,
        )
        if resp.status_code in (303, 302, 200):
            job_url = resp.headers.get("Location")
            if not job_url and resp.status_code == 200:
                root = ET.fromstring(resp.text)
                for el in root.iter():
                    if el.tag.endswith("jobId"):
                        job_url = f"{GAIA_ASYNC}/{el.text.strip()}"
                        break
            if job_url:
                print(f"  Submitted async job: {job_url}")
                break
        time.sleep(3 * (attempt + 1))
    else:
        raise RuntimeError("Failed to submit Gaia async TAP job")

    t0 = time.time()
    while time.time() - t0 < poll_timeout:
        phase = requests.get(f"{job_url}/phase", timeout=20).text.strip()
        if phase == "COMPLETED":
            break
        if phase in ("ERROR", "ABORTED"):
            err = requests.get(f"{job_url}/error", timeout=20).text
            raise RuntimeError(f"Gaia async job {phase}: {err[:400]}")
        time.sleep(2.5)
    res = requests.get(f"{job_url}/results/result", timeout=60)
    res.raise_for_status()
    return pd.read_csv(io.StringIO(res.text.strip()), dtype={"source_id": str})


def main():
    # Query top 100 clean Gaia DR3 WDs (M_G > 5.0*(BP-RP) + 10.5 to sit squarely on WD cooling track,
    # G < 18.0, RUWE < 1.3, Dec > -28) ranked by Gaia photometric excess scatter
    adql = """
    SELECT TOP 100
      source_id, ra, dec, parallax, parallax_over_error,
      pmra, pmdec, phot_g_mean_mag, bp_rp, ruwe,
      phot_g_n_obs, phot_g_mean_flux_over_error,
      phot_g_mean_mag + 5 * LOG10(parallax / 1000.0) + 5 AS mg,
      SQRT(phot_g_n_obs) / phot_g_mean_flux_over_error AS gaia_scatter
    FROM gaiadr3.gaia_source
    WHERE dec > -28.0
      AND phot_g_mean_mag BETWEEN 14.0 AND 18.0
      AND parallax > 2.0
      AND parallax_over_error > 10.0
      AND ruwe < 1.3
      AND bp_rp BETWEEN -0.5 AND 0.55
      AND (phot_g_mean_mag + 5 * LOG10(parallax / 1000.0) + 5) > (5.0 * bp_rp + 10.5)
      AND (phot_g_mean_mag + 5 * LOG10(parallax / 1000.0) + 5) < 15.5
      AND phot_g_n_obs > 100
      AND (SQRT(phot_g_n_obs) / phot_g_mean_flux_over_error) > 0.045
    ORDER BY gaia_scatter DESC
    """
    print("Querying top 100 photometrically variable clean Gaia DR3 white dwarfs (no AllWISE cut)...")
    df = run_gaia_async(adql)
    print(f"Retrieved {len(df)} high-variability clean Gaia DR3 white dwarfs!")
    out_csv = os.path.join(OUTDIR, "gaia_highvar_wds.csv")
    df.to_csv(out_csv, index=False)
    print(f"Saved to {out_csv}")
    # Check overlap with known debris WDs
    known = {
        "3796414192429498880": "WD 1145+017",
        "5161807767825277184": "ZTF J0328-1219",
        "817461778282929664": "ZTF J0923+4236",
    }
    for sid, name in known.items():
        if sid in set(df["source_id"]):
            print(f"  Recovered known debris WD: {name} ({sid})")
    print(df[["source_id", "ra", "dec", "phot_g_mean_mag", "bp_rp", "mg", "gaia_scatter"]].head(15).to_string(index=False))


if __name__ == "__main__":
    main()
