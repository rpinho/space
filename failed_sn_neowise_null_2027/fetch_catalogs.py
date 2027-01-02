#!/opt/homebrew/bin/python3
"""Fast Gaia DR3 luminous supergiant catalog builder for LMC, SMC, M31, and M33."""
import csv
import io
import json
import os
import time
import urllib.parse
import urllib.request

OUTDIR = "/tmp/cosmic-hunt-4-failed-sn/catalogs"
os.makedirs(OUTDIR, exist_ok=True)


def gaia_tap(adql, timeout=60, retries=4):
    url = "https://gea.esac.esa.int/tap-server/tap/sync?" + urllib.parse.urlencode({
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql,
    })
    req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-4/1.0"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                text = resp.read().decode("utf-8", errors="replace")
            return list(csv.DictReader(io.StringIO(text)))
        except Exception as exc:
            if attempt == retries - 1:
                raise
            print(f"  Retry {attempt+1}/{retries} after {exc}...", flush=True)
            time.sleep(2.5 * (attempt + 1))


# Luminous RSG + YSG progenitors (M_G <= -5.0 in LMC/SMC, M_G <= -5.8 in M31/M33)
# Strict Gaia parallax + proper-motion membership cuts eliminate foreground MW stars.
GALAXIES = [
    # (name, ra, dec, rad_deg, g_max, pm_ra0, pm_dec0, pm_rad, plx_max, bprp_min, top_n)
    # LMC: DM=18.48 -> G < 13.5 is M_G < -5.0 (most massive RSGs/YSGs/LBVs!)
    ("LMC", 80.894, -69.756, 3.5, 13.4, 1.91, 0.23, 1.2, 0.25, 1.2, 500),
    # SMC: DM=18.97 -> G < 14.0 is M_G < -5.0
    ("SMC", 13.187, -72.829, 2.0, 14.0, 0.69, -1.23, 1.0, 0.25, 1.2, 250),
    # M31: DM=24.47 -> G < 18.7 is M_G < -5.8 (top luminous yellow/red supergiants)
    ("M31", 10.6847, 41.2687, 1.1, 18.7, 0.0, 0.0, 0.8, 0.4, 1.2, 250),
    # M33: DM=24.62 -> G < 18.8 is M_G < -5.8
    ("M33", 23.4621, 30.6599, 0.5, 18.8, 0.0, 0.0, 0.8, 0.4, 1.2, 200),
]


def main():
    summary = {}
    for name, ra, dec, rad, g_max, pmra0, pmdec0, pmrad, plx_max, bprp_min, top_n in GALAXIES:
        print(f"[{name}] Querying Gaia DR3 luminous supergiants (G < {g_max}, BP-RP > {bprp_min})...", flush=True)
        adql = (
            f"SELECT TOP {top_n} source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,"
            f"pmra,pmdec,ruwe,phot_variable_flag "
            f"FROM gaiadr3.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},{rad})) "
            f"AND phot_g_mean_mag < {g_max} "
            f"AND bp_rp > {bprp_min} "
            f"AND parallax < {plx_max} "
            f"AND POWER(pmra - ({pmra0}), 2) + POWER(pmdec - ({pmdec0}), 2) < {pmrad**2:.4f} "
            f"ORDER BY phot_g_mean_mag ASC"
        )
        rows = gaia_tap(adql)
        print(f"[{name}] Retrieved {len(rows)} luminous supergiants", flush=True)
        out_path = os.path.join(OUTDIR, f"{name.lower()}_supergiants.json")
        with open(out_path, "w") as f:
            json.dump(rows, f, indent=2)
        summary[name] = {
            "count": len(rows),
            "g_max": g_max,
            "bprp_min": bprp_min,
            "file": out_path,
        }
    with open(os.path.join(OUTDIR, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\n=== CATALOG SUMMARY ===")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
