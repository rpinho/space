#!/opt/homebrew/bin/python3
"""Scan dusty extreme red supergiants (BP-RP > 2.8, 13.4 <= G < 17.5) in LMC and SMC."""
import concurrent.futures
import csv
import io
import json
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, "/tmp/cosmic-hunt-4-failed-sn")
from detector import bin_neowise_epochs, evaluate_lightcurve, parse_ipac_table


def gaia_tap(adql, timeout=60, retries=4):
    url = "https://gea.esac.esa.int/tap-server/tap/sync?" + urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql
    })
    req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-4/1.0"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return list(csv.DictReader(io.StringIO(resp.read().decode("utf-8", errors="replace"))))
        except Exception as exc:
            if attempt == retries - 1:
                raise
            time.sleep(2.5 * (attempt + 1))


def query_neowise(ra, dec, radius_arcsec=4.5, timeout=25, retries=3):
    params = {
        "catalog": "neowiser_p1bs_psd", "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:+.6f}", "radius": f"{radius_arcsec}",
        "radunits": "arcsec", "outfmt": "1",
        "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked",
    }
    url = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-4/1.0"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return parse_ipac_table(resp.read().decode("utf-8", errors="replace"))
        except Exception:
            if attempt == retries - 1:
                return None
            time.sleep(1.5 * (attempt + 1))
    return None


def scan_one(item):
    gal, s = item
    ra, dec = float(s["ra"]), float(s["dec"])
    rows = query_neowise(ra, dec, radius_arcsec=4.5)
    if rows is None:
        return {"galaxy": gal, "source_id": s["source_id"], "status": "err"}
    epochs = bin_neowise_epochs(rows, ra, dec, max_sep_arcsec=4.5)
    ev = evaluate_lightcurve(epochs, blended_mode=False)
    w1s = [e["w1"] for e in epochs if e["w1"] is not None]
    w2s = [e["w2"] for e in epochs if e["w2"] is not None]
    rec = {
        "galaxy": gal,
        "source_id": s["source_id"],
        "ra": ra,
        "dec": dec,
        "g_mag": round(float(s["phot_g_mean_mag"]), 3),
        "bp_rp": round(float(s["bp_rp"]), 3),
        "status": "ok",
        "w1_med": round(float(sorted(w1s)[len(w1s) // 2]), 3) if w1s else None,
        "w2_med": round(float(sorted(w2s)[len(w2s) // 2]), 3) if w2s else None,
        "eval": ev,
    }
    if ev["detected"] or ev["delta_w1_net"] >= 0.7 or ev["delta_w2_net"] >= 0.7 or ev["delta_w2_peak_to_late"] >= 0.9:
        rec["epochs"] = epochs
    return rec


def main():
    lmc_q = (
        "SELECT TOP 70 source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec "
        "FROM gaiadr3.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',80.894,-69.756,3.5)) "
        "AND phot_g_mean_mag >= 13.4 AND phot_g_mean_mag < 17.5 "
        "AND bp_rp > 2.8 AND parallax < 0.25 "
        "AND POWER(pmra - 1.91, 2) + POWER(pmdec - 0.23, 2) < 1.44 "
        "ORDER BY bp_rp DESC"
    )
    smc_q = (
        "SELECT TOP 30 source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec "
        "FROM gaiadr3.gaia_source "
        "WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',13.187,-72.829,2.0)) "
        "AND phot_g_mean_mag >= 14.0 AND phot_g_mean_mag < 17.8 "
        "AND bp_rp > 2.8 AND parallax < 0.25 "
        "AND POWER(pmra - 0.69, 2) + POWER(pmdec + 1.23, 2) < 1.0 "
        "ORDER BY bp_rp DESC"
    )
    lmc = gaia_tap(lmc_q)
    smc = gaia_tap(smc_q)
    print(f"Dusty extreme red stars fetched: LMC={len(lmc)}, SMC={len(smc)}", flush=True)
    tasks = [("LMC_dusty", s) for s in lmc] + [("SMC_dusty", s) for s in smc]

    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for r in ex.map(scan_one, tasks):
            results.append(r)
            if r.get("status") == "ok" and r["eval"]["detected"]:
                ev = r["eval"]
                print(
                    f"  [DUSTY HIT] {r['galaxy']} {r['source_id']} ({r['ra']:.5f},{r['dec']:+.5f}) "
                    f"G={r['g_mag']} BP-RP={r['bp_rp']} W1={r['w1_med']} W2={r['w2_med']} "
                    f"mode={ev['mode']} dW1={ev['delta_w1_net']} dW2={ev['delta_w2_net']} "
                    f"dW2pl={ev['delta_w2_peak_to_late']} rho2={ev['post_peak_rho_w2']}",
                    flush=True,
                )

    with open("/tmp/cosmic-hunt-4-failed-sn/dusty_scan_results.json", "w") as f:
        json.dump(results, f, indent=2)

    ok = [r for r in results if r.get("status") == "ok"]
    hits = [r for r in ok if r["eval"]["detected"]]
    vetoes = {}
    for r in ok:
        v = r["eval"].get("veto")
        if v:
            vetoes[v] = vetoes.get(v, 0) + 1
    print(f"Dusty scan complete: ok={len(ok)}, hits={len(hits)}, vetoes={vetoes}")


if __name__ == "__main__":
    main()
