#!/opt/homebrew/bin/python3
"""
Parallel NEOWISE-R 2014-2024 multi-epoch scanner across LMC, SMC, M31, and M33
kinematically confirmed Gaia DR3 luminous supergiants.
"""
import concurrent.futures
import json
import os
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, "/tmp/cosmic-hunt-4-failed-sn")
from detector import bin_neowise_epochs, evaluate_lightcurve, parse_ipac_table

CAT_DIR = "/tmp/cosmic-hunt-4-failed-sn/catalogs"
OUT_JSONL = "/tmp/cosmic-hunt-4-failed-sn/scan_results.jsonl"
CAND_JSON = "/tmp/cosmic-hunt-4-failed-sn/candidates.json"


def query_neowise_gator(ra, dec, radius_arcsec=4.5, timeout=25, retries=3):
    params = {
        "catalog": "neowiser_p1bs_psd",
        "spatial": "cone",
        "objstr": f"{ra:.6f} {dec:+.6f}",
        "radius": f"{radius_arcsec}",
        "radunits": "arcsec",
        "outfmt": "1",
        "selcols": "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame,qi_fact,saa_sep,moon_masked",
    }
    url = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-4/1.0"})
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                text = resp.read().decode("utf-8", errors="replace")
            return parse_ipac_table(text)
        except Exception:
            if attempt == retries - 1:
                return None
            time.sleep(1.5 * (attempt + 1))
    return None


def process_star(item):
    galaxy, star = item
    sid = star["source_id"]
    ra = float(star["ra"])
    dec = float(star["dec"])
    g_mag = float(star["phot_g_mean_mag"])
    bp_rp = float(star["bp_rp"]) if star.get("bp_rp") else None
    rad = 4.5 if galaxy in ("LMC", "SMC") else 5.5
    blended_mode = galaxy in ("M31", "M33")

    rows = query_neowise_gator(ra, dec, radius_arcsec=rad)
    if rows is None:
        return {
            "galaxy": galaxy,
            "source_id": sid,
            "ra": ra,
            "dec": dec,
            "g_mag": g_mag,
            "bp_rp": bp_rp,
            "status": "query_failed",
        }

    epochs = bin_neowise_epochs(rows, ra, dec, max_sep_arcsec=rad)
    ev = evaluate_lightcurve(epochs, blended_mode=blended_mode)
    w1_vals = [e["w1"] for e in epochs if e["w1"] is not None]
    w2_vals = [e["w2"] for e in epochs if e["w2"] is not None]
    rec = {
        "galaxy": galaxy,
        "source_id": sid,
        "ra": ra,
        "dec": dec,
        "g_mag": round(g_mag, 3),
        "bp_rp": round(bp_rp, 3) if bp_rp is not None else None,
        "pmra": star.get("pmra"),
        "pmdec": star.get("pmdec"),
        "parallax": star.get("parallax"),
        "status": "ok",
        "n_raw": len(rows),
        "w1_med": round(float(sorted(w1_vals)[len(w1_vals) // 2]), 3) if w1_vals else None,
        "w2_med": round(float(sorted(w2_vals)[len(w2_vals) // 2]), 3) if w2_vals else None,
        "first_year": round(epochs[0]["year"], 2) if epochs else None,
        "last_year": round(epochs[-1]["year"], 2) if epochs else None,
        "eval": ev,
    }
    # Keep full binned light curve for detections or notable outliers
    is_notable = (
        ev["detected"]
        or ev["delta_w1_net"] >= 0.7
        or ev["delta_w2_net"] >= 0.7
        or ev["delta_w2_peak_to_late"] >= 0.8
        or ev["delta_w1_peak_to_late"] >= 0.8
    )
    if is_notable:
        rec["epochs"] = epochs
    return rec


def main():
    # Load already-scanned IDs for safe resume
    done_ids = set()
    if os.path.exists(OUT_JSONL):
        with open(OUT_JSONL) as f:
            for line in f:
                if line.strip():
                    d = json.loads(line)
                    if d.get("status") == "ok":
                        done_ids.add(d["source_id"])

    tasks = []
    # Cap per galaxy for a fast, deep, representative survey of the most luminous supergiants
    caps = {"LMC": 350, "SMC": 200, "M31": 150, "M33": 150}
    for gal in ("LMC", "SMC", "M31", "M33"):
        path = os.path.join(CAT_DIR, f"{gal.lower()}_supergiants.json")
        if not os.path.exists(path):
            print(f"Missing catalog {path}, skipping")
            continue
        with open(path) as f:
            stars = json.load(f)[: caps[gal]]
        for s in stars:
            if s["source_id"] not in done_ids:
                tasks.append((gal, s))

    print(f"Already scanned: {len(done_ids)} | Remaining to scan: {len(tasks)}", flush=True)
    t0 = time.time()
    n_done = 0
    n_det = 0
    n_err = 0

    with open(OUT_JSONL, "a") as out_f:
        with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
            for rec in ex.map(process_star, tasks):
                out_f.write(json.dumps(rec) + "\n")
                out_f.flush()
                n_done += 1
                if rec["status"] != "ok":
                    n_err += 1
                elif rec["eval"]["detected"]:
                    n_det += 1
                    print(
                        f"  [HIT] {rec['galaxy']} Gaia {rec['source_id']} "
                        f"({rec['ra']:.5f}, {rec['dec']:+.5f}) mode={rec['eval']['mode']} "
                        f"dW1={rec['eval']['delta_w1_net']} dW2={rec['eval']['delta_w2_net']} "
                        f"dW2_pl={rec['eval']['delta_w2_peak_to_late']} rho2={rec['eval']['post_peak_rho_w2']}",
                        flush=True,
                    )
                if n_done % 50 == 0 or n_done == len(tasks):
                    dt = time.time() - t0
                    rate = n_done / max(dt, 0.1)
                    print(
                        f"Progress: {n_done}/{len(tasks)} ({rate:.1f}/s) | hits={n_det} | errs={n_err}",
                        flush=True,
                    )

    # Summarize all results
    all_recs = []
    with open(OUT_JSONL) as f:
        for line in f:
            if line.strip():
                all_recs.append(json.loads(line))

    by_gal = {}
    hits = []
    notable = []
    veto_counts = {}
    for r in all_recs:
        if r.get("status") != "ok":
            continue
        g = r["galaxy"]
        by_gal[g] = by_gal.get(g, 0) + 1
        ev = r["eval"]
        v = ev.get("veto")
        if v:
            veto_counts[v] = veto_counts.get(v, 0) + 1
        if ev.get("detected"):
            hits.append(r)
        elif (
            ev.get("delta_w1_net", 0) >= 0.7
            or ev.get("delta_w2_net", 0) >= 0.7
            or ev.get("delta_w2_peak_to_late", 0) >= 0.9
        ):
            notable.append(r)

    summary = {
        "total_scanned_ok": sum(by_gal.values()),
        "by_galaxy": by_gal,
        "veto_counts": veto_counts,
        "n_hits": len(hits),
        "n_notable_subthreshold": len(notable),
        "hits": hits,
        "notable": notable,
    }
    with open(CAND_JSON, "w") as f:
        json.dump(summary, f, indent=2)

    print("\n=== SCAN COMPLETE ===")
    print(f"Total OK: {summary['total_scanned_ok']} | By galaxy: {by_gal}")
    print(f"Veto counts: {veto_counts}")
    print(f"Detected hits: {len(hits)} | Notable sub-threshold: {len(notable)}")


if __name__ == "__main__":
    main()
