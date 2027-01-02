#!/usr/bin/env python3
"""Retry the timed-out X-ray+Gaia counterparts AND run working Path B blind ZTF DR24 search across all 60 4FGL-DR4 ellipses."""
import json
import math
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
from fits_and_ls import (
    fetch_ztf_lightcurve,
    lomb_scargle_weighted,
    baluev_fap_approx,
    fit_sinusoid,
    irradiation_color_test,
)
from step2_multiarchive_xmatch import query_gator, angsep_arcsec
from step3_xray_ztf_ls import analyze_one


def main():
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step2_xmatch.json") as f:
        s2 = json.load(f)
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step3a_xray_ztf.json") as f:
        s3a = json.load(f)

    done_ids = {(r["fgl_name"], r["xray_name"]) for r in s3a}
    missing = [x for x in s2["xray_with_gaia"] if (x["fgl_name"], x["xray_name"]) not in done_ids]
    print(f"Retrying {len(missing)} timed-out X-ray + Gaia DR3 counterparts (2 workers, timeout=45s)...", flush=True)

    new_res = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(analyze_one, x) for x in missing]
        for fut in as_completed(futs):
            try:
                r = fut.result()
                new_res.append(r)
                br = r["bands"].get("zr")
                bg = r["bands"].get("zg")
                btxt = ""
                if br:
                    btxt += f"r:P={br['p_hr']:.3f}h(Pow={br['p_max']:.3f},FAP={br['fap']:.1e},A={br['amp_ptp']:.2f}) "
                if bg:
                    btxt += f"g:P={bg['p_hr']:.3f}h(Pow={bg['p_max']:.3f},FAP={bg['fap']:.1e},A={bg['amp_ptp']:.2f})"
                ct = r["color_test"]
                ctxt = f"Bluer@Max={ct['bluer_at_max']}(dgr={ct['delta_gr_faint_minus_bright']})" if ct else "no-color"
                print(
                    f"  [{r['flag']:18s}] {r['fgl_name']} | {r['xray_cat']}:{r['xray_name']} | "
                    f"G={r['G']} BP-RP={r['bp_rp']} W1-W2={r['w1_w2']} | {btxt} | {ctxt}",
                    flush=True,
                )
            except Exception as e:
                print(f"  [ERR] {e}", flush=True)

    all_s3a = s3a + new_res
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step3a_xray_ztf_complete.json", "w") as f:
        json.dump(all_s3a, f, indent=2)
    print(f"Total X-ray+Gaia counterparts analyzed: {len(all_s3a)} / {len(s2['xray_with_gaia'])}", flush=True)

    # Also check Path B: blind ZTF DR24 high-amplitude variables inside all 60 4FGL-DR4 circles
    # Use weightedmagrms > 0.14 and ngoodobs > 40 and weightedmeanmag between 15.5 and 20.5 and vonneumannratio < 1.8
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step1_results.json") as f:
        cands = json.load(f)["fermi_candidates"]

    print("\nRunning Path B (fixed Gator SQL) on all 60 4FGL-DR4 circles...", flush=True)
    def _one_fgl(c):
        rad = c["r95_deg"] * 3600.0
        try:
            rows = query_gator(
                "ztf_objects_dr24", c["ra"], c["dec"], rad,
                selcols="oid,ra,dec,filtercode,ngoodobs,weightedmeanmag,weightedmagrms,percentiles_05,percentiles_95,vonneumannratio",
                constraints="ngoodobs > 50 and weightedmeanmag > 15.5 and weightedmeanmag < 20.5 and weightedmagrms > 0.15",
                timeout=25,
            )
        except Exception as e:
            return []
        out = []
        for r in rows:
            try:
                p95 = float(r["percentiles_95"])
                p05 = float(r["percentiles_05"])
                amp = p95 - p05
                if amp < 0.45:
                    continue
                out.append({
                    "fgl_name": c["name"],
                    "oid": r["oid"],
                    "ra": float(r["ra"]),
                    "dec": float(r["dec"]),
                    "filtercode": r["filtercode"],
                    "ngoodobs": int(float(r["ngoodobs"])),
                    "mean_mag": round(float(r["weightedmeanmag"]), 3),
                    "amp_p95_p05": round(amp, 3),
                    "rms": round(float(r["weightedmagrms"]), 3),
                    "vnr": round(float(r["vonneumannratio"]), 3) if r.get("vonneumannratio") else None,
                    "sep_fgl_arcmin": round(angsep_arcsec(c["ra"], c["dec"], float(r["ra"]), float(r["dec"])) / 60.0, 2),
                })
            except (ValueError, TypeError, KeyError):
                continue
        return out

    blind = []
    with ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(_one_fgl, cands):
            blind.extend(res)

    # Deduplicate within 2.5 arcsec
    blind.sort(key=lambda x: -x["amp_p95_p05"])
    uniq = []
    for z in blind:
        merged = False
        for uz in uniq:
            if uz["fgl_name"] == z["fgl_name"] and angsep_arcsec(uz["ra"], uz["dec"], z["ra"], z["dec"]) < 2.5:
                uz["bands"].append(f"{z['filtercode']}(n={z['ngoodobs']},amp={z['amp_p95_p05']})")
                merged = True
                break
        if not merged:
            z["bands"] = [f"{z['filtercode']}(n={z['ngoodobs']},amp={z['amp_p95_p05']})"]
            uniq.append(z)
    print(f"Path B unique high-amplitude ZTF variables (amp>=0.45, rms>0.15, n>50): {len(uniq)}", flush=True)
    for z in uniq[:20]:
        print(f"  {z['fgl_name']} | RA={z['ra']:.5f} Dec={z['dec']:+.5f} | mag={z['mean_mag']} amp={z['amp_p95_p05']} rms={z['rms']} | {z['bands']}")
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step3b_blind_ztf.json", "w") as f:
        json.dump(uniq, f, indent=2)
    print("Saved /tmp/cosmic-hunt-9-fermi-spiders/step3b_blind_ztf.json", flush=True)


if __name__ == "__main__":
    main()
