#!/usr/bin/env python3
"""Step 4: Expanded 4FGL-DR4 Unassociated Pulsar-Like Spider Hunt (1.8 < PLEC_SigCurv <= 3.0 or 5 < |b| <= 10 or r95 < 0.10 deg)."""
import json
import math
from concurrent.futures import ThreadPoolExecutor, as_completed
from fits_and_ls import read_fits_bintable
from step2_multiarchive_xmatch import (
    fetch_xray_for_catalog,
    enrich_xray,
    angsep_arcsec,
)
from step3_xray_ztf_ls import analyze_one


def main():
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step1_results.json") as f:
        seen_fgl = {c["name"] for c in json.load(f)["fermi_candidates"]}

    tbl = read_fits_bintable("/tmp/cosmic-hunt-9-fermi-spiders/gll_psc_v35.fit", hdu_index=1)
    expanded = []
    for row in tbl:
        name = row["Source_Name"].decode("ascii").strip()
        if name in seen_fgl:
            continue
        c1 = row["CLASS1"].decode("ascii", errors="ignore").strip()
        c2 = row["CLASS2"].decode("ascii", errors="ignore").strip()
        a1 = row["ASSOC1"].decode("ascii", errors="ignore").strip()
        if not (c1 == "" and c2 == "" and a1 == ""):
            continue
        glat = float(row["GLAT"])
        dec = float(row["DEJ2000"])
        ra = float(row["RAJ2000"])
        r95 = float(row["Conf_95_SemiMajor"])
        plec = float(row["PLEC_SigCurv"])
        lp = float(row["LP_SigCurv"])
        var_idx = float(row["Variability_Index"])
        sig = float(row["Signif_Avg"])

        # Expanded pulsar-like unassociated pool in ZTF northern sky:
        # |b| > 5 deg, Dec > -28 deg, r95 < 0.10 deg, PLEC_SigCurv > 2.0 (or LP_SigCurv > 2.5), Var < 30
        if abs(glat) > 5.0 and dec > -28.0 and math.isfinite(r95) and 0 < r95 < 0.10:
            if math.isfinite(var_idx) and var_idx < 30.0:
                if (math.isfinite(plec) and plec > 2.0) or (math.isfinite(lp) and lp > 2.5):
                    expanded.append({
                        "name": name,
                        "ra": round(ra, 5),
                        "dec": round(dec, 5),
                        "glat": round(glat, 3),
                        "r95_deg": round(r95, 5),
                        "r95_arcmin": round(r95 * 60.0, 2),
                        "plec_sigcurv": round(plec, 2),
                        "lp_sigcurv": round(lp, 2),
                        "var_idx": round(var_idx, 2),
                        "signif_avg": round(sig, 2),
                    })

    expanded.sort(key=lambda x: (-max(x["plec_sigcurv"], x["lp_sigcurv"]), x["r95_arcmin"]))
    print(f"Expanded unassociated 4FGL-DR4 pulsar-like pool: {len(expanded)} new sources", flush=True)

    # Query X-ray catalogs (csc, xmmssc, swiftlsxps, erass1main)
    xray_specs = [
        ("csc", "name, ra, dec, b_flux_ap"),
        ("xmmssc", "name, ra, dec, ep_flux"),
        ("swiftlsxps", "name, ra, dec, error_radius, pow_flux_a"),
        ("erass1main", "name, ra, dec, b1_flux"),
    ]
    all_xrays = []
    for cat, cols in xray_specs:
        rows = fetch_xray_for_catalog(cat, cols, expanded, batch_size=15)
        print(f"  X-ray {cat:12s}: {len(rows)} detections", flush=True)
        all_xrays.extend(rows)

    prio = {"csc": 0, "xmmssc": 1, "swiftlsxps": 2, "erass1main": 3}
    all_xrays.sort(key=lambda x: prio[x["catalog"]])
    unique_xrays = []
    for x in all_xrays:
        merged = False
        for ux in unique_xrays:
            if ux["fgl_name"] == x["fgl_name"] and angsep_arcsec(ux["ra"], ux["dec"], x["ra_f"], x["dec_f"]) < 10.0:
                ux["also_in"].append(f"{x['catalog']}:{x['name']}")
                merged = True
                break
        if not merged:
            rad = 4.0 if x["catalog"] in ("csc", "xmmssc") else (6.5 if x["catalog"] == "swiftlsxps" else 10.0)
            unique_xrays.append({
                "fgl_name": x["fgl_name"],
                "xray_name": x["name"],
                "xray_cat": x["catalog"],
                "ra": x["ra_f"],
                "dec": x["dec_f"],
                "sep_fgl_arcmin": x["sep_fgl_arcmin"],
                "match_rad_arcsec": rad,
                "also_in": [],
            })
    print(f"Unique X-ray sources in expanded pool: {len(unique_xrays)}", flush=True)

    # Enrich with Gaia DR3 + AllWISE via IRSA Gator
    enriched = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        for res in ex.map(enrich_xray, unique_xrays):
            enriched.append(res)

    # Filter to optical counterparts that are NOT obvious bright stars (G < 14) and NOT obvious red AGN (W1-W2 > 0.75)
    candidates_for_ztf = []
    skipped_agn = 0
    skipped_bright = 0
    for x in enriched:
        if not x["gaia"]:
            continue
        g = x["gaia"][0]
        gmag = float(g["phot_g_mean_mag"]) if g.get("phot_g_mean_mag") else 99.0
        if gmag < 14.0:
            skipped_bright += 1
            continue
        w1_w2 = None
        if x.get("wise"):
            w = x["wise"][0]
            if w.get("w1mpro") and w.get("w2mpro"):
                w1_w2 = float(w["w1mpro"]) - float(w["w2mpro"])
        if w1_w2 is not None and w1_w2 > 0.75:
            skipped_agn += 1
            continue
        candidates_for_ztf.append(x)

    print(
        f"Enriched with Gaia: {sum(1 for x in enriched if x['gaia'])} | "
        f"Skipped G<14: {skipped_bright} | Skipped WISE AGN (W1-W2>0.75): {skipped_agn} | "
        f"Sending to ZTF Lomb-Scargle: {len(candidates_for_ztf)}",
        flush=True,
    )

    ztf_results = []
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(analyze_one, x) for x in candidates_for_ztf]
        for fut in as_completed(futs):
            try:
                r = fut.result()
                ztf_results.append(r)
                if r["flag"] in ("PERIODIC_CANDIDATE", "WEAK_PERIODIC"):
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
                        f"  *** [{r['flag']}] {r['fgl_name']} | {r['xray_cat']}:{r['xray_name']} | "
                        f"RA={r['ra']} Dec={r['dec']} | G={r['G']} BP-RP={r['bp_rp']} W1-W2={r['w1_w2']} | {btxt} | {ctxt}",
                        flush=True,
                    )
            except Exception as e:
                print(f"  [ERR] {e}", flush=True)

    with open("/tmp/cosmic-hunt-9-fermi-spiders/step4_expanded_results.json", "w") as f:
        json.dump(
            {
                "n_expanded_fgl": len(expanded),
                "n_unique_xrays": len(unique_xrays),
                "n_tested_ztf": len(ztf_results),
                "results": ztf_results,
            },
            f,
            indent=2,
        )
    print(f"Done! Analyzed {len(ztf_results)} / {len(candidates_for_ztf)} non-AGN X-ray+Gaia counterparts.", flush=True)


if __name__ == "__main__":
    main()
