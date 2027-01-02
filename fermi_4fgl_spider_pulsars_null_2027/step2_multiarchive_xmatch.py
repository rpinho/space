#!/usr/bin/env python3
"""Step 2: Fast Multi-Archive X-ray (HEASARC XAMIN) + Gaia DR3 / AllWISE / ZTF DR24 (IRSA Gator) cross-match across all 60 4FGL-DR4 sources."""
import json
import math
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

HEASARC_TAP = "https://heasarc.gsfc.nasa.gov/xamin/vo/tap/sync"
IRSA_GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"


def angsep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_a = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, cos_a)))) * 3600.0


def query_heasarc(adql, timeout=25):
    data = urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "text", "QUERY": adql}
    ).encode()
    req = urllib.request.Request(HEASARC_TAP, data=data, headers={"User-Agent": "CosmicHunt9/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        txt = r.read().decode("utf-8", errors="replace")
    lines = [l for l in txt.splitlines() if l.strip() and not l.startswith("#")]
    if len(lines) < 2:
        return []
    header = [h.strip() for h in lines[0].split("|")]
    rows = []
    for line in lines[1:]:
        parts = [p.strip() for p in line.split("|")]
        if len(parts) == len(header):
            rows.append(dict(zip(header, parts)))
    return rows


def parse_ipac_table(txt):
    """Parse IRSA Gator outfmt=1 fixed-width IPAC table."""
    lines = txt.splitlines()
    hdr_idx = None
    for i, l in enumerate(lines):
        if l.startswith("|"):
            hdr_idx = i
            break
    if hdr_idx is None:
        return []
    hdr_line = lines[hdr_idx]
    # Find pipe positions
    pipes = [i for i, ch in enumerate(hdr_line) if ch == "|"]
    cols = [hdr_line[pipes[j] + 1 : pipes[j + 1]].strip() for j in range(len(pipes) - 1)]
    rows = []
    for l in lines[hdr_idx + 1 :]:
        if not l.strip() or l.startswith(("|", "\\")):
            continue
        vals = {}
        for j, col in enumerate(cols):
            v = l[pipes[j] + 1 : pipes[j + 1]].strip() if pipes[j + 1] <= len(l) else l[pipes[j] + 1 :].strip()
            vals[col] = None if v in ("null", "") else v
        rows.append(vals)
    return rows


def query_gator(catalog, ra, dec, radius_arcsec, selcols=None, constraints=None, timeout=25):
    params = {
        "catalog": catalog,
        "spatial": "Cone",
        "objstr": f"{ra:.6f} {dec:.6f}",
        "radius": f"{radius_arcsec:.2f}",
        "radunits": "arcsec",
        "outfmt": "1",
    }
    if selcols:
        params["selcols"] = selcols
    if constraints:
        params["constraints"] = constraints
    url = IRSA_GATOR + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "CosmicHunt9/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        txt = r.read().decode("utf-8", errors="replace")
    return parse_ipac_table(txt)


def fetch_xray_for_catalog(cat_name, cols, cands, batch_size=12):
    out = []
    for i in range(0, len(cands), batch_size):
        batch = cands[i : i + batch_size]
        conds = " OR ".join(
            f"CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {c['ra']}, {c['dec']}, {c['r95_deg']}))=1"
            for c in batch
        )
        adql = f"SELECT {cols} FROM {cat_name} WHERE {conds}"
        try:
            rows = query_heasarc(adql, timeout=25)
        except Exception as e:
            print(f"  [WARN] {cat_name} batch {i}: {e}", flush=True)
            rows = []
        for r in rows:
            try:
                xra = float(r["ra"])
                xdec = float(r["dec"])
            except (ValueError, KeyError):
                continue
            for c in batch:
                sep = angsep_arcsec(c["ra"], c["dec"], xra, xdec)
                if sep <= c["r95_deg"] * 3600.0 * 1.02:
                    r_clean = dict(r)
                    r_clean["catalog"] = cat_name
                    r_clean["fgl_name"] = c["name"]
                    r_clean["sep_fgl_arcmin"] = round(sep / 60.0, 2)
                    r_clean["ra_f"] = xra
                    r_clean["dec_f"] = xdec
                    out.append(r_clean)
    return out


def enrich_xray(ux):
    ra, dec = ux["ra"], ux["dec"]
    rad = ux["match_rad_arcsec"]
    gaia = []
    try:
        rows = query_gator(
            "gaia_dr3_source", ra, dec, rad,
            selcols="source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pm,ruwe",
        )
        for r in rows:
            if r.get("ra") and r.get("dec"):
                r["sep_arcsec"] = round(angsep_arcsec(ra, dec, float(r["ra"]), float(r["dec"])), 2)
                gaia.append(r)
        gaia.sort(key=lambda x: x["sep_arcsec"])
    except Exception as e:
        ux["gaia_err"] = str(e)

    wise = []
    try:
        rows = query_gator(
            "allwise_p3as_psd", ra, dec, max(5.0, rad),
            selcols="designation,ra,dec,w1mpro,w2mpro,w3mpro",
        )
        for r in rows:
            if r.get("ra") and r.get("dec"):
                r["sep_arcsec"] = round(angsep_arcsec(ra, dec, float(r["ra"]), float(r["dec"])), 2)
                wise.append(r)
        wise.sort(key=lambda x: x["sep_arcsec"])
    except Exception:
        pass

    out = dict(ux)
    out["gaia"] = gaia[:2]
    out["wise"] = wise[:1]
    return out


def fetch_blind_ztf_for_fgl(c):
    rad_arcsec = c["r95_deg"] * 3600.0
    try:
        rows = query_gator(
            "ztf_objects_dr24", c["ra"], c["dec"], rad_arcsec,
            selcols="oid,ra,dec,filtercode,ngoodobs,weightedmeanmag,weightedmagrms,percentiles_05,percentiles_95,stetsonj",
            constraints="ngoodobs >= 35 and weightedmeanmag >= 14.5 and weightedmeanmag <= 21.0 and weightedmagrms >= 0.10 and stetsonj >= 1.5",
        )
    except Exception as e:
        return [], f"{c['name']}: {e}"
    out = []
    for r in rows:
        try:
            zra = float(r["ra"])
            zdec = float(r["dec"])
            p95 = float(r["percentiles_95"])
            p05 = float(r["percentiles_05"])
            amp = p95 - p05
            if amp < 0.30:
                continue
            out.append({
                "fgl_name": c["name"],
                "oid": r["oid"],
                "ra": zra,
                "dec": zdec,
                "filtercode": r["filtercode"],
                "ngoodobs": int(float(r["ngoodobs"])),
                "mean_mag": round(float(r["weightedmeanmag"]), 3),
                "amp_p95_p05": round(amp, 3),
                "rms": round(float(r["weightedmagrms"]), 3),
                "stetsonj": round(float(r["stetsonj"]), 2),
                "sep_fgl_arcmin": round(angsep_arcsec(c["ra"], c["dec"], zra, zdec) / 60.0, 2),
            })
        except (ValueError, TypeError, KeyError):
            continue
    return out, None


def main():
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step1_results.json") as f:
        s1 = json.load(f)
    cands = s1["fermi_candidates"]
    print(f"Loaded {len(cands)} qualifying 4FGL-DR4 unassociated pulsar-like sources.", flush=True)

    # 1. X-ray cross-match across 4 catalogs
    xray_specs = [
        ("csc", "name, ra, dec, b_flux_ap"),
        ("xmmssc", "name, ra, dec, ep_flux"),
        ("swiftlsxps", "name, ra, dec, error_radius, pow_flux_a"),
        ("erass1main", "name, ra, dec, b1_flux"),
    ]
    all_xrays = []
    for cat, cols in xray_specs:
        rows = fetch_xray_for_catalog(cat, cols, cands)
        print(f"  X-ray catalog {cat:12s}: {len(rows)} detections inside 60 4FGL-DR4 95% circles", flush=True)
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
                "raw": x,
            })
    print(f"Unique deduplicated X-ray sources inside 60 4FGL-DR4 circles: {len(unique_xrays)}", flush=True)

    # 2. Enrich X-ray sources via IRSA Gator
    print("Enriching X-ray sources with Gaia DR3 + AllWISE via IRSA Gator...", flush=True)
    enriched_xrays = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(enrich_xray, ux) for ux in unique_xrays]
        for fut in as_completed(futs):
            enriched_xrays.append(fut.result())
    xray_with_gaia = [x for x in enriched_xrays if x["gaia"]]
    print(f"X-ray sources with Gaia DR3 optical counterpart: {len(xray_with_gaia)} / {len(unique_xrays)}", flush=True)

    # 3. Blind ZTF DR24 high-amplitude variable search inside all 60 4FGL-DR4 circles
    print("Running Path B: Blind ZTF DR24 high-amplitude variable search inside all 60 circles...", flush=True)
    ztf_vars = []
    errs = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch_blind_ztf_for_fgl, c) for c in cands]
        for fut in as_completed(futs):
            rows, err = fut.result()
            if err:
                errs += 1
            ztf_vars.extend(rows)
    if errs:
        print(f"  [WARN] {errs} blind ZTF queries errored", flush=True)

    ztf_vars.sort(key=lambda x: -x["amp_p95_p05"])
    unique_ztf = []
    for z in ztf_vars:
        merged = False
        for uz in unique_ztf:
            if uz["fgl_name"] == z["fgl_name"] and angsep_arcsec(uz["ra"], uz["dec"], z["ra"], z["dec"]) < 2.5:
                uz["bands"].append(f"{z['filtercode']}(n={z['ngoodobs']},amp={z['amp_p95_p05']})")
                merged = True
                break
        if not merged:
            z["bands"] = [f"{z['filtercode']}(n={z['ngoodobs']},amp={z['amp_p95_p05']})"]
            unique_ztf.append(z)
    print(f"Unique blind ZTF DR24 high-amplitude variables (amp>=0.30, rms>=0.10, StetsonJ>=1.5): {len(unique_ztf)}", flush=True)

    # Check overlap
    for z in unique_ztf:
        z["has_xray"] = False
        for ux in unique_xrays:
            if ux["fgl_name"] == z["fgl_name"] and angsep_arcsec(ux["ra"], ux["dec"], z["ra"], z["dec"]) < 10.0:
                z["has_xray"] = True
                z["xray_name"] = ux["xray_name"]
                z["xray_cat"] = ux["xray_cat"]
                break

    xray_ztf_overlap = [z for z in unique_ztf if z["has_xray"]]
    print(f"\n=== DIRECT X-RAY + ZTF HIGH-AMPLITUDE VARIABLE OVERLAPS: {len(xray_ztf_overlap)} ===", flush=True)
    for z in xray_ztf_overlap:
        print(
            f"  *** {z['fgl_name']} | {z['xray_cat']}:{z['xray_name']} | "
            f"RA={z['ra']:.5f} Dec={z['dec']:+.5f} | mag={z['mean_mag']} | amp={z['amp_p95_p05']} | "
            f"StetsonJ={z['stetsonj']} | {z['bands']}", flush=True
        )

    out = {
        "n_fgl": len(cands),
        "n_unique_xrays": len(unique_xrays),
        "n_xray_with_gaia": len(xray_with_gaia),
        "n_blind_ztf_vars": len(unique_ztf),
        "xray_with_gaia": xray_with_gaia,
        "blind_ztf_vars": unique_ztf,
        "xray_ztf_overlap": xray_ztf_overlap,
    }
    with open("/tmp/cosmic-hunt-9-fermi-spiders/step2_xmatch.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved /tmp/cosmic-hunt-9-fermi-spiders/step2_xmatch.json", flush=True)


if __name__ == "__main__":
    main()
