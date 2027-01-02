#!/usr/bin/env python3
"""Build a deduplicated master catalog of known TDE host galaxies from ZTF BTS + Open TDE Catalog."""
import concurrent.futures
import csv
import json
import math
import os
import re
import urllib.parse
import urllib.request

OUT_DIR = "/tmp/cosmic-hunt-6-repeat-tde"
os.makedirs(OUT_DIR, exist_ok=True)

KNOWN_REPEATING_NAMES = {
    "AT2020vdq", "TDE2020vdq", "ZTF20abxwugz",
    "AT2022dbl", "TDE2022dbl", "ASASSN-22ci", "ZTF22aadesap",
    "AT2018fyk", "ASASSN-18ul",
    "ASASSN-14ko", "ESO253-G003",
    "eRASStJ0456", "J045650.3-203750",
    "AT2021aeuk", "ZTF21ackbklw",
    "AT2019avd", "ZTF19aaiqmgl",
    "AT2023adr", "ZTF23aaazkpm",
    "AT2020afhd", "ZTF20abwtifz",
    "AT2019aalc", "ZTF19aaejtoy",
    "IC3599", "RXJ133157", "SwiftJ0230", "AT2021mhg", "AT2022upj",
}

POSITIVE_CONTROLS = [
    {"name": "AT2020vdq", "ra": 152.22279, "dec": 42.71689, "primary_mjd": 59125.0, "z": 0.045, "source": "control"},
    {"name": "AT2022dbl", "ra": 185.18754, "dec": 49.55130, "primary_mjd": 59635.0, "z": 0.0284, "source": "control"},
    {"name": "AT2018fyk", "ra": 342.56704, "dec": -44.86486, "primary_mjd": 58369.0, "z": 0.059, "source": "control"},
    {"name": "ASASSN-14ko", "ra": 81.32040, "dec": -46.00610, "primary_mjd": 56975.0, "z": 0.0425, "source": "control"},
]


def fetch(url, timeout=20):
    req = urllib.request.Request(url, headers={"User-Agent": "CosmicHunt6-TDE/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def parse_ra(val):
    if val is None:
        return None
    s = str(val).strip()
    if not s or s == "-":
        return None
    if ":" in s:
        parts = s.split(":")
        h = float(parts[0])
        m = float(parts[1]) if len(parts) > 1 else 0.0
        sec = float(parts[2]) if len(parts) > 2 else 0.0
        return 15.0 * (h + m / 60.0 + sec / 3600.0)
    return float(s)


def parse_dec(val):
    if val is None:
        return None
    s = str(val).strip()
    if not s or s == "-":
        return None
    if ":" in s:
        sign = -1.0 if s.startswith("-") else 1.0
        s2 = s.lstrip("+-")
        parts = s2.split(":")
        d = float(parts[0])
        m = float(parts[1]) if len(parts) > 1 else 0.0
        sec = float(parts[2]) if len(parts) > 2 else 0.0
        return sign * (d + m / 60.0 + sec / 3600.0)
    return float(s)


def date_str_to_mjd(s):
    if not s:
        return None
    m = re.match(r"(\d{4})[/-](\d{1,2})(?:[/-](\d{1,2}))?", str(s).strip())
    if not m:
        return None
    y = int(m.group(1))
    mo = int(m.group(2))
    d = int(m.group(3)) if m.group(3) else 15
    # Fliegel-Van Flandern Julian Day
    a = (14 - mo) // 12
    y2 = y + 4800 - a
    m2 = mo + 12 * a - 3
    jd = d + (153 * m2 + 2) // 5 + 365 * y2 + y2 // 4 - y2 // 100 + y2 // 400 - 32045
    return float(jd - 2400001)


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    cos_sep = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    cos_sep = max(-1.0, min(1.0, cos_sep))
    return math.degrees(math.acos(cos_sep)) * 3600.0


def norm_name(s):
    return re.sub(r"[^A-Za-z0-9]", "", str(s or "")).lower()


def load_ztf_bts():
    path = os.path.join(OUT_DIR, "ztf_bts_tdes.csv")
    entries = []
    with open(path, newline="") as f:
        lines = [l for l in f if l.strip()]
    reader = csv.reader(lines)
    header = next(reader)
    idx = {h.strip(): i for i, h in enumerate(header)}
    for row in reader:
            if not row or len(row) < 6:
                continue
            ztfid = row[idx["ZTFID"]].strip()
            iauid = row[idx["IAUID"]].strip()
            ra = parse_ra(row[idx["RA"]])
            dec = parse_dec(row[idx["Dec"]])
            if ra is None or dec is None:
                continue
            peakt_raw = row[idx["peakt"]].strip()
            # ZTF BTS peakt is JD - 2458000 (MJD = peakt + 57999.5)
            primary_mjd = None
            try:
                pt = float(peakt_raw)
                primary_mjd = 57999.5 + pt
            except Exception:
                pass
            z_val = None
            try:
                z_val = float(row[idx["redshift"]])
            except Exception:
                pass
            name = iauid if iauid and iauid != "-" else ztfid
            aliases = [a for a in [iauid, ztfid] if a and a != "-"]
            entries.append({
                "name": name,
                "aliases": aliases,
                "ra": ra,
                "dec": dec,
                "primary_mjd": primary_mjd,
                "z": z_val,
                "source": "ZTF_BTS",
            })
    return entries


def fetch_open_tde_one(fname):
    url = f"https://raw.githubusercontent.com/astrocatalogs/tde-1980-2025/master/{urllib.parse.quote(fname)}"
    try:
        obj = json.loads(fetch(url, 20))
        k = list(obj.keys())[0]
        d = obj[k]
        ra_list = d.get("ra") or d.get("hostra") or []
        dec_list = d.get("dec") or d.get("hostdec") or []
        if not ra_list or not dec_list:
            return None
        ra = parse_ra(ra_list[0].get("value"))
        dec = parse_dec(dec_list[0].get("value"))
        if ra is None or dec is None:
            return None
        mjd = None
        for fld in ("maxdate", "discoverdate"):
            if d.get(fld):
                mjd = date_str_to_mjd(d[fld][0].get("value"))
                if mjd:
                    break
        z_val = None
        if d.get("redshift"):
            try:
                z_val = float(d["redshift"][0].get("value"))
            except Exception:
                pass
        aliases = [k]
        for al in d.get("alias", []):
            v = al.get("value")
            if v and v not in aliases:
                aliases.append(v)
        return {
            "name": k,
            "aliases": aliases,
            "ra": ra,
            "dec": dec,
            "primary_mjd": mjd,
            "z": z_val,
            "source": "OpenTDE",
        }
    except Exception:
        return None


def load_open_tde():
    items = json.loads(fetch("https://api.github.com/repos/astrocatalogs/tde-1980-2025/contents", 20))
    jsons = [it["name"] for it in items if it["name"].endswith(".json")]
    entries = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        for res in ex.map(fetch_open_tde_one, jsons):
            if res is not None:
                entries.append(res)
    return entries


def main():
    bts = load_ztf_bts()
    otde = load_open_tde()
    print(f"Loaded ZTF BTS: {len(bts)}, Open TDE: {len(otde)}")

    all_raw = bts + otde + [
        {
            "name": c["name"],
            "aliases": [c["name"]],
            "ra": c["ra"],
            "dec": c["dec"],
            "primary_mjd": c["primary_mjd"],
            "z": c["z"],
            "source": c["source"],
        }
        for c in POSITIVE_CONTROLS
    ]

    known_rep_norm = {norm_name(x) for x in KNOWN_REPEATING_NAMES}
    dedup = []
    for item in all_raw:
        matched = None
        for existing in dedup:
            if ang_sep_arcsec(item["ra"], item["dec"], existing["ra"], existing["dec"]) < 5.0:
                matched = existing
                break
        if matched is None:
            item["sources"] = [item["source"]]
            dedup.append(item)
        else:
            for a in item["aliases"]:
                if a not in matched["aliases"]:
                    matched["aliases"].append(a)
            if item["source"] not in matched["sources"]:
                matched["sources"].append(item["source"])
            if matched["primary_mjd"] is None and item["primary_mjd"] is not None:
                matched["primary_mjd"] = item["primary_mjd"]
            if matched["z"] is None and item["z"] is not None:
                matched["z"] = item["z"]

    for item in dedup:
        is_known_rep = any(norm_name(a) in known_rep_norm for a in [item["name"]] + item["aliases"])
        item["known_repeating"] = is_known_rep

    out_path = os.path.join(OUT_DIR, "master_tde_catalog.json")
    with open(out_path, "w") as f:
        json.dump(dedup, f, indent=2)

    n_north = sum(1 for x in dedup if x["dec"] > -30.0)
    n_known_rep = sum(1 for x in dedup if x["known_repeating"])
    print(f"Master deduplicated catalog: {len(dedup)} unique TDE hosts")
    print(f"  Dec > -30 (ZTF + PS1 footprint): {n_north}")
    print(f"  Known repeating/partial TDEs flagged: {n_known_rep}")
    for x in dedup:
        if x["known_repeating"]:
            print(f"    [KNOWN REP] {x['name']} ({x['ra']:.4f}, {x['dec']:.4f}) MJD={x['primary_mjd']} aliases={x['aliases'][:4]}")


if __name__ == "__main__":
    main()
