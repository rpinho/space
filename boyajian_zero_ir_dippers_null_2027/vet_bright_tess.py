#!/usr/bin/env python3
"""
Query MAST for TESS timeseries (SPOC / QLP / TESS-SPOC) light curves for all 32
bright (V=8.5..12.0) ASAS-SN MS Zero-IR-Excess candidates, download the FITS LCs,
parse them with a pure-Python FITS binary-table reader, and run strict dipper +
periodicity + centroid-shift vetting!
"""
import json, math, struct, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np

def mast_invoke(service, params, timeout=25):
    req_body = json.dumps({"service": service, "params": params, "format": "json"})
    req = urllib.request.Request(
        "https://mast.stsci.edu/api/v0/invoke",
        data=urllib.parse.urlencode({"request": req_body}).encode()
    )
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode())

def parse_fits_bintable(raw_bytes):
    """Minimal pure-Python FITS binary table parser for TESS SPOC/QLP light curves."""
    pos = 0
    n = len(raw_bytes)
    hdu_idx = 0
    while pos < n:
        # Read header blocks (2880 bytes each)
        hdr_cards = {}
        while pos < n:
            blk = raw_bytes[pos:pos+2880].decode("ascii", errors="ignore")
            pos += 2880
            ended = False
            for i in range(0, 2880, 80):
                card = blk[i:i+80]
                if card.startswith("END     "):
                    ended = True
                    break
                if "=" in card[:10]:
                    k = card[:8].strip()
                    v = card[10:].split("/")[0].strip().strip("'").strip()
                    hdr_cards[k] = v
            if ended:
                break
        naxis = int(hdr_cards.get("NAXIS", 0))
        bitpix = int(hdr_cards.get("BITPIX", 8))
        pcount = int(hdr_cards.get("PCOUNT", 0))
        gcount = int(hdr_cards.get("GCOUNT", 1))
        data_bytes = 0
        if naxis > 0:
            sz = abs(bitpix) // 8
            for ax in range(1, naxis + 1):
                sz *= int(hdr_cards.get(f"NAXIS{ax}", 0))
            data_bytes = (sz + pcount) * gcount
        padded = ((data_bytes + 2879) // 2880) * 2880

        if hdr_cards.get("XTENSION") == "BINTABLE" and hdu_idx == 1:
            tfields = int(hdr_cards.get("TFIELDS", 0))
            nrows = int(hdr_cards.get("NAXIS2", 0))
            row_len = int(hdr_cards.get("NAXIS1", 0))
            cols = []
            offset = 0
            type_map = {"D": ("d", 8), "E": ("f", 4), "J": ("i", 4), "K": ("q", 8), "I": ("h", 2), "B": ("B", 1), "L": ("B", 1), "A": ("s", 1)}
            for f_i in range(1, tfields + 1):
                name = hdr_cards.get(f"TTYPE{f_i}", "").strip()
                tform = hdr_cards.get(f"TFORM{f_i}", "").strip()
                cnt_str = "".join(ch for ch in tform if ch.isdigit())
                cnt = int(cnt_str) if cnt_str else 1
                code = "".join(ch for ch in tform if ch.isalpha())[-1]
                fmt_ch, bsz = type_map.get(code, ("B", 1))
                cols.append((name, offset, cnt, fmt_ch, bsz))
                offset += cnt * bsz

            # Extract TIME, PDCSAP_FLUX / SAP_FLUX / KSPSAP_FLUX, QUALITY, MOM_CENTR1/2
            wanted = {"TIME", "PDCSAP_FLUX", "SAP_FLUX", "KSPSAP_FLUX", "QUALITY", "MOM_CENTR1", "MOM_CENTR2"}
            out = {}
            buf = memoryview(raw_bytes)[pos:pos + nrows * row_len]
            for name, off, cnt, fmt_ch, bsz in cols:
                if name in wanted and cnt == 1:
                    dt = np.dtype(">" + fmt_ch)
                    arr = np.ndarray(shape=(nrows,), dtype=dt, buffer=buf, offset=off, strides=(row_len,))
                    out[name] = arr.astype(np.float64)
            return out

        pos += padded
        hdu_idx += 1
    return None

def fast_ls(t, y, pmin=0.2, pmax=14.0, nfreq=8000):
    # Subsample to at most 4000 points for speed
    if len(t) > 4000:
        idx = np.linspace(0, len(t) - 1, 4000).astype(int)
        t, y = t[idx], y[idx]
    y0 = y - np.mean(y)
    var = np.var(y0)
    if var < 1e-12:
        return None, 0.0
    freqs = np.linspace(1.0 / pmax, 1.0 / pmin, nfreq)
    best_p, best_pow = None, 0.0
    for fchunk in np.array_split(freqs, 16):
        ang = 2.0 * np.pi * np.outer(fchunk, t)
        c = np.cos(ang); s = np.sin(ang)
        xc = c @ y0; xs = s @ y0
        cc = np.sum(c * c, axis=1) + 1e-12
        ss = np.sum(s * s, axis=1) + 1e-12
        pw = (xc * xc / cc + xs * xs / ss) / (len(t) * var)
        i = int(np.argmax(pw))
        if pw[i] > best_pow:
            best_pow = float(pw[i])
            best_p = float(1.0 / fchunk[i])
    return best_p, best_pow

def inspect_tess_star(cand):
    tic_num = cand["tic_id"].replace("TIC ", "").strip()
    cand["tess"] = None
    if not tic_num:
        return cand
    try:
        res = mast_invoke("Mast.Caom.Filtered", {
            "columns": "obs_id,obs_collection,provenance_name,t_exptime,dataURL",
            "filters": [
                {"paramName": "target_name", "values": [tic_num]},
                {"paramName": "dataproduct_type", "values": ["timeseries"]},
                {"paramName": "obs_collection", "values": ["TESS", "HLSP"]},
            ],
            "pagesize": 15, "page": 1
        })
        rows = res.get("data", [])
        # Prefer SPOC 120s, then TESS-SPOC, then QLP
        lc_urls = []
        for pref in ["SPOC", "TESS-SPOC", "QLP"]:
            for r in rows:
                u = r.get("dataURL") or ""
                if r.get("provenance_name") == pref and u.endswith(".fits"):
                    lc_urls.append((pref, r.get("obs_id"), u))
        if not lc_urls:
            cand["tess"] = {"n_obs": len(rows), "status": "NO_FITS_LC"}
            return cand

        # Analyze up to 2 sectors per star
        sec_stats = []
        for pref, obs_id, uri in lc_urls[:2]:
            dl_url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + urllib.parse.quote(uri)
            with urllib.request.urlopen(dl_url, timeout=25) as resp:
                raw = resp.read()
            tbl = parse_fits_bintable(raw)
            if not tbl or "TIME" not in tbl:
                continue
            t = tbl["TIME"]
            flux = tbl.get("PDCSAP_FLUX")
            if flux is None or np.sum(np.isfinite(flux)) < 50:
                flux = tbl.get("SAP_FLUX")
            if flux is None or np.sum(np.isfinite(flux)) < 50:
                flux = tbl.get("KSPSAP_FLUX")
            if flux is None:
                continue
            qual = tbl.get("QUALITY", np.zeros_like(t))
            mask = np.isfinite(t) & np.isfinite(flux) & (flux > 0) & (qual == 0)
            if np.sum(mask) < 50:
                continue
            t = t[mask]
            f = flux[mask]
            med = float(np.median(f))
            fn = f / med
            # Convert to relative dip (positive = dimmer!)
            dip = 1.0 - fn
            mad = float(np.median(np.abs(dip)))
            std = float(np.std(dip))
            skew = float(np.mean(((dip - np.mean(dip)) / (std + 1e-12)) ** 3))
            max_dip_pct = float(np.max(dip) * 100.0)
            max_br_pct = float(-np.min(dip) * 100.0)
            thr = max(0.03, 5.0 * 1.4826 * mad)
            n_dip = int(np.sum(dip > thr))
            n_br = int(np.sum(dip < -thr))
            # Check centroid shift if MOM_CENTR1 available
            cent_corr = 0.0
            if "MOM_CENTR1" in tbl and "MOM_CENTR2" in tbl:
                c1 = tbl["MOM_CENTR1"][mask]
                c2 = tbl["MOM_CENTR2"][mask]
                ok = np.isfinite(c1) & np.isfinite(c2)
                if np.sum(ok) > 50 and np.std(dip[ok]) > 1e-9:
                    r1 = float(np.corrcoef(dip[ok], c1[ok])[0, 1]) if np.std(c1[ok]) > 1e-9 else 0.0
                    r2 = float(np.corrcoef(dip[ok], c2[ok])[0, 1]) if np.std(c2[ok]) > 1e-9 else 0.0
                    cent_corr = max(abs(r1), abs(r2))
            p_ls, pow_ls = fast_ls(t, dip) if (max_dip_pct > 2.0 and n_dip >= 3) else (None, 0.0)
            sec_stats.append({
                "prov": pref, "obs_id": obs_id, "N": int(len(t)),
                "span_d": round(float(t[-1] - t[0]), 2),
                "MAD_pct": round(mad * 100.0, 3),
                "max_dip_pct": round(max_dip_pct, 2),
                "max_br_pct": round(max_br_pct, 2),
                "skew": round(skew, 2),
                "n_dip": n_dip, "n_br": n_br,
                "cent_corr": round(cent_corr, 3),
                "ls_P": round(p_ls, 4) if p_ls else None,
                "ls_pow": round(pow_ls, 3),
            })
        cand["tess"] = {"n_obs": len(rows), "sectors": sec_stats}
    except Exception as e:
        cand["tess"] = {"error": str(e)}
    return cand

def main():
    t0 = time.time()
    with open("/tmp/cosmic-hunt-3-dippers/bright_tess_ms_zero_ir.json") as f:
        cands = json.load(f)
    print(f"Fetching TESS light curves for {len(cands)} bright MS zero-IR-excess stars...")
    out = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(inspect_tess_star, c) for c in cands]
        for fut in as_completed(futs):
            out.append(fut.result())

    # Sort by max dip depth * skew where max_dip_pct >= 3%
    def rank_key(c):
        secs = (c.get("tess") or {}).get("sectors") or []
        if not secs: return -999
        best = max(secs, key=lambda s: s["max_dip_pct"])
        return best["max_dip_pct"] * (1.0 if best["skew"] > 1.0 else 0.1)

    out.sort(key=rank_key, reverse=True)
    with open("/tmp/cosmic-hunt-3-dippers/bright_tess_vetted.json", "w") as f:
        json.dump(out, f, indent=2)

    print(f"\nDone in {time.time()-t0:.1f}s. TESS Light Curve Summary (all 32 bright stars):")
    for c in out:
        secs = (c.get("tess") or {}).get("sectors") or []
        if not secs:
            st = (c.get("tess") or {}).get("status") or (c.get("tess") or {}).get("error") or "NONE"
            print(f"  {c['asassn_name']} ({c['tic_id']:14s}) V={c['mean_vmag']:.2f} amp={c['amplitude']:.2f} W1-W3={c['w1_w3']:+.2f} | TESS: {st}")
            continue
        s = max(secs, key=lambda x: x["max_dip_pct"])
        print(
            f"  {c['asassn_name']} ({c['tic_id']:14s}) V={c['mean_vmag']:.2f} M_G={c['M_G']} BP-RP={c['bp_rp']:.2f} W1-W3={c['w1_w3']:+.2f} | "
            f"TESS({s['prov']} N={s['N']}): dip={s['max_dip_pct']:5.2f}% br={s['max_br_pct']:5.2f}% sk={s['skew']:+5.2f} "
            f"n={s['n_dip']}/{s['n_br']} centR={s['cent_corr']:.2f} P={s['ls_P']}({s['ls_pow']:.2f})"
        )

if __name__ == "__main__":
    main()
