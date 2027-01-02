#!/usr/bin/env python3
"""Pure-NumPy FITS BINTABLE reader, weighted Lomb-Scargle, and IRSA ZTF fetcher."""
import csv
import io
import math
import re
import urllib.parse
import urllib.request
import numpy as np


def read_fits_bintable(path, hdu_index=1):
    """Read a FITS BINTABLE HDU into a numpy structured array."""
    with open(path, "rb") as f:
        cur_hdu = 0
        while True:
            header_cards = []
            while True:
                block = f.read(2880)
                if not block:
                    raise ValueError(f"EOF before HDU {hdu_index}")
                end_found = False
                for i in range(0, 2880, 80):
                    card = block[i : i + 80].decode("ascii", errors="replace")
                    header_cards.append(card)
                    if card.startswith("END     "):
                        end_found = True
                        break
                if end_found:
                    break

            hdr = {}
            for card in header_cards:
                if "=" in card[:10]:
                    key = card[:8].strip()
                    val = card[10:].split("/")[0].strip()
                    if val.startswith("'") and val.endswith("'"):
                        val = val[1:-1].strip()
                    elif val in ("T", "F"):
                        val = val == "T"
                    else:
                        try:
                            val = int(val)
                        except ValueError:
                            try:
                                val = float(val)
                            except ValueError:
                                pass
                    hdr[key] = val

            naxis = hdr.get("NAXIS", 0)
            bitpix = abs(hdr.get("BITPIX", 8)) // 8
            pcount = hdr.get("PCOUNT", 0)
            gcount = hdr.get("GCOUNT", 1)
            if naxis == 0:
                data_bytes = 0
            else:
                nelem = 1
                for ax in range(1, naxis + 1):
                    nelem *= hdr.get(f"NAXIS{ax}", 0)
                data_bytes = bitpix * gcount * (pcount + nelem)
            padded_bytes = ((data_bytes + 2879) // 2880) * 2880

            if cur_hdu == hdu_index:
                raw = f.read(data_bytes)
                tfields = hdr["TFIELDS"]
                nrows = hdr["NAXIS2"]
                row_size = hdr["NAXIS1"]
                type_map = {
                    "L": "b",
                    "B": "u1",
                    "I": ">i2",
                    "J": ">i4",
                    "K": ">i8",
                    "E": ">f4",
                    "D": ">f8",
                    "A": "S",
                }
                fields = []
                for col in range(1, tfields + 1):
                    name = str(hdr[f"TTYPE{col}"]).strip()
                    tform = str(hdr[f"TFORM{col}"]).strip()
                    m = re.match(r"^(\d*)([A-Z])", tform)
                    if not m:
                        raise ValueError(f"Unsupported TFORM {tform}")
                    rep = int(m.group(1)) if m.group(1) else 1
                    code = m.group(2)
                    if code == "A":
                        dt = f"S{rep}"
                        fields.append((name, dt))
                    else:
                        dt = type_map[code]
                        if rep == 1:
                            fields.append((name, dt))
                        else:
                            fields.append((name, dt, (rep,)))
                dtype = np.dtype(fields)
                if dtype.itemsize != row_size:
                    raise ValueError(f"Row size mismatch: {dtype.itemsize} != {row_size}")
                return np.frombuffer(raw[: nrows * row_size], dtype=dtype)
            else:
                f.seek(padded_bytes, 1)
                cur_hdu += 1


def fetch_ztf_lightcurve(ra, dec, radius_arcsec=2.0, timeout=30):
    """Fetch ZTF DR24 light curve from IRSA for (ra, dec) in degrees."""
    rad_deg = radius_arcsec / 3600.0
    url = (
        "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?"
        f"POS=CIRCLE+{ra:.6f}+{dec:.6f}+{rad_deg:.6f}"
        "&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
    )
    req = urllib.request.Request(url, headers={"User-Agent": "CosmicHunt9/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    rows = {"zg": [], "zr": [], "zi": []}
    reader = csv.DictReader(io.StringIO(text))
    for r in reader:
        fc = r.get("filtercode", "").strip()
        if fc not in rows:
            continue
        try:
            mjd = float(r["mjd"])
            mag = float(r["mag"])
            err = float(r["magerr"])
            catflags = int(r.get("catflags", "0"))
        except (ValueError, KeyError):
            continue
        if catflags == 0 and math.isfinite(mjd) and math.isfinite(mag) and err > 0:
            rows[fc].append((mjd, mag, err))
    out = {}
    for fc, pts in rows.items():
        if pts:
            arr = np.array(pts, dtype=np.float64)
            arr = arr[np.argsort(arr[:, 0])]
            out[fc] = arr
        else:
            out[fc] = np.empty((0, 3), dtype=np.float64)
    return out


def lomb_scargle_weighted(t, y, dy, f_min=0.5, f_max=20.0, oversample=5, chunk_size=2000):
    """Floating-mean weighted Lomb-Scargle periodogram (Zechmeister & Kurster 2009)."""
    t = np.asarray(t, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    dy = np.asarray(dy, dtype=np.float64)
    t0 = t.min()
    tt = t - t0
    baseline = tt.max()
    if baseline <= 0 or len(t) < 10:
        return np.array([]), np.array([])

    df = 1.0 / (oversample * baseline)
    n_freq = int(math.ceil((f_max - f_min) / df))
    # Cap n_freq at 400k for speed while preserving fine sampling
    if n_freq > 400000:
        n_freq = 400000
    freqs = np.linspace(f_min, f_max, n_freq)

    w = 1.0 / np.maximum(dy, 0.005) ** 2
    w /= np.sum(w)
    y_mean = np.sum(w * y)
    ym = y - y_mean
    YY = np.sum(w * ym * ym)
    if YY <= 0:
        return freqs, np.zeros_like(freqs)

    wy = w * ym
    power = np.empty(n_freq, dtype=np.float64)

    for i0 in range(0, n_freq, chunk_size):
        i1 = min(i0 + chunk_size, n_freq)
        f_sub = freqs[i0:i1]
        omega = 2.0 * np.pi * f_sub[:, None]  # (M, 1)
        wt = omega * tt[None, :]              # (M, N)
        cos_wt = np.cos(wt)
        sin_wt = np.sin(wt)

        C = cos_wt @ w
        S = sin_wt @ w
        YC = cos_wt @ wy
        YS = sin_wt @ wy

        CC = (cos_wt * cos_wt) @ w - C * C
        SS = (sin_wt * sin_wt) @ w - S * S
        CS = (cos_wt * sin_wt) @ w - C * S

        D = CC * SS - CS * CS
        D = np.where(np.abs(D) < 1e-15, 1e-15, D)
        num = SS * YC * YC + CC * YS * YS - 2.0 * CS * YC * YS
        power[i0:i1] = np.clip(num / (YY * D), 0.0, 1.0)

    return freqs, power


def baluev_fap_approx(p_max, n_obs, f_max, baseline):
    """Conservative analytic FAP approximation (Baluev 2008 / Horne-Baliunas)."""
    if n_obs <= 4 or p_max <= 0:
        return 1.0
    if p_max >= 0.999999:
        return 0.0
    n_eff = max(1.0, f_max * baseline)
    # Exact single-frequency beta-distribution tail for floating-mean LS: (1 - P)^((N-3)/2)
    single_p = (1.0 - p_max) ** (0.5 * (n_obs - 3))
    # Baluev extreme-value factor ~ W * sqrt(P) * (1-P)^((N-4)/2)
    W = f_max * baseline * math.sqrt(4.0 * math.pi)
    tau = W * math.sqrt(p_max) * ((1.0 - p_max) ** (0.5 * (n_obs - 4)))
    fap = 1.0 - math.exp(-min(700.0, tau + single_p * n_eff))
    if tau + single_p * n_eff < 1e-8:
        fap = tau + single_p * n_eff
    return min(1.0, max(0.0, fap))


def fit_sinusoid(t, y, dy, freq):
    """Weighted least-squares fit: y(t) = c0 + a*cos(2pi f t) + b*sin(2pi f t).
    Returns (mean_mag, peak_to_peak_amp, t_max_bright, chi2_red, c0, a, b).
    Note: brighter = smaller magnitude, so minimum mag = maximum light!
    """
    t = np.asarray(t, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    dy = np.asarray(dy, dtype=np.float64)
    w = 1.0 / np.maximum(dy, 0.005) ** 2
    wt = 2.0 * np.pi * freq * t
    X = np.column_stack([np.ones_like(t), np.cos(wt), np.sin(wt)])
    Xw = X * w[:, None]
    beta = np.linalg.lstsq(Xw.T @ X, Xw.T @ y, rcond=None)[0]
    c0, a, b = beta
    amp_semi = math.hypot(a, b)
    amp_ptp = 2.0 * amp_semi
    resid = y - (X @ beta)
    chi2_red = float(np.sum((resid / np.maximum(dy, 0.005)) ** 2) / max(1, len(t) - 3))
    # Brightest light = minimum magnitude = a*cos + b*sin is at -amp_semi
    # a*cos(phi) + b*sin(phi) = amp_semi * cos(phi - phi0) where phi0 = atan2(b, a)
    # Minimum mag is at phi = phi0 + pi
    phi_max_light = (math.atan2(b, a) + math.pi) % (2.0 * math.pi)
    phase_max_light = phi_max_light / (2.0 * math.pi)
    return float(c0), float(amp_ptp), float(phase_max_light), chi2_red, float(a), float(b)


def irradiation_color_test(lc_g, lc_r, freq):
    """Test whether companion is BLUER (smaller g-r) at maximum light (minimum mag).
    Returns dict with g-r at bright phase (phase near 0 of r max light), g-r at faint phase,
    delta_color = (g-r)_faint - (g-r)_bright (POSITIVE means BLUER at max light!).
    """
    if len(lc_g) < 15 or len(lc_r) < 15:
        return None
    cg, ampg, phg, _, ag, bg = fit_sinusoid(lc_g[:, 0], lc_g[:, 1], lc_g[:, 2], freq)
    cr, ampr, phr, _, ar, br = fit_sinusoid(lc_r[:, 0], lc_r[:, 1], lc_r[:, 2], freq)
    # Evaluate fitted g(phi) and r(phi) at r's brightest phase (minimum r mag) and faintest phase
    phi_bright = 2.0 * math.pi * phr
    phi_faint = phi_bright + math.pi
    g_bright = cg + ag * math.cos(phi_bright) + bg * math.sin(phi_bright)
    r_bright = cr + ar * math.cos(phi_bright) + br * math.sin(phi_bright)
    g_faint = cg + ag * math.cos(phi_faint) + bg * math.sin(phi_faint)
    r_faint = cr + ar * math.cos(phi_faint) + br * math.sin(phi_faint)
    gr_bright = g_bright - r_bright
    gr_faint = g_faint - r_faint
    delta_gr = gr_faint - gr_bright  # > 0 means bluer at max light!
    phase_diff = abs(((phg - phr + 0.5) % 1.0) - 0.5)
    return {
        "amp_g": round(ampg, 3),
        "amp_r": round(ampr, 3),
        "amp_ratio_g_over_r": round(ampg / max(ampr, 1e-4), 3),
        "gr_bright": round(gr_bright, 3),
        "gr_faint": round(gr_faint, 3),
        "delta_gr_faint_minus_bright": round(delta_gr, 3),
        "phase_diff_cycles": round(phase_diff, 3),
        "bluer_at_max": bool(delta_gr > 0.05 and phase_diff < 0.15),
    }
