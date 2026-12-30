#!/usr/bin/env python3
"""
Part 2: Blind 100-1200 Hz Barycentered Coherent/Semi-Coherent FFT + Acceleration (f_dot)
AMXP Search across 8 Public NASA HEASARC NICER Neutron-Star LMXBs.
"""
import glob
import json
import math
import os
import time
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from astropy import units as u
from scipy.stats import chi2

CAT_JSON = "./results/part2_targets_catalog.json"
RAW_ROOT = "./raw_sources/part2"
OUT_JSON = "./results/part2_blind_hunt.json"
C_MPS = 299792458.0

# Search parameters
DT = 1.0 / 4096.0      # 244.14 us -> Nyquist 2048 Hz
SEG_T = 256.0          # 256 s coherent segments -> N_bins = 1,048,576 (2^20), df = 1/256 Hz = 3.90625 mHz
N_BINS = 1 << 20       # 1,048,576
F_MIN = 100.0
F_MAX = 1200.0
Z_GRID = np.arange(-16, 17, 2)  # 17 acceleration trials (z = f_dot * T^2, |f_dot| <= 2.44e-4 Hz/s)


def unit_vec(ra_deg, dec_deg):
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)], dtype=np.float64)


def load_nicer_segments(slug, ra_deg, dec_deg):
    nhat = unit_vec(ra_deg, dec_deg)
    tdir = os.path.join(RAW_ROOT, slug)
    evt_files = sorted(glob.glob(os.path.join(tdir, "ni*_0mpu7_cl.evt.gz")))
    segs = []
    total_phot = 0
    total_exp = 0.0
    obsids_used = []

    for ef in evt_files:
        oid = os.path.basename(ef)[2:12]
        of = os.path.join(tdir, f"ni{oid}.orb.gz")
        if not os.path.exists(of):
            continue
        with fits.open(ef) as hd:
            eh = hd["EVENTS"].header
            ev = hd["EVENTS"].data
            if ev is None or len(ev) < 1000:
                continue
            mjdref = float(eh["MJDREFI"]) + float(eh["MJDREFF"])
            tze = float(eh.get("TIMEZERO", 0.0))
            t_tt = np.asarray(ev["TIME"], dtype=np.float64) + tze
            pi = np.asarray(ev["PI"], dtype=np.int32)
            gti = hd["GTI"].data
            gs = np.asarray(gti["START"], dtype=np.float64) + tze
            ge = np.asarray(gti["STOP"], dtype=np.float64) + tze

        with fits.open(of) as ohd:
            od = ohd["ORBIT"].data
            tzo = float(ohd["ORBIT"].header.get("TIMEZERO", 0.0))
            ot = np.asarray(od["TIME"], dtype=np.float64) + tzo
            ox = np.asarray(od["X"], dtype=np.float64)
            oy = np.asarray(od["Y"], dtype=np.float64)
            oz = np.asarray(od["Z"], dtype=np.float64)

        # Energy filter 0.8 - 10.0 keV (PI 80..1000)
        m_e = (pi >= 80) & (pi <= 1000)
        t_tt = t_tt[m_e]
        pi = pi[m_e]
        order = np.argsort(t_tt)
        t_tt = t_tt[order]
        pi = pi[order]

        # Barycentric TDB correction
        tg = np.linspace(t_tt[0] - 10.0, t_tt[-1] + 10.0, max(5, int((t_tt[-1] - t_tt[0]) / 10.0) + 2))
        tg_mjd = mjdref + tg / 86400.0
        ta = Time(tg_mjd, format="mjd", scale="tt")
        exyz = get_body_barycentric("earth", ta).xyz.to(u.m).value
        dt_e = np.interp(t_tt, tg, (nhat[0] * exyz[0] + nhat[1] * exyz[1] + nhat[2] * exyz[2]) / C_MPS + (ta.tdb.mjd - tg_mjd) * 86400.0)
        dt_s = (nhat[0] * np.interp(t_tt, ot, ox) + nhat[1] * np.interp(t_tt, ot, oy) + nhat[2] * np.interp(t_tt, ot, oz)) / C_MPS
        t_bary = t_tt + dt_e + dt_s
        obsids_used.append(oid)

        for s0, s1 in zip(gs, ge):
            dur = s1 - s0
            if dur < SEG_T:
                continue
            n_ch = int(dur // SEG_T)
            for k in range(n_ch):
                c0 = s0 + k * SEG_T
                c1 = c0 + SEG_T
                i0 = np.searchsorted(t_tt, c0, side="left")
                i1 = np.searchsorted(t_tt, c1, side="right")
                if i1 - i0 < 500:
                    continue
                tb = t_bary[i0:i1]
                # Exclude segments containing bright Type-I X-ray bursts (max 2s rate > 5x median 2s rate)
                c2s, _ = np.histogram(tb, bins=np.arange(tb[0], tb[-1] + 2.0, 2.0))
                if len(c2s) > 10 and np.max(c2s) > 5.0 * max(10.0, np.median(c2s)):
                    continue
                segs.append({"obsid": oid, "t": tb, "pi": pi[i0:i1]})
                total_phot += len(tb)
                total_exp += SEG_T

    return segs, obsids_used, total_phot, total_exp


def build_accel_kernels(z_grid):
    """Precompute exact Fourier-domain acceleration convolution kernels (Ransom et al. 2002)."""
    kernels = {}
    for z in z_grid:
        if z == 0:
            kernels[int(z)] = None
            continue
        # Half-width of kernel in bins
        hw = max(4, int(abs(z) // 2) + 4)
        # Time-domain chirp on fine grid -> small FFT response
        m = 2 * hw + 1
        # Analytical Fresnel/Dirichlet kernel via dense numerical quadrature
        u_grid = np.linspace(-0.5, 0.5, 512, endpoint=False)
        du = 1.0 / len(u_grid)
        dk = np.arange(-hw, hw + 1, dtype=np.float64)[:, None]
        # Response for a signal with drift z bins over [0, 1]: exp(-i*pi*z*u^2 - 2*pi*i*dk*u)
        kern = np.sum(np.exp(-1j * np.pi * z * (u_grid[None, :] ** 2) - 2j * np.pi * dk * u_grid[None, :]), axis=1) * du
        # Normalize so unit-variance complex Gaussian noise keeps variance = 1 (Leahy mean = 2)
        kern = kern / np.sqrt(np.sum(np.abs(kern) ** 2))
        kernels[int(z)] = kern
    return kernels


def is_instrumental_freq(f):
    """Flag exact integer/power-of-two clock harmonics within 0.01 Hz."""
    if abs(f - round(f)) < 0.01 and int(round(f)) in (100, 128, 200, 256, 300, 400, 500, 512, 600, 640, 768, 800, 1000, 1024, 1200):
        return True
    return False


def search_target(name, info, kernels):
    slug = name.lower().replace(" ", "_").replace("-", "_")
    segs, obsids, nphot, texp = load_nicer_segments(slug, info["ra"], info["dec"])
    if not segs:
        return {"target": name, "status": "NO_SEGMENTS"}

    # Cap to at most 40 clean 256s segments (~10.2 ks) per target for fast uniform sensitivity
    if len(segs) > 40:
        segs = segs[:40]
        nphot = sum(len(s["t"]) for s in segs)
        texp = len(segs) * SEG_T

    freqs = np.fft.rfftfreq(N_BINS, d=DT)
    k0 = int(np.searchsorted(freqs, F_MIN))
    k1 = int(np.searchsorted(freqs, F_MAX))
    f_band = freqs[k0:k1]
    nf = len(f_band)

    n_segs = len(segs)
    stack_z0 = np.zeros(nf, dtype=np.float64)
    best_single = {"power": 0.0, "freq_hz": 0.0, "z": 0, "seg_idx": -1, "obsid": ""}
    burst_f = info.get("f_burst_hz")
    best_burst_band = {"power": 0.0, "freq_hz": 0.0, "z": 0} if burst_f else None

    for si, seg in enumerate(segs):
        t = seg["t"]
        t0 = t[0]
        idx = ((t - t0) / DT).astype(np.int64)
        idx = idx[(idx >= 0) & (idx < N_BINS)]
        n_s = len(idx)
        lc = np.bincount(idx, minlength=N_BINS).astype(np.float64)
        fft_c = np.fft.rfft(lc)[k0:k1]
        # Leahy normalization: P = 2 * |fft|^2 / N_phot
        norm = math.sqrt(2.0 / n_s)
        a = fft_c * norm
        p0 = (a.real * a.real + a.imag * a.imag)
        stack_z0 += p0

        # Check all acceleration trials
        for z_val, kern in kernels.items():
            if kern is None:
                pz = p0
            else:
                conv = np.convolve(a, kern, mode="same")
                pz = conv.real * conv.real + conv.imag * conv.imag
            mi = int(np.argmax(pz))
            mp = float(pz[mi])
            mf = float(f_band[mi])
            if mp > best_single["power"] and not is_instrumental_freq(mf):
                best_single = {"power": mp, "freq_hz": mf, "z": int(z_val), "seg_idx": si, "obsid": seg["obsid"]}
            if burst_f is not None:
                bm0 = max(0, int((burst_f - 5.0 - F_MIN) * SEG_T))
                bm1 = min(nf, int((burst_f + 5.0 - F_MIN) * SEG_T))
                if bm1 > bm0:
                    bi = bm0 + int(np.argmax(pz[bm0:bm1]))
                    bp = float(pz[bi])
                    if bp > best_burst_band["power"]:
                        best_burst_band = {"power": bp, "freq_hz": float(f_band[bi]), "z": int(z_val)}

    # Evaluate global significance with exact look-elsewhere trials
    n_trials_single = n_segs * nf * len(kernels)
    p_single_raw = float(chi2.sf(best_single["power"], 2))
    p_single_global = min(1.0, p_single_raw * n_trials_single)

    # Stacked (un-accelerated) significance
    si_max = int(np.argmax(stack_z0))
    stack_max_p = float(stack_z0[si_max])
    stack_max_f = float(f_band[si_max])
    p_stack_raw = float(chi2.sf(stack_max_p, 2 * n_segs))
    p_stack_global = min(1.0, p_stack_raw * nf)

    # Burst-band targeted trials (+/- 5 Hz around known burst oscillation)
    burst_p_global = None
    if best_burst_band is not None:
        n_trials_burst = n_segs * int(10.0 * SEG_T) * len(kernels)
        burst_p_global = min(1.0, float(chi2.sf(best_burst_band["power"], 2)) * n_trials_burst)
        best_burst_band["p_global_burst_band"] = round(burst_p_global, 4)

    # 95% CL upper limit on fractional rms pulsation amplitude (single-segment coherent, Groth 1975)
    # P_ul95 ~ P_max + 2 * sqrt(P_max * 6) -> conservative: use chi2 threshold for 95% detection at median segment count
    mean_n_seg = nphot / n_segs
    # Binning sinc attenuation at 500 Hz for f_Nyq=2048 Hz: sinc(500/4096) ~ 0.976
    p_thresh_95 = max(best_single["power"], 2.0 * math.log(n_trials_single / 0.05))
    rms_ul95_single_pct = 100.0 * math.sqrt(p_thresh_95 / mean_n_seg) / 0.976
    # Semi-coherent stack 95% UL (for low-acceleration / face-on orbits)
    p_stack_thresh = float(chi2.isf(0.05 / nf, 2 * n_segs))
    excess_ul = max(1.0, p_stack_thresh - 2.0 * n_segs)
    rms_ul95_stack_pct = 100.0 * math.sqrt(excess_ul / nphot) / 0.976

    verdict = "CANDIDATE_DETECTED" if (p_single_global < 0.001 or p_stack_global < 0.001) else "NULL_UPPER_LIMIT"
    res = {
        "target": name,
        "obsids": obsids,
        "n_segments_256s": n_segs,
        "exposure_s": int(texp),
        "n_photons_0p8_10keV": int(nphot),
        "mean_rate_cps": round(nphot / texp, 1),
        "f_burst_known_hz": burst_f,
        "best_single_accel": {
            "power": round(best_single["power"], 2),
            "freq_hz": round(best_single["freq_hz"], 4),
            "z_drift": best_single["z"],
            "obsid": best_single["obsid"],
            "n_trials": n_trials_single,
            "p_global": float(f"{p_single_global:.3e}"),
        },
        "best_stack_z0": {
            "power": round(stack_max_p, 1),
            "noise_2M": 2 * n_segs,
            "freq_hz": round(stack_max_f, 4),
            "p_global": float(f"{p_stack_global:.3e}"),
        },
        "best_burst_band": best_burst_band,
        "rms_ul95_single_pct": round(rms_ul95_single_pct, 2),
        "rms_ul95_stack_pct": round(rms_ul95_stack_pct, 2),
        "verdict": verdict,
    }
    print(f"  {name:14s}: {n_segs:2d}x256s ({nphot:8,d} ph, {nphot/texp:5.0f} c/s) | "
          f"max P_acc={best_single['power']:5.1f} @ {best_single['freq_hz']:7.2f} Hz (z={best_single['z']:+3d}, p_glob={p_single_global:.2e}) | "
          f"stack={stack_max_p:5.1f}/{2*n_segs} (p={p_stack_global:.2e}) | UL95={rms_ul95_single_pct:.2f}% / {rms_ul95_stack_pct:.2f}% -> {verdict}")
    return res


def main():
    t0 = time.time()
    with open(CAT_JSON) as f:
        cat = json.load(f)
    kernels = build_accel_kernels(Z_GRID)
    print(f"Part 2 Blind 100-1200 Hz Acceleration Search across {len(cat)} NICER NS-LMXBs ({len(kernels)} z-trials, T={SEG_T}s)...")
    results = []
    for name, info in cat.items():
        results.append(search_target(name, info, kernels))

    out = {
        "search_config": {
            "freq_range_hz": [F_MIN, F_MAX],
            "seg_duration_s": SEG_T,
            "dt_s": DT,
            "nyquist_hz": 0.5 / DT,
            "z_grid": [int(z) for z in Z_GRID],
            "energy_band_keV": [0.8, 10.0],
        },
        "targets": results,
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted Part 2 blind search in {time.time() - t0:.1f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
