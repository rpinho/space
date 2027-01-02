#!/usr/bin/env python3
"""Final verification script for COSMIC HUNT #7 (LPRTs & Radio-Active WD/M-Dwarf Binaries):
1. Inspect ZTF light curves (flare outliers vs coherent periodicity in zg & zr) for top Stokes V & LoTSS DR3 hits.
2. Compute exact Poisson & 100,000-trial Monte Carlo chance-alignment probabilities and 95% CL upper limits.
Zero assert statements (python3 -O safe).
"""
import io
import math
import requests
import pandas as pd
import numpy as np
from astropy.timeseries import LombScargle


def inspect_ztf(name, ra, dec):
    print(f"\n--- ZTF Detailed Check: {name} ({ra:.5f}, {dec:.5f}) ---")
    url = f"https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?POS=CIRCLE+{ra:.6f}+{dec:.6f}+0.0014&BAD_CATFLAGS_MASK=32768&FORMAT=CSV"
    r = requests.get(url, timeout=25)
    if r.status_code != 200 or len(r.text.splitlines()) < 15:
        print(f"  No ZTF data (HTTP {r.status_code})")
        return
    df = pd.read_csv(io.StringIO(r.text))
    for filt, grp in df.groupby("filtercode"):
        if len(grp) < 15:
            continue
        t = grp["hjd"].values
        y = grp["mag"].values
        dy = grp["magerr"].values
        med = float(np.median(y))
        mad = float(np.median(np.abs(y - med)))
        # Clip 3.5-sigma flare outliers to test whether periodicity is real or flare-driven!
        sig_rob = max(1.4826 * mad, 0.01)
        keep = np.abs(y - med) < 3.5 * sig_rob
        n_out = int((~keep).sum())
        tc, yc, dyc = t[keep], y[keep], dy[keep]
        if len(tc) < 15:
            continue
        ls = LombScargle(tc, yc, dyc)
        freq = np.linspace(0.2, 288.0, 50000)
        pwr = ls.power(freq)
        # Exclude sidereal harmonics
        sid = 1.0027379
        k_near = np.round(freq / sid)
        mask = ~((k_near >= 1) & (np.abs(freq - k_near * sid) < 0.015 * np.maximum(1.0, k_near * 0.25)))
        idx = int(np.argmax(np.where(mask, pwr, -1.0)))
        best_f = float(freq[idx])
        best_p_hr = 24.0 / best_f
        fap = float(ls.false_alarm_probability(pwr[idx]))
        # Peak-to-peak amplitude of sinusoidal fit
        amp = float(np.ptp(ls.model(tc, best_f)))
        print(
            f"  {filt}: N={len(y)} (clipped {n_out} flare/outliers -> {len(tc)}), "
            f"med={med:.3f}, rob_std={sig_rob:.4f}, best_P={best_p_hr:.4f} hr ({best_p_hr*60:.2f} min), "
            f"pwr={pwr[idx]:.4f}, amp={amp:.4f} mag, FAP={fap:.2e}"
        )


def mc_chance_alignment(n_stars, radius_arcsec, density_per_deg2, n_obs, n_trials=100000, seed=42):
    rng = np.random.default_rng(seed)
    area_deg2 = math.pi * (radius_arcsec / 3600.0) ** 2
    lam = n_stars * density_per_deg2 * area_deg2
    draws = rng.poisson(lam, size=n_trials)
    p_ge = float(np.mean(draws >= n_obs))
    return lam, p_ge


def main():
    targets = [
        ("RACS-LOW2 J084028.3+182356 (M6/7 d=13.6pc)", 130.118056, 18.399044),
        ("RACS-LOW2 J192649.6+164257 (M3V d=20.9pc)", 291.706706, 16.715978),
        ("RACS-LOW2 J150939.1-133213 (M3V d=52.6pc)", 227.412917, -13.537083),
        ("ILTJ153450.53+180004.9 (NSS M4.5V d=17.1pc)", 233.710489, 18.001589),
    ]
    for name, ra, dec in targets:
        inspect_ztf(name, ra, dec)

    print("\n=== 100,000-TRIAL MONTE CARLO POISSON CHANCE-ALIGNMENT & 95% CL UPPER LIMITS ===")
    # LoTSS DR3 source density: ~13.6M sources over ~19,000 deg^2 = ~715 / deg^2 (all); ~320 / deg^2 (compact S-code dc_maj < 3'')
    lam2, p2 = mc_chance_alignment(6635, 2.0, 715.0, 3)
    print(f"Channel 2 (6,635 northern WDs/bridge <100pc x LoTSS DR3, r<=2.0''): expected={lam2:.2f}, observed=3, P_MC(>=3)={p2:.4f}")

    # Channel 3: 9,848 northern NSS faint binaries (<300pc) x LoTSS DR3 compact point sources (dc_maj < 3'', ~320/deg^2), r <= 0.82''
    lam3_pt, p3_pt = mc_chance_alignment(9848, 0.82, 320.0, 2)
    print(f"Channel 3 (9,848 northern NSS binaries <300pc x LoTSS DR3 point-sources, r<=0.82''): expected={lam3_pt:.3f}, observed=2, P_MC(>=2)={p3_pt:.4f}")

    # Channel 3 all (r <= 0.82'', all LoTSS DR3 ~715/deg^2, 3 hits)
    lam3_all, p3_all = mc_chance_alignment(9848, 0.82, 715.0, 3)
    print(f"Channel 3 (9,848 northern NSS binaries <300pc x LoTSS DR3 all, r<=0.82''): expected={lam3_all:.3f}, observed=3, P_MC(>=3)={p3_all:.4f}")

    # 95% CL upper limit on radio-loud LPRT WD/bridge fraction within 100 pc (0 surviving uncataloged LPRTs out of 6,635 northern WDs * 0.88 LoTSS DR3 sky coverage = 5,839 effective WDs)
    n_eff = 6635 * 0.88
    ul_frac = 2.9957 / n_eff
    # Volume of northern hemisphere within 100 pc covered by LoTSS DR3 (0.88 * 0.5 * 4/3 pi 100^3)
    vol_pc3 = 0.88 * 0.5 * (4.0 / 3.0) * math.pi * (100.0 ** 3)
    ul_rho = 2.9957 / vol_pc3
    print(f"95% CL Upper Limit (0 surviving LPRT/radio-loud WDs in LoTSS DR3 <100pc, N_eff={n_eff:.0f}):")
    print(f"  Fraction f_LPRT < {ul_frac*100:.4f}% (1 in {int(1/ul_frac):,})")
    print(f"  Local space density rho_LPRT(S_144MHz > 0.5 mJy, d < 100 pc) < {ul_rho:.2e} pc^-3")


if __name__ == "__main__":
    main()
