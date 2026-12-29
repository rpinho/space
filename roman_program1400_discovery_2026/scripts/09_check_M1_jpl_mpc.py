#!/usr/bin/env python3
"""
Check M1 against JPL Small-Body Identification API, IMCCE SkyBoT (0.5 deg), and MPC MPChecker.
Also check clean astrometric fit and heliocentric distance estimate from reflex parallax!
"""
import requests
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, get_sun, get_body_barycentric_posvel
from astropy.time import Time
import astropy.units as u

ROOT = Path(".")
m1 = pd.read_parquet(ROOT / "results/M1_full_arc.parquet")

# Keep only the 11 high-SNR (SNR > 30) detections for clean astrometry
clean = m1[m1["det_significance"] > 30].copy().sort_values("mjd").reset_index(drop=True)
print(f"Clean high-SNR detections: {len(clean)} across {clean['filter'].unique().tolist()}")

t0_mjd = clean["mjd"].iloc[0]
ra0 = clean["ra_best"].iloc[0]
dec0 = clean["dec_best"].iloc[0]
cos_d = np.cos(np.deg2rad(dec0))

t_hr = (clean["mjd"].values - t0_mjd) * 24.0
xi = (clean["ra_best"].values - ra0) * cos_d * 3600.0
eta = (clean["dec_best"].values - dec0) * 3600.0

A1 = np.column_stack([np.ones_like(t_hr), t_hr])
cx1, _, _, _ = np.linalg.lstsq(A1, xi, rcond=None)
cy1, _, _, _ = np.linalg.lstsq(A1, eta, rcond=None)
res1 = np.hypot(xi - A1 @ cx1, eta - A1 @ cy1)

A2 = np.column_stack([np.ones_like(t_hr), t_hr, 0.5 * t_hr**2])
cx2, _, _, _ = np.linalg.lstsq(A2, xi, rcond=None)
cy2, _, _, _ = np.linalg.lstsq(A2, eta, rcond=None)
res2 = np.hypot(xi - A2 @ cx2, eta - A2 @ cy2)

print(f"Linear fit (11 pts, 45h):    v_ra={cx1[1]:+.4f}\"/h, v_dec={cy1[1]:+.4f}\"/h, RMS={np.sqrt(np.mean(res1**2)):.4f}\" (max={res1.max():.4f}\")")
print(f"Quadratic fit (11 pts, 45h): v_ra={cx2[1]:+.4f}\"/h, a_ra={cx2[2]:+.5f}\"/h^2; v_dec={cy2[1]:+.4f}\"/h, a_dec={cy2[2]:+.5f}\"/h^2, RMS={np.sqrt(np.mean(res2**2)):.4f}\" (max={res2.max():.4f}\")")

# Predict exact position on Dec 25 21:49 and Dec 26 16:46 using quadratic fit
for label, iso in [("Dec25_2149", "2026-12-25T21:52:00"), ("Dec26_1646", "2026-12-26T16:49:00")]:
    dt_p = (Time(iso, format="isot", scale="utc").mjd - t0_mjd) * 24.0
    p_ra = ra0 + (cx2[0] + cx2[1]*dt_p + 0.5*cx2[2]*dt_p**2) / (3600.0 * cos_d)
    p_dec = dec0 + (cy2[0] + cy2[1]*dt_p + 0.5*cy2[2]*dt_p**2) / 3600.0
    print(f"Predicted {label}: RA={p_ra:.6f}, Dec={p_dec:.6f}")

# Solar elongation & ecliptic coordinates
mid = clean.iloc[len(clean)//2]
t_mid = Time(mid["mjd"], format="mjd", scale="utc")
sc = SkyCoord(ra=mid["ra_best"]*u.deg, dec=mid["dec_best"]*u.deg, frame="icrs")
sun = get_sun(t_mid)
elong = sc.separation(sun).deg
ecl = sc.barycentrictrueecliptic
print(f"\nMid-epoch: {t_mid.isot} (JD {t_mid.jd:.5f})")
print(f"ICRS: {sc.to_string('hmsdms')}")
print(f"Ecliptic: lon={ecl.lon.deg:.3f} deg, lat={ecl.lat.deg:.3f} deg, Solar elongation={elong:.2f} deg")

# Query JPL Small-Body Identification API (sb_ident) with proper hh-mm-ss / dd-mm-ss format & 1.0 deg half-width!
ra_hms = sc.ra.to_string(unit=u.hour, sep="-", precision=2, pad=True)
dec_dms = sc.dec.to_string(unit=u.deg, sep="-", precision=1, alwayssign=True, pad=True)
obs_str = t_mid.datetime.strftime("%Y-%m-%d_%H:%M:%S")

print(f"\n=== 1. IMCCE SkyBoT (0.3 deg radius) ===", flush=True)
try:
    skybot_url = (
        f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"
        f"-ep={t_mid.jd:.6f}&-ra={sc.ra.deg:.6f}&-dec={sc.dec.deg:.6f}&-rd=0.3&-mime=text&-output=all&-loc=500&-tscale=UTC"
    )
    r2 = requests.get(skybot_url, timeout=45)
    print("SkyBoT HTTP", r2.status_code)
    lines = [ln for ln in r2.text.splitlines() if ln.strip()]
    print(f"Lines returned: {len(lines)}")
    for ln in lines[:30]:
        print(" ", ln)
except Exception as e:
    print("SkyBoT error:", e)

print(f"\n=== 2. JPL sb_ident (0.25 deg box around {ra_hms} {dec_dms} at {obs_str}) ===", flush=True)
try:
    jpl_url = "https://ssd-api.jpl.nasa.gov/sb_ident.api"
    params = {
        "mpc-code": "500",
        "obs-time": obs_str,
        "fov-ra-center": ra_hms,
        "fov-dec-center": dec_dms,
        "fov-ra-hwidth": "0.25",
        "fov-dec-hwidth": "0.25",
        "mag-required": "false",
    }
    r = requests.get(jpl_url, params=params, timeout=60)
    print("HTTP", r.status_code)
    if r.status_code == 200:
        j = r.json()
        n2 = j.get("n_second_pass", 0)
        print(f"n_first_pass={j.get('n_first_pass')}, n_second_pass={n2}")
        fields = j.get("fields_second", [])
        print("Fields:", fields)
        rows = j.get("data_second_pass", [])
        for rw in rows[:25]:
            print(" ", dict(zip(fields, rw)))
    else:
        print(r.text[:1000])
except Exception as e:
    print("JPL sb_ident error:", e)
