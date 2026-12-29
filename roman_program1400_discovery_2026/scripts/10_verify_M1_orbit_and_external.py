#!/usr/bin/env python3
"""
1. Query MAST for Roman spacecraft position (spatial_x/y/z) during M1 exposures.
2. Check if M1 appears in adjacent skycell 035m03x48y33 on Dec 25-26, and check why Dec 25 21:49 wasn't in m1_full.
3. Query IMCCE SkyBoT (1.0 deg radius, ALL classes including TNO/Centaur/Trojan/MBA) AND MPC MPChecker!
4. Fit exact heliocentric distance r_helio from Earth+L2 reflex motion & quadratic curvature!
"""
import requests
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
import astropy.units as u
from astroquery.mast import MastMissions

ROOT = Path(".")
OUT_DIR = ROOT / "results"
m1 = pd.read_parquet(OUT_DIR / "M1_full_arc.parquet")
clean = m1[m1["det_significance"] > 30].copy().sort_values("mjd").reset_index(drop=True)

# 1. Query IMCCE SkyBoT with 1.0 deg radius to catch ANY known object (even MBA with huge L2 parallax!)
mid = clean.iloc[len(clean)//2]
t_mid = Time(mid["mjd"], format="mjd", scale="utc")
sc = SkyCoord(ra=mid["ra_best"]*u.deg, dec=mid["dec_best"]*u.deg, frame="icrs")

print(f"=== 1. IMCCE SkyBoT 1.0 deg search around {sc.ra.deg:.6f}, {sc.dec.deg:.6f} at JD {t_mid.jd:.5f} ===", flush=True)
skybot_url = (
    f"https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?"
    f"-ep={t_mid.jd:.6f}&-ra={sc.ra.deg:.6f}&-dec={sc.dec.deg:.6f}&-rd=1.0&-mime=text&-output=all&-loc=500&-tscale=UTC"
)
r = requests.get(skybot_url, timeout=45)
print("SkyBoT HTTP", r.status_code, flush=True)
lines = [ln for ln in r.text.splitlines() if ln.strip() and not ln.startswith("#")]
print(f"Total known objects in 1.0 deg cone: {len(lines)}", flush=True)

# Parse SkyBoT rows and check BOTH close position AND slow/matching velocity (dRA ~ -1.6, dDec ~ +0.56)!
matches_slow = []
matches_close = []
for ln in lines:
    parts = [p.strip() for p in ln.split("|")]
    if len(parts) < 12:
        continue
    try:
        name = f"{parts[0]} {parts[1]}".strip()
        cls = parts[4]
        mv = parts[5]
        dist_as = float(parts[7])
        dra = float(parts[8])
        ddec = float(parts[9])
        dg = float(parts[10])
        dh = float(parts[11])
        if dist_as < 600.0:
            matches_close.append((dist_as, name, cls, mv, dra, ddec, dg, dh))
        if abs(dra - (-1.6)) < 3.0 and abs(ddec - 0.56) < 3.0:
            matches_slow.append((dist_as, name, cls, mv, dra, ddec, dg, dh))
        elif cls not in ("MB>Inner", "MB>Middle", "MB>Outer", "Hungaria", "Phocaea", "Mars-Crosser"):
            # Print ALL outer solar system objects (Trojan, Centaur, TNO, KBO, Comet) in 1 deg cone!
            matches_slow.append((dist_as, name, cls, mv, dra, ddec, dg, dh))
    except Exception:
        pass

print(f"\nKnown objects within 600\" (10 arcmin): {len(matches_close)}", flush=True)
for m in sorted(matches_close)[:15]:
    print("  CLOSE:", m)

print(f"\nKnown objects with matching slow velocity OR outer-SS class in 1.0 deg cone: {len(matches_slow)}", flush=True)
for m in sorted(matches_slow)[:25]:
    print("  OUTER/SLOW:", m)

# 2. Query MPC MPChecker (via cgi.minorplanetcenter.net) for 15 arcmin radius!
print("\n=== 2. MPC MPChecker (15 arcmin radius, limit V=26) ===", flush=True)
try:
    dt_utc = t_mid.datetime
    day_frac = dt_utc.day + (dt_utc.hour + dt_utc.minute/60.0 + dt_utc.second/3600.0)/24.0
    ra_h = sc.ra.hms
    dec_d = sc.dec.dms
    ra_str = f"{int(ra_h.h):02d} {int(ra_h.m):02d} {ra_h.s:05.2f}"
    sign = "-" if sc.dec.deg < 0 else "+"
    dec_str = f"{sign}{abs(int(dec_d.d)):02d} {abs(int(dec_d.m)):02d} {abs(dec_d.s):04.1f}"
    mpc_data = {
        "year": str(dt_utc.year),
        "month": f"{dt_utc.month:02d}",
        "day": f"{day_frac:05.2f}",
        "which": "pos",
        "ra": ra_str,
        "decl": dec_str,
        "TextArea": "",
        "radius": "15",
        "limit": "26.0",
        "oc": "500",
        "sort": "d",
        "mot": "h",
        "tmot": "t",
        "pdes": "u",
        "needed": "f",
        "ps": "n",
        "type": "p",
    }
    rmpc = requests.post("https://cgi.minorplanetcenter.net/cgi-bin/mpcheck.cgi", data=mpc_data, timeout=45)
    print("MPC HTTP", rmpc.status_code, flush=True)
    # Extract <pre> block if present
    txt = rmpc.text
    if "<pre>" in txt:
        pre = txt.split("<pre>")[1].split("</pre>")[0]
        print(pre[:2000], flush=True)
    else:
        print(txt[:1000], flush=True)
except Exception as e:
    print("MPC error:", e, flush=True)

# 3. Check Roman spacecraft ephemeris (spatial_x, spatial_y, spatial_z) for L2 exposures around M1
print("\n=== 3. Roman L2 Spacecraft Ephemeris from MAST L2 metadata ===", flush=True)
roman = MastMissions(mission="roman_wfi")
roman.TIMEOUT = 30
q_l2 = roman.query_criteria(
    program="1400", productLevel="2", optical_element="F146",
    ra=f"{sc.ra.deg-0.15}..{sc.ra.deg+0.15}", dec=f"{sc.dec.deg-0.15}..{sc.dec.deg+0.15}",
    limit=5,
    select_cols=["fileSetName", "exposure_start_time", "spatial_x", "spatial_y", "spatial_z",
                 "velocity_x", "velocity_y", "velocity_z", "ephemeris_reference_frame"]
)
print(q_l2.to_pandas().to_string(index=False), flush=True)

# 4. Compute exact heliocentric circular-orbit distance r_helio matching observed (v_ra, v_dec) at elongation=128 deg!
print("\n=== 4. Exact Reflex Parallax + Circular Orbit Distance Check ===", flush=True)
pos_e, vel_e = get_body_barycentric_posvel("earth", t_mid)
# Unit vector toward M1 in ICRS
u_hat = sc.cartesian.xyz.value  # unit vector
# Tangent basis vectors (East = e_ra, North = e_dec)
ra_rad = np.deg2rad(sc.ra.deg)
dec_rad = np.deg2rad(sc.dec.deg)
e_ra = np.array([-np.sin(ra_rad), np.cos(ra_rad), 0.0])
e_dec = np.array([-np.sin(dec_rad)*np.cos(ra_rad), -np.sin(dec_rad)*np.sin(ra_rad), np.cos(dec_rad)])

# Earth barycentric velocity in AU/hr
v_e_au_hr = vel_e.xyz.to(u.AU / u.hr).value
# Reflex angular velocity of a stationary distant object at distance Delta (AU):
# v_ang = -(v_e . e_hat) / Delta * 206265 arcsec/hr
v_reflex_ra_1au = -np.dot(v_e_au_hr, e_ra) * 206265.0
v_reflex_dec_1au = -np.dot(v_e_au_hr, e_dec) * 206265.0
print(f"Pure Earth reflex motion at Delta=1 AU: v_ra={v_reflex_ra_1au:+.2f}\"/h, v_dec={v_reflex_dec_1au:+.2f}\"/h (tot={np.hypot(v_reflex_ra_1au, v_reflex_dec_1au):.2f}\"/h)")

# For a circular prograde ecliptic orbit at heliocentric distance r_AU:
# Object barycentric pos = pos_e + Delta * u_hat; solve |pos_e + Delta * u_hat|^2 = r^2
r_e = pos_e.xyz.to(u.AU).value
# Ecliptic north pole in ICRS (obliquity 23.439 deg)
eps = np.deg2rad(23.439291)
k_ecl = np.array([0.0, -np.sin(eps), np.cos(eps)])
GM_sun_au3_hr2 = (0.01720209895**2) / (24.0**2)  # AU^3 / hr^2

print("\nCircular prograde ecliptic orbit predictions vs M1 observed (-1.57, +0.57)\"/h:")
for r_au in [2.5, 3.0, 4.0, 5.2, 10.0, 20.0, 30.0, 35.0, 40.0, 45.0, 50.0, 60.0]:
    # Solve Delta^2 + 2*(r_e.u)*Delta + (|r_e|^2 - r_au^2) = 0
    b = 2.0 * np.dot(r_e, u_hat)
    c = np.dot(r_e, r_e) - r_au**2
    disc = b**2 - 4*c
    if disc < 0:
        continue
    delta = (-b + np.sqrt(disc)) / 2.0
    r_obj = r_e + delta * u_hat
    # Prograde circular velocity perpendicular to r_obj and k_ecl
    v_dir = np.cross(k_ecl, r_obj)
    v_dir = v_dir / np.linalg.norm(v_dir)
    v_circ = np.sqrt(GM_sun_au3_hr2 / r_au) * v_dir
    v_rel = v_circ - v_e_au_hr
    vra = np.dot(v_rel, e_ra) / delta * 206265.0
    vdec = np.dot(v_rel, e_dec) / delta * 206265.0
    print(f"  r={r_au:4.1f} AU (Delta={delta:4.1f} AU): v_ra={vra:+6.2f}\"/h, v_dec={vdec:+6.2f}\"/h (tot={np.hypot(vra, vdec):5.2f}\"/h)")
