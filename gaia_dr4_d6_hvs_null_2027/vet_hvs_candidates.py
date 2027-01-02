"""100k MC Galactocentric kinematics, SIMBAD/VizieR cross-match, and multi-epoch vetting for Gaia DR4 HVS/D^6 candidates."""

import csv
import json
import math
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import numpy as np

sys.path.insert(0, "/tmp/cosmic-hunt-2-hvs")
from tap_client import gaia_query, tap_sync_csv

OUT_DIR = "/tmp/cosmic-hunt-2-hvs"
SIMBAD_TAP = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
VIZIER_ASU = "https://vizier.cds.unistra.fr/viz-bin/asu-tsv"
PS1_MEAN_API = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json"

# Exact IAU 2000 equatorial (ICRS) to Galactic rotation matrix
R_EQ_TO_GAL = np.array(
    [
        [-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
        [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
        [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669],
    ],
    dtype=np.float64,
)

# Standard Milky Way parameters (GRAVITY 2022, Bennett & Bovy 2019, Schonrich+ 2010, Reid & Brunthaler 2020)
R_SUN_KPC = 8.277
Z_SUN_KPC = 0.0208
V_SUN_KMS = np.array([11.1, 248.0, 7.25], dtype=np.float64)

# 3-component Milky Way potential (G=4.30091e-6 kpc (km/s)^2 / M_sun)
# Calibrated to v_circ(R_sun) ~ 236 km/s, v_esc(R_sun) ~ 550 km/s (McMillan 2017 / Bovy 2015)
G_KPC = 4.30091e-6
M_BULGE = 1.4e10
A_BULGE = 0.7
M_DISK = 6.8e10
A_DISK = 3.0
B_DISK = 0.28
M_NFW = 1.15e12
R_NFW = 19.0
C_NFW = 12.0
G_NFW_NORM = math.log(1.0 + C_NFW) - C_NFW / (1.0 + C_NFW)


def mw_potential(x, y, z):
    """Gravitational potential Phi(x, y, z) in (km/s)^2."""
    r = np.sqrt(x * x + y * y + z * z) + 1e-12
    R2 = x * x + y * y
    phi_bulge = -G_KPC * M_BULGE / (r + A_BULGE)
    phi_disk = -G_KPC * M_DISK / np.sqrt(R2 + (A_DISK + np.sqrt(z * z + B_DISK * B_DISK)) ** 2)
    phi_nfw = -(G_KPC * M_NFW / G_NFW_NORM) * np.log(1.0 + r / R_NFW) / r
    return phi_bulge + phi_disk + phi_nfw


def mw_accel(pos):
    """Gravitational acceleration a(x, y, z) in (km/s)^2 / kpc."""
    x, y, z = pos[0], pos[1], pos[2]
    r = math.sqrt(x * x + y * y + z * z) + 1e-12
    R2 = x * x + y * y

    # Bulge (Hernquist)
    f_b = -G_KPC * M_BULGE / (r * (r + A_BULGE) ** 2)
    ax_b, ay_b, az_b = f_b * x, f_b * y, f_b * z

    # Disk (Miyamoto-Nagai)
    sz = math.sqrt(z * z + B_DISK * B_DISK)
    az_term = A_DISK + sz
    denom_d = (R2 + az_term * az_term) ** 1.5
    f_d = -G_KPC * M_DISK / denom_d
    ax_d, ay_d = f_d * x, f_d * y
    az_d = f_d * az_term * (z / sz)

    # Halo (NFW)
    u = r / R_NFW
    f_h = -(G_KPC * M_NFW / G_NFW_NORM) * (math.log(1.0 + u) - u / (1.0 + u)) / (r ** 3)
    ax_h, ay_h, az_h = f_h * x, f_h * y, f_h * z

    return np.array([ax_b + ax_d + ax_h, ay_b + ay_d + ay_h, az_b + az_d + az_h], dtype=np.float64)


def mw_vesc(x, y, z):
    """Local escape velocity v_esc = sqrt(-2 * Phi) in km/s (truncated at 200 kpc)."""
    phi_here = mw_potential(x, y, z)
    phi_200 = mw_potential(200.0, 0.0, 0.0)
    return np.sqrt(np.maximum(0.0, -2.0 * (phi_here - phi_200)))


def integrate_backward(pos0, vel0, t_max_myr=50.0, dt_myr=0.05):
    """RK4 backward integration in the 3-component Milky Way potential.
    Units: kpc, km/s, Myr (1 km/s = 1.022712165e-3 kpc/Myr).
    """
    KMS_TO_KPC_MYR = 1.022712165e-3
    ACC_TO_KMS_MYR = 1.022712165e-3  # (km/s)^2 / kpc -> (km/s)/Myr
    pos = pos0.astype(np.float64).copy()
    vel = vel0.astype(np.float64).copy()

    r_min_gc = float(np.linalg.norm(pos))
    t_min_gc = 0.0
    z_cross_t = None
    z_cross_R = None

    n_steps = int(t_max_myr / dt_myr)
    dt = -dt_myr
    prev_z = float(pos[2])

    for step in range(1, n_steps + 1):
        # RK4 step
        k1_x = vel * KMS_TO_KPC_MYR
        k1_v = mw_accel(pos) * ACC_TO_KMS_MYR

        p2 = pos + 0.5 * dt * k1_x
        v2 = vel + 0.5 * dt * k1_v
        k2_x = v2 * KMS_TO_KPC_MYR
        k2_v = mw_accel(p2) * ACC_TO_KMS_MYR

        p3 = pos + 0.5 * dt * k2_x
        v3 = vel + 0.5 * dt * k2_v
        k3_x = v3 * KMS_TO_KPC_MYR
        k3_v = mw_accel(p3) * ACC_TO_KMS_MYR

        p4 = pos + dt * k3_x
        v4 = vel + dt * k3_v
        k4_x = v4 * KMS_TO_KPC_MYR
        k4_v = mw_accel(p4) * ACC_TO_KMS_MYR

        pos = pos + (dt / 6.0) * (k1_x + 2.0 * k2_x + 2.0 * k3_x + k4_x)
        vel = vel + (dt / 6.0) * (k1_v + 2.0 * k2_v + 2.0 * k3_v + k4_v)

        r_now = float(np.linalg.norm(pos))
        t_now = step * dt_myr
        if r_now < r_min_gc:
            r_min_gc = r_now
            t_min_gc = t_now

        cur_z = float(pos[2])
        if z_cross_t is None and prev_z * cur_z <= 0.0:
            frac = abs(prev_z) / (abs(prev_z) + abs(cur_z) + 1e-12)
            z_cross_t = (step - 1 + frac) * dt_myr
            z_cross_R = float(math.sqrt(pos[0] ** 2 + pos[1] ** 2))
        prev_z = cur_z

        if r_now > 150.0:
            break

    return {
        "r_min_gc_kpc": round(r_min_gc, 3),
        "t_min_gc_myr": round(t_min_gc, 2),
        "z_cross_t_myr": round(z_cross_t, 2) if z_cross_t is not None else None,
        "z_cross_R_kpc": round(z_cross_R, 3) if z_cross_R is not None else None,
    }


def run_mc_kinematics(row, n_mc=100000, seed=42, apply_plx_bias=False):
    """Vectorized 100k MC Galactocentric kinematics with exact Gaia DR4 astrometric covariance."""
    rng = np.random.default_rng(seed)

    ra_deg = float(row["ra"])
    dec_deg = float(row["dec"])
    plx = float(row["parallax"])
    plx_err = float(row["parallax_error"])
    pmra = float(row["pmra"])
    pmra_err = float(row["pmra_error"])
    pmdec = float(row["pmdec"])
    pmdec_err = float(row["pmdec_error"])

    if apply_plx_bias and row.get("tentative_parallax_bias"):
        try:
            plx = plx - float(row["tentative_parallax_bias"])
        except ValueError:
            pass

    c_pra = float(row.get("parallax_pmra_corr") or 0.0)
    c_pdec = float(row.get("parallax_pmdec_corr") or 0.0)
    c_radec = float(row.get("pmra_pmdec_corr") or 0.0)

    cov = np.array(
        [
            [plx_err ** 2, c_pra * plx_err * pmra_err, c_pdec * plx_err * pmdec_err],
            [c_pra * plx_err * pmra_err, pmra_err ** 2, c_radec * pmra_err * pmdec_err],
            [c_pdec * plx_err * pmdec_err, c_radec * pmra_err * pmdec_err, pmdec_err ** 2],
        ],
        dtype=np.float64,
    )
    eigvals, eigvecs = np.linalg.eigh(cov)
    eigvals = np.maximum(eigvals, 1e-12)
    cov_psd = eigvecs @ np.diag(eigvals) @ eigvecs.T

    mean = np.array([plx, pmra, pmdec], dtype=np.float64)
    samples = rng.multivariate_normal(mean, cov_psd, size=n_mc)
    plx_s = samples[:, 0]
    pmra_s = samples[:, 1]
    pmdec_s = samples[:, 2]

    valid = plx_s > 0.005
    plx_s = plx_s[valid]
    pmra_s = pmra_s[valid]
    pmdec_s = pmdec_s[valid]
    d_kpc = 1.0 / plx_s

    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    r_hat_eq = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
    e_ra_eq = np.array([-math.sin(ra), math.cos(ra), 0.0])
    e_dec_eq = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])

    r_hat = R_EQ_TO_GAL @ r_hat_eq
    e_ra = R_EQ_TO_GAL @ e_ra_eq
    e_dec = R_EQ_TO_GAL @ e_dec_eq

    # Galactocentric positions (Sun at X = -R_sun, Y = 0, Z = +z_sun)
    X = -R_SUN_KPC + d_kpc * r_hat[0]
    Y = d_kpc * r_hat[1]
    Z = Z_SUN_KPC + d_kpc * r_hat[2]
    r_gc = np.sqrt(X * X + Y * Y + Z * Z)

    # Heliocentric tangential velocity vector in Galactic Cartesian coords
    v_ra = 4.74047 * pmra_s * d_kpc
    v_dec = 4.74047 * pmdec_s * d_kpc
    v_tan = np.sqrt(v_ra * v_ra + v_dec * v_dec)

    v_gc_no_rv = (
        V_SUN_KMS[None, :]
        + v_ra[:, None] * e_ra[None, :]
        + v_dec[:, None] * e_dec[None, :]
    )

    # Exact RV-independent minimum Galactocentric speed: projection perpendicular to r_hat
    dot_los = v_gc_no_rv @ r_hat
    v_gc_perp = v_gc_no_rv - dot_los[:, None] * r_hat[None, :]
    v_gc_min = np.linalg.norm(v_gc_perp, axis=1)

    v_esc = mw_vesc(X, Y, Z)
    p_unbound_min = float(np.mean(v_gc_min > v_esc))
    p_unbound_heavy = float(np.mean(v_gc_min > (v_esc + 50.0)))

    # If radial_velocity is measured, also compute full 3D v_gc
    has_rv = bool(row.get("radial_velocity")) and row.get("radial_velocity") != ""
    v_gc_3d_med = None
    p_unbound_3d = None
    if has_rv:
        rv = float(row["radial_velocity"])
        rv_err = float(row.get("radial_velocity_error") or 10.0)
        rv_s = rng.normal(rv, rv_err, size=len(plx_s))
        v_gc_3d = np.linalg.norm(v_gc_no_rv + rv_s[:, None] * r_hat[None, :], axis=1)
        v_gc_3d_med = float(np.median(v_gc_3d))
        p_unbound_3d = float(np.mean(v_gc_3d > v_esc))

    # Nominal backward orbit integration (if RV unknown, check v_r that minimizes v_gc, i.e., v_r = -dot_los_nom)
    d_nom = 1.0 / max(plx, 0.01)
    pos_nom = np.array([-R_SUN_KPC, 0.0, Z_SUN_KPC]) + d_nom * r_hat
    v_no_rv_nom = V_SUN_KMS + (4.74047 * pmra * d_nom) * e_ra + (4.74047 * pmdec * d_nom) * e_dec
    if has_rv:
        vr_nom = float(row["radial_velocity"])
    else:
        vr_nom = -float(np.dot(v_no_rv_nom, r_hat))
    vel_nom = v_no_rv_nom + vr_nom * r_hat
    orbit_nom = integrate_backward(pos_nom, vel_nom)

    # Also scan RV grid [-1000, +1000] to find minimum possible closest approach to GC
    best_gc_r = orbit_nom["r_min_gc_kpc"]
    best_gc_vr = vr_nom
    if not has_rv:
        for vr_try in range(-1000, 1001, 100):
            orb_try = integrate_backward(pos_nom, v_no_rv_nom + vr_try * r_hat, t_max_myr=30.0, dt_myr=0.1)
            if orb_try["r_min_gc_kpc"] < best_gc_r:
                best_gc_r = orb_try["r_min_gc_kpc"]
                best_gc_vr = vr_try

    return {
        "n_valid_mc": int(len(plx_s)),
        "d_kpc_med": round(float(np.median(d_kpc)), 3),
        "d_kpc_p16": round(float(np.percentile(d_kpc, 16)), 3),
        "d_kpc_p84": round(float(np.percentile(d_kpc, 84)), 3),
        "r_gc_kpc_med": round(float(np.median(r_gc)), 3),
        "v_tan_med": round(float(np.median(v_tan)), 1),
        "v_tan_p16": round(float(np.percentile(v_tan, 16)), 1),
        "v_tan_p84": round(float(np.percentile(v_tan, 84)), 1),
        "v_gc_min_med": round(float(np.median(v_gc_min)), 1),
        "v_gc_min_p05": round(float(np.percentile(v_gc_min, 5)), 1),
        "v_gc_min_p16": round(float(np.percentile(v_gc_min, 16)), 1),
        "v_gc_min_p84": round(float(np.percentile(v_gc_min, 84)), 1),
        "v_esc_med": round(float(np.median(v_esc)), 1),
        "p_unbound_min": round(p_unbound_min, 5),
        "p_unbound_heavy": round(p_unbound_heavy, 5),
        "v_gc_3d_med": round(v_gc_3d_med, 1) if v_gc_3d_med is not None else None,
        "p_unbound_3d": round(p_unbound_3d, 5) if p_unbound_3d is not None else None,
        "orbit_nom": orbit_nom,
        "best_gc_r_kpc": round(best_gc_r, 3),
        "best_gc_vr_kms": round(best_gc_vr, 1),
    }


def propagate_to_epoch(ra_deg, dec_deg, pmra_mas, pmdec_mas, from_epoch, to_epoch):
    dt = to_epoch - from_epoch
    cosd = math.cos(math.radians(dec_deg))
    new_ra = ra_deg + (pmra_mas * dt) / (3600000.0 * max(abs(cosd), 1e-6))
    new_dec = dec_deg + (pmdec_mas * dt) / 3600000.0
    return new_ra % 360.0, new_dec


def query_simbad(ra_deg, dec_deg, radius_arcsec=15.0):
    """Query SIMBAD TAP around (ra, dec) and return matches + bibliographic reference counts."""
    q = f"""
    SELECT b.main_id, b.otype_txt, b.nbref, b.ra, b.dec,
           DISTANCE(POINT('ICRS', b.ra, b.dec), POINT('ICRS', {ra_deg:.6f}, {dec_deg:.6f})) * 3600.0 AS sep_arcsec
    FROM basic AS b
    WHERE CONTAINS(POINT('ICRS', b.ra, b.dec), CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_arcsec / 3600.0:.6f})) = 1
    ORDER BY sep_arcsec ASC
    """
    try:
        return tap_sync_csv(SIMBAD_TAP, q, timeout=30, retries=3, backoff=2.0)
    except Exception as exc:
        return [{"error": str(exc)[:180]}]


def query_ps1_dr2(ra_deg, dec_deg, radius_deg=0.002):
    """Query MAST Pan-STARRS1 DR2 mean catalog (epoch ~2012) for independent multi-epoch verification."""
    if dec_deg < -30.5:
        return {"status": "OUT_OF_FOOTPRINT_DEC_LT_-30"}
    params = urllib.parse.urlencode(
        {
            "ra": f"{ra_deg:.6f}",
            "dec": f"{dec_deg:.6f}",
            "radius": f"{radius_deg:.6f}",
            "columns": "objID,raMean,decMean,epochMean,nDetections,gMeanPSFMag,rMeanPSFMag,iMeanPSFMag,zMeanPSFMag",
        }
    )
    url = f"{PS1_MEAN_API}?{params}"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-2-hvs/1.0"})
        with urllib.request.urlopen(req, timeout=25) as resp:
            data = json.loads(resp.read().decode("utf-8"))
        return {"status": "OK", "rows": data.get("data", [])}
    except Exception as exc:
        return {"status": "ERR", "error": str(exc)[:180]}


def query_vizier_catalogs(ra_deg, dec_deg, radius_arcsec=6.0):
    """Query VizieR ASU for key HVS/WD/multi-epoch catalogs."""
    cats = [
        ("ElBadry23_D6", "J/MNRAS/525/1805"),
        ("Igoshev23_HVS", "J/MNRAS/518/6223"),
        ("GentileFusillo21_WD", "J/MNRAS/508/3877"),
        ("Shen18_D6", "J/ApJ/865/15"),
        ("2MASS", "II/246/out"),
        ("CatWISE2020", "II/365/catwise"),
        ("SDSS16", "V/154/sdss16"),
        ("SkyMapperDR4", "II/379/smssdr4"),
        ("VHS_DR5", "II/367/vhs_dr5"),
    ]
    found = {}
    for label, source in cats:
        params = urllib.parse.urlencode(
            {
                "-source": source,
                "-c": f"{ra_deg:.6f} {dec_deg:+.6f}",
                "-c.rs": f"{radius_arcsec:.1f}",
                "-out.max": "3",
                "-out.form": "Tab-Separated-Values",
            }
        )
        url = f"{VIZIER_ASU}?{params}"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "cosmic-hunt-2-hvs/1.0"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                txt = resp.read().decode("utf-8", errors="replace")
            data_lines = [
                ln for ln in txt.splitlines()
                if ln.strip() and not ln.startswith("#") and not ln.startswith("-")
            ]
            # First two non-comment lines are header and units
            if len(data_lines) >= 3:
                hdr = data_lines[0].split("\t")
                vals = data_lines[2].split("\t")
                found[label] = dict(zip(hdr, vals))
        except Exception:
            pass
    return found


def main():
    raw_path = os.path.join(OUT_DIR, "gaia_dr4_raw_candidates.csv")
    if not os.path.exists(raw_path):
        print(f"Missing {raw_path}")
        sys.exit(1)

    with open(raw_path, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    print(f"Loaded {len(rows)} Gaia DR4 raw candidates.", flush=True)

    # Stage 1: Run 100k MC Galactocentric kinematics on ALL raw candidates
    kin_results = []
    for r in rows:
        mc_raw = run_mc_kinematics(r, n_mc=100000, seed=42, apply_plx_bias=False)
        mc_corr = run_mc_kinematics(r, n_mc=100000, seed=42, apply_plx_bias=True)
        entry = {
            "source_id": r["source_id"],
            "category": r["search_category"],
            "slice": r["search_slice"],
            "ra": float(r["ra"]),
            "dec": float(r["dec"]),
            "l": float(r["l"]),
            "b": float(r["b"]),
            "ref_epoch": float(r["ref_epoch"]),
            "parallax": float(r["parallax"]),
            "parallax_error": float(r["parallax_error"]),
            "parallax_over_error": float(r["parallax_over_error"]),
            "tentative_parallax_bias": float(r["tentative_parallax_bias"]) if r.get("tentative_parallax_bias") else 0.0,
            "pm": float(r["pm"]),
            "pmra": float(r["pmra"]),
            "pmdec": float(r["pmdec"]),
            "ruwe": float(r["ruwe"]),
            "aen": float(r["astrometric_excess_noise"]),
            "ipd_multi": int(float(r["ipd_frac_multi_peak"])),
            "vis_periods": int(float(r["visibility_periods_used"])),
            "blended": r.get("blended", ""),
            "G": float(r["phot_g_mean_mag"]),
            "bp_rp": float(r["bp_rp"]) if r.get("bp_rp") else None,
            "mg_abs": float(r["mg_abs"]),
            "bp_rp_excess": float(r["bp_rp_excess_factor"]),
            "rv": float(r["radial_velocity"]) if r.get("radial_velocity") else None,
            "rv_err": float(r["radial_velocity_error"]) if r.get("radial_velocity_error") else None,
            "teff": float(r["teff"]) if r.get("teff") else None,
            "logg": float(r["logg"]) if r.get("logg") else None,
            "v_tan_raw": float(r["v_tan_kms"]),
            "mc_raw": mc_raw,
            "mc_bias_corr": mc_corr,
        }
        kin_results.append(entry)

    # Filter to genuinely unbound candidates (P_unbound_min >= 0.50 or P_unbound_3d >= 0.50)
    unbound = [
        e for e in kin_results
        if e["mc_raw"]["p_unbound_min"] >= 0.50
        or (e["mc_raw"]["p_unbound_3d"] is not None and e["mc_raw"]["p_unbound_3d"] >= 0.50)
    ]
    unbound.sort(key=lambda e: (e["mc_raw"]["p_unbound_min"], e["mc_raw"]["v_gc_min_med"]), reverse=True)
    print(f"Unbound candidates (P_unbound >= 0.50 in 100k MC): {len(unbound)}", flush=True)

    # Stage 2: Cross-match top unbound candidates (up to 60) against SIMBAD, VizieR, PS1 DR2
    vetted = []
    for idx, e in enumerate(unbound[:60]):
        ra_2000, dec_2000 = propagate_to_epoch(
            e["ra"], e["dec"], e["pmra"], e["pmdec"], e["ref_epoch"], 2000.0
        )
        ra_2012, dec_2012 = propagate_to_epoch(
            e["ra"], e["dec"], e["pmra"], e["pmdec"], e["ref_epoch"], 2012.5
        )
        simbad_now = query_simbad(e["ra"], e["dec"], radius_arcsec=12.0)
        simbad_2000 = query_simbad(ra_2000, dec_2000, radius_arcsec=12.0)
        # Deduplicate SIMBAD matches by main_id
        sim_map = {}
        for m in simbad_now + simbad_2000:
            if "main_id" in m:
                mid = m["main_id"]
                if mid not in sim_map or float(m["sep_arcsec"]) < float(sim_map[mid]["sep_arcsec"]):
                    sim_map[mid] = m
        sim_matches = sorted(sim_map.values(), key=lambda x: float(x["sep_arcsec"]))

        ps1 = query_ps1_dr2(ra_2012, dec_2012, radius_deg=0.0025)
        viz = query_vizier_catalogs(ra_2000, dec_2000, radius_arcsec=6.0)

        e["ra_2000"] = round(ra_2000, 6)
        e["dec_2000"] = round(dec_2000, 6)
        e["simbad_matches"] = sim_matches[:5]
        e["ps1_dr2"] = ps1
        e["vizier"] = viz
        vetted.append(e)

        sim_tag = sim_matches[0]["main_id"] if sim_matches else "NONE"
        nbref = sim_matches[0].get("nbref", "0") if sim_matches else "0"
        print(
            f"  [{idx+1}/{min(len(unbound),60)}] {e['source_id']} ({e['category']}) "
            f"G={e['G']:.2f} M_G={e['mg_abs']:.2f} BP-RP={e['bp_rp']} "
            f"v_gc_min={e['mc_raw']['v_gc_min_med']:.0f} P_unb={e['mc_raw']['p_unbound_min']:.3f} "
            f"SIMBAD={sim_tag} (nbref={nbref}) Viz={list(viz.keys())}",
            flush=True,
        )

    out_json = os.path.join(OUT_DIR, "vetted_hvs_candidates.json")
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(
            {
                "n_raw": len(rows),
                "n_unbound": len(unbound),
                "n_vetted": len(vetted),
                "all_kinematics_summary": [
                    {
                        "source_id": e["source_id"],
                        "category": e["category"],
                        "G": e["G"],
                        "mg_abs": e["mg_abs"],
                        "bp_rp": e["bp_rp"],
                        "v_tan_raw": e["v_tan_raw"],
                        "v_gc_min_med": e["mc_raw"]["v_gc_min_med"],
                        "p_unbound_min": e["mc_raw"]["p_unbound_min"],
                        "p_unbound_3d": e["mc_raw"]["p_unbound_3d"],
                    }
                    for e in kin_results
                ],
                "vetted_candidates": vetted,
            },
            f,
            indent=2,
        )
    print(f"Saved full vetting results to {out_json}", flush=True)


if __name__ == "__main__":
    main()
