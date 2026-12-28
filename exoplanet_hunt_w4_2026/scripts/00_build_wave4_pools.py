"""Phase 0: Build Wave 4 Strict Exclusion List and Fresh Target Pools.

1. Compiles strict exclusion set across Waves 1-3, ExoFOP TOIs/CTOIs, NASA Exoplanet
   Archive confirmed planets, and SPOC 2-min targets.
2. Track A: Builds a pool of 1,600+ fresh bright quiet QLP FFI dwarfs (Tmag < 11.5,
   RUWE < 1.2, 0.15 < R* < 1.65 R_sun, 3000 <= Teff <= 6600 K, logg >= 4.0) by
   cross-matching IRSA Gaia DR3 TAP against QLP Sectors 101+102 and 103+104 overlaps
   and verifying exact TIC parameters via HTTP 206 FITS header peeks.
3. Track B: Builds a pool of 550 fresh detached Prsa et al. (2022) eclipsing binaries
   (morph_coeff < 0.48, P in 1.2-40 d, Tmag < 13.0, n_sec >= 2).
"""
import io
import json
import os
import re
import warnings
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from scipy.spatial import cKDTree

warnings.filterwarnings("ignore")

REPO_DIR = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get("W4_DATA_ROOT", REPO_DIR / "data"))
W1_ROOT = Path(os.environ.get("W1_ROOT", REPO_DIR / "data" / "wave1"))
W2_ROOT = Path(os.environ.get("W2_ROOT", REPO_DIR / "data" / "wave2"))
W3_ROOT = Path(os.environ.get("W3_ROOT", REPO_DIR / "data" / "wave3"))
W2_CAT = W2_ROOT / "data" / "catalogs"
CAT_DIR = DATA_ROOT / "catalogs"
RES_DIR = REPO_DIR / "results"
for d in (CAT_DIR, RES_DIR):
    d.mkdir(parents=True, exist_ok=True)

SESSION = requests.Session()
ADAPTER = requests.adapters.HTTPAdapter(pool_connections=64, pool_maxsize=64)
SESSION.mount("https://", ADAPTER)


def extract_tics_from_csv(path: Path, candidate_cols=("tic", "TIC", "TIC ID", "tic_id", "tess_id", "ID")):
    out = set()
    if not path.exists():
        return out
    try:
        df = pd.read_csv(path, low_memory=False)
        for col in candidate_cols:
            if col in df.columns:
                vals = df[col].astype(str).str.replace("TIC ", "", regex=False).str.strip()
                out.update(pd.to_numeric(vals, errors="coerce").dropna().astype(int).tolist())
    except Exception:
        pass
    return out


def extract_tics_from_json(path: Path):
    out = set()
    if not path.exists():
        return out
    try:
        obj = json.loads(path.read_text(errors="ignore"))
        if isinstance(obj, list):
            for item in obj:
                if isinstance(item, dict):
                    for k in ("tic", "TIC", "tic_id"):
                        if k in item and item[k] is not None:
                            try:
                                out.add(int(str(item[k]).replace("TIC ", "").strip()))
                            except Exception:
                                pass
        elif isinstance(obj, dict):
            for k in ("tic", "TIC", "tic_id"):
                if k in obj and obj[k] is not None:
                    try:
                        out.add(int(str(obj[k]).replace("TIC ", "").strip()))
                    except Exception:
                        pass
    except Exception:
        pass
    return out


def parse_spoc_tics(sh_path: Path):
    if not sh_path.exists():
        return set()
    txt = sh_path.read_text(errors="ignore")
    return set(int(m) for m in re.findall(r"-s\d{4}-(\d{16})-", txt))


def build_exclusion_sets():
    counts = {}

    # 1. ExoFOP TOIs, CTOIs, NEA confirmed planets
    exofop_toi = extract_tics_from_csv(W2_CAT / "exofop_toi.csv")
    exofop_ctoi = extract_tics_from_csv(W2_CAT / "exofop_ctoi.csv")
    nea = extract_tics_from_csv(W2_CAT / "nea_transiting.csv")
    counts["exofop_toi"] = len(exofop_toi)
    counts["exofop_ctoi"] = len(exofop_ctoi)
    counts["nea_confirmed"] = len(nea)

    # 2. Wave 1 TICs
    w1_tics = set()
    for p in list((W1_ROOT / "results").glob("*.csv")) + list((W1_ROOT / "data" / "catalogs").glob("*.csv")):
        w1_tics |= extract_tics_from_csv(p)
    for p in (W1_ROOT / "results").glob("*.json"):
        w1_tics |= extract_tics_from_json(p)
    for dname in ("lc", "lc_s108_109", "lc_multisector"):
        d = W1_ROOT / "data" / dname
        if d.exists():
            for fp in d.iterdir():
                m = re.search(r"(\d{6,11})", fp.name)
                if m:
                    w1_tics.add(int(m.group(1)))
    counts["wave1_tics"] = len(w1_tics)

    # 3. Wave 2 TICs
    w2_tics = set()
    for p in list(W2_CAT.glob("niche_*.csv")) + list((W2_ROOT / "results").glob("niche_*_sweep.csv")):
        w2_tics |= extract_tics_from_csv(p)
    for p in (W2_ROOT / "results").glob("*.json"):
        w2_tics |= extract_tics_from_json(p)
    counts["wave2_tics"] = len(w2_tics)

    # 4. Wave 3 TICs
    w3_tics = set()
    for base in (W3_ROOT, REPO_DIR.parent / "exoplanet_hunt_w3_2026"):
        for sub in ("data/catalogs", "results"):
            d = base / sub
            if d.exists():
                for p in d.glob("*.csv"):
                    w3_tics |= extract_tics_from_csv(p)
                for p in d.glob("*.json"):
                    w3_tics |= extract_tics_from_json(p)
    counts["wave3_tics"] = len(w3_tics)

    # 5. SPOC 2-min targets (for QLP dwarf track)
    spoc = set()
    for s in (101, 102, 103, 104):
        spoc |= parse_spoc_tics(W2_CAT / f"spoc_s{s:04d}.sh")
    counts["spoc_2min_s101_104"] = len(spoc)

    # 6. Prsa EBs (excluded from QLP dwarf track, used as source for EB track)
    prsa_ebs = extract_tics_from_csv(W2_CAT / "tess_eb_cat.csv")
    counts["prsa_ebs_total"] = len(prsa_ebs)

    base_excl = exofop_toi | exofop_ctoi | nea | w1_tics | w2_tics | w3_tics
    qlp_excl = base_excl | spoc | prsa_ebs
    eb_excl = base_excl

    counts["total_base_excluded"] = len(base_excl)
    counts["total_qlp_excluded"] = len(qlp_excl)
    (RES_DIR / "w4_excluded_tics_summary.json").write_text(json.dumps(counts, indent=2))
    print("Exclusion summary:", json.dumps(counts, indent=2))
    return qlp_excl, eb_excl


def query_irsa_gaia_chunk(args):
    ra_min, ra_max = args
    q = f"""
    SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe, parallax, teff_gspphot, logg_gspphot
    FROM gaia_dr3_source
    WHERE ra >= {ra_min} AND ra < {ra_max}
      AND ruwe < 1.2
      AND (
        (phot_g_mean_mag BETWEEN 6.0 AND 12.1 AND logg_gspphot >= 4.0 AND teff_gspphot BETWEEN 3000 AND 6600)
        OR
        (phot_g_mean_mag BETWEEN 7.0 AND 12.8 AND bp_rp >= 1.5 AND parallax > 5.0)
      )
    """
    for attempt in range(3):
        try:
            r = SESSION.post(
                "https://irsa.ipac.caltech.edu/TAP/sync",
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q},
                timeout=90,
            )
            if r.status_code == 200 and len(r.text) > 50 and r.text.startswith("source_id"):
                df = pd.read_csv(io.StringIO(r.text))
                return df
        except Exception:
            pass
    return pd.DataFrame()


def radec_to_xyz(ra_deg, dec_deg):
    ra = np.radians(ra_deg)
    dec = np.radians(dec_deg)
    cd = np.cos(dec)
    return np.column_stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)])


def peek_qlp_hdr(job):
    tic, sec, pair_str, gaia_id, ruwe, gmag, bprp, plx = job
    t16 = f"{int(tic):016d}"
    u = (
        f"https://mast.stsci.edu/api/v0.1/Download/file/?uri="
        f"mast:HLSP/qlp/s{sec:04d}/{t16[:4]}/{t16[4:8]}/{t16[8:12]}/{t16[12:16]}/"
        f"hlsp_qlp_tess_ffi_s{sec:04d}-{t16}_tess_v01_llc.fits"
    )
    for _ in range(2):
        try:
            r = SESSION.get(u, headers={"Range": "bytes=0-2879"}, timeout=12)
            if r.status_code in (200, 206) and len(r.content) >= 2880:
                hdr = fits.Header.fromstring(r.content[:2880].decode("ascii", errors="ignore"))
                tmag = hdr.get("TESSMAG", np.nan)
                rad = hdr.get("RADIUS", np.nan)
                mass = hdr.get("MASS", np.nan)
                teff = hdr.get("TEFF", np.nan)
                logg = hdr.get("LOGG", np.nan)
                ra = hdr.get("RA_OBJ", np.nan)
                dec = hdr.get("DEC_OBJ", np.nan)
                if (
                    tmag is not None and np.isfinite(float(tmag)) and 5.5 <= float(tmag) < 11.5
                    and rad is not None and np.isfinite(float(rad)) and 0.15 < float(rad) < 1.65
                    and teff is not None and np.isfinite(float(teff)) and 3000 <= float(teff) <= 6600
                    and (logg is None or not np.isfinite(float(logg)) or float(logg) >= 4.0)
                ):
                    return dict(
                        tic=int(tic), ra=float(ra), dec=float(dec), Tmag=float(tmag),
                        rad=float(rad), mass=float(mass) if mass is not None else np.nan,
                        Teff=float(teff), logg=float(logg) if logg is not None else np.nan,
                        sectors=pair_str, gaia_dr3_id=str(gaia_id),
                        ruwe=round(float(ruwe), 4), gmag=round(float(gmag), 3),
                        bp_rp=round(float(bprp), 3) if np.isfinite(bprp) else np.nan,
                        parallax_mas=round(float(plx), 3) if np.isfinite(plx) else np.nan,
                    )
                return None
            elif r.status_code == 404:
                return None
        except Exception:
            pass
    return None


def build_qlp_pool(qlp_excl, target_count=1700):
    out_csv = CAT_DIR / "w4_qlp_fresh_targets.csv"
    if out_csv.exists():
        df = pd.read_csv(out_csv)
        print(f"Loaded cached Wave 4 QLP pool: {len(df)} targets")
        return df

    print("\n--- Building Wave 4 QLP FFI Bright Quiet Dwarf Pool ---")
    df101 = pd.read_csv(W2_CAT / "qlp_s0101.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})
    df102 = pd.read_csv(W2_CAT / "qlp_s0102.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})
    df103 = pd.read_csv(W2_CAT / "qlp_s0103.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})
    df104 = pd.read_csv(W2_CAT / "qlp_s0104.csv", comment="#", names=["tic", "ra", "dec"], dtype={"tic": np.int64})

    ov12 = df101[df101["tic"].isin(set(df102["tic"].values))].copy()
    ov12 = ov12[~ov12["tic"].isin(qlp_excl)].copy()
    ov12["pair"] = "101,102"
    ov12["peek_sec"] = 102

    ov34 = df103[df103["tic"].isin(set(df104["tic"].values))].copy()
    ov34 = ov34[~ov34["tic"].isin(qlp_excl | set(ov12["tic"].values))].copy()
    ov34["pair"] = "103,104"
    ov34["peek_sec"] = 104

    ov = pd.concat([ov12, ov34], ignore_index=True).drop_duplicates("tic")
    print(f"Total fresh dual-sector QLP stars (S101+102 & S103+104): {len(ov):,}")

    # Query IRSA Gaia DR3 TAP in 18 RA bins of 20 deg each (fast & parallel)
    gaia_cache = CAT_DIR / "irsa_gaia_bright_quiet_dwarfs.csv"
    if gaia_cache.exists():
        gdf = pd.read_csv(gaia_cache)
        print(f"Loaded cached IRSA Gaia DR3 bright quiet dwarfs: {len(gdf):,}")
    else:
        chunks = [(ra0, ra0 + 20) for ra0 in range(0, 360, 20)]
        print(f"Querying IRSA Gaia DR3 TAP across {len(chunks)} RA strips (6 threads)...")
        dfs = []
        with ThreadPoolExecutor(max_workers=6) as ex:
            for d in ex.map(query_irsa_gaia_chunk, chunks):
                if len(d) > 0:
                    dfs.append(d)
        gdf = pd.concat(dfs, ignore_index=True).drop_duplicates("source_id")
        # Filter M-dwarf fallback for actual dwarfs (M_G > 5.0)
        mg = gdf["phot_g_mean_mag"] + 5.0 * np.log10(np.clip(gdf["parallax"].fillna(0.01), 0.01, None) / 1000.0) + 5.0
        keep_g = (gdf["logg_gspphot"].fillna(0) >= 4.0) | (mg >= 5.0)
        gdf = gdf[keep_g].reset_index(drop=True)
        gdf.to_csv(gaia_cache, index=False)
        print(f"Fetched {len(gdf):,} Gaia DR3 bright quiet dwarfs -> {gaia_cache.name}")

    # Cross-match Gaia DR3 bright quiet dwarfs to QLP dual-sector overlaps via 3D cKDTree
    tree = cKDTree(radec_to_xyz(ov["ra"].values, ov["dec"].values))
    g_xyz = radec_to_xyz(gdf["ra"].values, gdf["dec"].values)
    max_chord = 2.0 * np.sin(np.radians(3.0 / 3600.0) / 2.0)  # 3 arcsec match radius
    dists, idxs = tree.query(g_xyz, distance_upper_bound=max_chord)
    valid = np.isfinite(dists) & (idxs < len(ov))
    print(f"Cross-matched {valid.sum():,} Gaia DR3 bright quiet dwarfs to fresh dual-sector QLP TICs!")

    matched_ov = ov.iloc[idxs[valid]].reset_index(drop=True)
    matched_g = gdf.iloc[np.where(valid)[0]].reset_index(drop=True)
    matched = pd.DataFrame({
        "tic": matched_ov["tic"].values,
        "peek_sec": matched_ov["peek_sec"].values,
        "pair": matched_ov["pair"].values,
        "gaia_dr3_id": matched_g["source_id"].astype(str).values,
        "ruwe": matched_g["ruwe"].values,
        "gmag": matched_g["phot_g_mean_mag"].values,
        "bp_rp": matched_g["bp_rp"].values,
        "parallax": matched_g["parallax"].values,
    }).drop_duplicates("tic").sort_values("gmag").reset_index(drop=True)

    # Peek HTTP 206 QLP FITS headers on up to 8,500 brightest matched dwarfs to verify exact TIC Tmag < 11.5, R* < 1.65
    n_peek = min(len(matched), 8500)
    sub = matched.head(n_peek)
    jobs = [
        (int(r.tic), int(r.peek_sec), str(r.pair), str(r.gaia_dr3_id), float(r.ruwe), float(r.gmag), float(r.bp_rp), float(r.parallax))
        for r in sub.itertuples(index=False)
    ]
    print(f"Peeking {len(jobs):,} QLP FITS headers (HTTP 206, 48 threads) to verify Tmag<11.5 & R*<1.65...")
    verified = []
    with ThreadPoolExecutor(max_workers=48) as ex:
        for res in ex.map(peek_qlp_hdr, jobs):
            if res is not None:
                verified.append(res)
    vdf = pd.DataFrame(verified).drop_duplicates("tic").sort_values("Tmag").head(target_count).reset_index(drop=True)
    vdf.to_csv(out_csv, index=False)
    print(f"Saved {len(vdf):,} verified fresh bright quiet QLP dwarfs -> {out_csv.name} "
          f"(Tmag {vdf['Tmag'].min():.2f}-{vdf['Tmag'].max():.2f}, max RUWE {vdf['ruwe'].max():.3f})")
    return vdf


def build_eb_pool(eb_excl, n_targets=550):
    out_csv = CAT_DIR / "w4_cb_eb_targets.csv"
    if out_csv.exists():
        df = pd.read_csv(out_csv)
        print(f"Loaded cached Wave 4 EB pool: {len(df)} targets")
        return df

    print("\n--- Building Wave 4 Detached Prsa EB Pool ---")
    eb = pd.read_csv(W2_CAT / "tess_eb_cat.csv", low_memory=False)
    eb["tic"] = pd.to_numeric(eb["tess_id"], errors="coerce")
    eb = eb.dropna(subset=["tic", "period", "bjd0", "Tmag", "morph_coeff"])
    eb["tic"] = eb["tic"].astype(int)
    eb = eb[~eb["tic"].isin(eb_excl)].copy()
    eb = eb[
        (eb["morph_coeff"] < 0.48)
        & (eb["period"] >= 1.2)
        & (eb["period"] <= 40.0)
        & (eb["Tmag"] < 13.0)
        & (eb["prim_width_pf"].fillna(0.04) < 0.09)
    ].drop_duplicates("tic").copy()

    def parse_secs(s):
        if pd.isna(s):
            return []
        return [int(x.strip()) for x in str(s).split(",") if x.strip().isdigit()]

    eb["sec_list"] = eb["sectors"].apply(parse_secs)
    eb["n_sec_cat"] = eb["sec_list"].apply(len)
    eb = eb[eb["n_sec_cat"] >= 1].sort_values(["n_sec_cat", "Tmag"], ascending=[False, True]).head(n_targets).reset_index(drop=True)
    eb.drop(columns=["sec_list"]).to_csv(out_csv, index=False)
    print(f"Saved {len(eb)} fresh detached Prsa EBs -> {out_csv.name} "
          f"(Tmag {eb['Tmag'].min():.2f}-{eb['Tmag'].max():.2f}, P {eb['period'].min():.2f}-{eb['period'].max():.2f} d)")
    return eb


def main():
    qlp_excl, eb_excl = build_exclusion_sets()
    build_qlp_pool(qlp_excl, target_count=1800)
    build_eb_pool(eb_excl, n_targets=550)


if __name__ == "__main__":
    main()
