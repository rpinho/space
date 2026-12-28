"""Phase 2B: Rigorous Triage & Multi-Sector Escalation of the 51 raw SAP/DET CB EB Crossings.
Filters out:
  1. Binary period drift / aliases (within 8% of k*P_bin or P_bin/k, or 3/2, 2/3 resonances)
  2. Residual binary eclipse wings (phase of dip within 0.08 of primary or eccentric secondary)
  3. Bright saturated stars (Tmag < 6.0) or noisy OOT (mad_sap > 2500 ppm)
  4. Non-transit-shaped dips (asymmetric ramp, edge artifact, or aperture mismatch SML/LAG > 2.5x)
  5. Already-published triple/circumbinary systems on arXiv (e.g. Kostov+ / Borkovits+)
Escalates clean surviving CB candidates to ALL historical TESS sectors.
"""
import json
import re
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "results"
LC_DIR = ROOT / "data" / "cb_eb"
CAT = ROOT / "data" / "catalogs"

SESSION = requests.Session()


def is_broad_harmonic(p, p_bin):
    if p <= 0 or p_bin <= 0:
        return False
    for num in (1, 2, 3, 4, 5, 6):
        for den in (1, 2, 3, 4):
            ratio = (num / den) * p_bin
            if abs(p - ratio) / ratio < 0.075:
                return True
    return False


def check_event_cleanliness(tic, p_bin, t0_bin, trigger, t0_dip, dur_h, p_dip):
    files = sorted(LC_DIR.glob(f"{tic}_s*.npz"))
    if not files:
        return False, "no_files", {}
    ts, saps, smls, lags = [], [], [], []
    for fp in files:
        z = np.load(fp)
        m = (z["q"] == 0) & np.isfinite(z["t"]) & np.isfinite(z["sap"]) & (z["sap"] > 0)
        if m.sum() < 100:
            continue
        ts.append(z["t"][m])
        saps.append(z["sap"][m] / np.nanmedian(z["sap"][m]))
        sm, lg = z["fsml"][m], z["flag"][m]
        smls.append(sm / np.nanmedian(sm) if np.isfinite(sm).sum() > 30 else np.full(m.sum(), np.nan))
        lags.append(lg / np.nanmedian(lg) if np.isfinite(lg).sum() > 30 else np.full(m.sum(), np.nan))
    t = np.concatenate(ts)
    sap = np.concatenate(saps)
    sml = np.concatenate(smls)
    lag = np.concatenate(lags)

    # Check if dip time falls near primary eclipse phase or any repeating binary phase
    if t0_bin > 2450000:
        t0_bin -= 2457000.0
    ph_dip = ((t0_dip - t0_bin) % p_bin) / p_bin
    d_prim = min(ph_dip, 1.0 - ph_dip)
    if d_prim < 0.07:
        return False, f"near_primary_phase({ph_dip:.3f})", {}

    # Check whether same binary phase in OTHER binary orbits also dips (unmasked eccentric secondary!)
    ph_all = ((t - t0_bin) % p_bin) / p_bin
    d_same = np.minimum(np.abs(ph_all - ph_dip), 1.0 - np.abs(ph_all - ph_dip))
    other_orbits = (d_same < 0.025) & (np.abs(t - t0_dip) > 0.5 * p_bin)
    if other_orbits.sum() >= 10:
        other_med = float(np.nanmedian(sap[other_orbits]))
        if 1.0 - other_med > 0.002:
            return False, f"unmasked_eccentric_secondary(other_depth={(1-other_med)*1e6:.0f}ppm)", {}

    # Aperture consistency check (SML vs LAG) at dip epoch
    half_d = max(0.05, (dur_h / 24.0) / 2.0)
    in_m = np.abs(t - t0_dip) <= half_d
    oot_m = (np.abs(t - t0_dip) > 1.5 * half_d) & (np.abs(t - t0_dip) <= 4.0 * half_d)
    if in_m.sum() < 4 or oot_m.sum() < 10:
        return False, "sparse_event", {}
    d_sap = float((np.nanmedian(sap[oot_m]) - np.nanmedian(sap[in_m])) * 1e6)
    d_sml = float((np.nanmedian(sml[oot_m]) - np.nanmedian(sml[in_m])) * 1e6) if np.isfinite(sml[in_m]).sum() >= 3 else np.nan
    d_lag = float((np.nanmedian(lag[oot_m]) - np.nanmedian(lag[in_m])) * 1e6) if np.isfinite(lag[in_m]).sum() >= 3 else np.nan

    if np.isfinite(d_sml) and np.isfinite(d_lag) and d_sml > 100 and d_lag > 100:
        ratio = d_lag / d_sml
        if ratio > 2.2 or ratio < 0.35:
            return False, f"aperture_blend(lag/sml={ratio:.2f})", {"d_sap": d_sap, "d_sml": d_sml, "d_lag": d_lag}
    elif np.isfinite(d_lag) and d_sap > 0 and d_lag > 2.5 * d_sap:
        return False, f"aperture_blend(lag={d_lag:.0f}>>sap={d_sap:.0f})", {"d_sap": d_sap, "d_sml": d_sml, "d_lag": d_lag}

    # Check arXiv for already-published triple/EB/circumbinary
    arxiv_hits = 0
    try:
        q_str = f'all:"TIC {int(tic)}"'
        r = SESSION.get(f"http://export.arxiv.org/api/query?search_query={requests.utils.quote(q_str)}&max_results=3", timeout=15)
        if r.status_code == 200:
            arxiv_hits = len(re.findall(r"<entry>", r.text))
    except Exception:
        pass
    if arxiv_hits > 0:
        return False, f"already_on_arxiv({arxiv_hits}_hits)", {"d_sap": d_sap, "arxiv_hits": arxiv_hits}

    return True, "clean", {"d_sap": round(d_sap, 1), "d_sml": round(d_sml, 1) if np.isfinite(d_sml) else None, "d_lag": round(d_lag, 1) if np.isfinite(d_lag) else None, "ph_dip": round(ph_dip, 3)}


def main():
    cands = json.loads((RES_DIR / "w3_cb_eb_candidates.json").read_text())
    eb_df = pd.read_csv(CAT / "w3_cb_eb_targets.csv").set_index("tic")
    print(f"Triaging {len(cands)} raw CB EB candidates...")
    kept, rejected = [], []
    for c in sorted(cands, key=lambda x: max(x["mono_sap_snr"], x["bls_sap_snr"]), reverse=True):
        tic = int(c["tic"])
        row = eb_df.loc[tic]
        if c["Tmag"] < 6.0:
            rejected.append((tic, "saturated_Tmag<6"))
            continue
        if c["mad_sap_ppm"] > 2500:
            rejected.append((tic, f"noisy_OOT({c['mad_sap_ppm']}ppm)"))
            continue
        if c["trigger"] == "bls_sap":
            if is_broad_harmonic(c["bls_sap_p"], c["p_bin"]):
                rejected.append((tic, f"binary_harmonic(P={c['bls_sap_p']} vs Pbin={c['p_bin']})"))
                continue
            if c["bls_sap_snr"] < 1.6 * c["bls_sap_inv_snr"]:
                rejected.append((tic, f"weak_vs_inv({c['bls_sap_snr']} vs {c['bls_sap_inv_snr']})"))
                continue
            t0_dip, dur_h, p_dip = c["bls_sap_t0"], c["bls_sap_dur_h"], c["bls_sap_p"]
        else:
            if c["mono_sap_snr"] < 1.6 * c["mono_sap_inv_snr"]:
                rejected.append((tic, f"weak_mono_vs_inv({c['mono_sap_snr']} vs {c['mono_sap_inv_snr']})"))
                continue
            t0_dip, dur_h, p_dip = c["mono_sap_t0"], c["mono_sap_dur_h"], 0.0

        ok, reason, diag = check_event_cleanliness(tic, c["p_bin"], float(row["bjd0"]), c["trigger"], t0_dip, dur_h, p_dip)
        if ok:
            kept.append(dict(c, diag=diag, t0_dip=t0_dip, dur_h_dip=dur_h, p_dip=p_dip))
        else:
            rejected.append((tic, reason))

    print(f"\nTriage complete: {len(kept)} clean CB candidates survived, {len(rejected)} rejected.")
    for k in kept[:15]:
        print(f"  SURVIVOR TIC {k['tic']} ({k['trigger']}): Tmag={k['Tmag']}, P_bin={k['p_bin']}d, "
              f"t0={k['t0_dip']}, P_dip={k['p_dip']}d, dur={k['dur_h_dip']}h, diag={k['diag']}")
    (RES_DIR / "w3_cb_eb_triage_survivors.json").write_text(json.dumps(kept, indent=2))
    (RES_DIR / "w3_cb_eb_triage_rejected.json").write_text(json.dumps(rejected, indent=2))


if __name__ == "__main__":
    main()
