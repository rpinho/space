"""Phase 4: Wave 4 Full 3-Model Adversarial Court.

Strictly native $0 CLIs ($0.00 OpenRouter spend):
  - Blue Team:     claude -p --model claude-opus-5-6
  - Red Team:      codex exec -m gpt-6.3-astra -c model_reasoning_effort="high"
  - Blind Arbiter: claude -p --model claude-fable-5-2
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

REPO_DIR = Path(__file__).resolve().parent.parent
DATA_ROOT = Path(os.environ.get("W4_DATA_ROOT", REPO_DIR / "data"))
RES_DIR = REPO_DIR / "results"
COURT_DIR = REPO_DIR / "court"
COURT_DIR.mkdir(parents=True, exist_ok=True)


def run_claude(model: str, prompt: str, timeout: int = 240) -> str:
    cmd = ["claude", "-p", "--model", model, "--output-format", "text"]
    p = subprocess.run(cmd, input=prompt, text=True, capture_output=True, timeout=timeout, cwd=str(REPO_DIR))
    if p.returncode != 0:
        raise RuntimeError(f"claude {model} failed ({p.returncode}): {p.stderr[:500]}")
    return p.stdout.strip()


def run_codex_astra(prompt: str, out_file: Path, timeout: int = 360) -> str:
    cmd = [
        "codex", "exec",
        "-m", "gpt-6.3-astra",
        "-c", 'model_reasoning_effort="high"',
        "-s", "workspace-write",
        "-c", "sandbox_workspace_write.network_access=true",
        "-o", str(out_file),
        prompt,
    ]
    p = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout, cwd=str(REPO_DIR))
    if out_file.exists() and out_file.stat().st_size > 20:
        return out_file.read_text().strip()
    if p.returncode != 0:
        raise RuntimeError(f"codex astra failed ({p.returncode}): {p.stderr[:500]}")
    return p.stdout.strip()


def run_court_for_tic(tic: int):
    dossier_path = RES_DIR / f"dossier_TIC{tic}.json"
    dossier = json.loads(dossier_path.read_text())
    dossier_str = json.dumps(dossier, indent=2)

    print(f"\n=== WAVE 4 ADVERSARIAL COURT: TIC {tic} ===")

    print(f"  [1/3] Running Blue Team (claude-opus-5-6) for TIC {tic}...")
    blue_prompt = f"""You are the BLUE TEAM Astrophysicist (Exoplanet Vetting Defense) for Roots Exoplanet Hunt Wave 4.
Analyze the following real NASA MAST TESS + TESSCut raw-pixel + STScI PRF + Gaia DR3 vetting dossier for TIC {tic}:

```json
{dossier_str}
```

Write a concise, rigorous, evidence-backed Blue Team brief (max 500 words, ZERO em dashes) covering:
1. Physical transit model & multi-sector ephemeris (P, T0 in BTJD, T14 vs T_circ_max, T23/T14 shape, depth in DET vs SAP vs raw-pixel multi-aperture extraction, R_p undiluted and dilution-corrected, positive-transit consistency, odd/even, secondary eclipse).
2. Background-corrected STScI TESS PRF photocenter & raw-pixel aperture-growth interpretation (including per-sector scatter and rim background shift).
3. Gaia DR3 42" crowding & dilution budget (total dilution factor, closest/brightest viable NEB neighbors, and exact ground follow-up instrument sequence: e.g., LCOGT 1m Sinistro resolved transit photometry vs SOAR Speckle vs recon spectroscopy).
4. Recommended classification (`FOLLOWUP_READY_CANDIDATE`, `CONDITIONAL_CANDIDATE`, or `KILLED`) and exact follow-up observing plan.
Do NOT exaggerate or claim planet confirmation. Use only numbers present in the dossier."""
    blue_out = run_claude("claude-opus-5-6", blue_prompt)
    (COURT_DIR / f"TIC{tic}_blue_opus56.md").write_text(blue_out + "\n")
    print(f"  [1/3] Blue Team done ({len(blue_out)} chars).")

    print(f"  [2/3] Running Red Team (codex gpt-6.3-astra high) for TIC {tic}...")
    red_file = COURT_DIR / f"TIC{tic}_red_astra.md"
    red_prompt = f"""You are the RED TEAM Adversarial Exoplanet Referee (GPT-6.3 Astra) for Roots Exoplanet Hunt Wave 4.
Your job is to RUTHLESSLY try to KILL candidate TIC {tic} as a false positive:
- Blended / nearby eclipsing binary (NEB/BEB) on any Gaia DR3 neighbor within 42"
- Centroid / PRF photocenter shift toward a neighbor or aperture depth growth (r=1.5 vs 3.0 px)
- Raw-pixel non-detection or rim background correlation
- V-shaped / grazing / high-impact-parameter EB (`T23/T14` small), unphysical duration (`T14 > T_circ_max`), or significant secondary eclipse / odd-even mismatch
- Momentum dump, scattered light, harmonic alias, or detrending artifact
- Already-published TOI, CTOI, TCE, EB, or arXiv/web hit

Read the dossier at `{dossier_path}` and inspect the cached light curves / TPF data under `{DATA_ROOT}` if helpful (Python is at `{sys.executable}`).
Write a concise, ruthless Red Team brief (max 500 words, ZERO em dashes) stating:
1. Strongest kill hypotheses with exact numbers from the dossier / independent checks.
2. Whether any kill hypothesis is ALREADY decisive (KILL) or only leaves the host unresolved (CONDITIONAL / requires resolved follow-up).
3. Exact critical test that would kill or confirm this candidate (e.g., LCOGT 1m Sinistro resolved transit photometry vs SOAR Speckle vs recon spectra).
Be maximally skeptical and strictly factual."""
    red_out = run_codex_astra(red_prompt, red_file)
    print(f"  [2/3] Red Team done ({len(red_out)} chars).")

    print(f"  [3/3] Running Blind Arbiter (claude-fable-5-2) for TIC {tic}...")
    arbiter_prompt = f"""You are the BLIND ARBITER for Roots Exoplanet Hunt Wave 4.
You must issue a binding scientific verdict on candidate TIC {tic} based ONLY on the raw quantitative dossier and the two opposing briefs below.

RAW DOSSIER:
```json
{dossier_str}
```

BRIEF A (DEFENSE):
{blue_out}

BRIEF B (PROSECUTION):
{red_out}

Choose EXACTLY ONE final verdict on the first line:
- `VERDICT: FOLLOWUP_READY_CANDIDATE` (clean uncataloged transit signal, confirmed in raw pixels and PRF-consistent, ready for immediate follow-up)
- `VERDICT: CONDITIONAL_CANDIDATE` (genuine uncataloged repeating transit signal confirmed in raw pixels, NOT killed, but host unresolved / crowded / shape caveat requires spatially resolved follow-up before planet claim)
- `VERDICT: KILLED` (decisively refuted as BEB/NEB, raw-pixel non-detection, artifact, harmonic, or already-published)

Then provide (max 300 words, ZERO em dashes):
1. Why you chose this verdict (weighing Defense vs Prosecution).
2. Exact follow-up instrument recommendation (if not KILLED: e.g. LCOGT 1m Sinistro / SOAR Speckle / recon spectra) and sequence.
3. Exact confidence and key risk."""
    arbiter_out = run_claude("claude-fable-5-2", arbiter_prompt)
    (COURT_DIR / f"TIC{tic}_arbiter_fable52.md").write_text(arbiter_out + "\n")
    first_line = arbiter_out.splitlines()[0] if arbiter_out else "VERDICT: UNKNOWN"
    print(f"  [3/3] Blind Arbiter done -> {first_line}")

    summary = {
        "tic": tic,
        "verdict_line": first_line,
        "blue_file": str(COURT_DIR / f"TIC{tic}_blue_opus56.md"),
        "red_file": str(red_file),
        "arbiter_file": str(COURT_DIR / f"TIC{tic}_arbiter_fable52.md"),
    }
    (COURT_DIR / f"TIC{tic}_court_summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tic", type=int, required=True)
    args = ap.parse_args()
    run_court_for_tic(args.tic)
