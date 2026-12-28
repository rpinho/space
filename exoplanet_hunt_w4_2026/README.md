# Roots Exoplanet Hunt Wave 4 (2026-12-28)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25706089.svg)](https://doi.org/10.5281/zenodo.25706089)

Deep multi-sector TESS QLP FFI + Gaia DR3 uncataloged exoplanet and circumbinary sweep across **2,350 strictly fresh systems** (`1,800` bright quiet QLP FFI dwarfs with `Tmag < 11.5`, `RUWE < 1.2` + `550` detached Prsa et al. 2022 eclipsing binaries) and **8,643 light curves**.

**Status:** Calibrated null release (adversarial Blue/Red/Blind court transcripts included in `court/`). All 3 finalists reaching the 3-model Adversarial Court were decisively `KILLED`, leaving `0` new Wave 4 targets recommended for telescope allocation.
**Zenodo Archive:** Version DOI [`10.5281/zenodo.25706089`](https://doi.org/10.5281/zenodo.25706089) (Concept DOI [`10.5281/zenodo.25706088`](https://doi.org/10.5281/zenodo.25706088), CC-BY-4.0)

## Key Numbers

- **Fresh systems swept:** `2,350` (`1,800` QLP FFI bright quiet dwarfs, `1,760` usable; `550` detached Prsa EBs, `323` usable)
- **Strict exclusions:** `65,227` TICs excluded from Track A (`30,936` from Track B), covering all Waves 1-3, ExoFOP TOIs/CTOIs, NASA Exoplanet Archive confirmed planets, and SPOC 2-min targets
- **Total light curves analyzed:** `8,643` (`3,600` initial dual-sector QLP + `3,753` historical multi-sector escalated QLP + `1,290` detached EB QLP)
- **Borderline escalations (`SNR >= 7.5`):** `538` dwarfs escalated across all historical TESS sectors -> `19` multi-sector QLP survivors + `1` CB EB survivor
- **TPF raw-pixel + STScI PRF vetted:** `9` targets (`6` eliminated in Phase 3; `3` advanced to 3-model Adversarial Court)
- **3-Model Adversarial Court verdicts (`claude-opus-5-6` / `gpt-6.3-astra` high / `claude-fable-5-2`):**
  - `TIC 453601725` (`P = 5.5666748 d`, 7 secs): **`KILLED`** (Gaia DR3 `nss_two_body_orbit` SB2 + eccentric `31,128 ppm` secondary eclipse at phase `0.51602`)
  - `TIC 381647722` (`Tmag = 7.676`, `P = 3.2291769 d`, 6 secs): **`KILLED`** (`8.5x` alias of Gaia DR3 EB `TIC 381647770` at `44.75"` NE, confirmed by harmonic subtraction and SPOC DVR)
  - `TIC 394556883` (`Tmag = 9.745`, `P = 34.9826029 d`, 10 secs): **`KILLED`** (Sector 94 field-wide systematic across 97/97 cached stars; 3.0 px raw-pixel depth collapses to `-31.4 +/- 88.5 ppm`)

## Contents

- `REPORT.md`: Full Wave 4 technical summary and funnel plot
- `FOLLOWUP_TARGETS_W4.md`: Final target disposition, kill table, and Wave 5 pipeline upgrades
- `scripts/`: End-to-end reproducible pipeline (`00` through `04`)
- `results/`: Exclusion summary, sweep CSVs, escalation logs, and 9 TPF+PRF vetting dossiers
- `court/`: Blue (`claude-opus-5-6`), Red (`gpt-6.3-astra`), and Blind Arbiter (`claude-fable-5-2`) transcripts
- `plots/`: Wave 4 sweep funnel and candidate vetting diagnostic figures

## Reproduction & Data

Raw FITS/NPZ light curves and TESSCut FFI pixel files (`data/`) are excluded from git due to size and can be re-fetched from NASA MAST, TESSCut, STScI PRF archives, and IRSA/MAST Gaia DR3 by running `scripts/00` through `scripts/04` in order.

## AI Assistance Disclosure

AI agents (`claude-opus-5-6`, `gpt-6.3-astra`, and `claude-fable-5-2`) wrote and executed the analysis scripts and blind adversarial court evaluations at the direction of Ricardo Pinho (`ORCID 0009-0006-2744-2599`). No human astronomer has peer-reviewed this release.
