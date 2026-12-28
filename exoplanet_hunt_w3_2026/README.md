# Roots Exoplanet Hunt Wave 3 (2026-12-28)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25702687.svg)](https://doi.org/10.5281/zenodo.25702687)

Circumbinary `SAP_FLUX` + QLP Adaptive-BLS multi-sector search over public NASA MAST HLSP QLP light curves, NASA TESSCut FFI cutouts, STScI TESS PRF models, Prsa et al. (2022) TESS eclipsing binaries, and MAST Gaia DR3.

**Status:** Unrefereed candidate release (adversarial Blue/Red/Blind referee reports included in `court/`). Neither surviving candidate is a confirmed or validated exoplanet.
**Zenodo Archive:** Version DOI [`10.5281/zenodo.25702687`](https://doi.org/10.5281/zenodo.25702687) (Concept DOI [`10.5281/zenodo.25702686`](https://doi.org/10.5281/zenodo.25702686), CC-BY-4.0)

## Key Results

1. **Positive Control Calibration (`TOI-1338 b` & Adaptive BLS):**
   - `TOI-1338 b` (`TIC 260128333`) blind transit recovery: **3/3** transits recovered in long-baseline binary-masked `SAP_FLUX` (`SNR = 14.77`, `14.62`, `19.79`) vs **0/3** in QLP `DET_FLUX` (`SNR = 3.73`, `1.02`, `0.90`). See `results/positive_control_toi1338b.json` and `plots/toi1338b_positive_control.png`.
   - Adaptive BLS (`autoperiod`, `118,892` points) injection-recovery on `TIC 124102183` (`800 ppm` at `P = 14.99599 d`): **99.4%** depth recovery (`SNR = 19.45`, `P = 14.99524 d`) vs **76.1%** on a coarse 3,500-point grid. See `results/bls_injection_calibration.json`.
2. **Phase 2: Detached Prsa EB Circumbinary Hunt (`SAP_FLUX` + `DET_FLUX`):**
   - Swept 287 fresh detached Prsa et al. (2022) eclipsing binaries (222 usable, 597 QLP light curves).
   - **0** uncataloged circumbinary planet candidates (`TIC 197887879` eliminated as a 3.94% Prsa catalog period error on a `2.2"` Gaia visual binary).
3. **Phase 3-5: Fresh Quiet QLP FFI Dwarf Sweep (`RUWE < 1.2`) & Adversarial Court:**
   - Screened 95,000 QLP headers -> 156 quiet bright dwarfs (`153` usable, `312` dual-sector light curves), plus Wave 2 rescue `TIC 454591748`.
   - **`TIC 454591748`** (`P = 1.7513866 d`, 8 sectors, `658 ppm` QLP `DET_FLUX`, `743 ppm` `SAP_FLUX`): **`CONDITIONAL_CANDIDATE`** (unanimous Blue/Red/Blind court; `88/111` positive pixel transits). Requires LCOGT 1m Sinistro PSF photometry (`<= 1.5"` seeing) to separate the `5.96"` and `7.10"` NW Gaia neighbors before SOAR Speckle.
   - **`TIC 320785801`** (`P = 8.7135299 d`, 7 sectors, `530 ppm` QLP `DET_FLUX`, `214 ppm` `SAP_FLUX`): **`CONDITIONAL_CANDIDATE` (Archival-Gate Hold)**. Red Team `1.8 px` pixel photometry measured `-11 +/- 164 ppm` and `T14 = 5.503 h` exceeds the circular maximum (`~3.3 h`); held for custom multi-aperture archival pixel re-extraction before any telescope request.

## Contents

- `REPORT.md`: Full Wave 3 technical summary
- `FOLLOWUP_TARGETS.md`: Ground-based observing target sheet and caveats
- `scripts/`: Analysis, PRF photocenter, and adversarial court scripts (`01` through `05`)
- `results/`: Calibration JSONs, sweep CSVs, and candidate vetting dossiers
- `court/`: Blue (`claude-opus-5-6`), Red (`gpt-6.3-astra`), and Blind Arbiter (`claude-fable-5-2`) transcripts
- `plots/`: Calibration and candidate vetting diagnostic figures

## Reproduction & Data

Raw FITS/NPZ light curves and TESSCut FFI pixel files (`data/`) are excluded from git due to size and can be re-fetched from MAST, TESSCut, STScI PRF archives, and Gaia DR3 by running `scripts/01` through `scripts/05` in order.

## AI Assistance Disclosure

AI agents (`claude-opus-5-6`, `gpt-6.3-astra`, and `claude-fable-5-2`) wrote and executed the analysis scripts and blind adversarial court evaluations at the direction of Ricardo Pinho (`ORCID 0009-0006-2744-2599`). No human astronomer has peer-reviewed these candidates.
