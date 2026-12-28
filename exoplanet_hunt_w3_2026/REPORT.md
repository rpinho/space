# Roots Exoplanet Hunt Wave 3 (2026-12-28): Circumbinary SAP + QLP Adaptive-BLS Multi-Sector Mega-Swarm

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25702687.svg)](https://doi.org/10.5281/zenodo.25702687)

**Date:** 2026-12-28
**Repository:** `rpinho/space/exoplanet_hunt_w3_2026`
**Zenodo DOI:** [`10.5281/zenodo.25702687`](https://doi.org/10.5281/zenodo.25702687) (Concept DOI [`10.5281/zenodo.25702686`](https://doi.org/10.5281/zenodo.25702686))
**Swarm Stack:** Native `$0` `claude-opus-5-6` (Blue Team) + `codex exec -m gpt-6.3-astra -c model_reasoning_effort="high"` (Red Team) + `claude-fable-5-2` (Blind Arbiter). Strictly `$0.00` OpenRouter spend.
**Data Provenance:** 100% real public NASA MAST HLSP QLP FFI light curves, NASA TESSCut FFI cutouts, STScI TESS PRF models, Prsa et al. (2022) TESS Eclipsing Binary Catalog, MAST Gaia DR3, ExoFOP-TESS, NASA Exoplanet Archive, and arXiv API.
**Publication Status:** Public unrefereed candidate release in `rpinho/space/exoplanet_hunt_w3_2026` (see `court/` for Blue/Red/Blind referee reports).

---

## Executive Summary

Wave 3 implemented all four silver-bullet fixes from GPT-6.3 Astra's Wave 2 adversarial audit:

1. **Positive Control Calibration (`TOI-1338 b` on `SAP_FLUX` vs `DET_FLUX` + Adaptive BLS Injection-Recovery):**
   - **PASS (`3/3` blind recoveries in `SAP_FLUX`, `0/3` in `DET_FLUX`):** Using our long-baseline (`2.5 d`) iterative binary-masked `SAP_FLUX` detrender on `TIC 260128333` (`TOI-1338`, 10 QLP sectors), we blindly recovered all three Year 1 / Year 3 `TOI-1338 b` transits:
     - **Sector 6 (`1483.88 BTJD`):** `SAP_FLUX = 3,468.4 ppm (SNR = 14.77, blind = True)` vs `DET_FLUX = 881.1 ppm (SNR = 3.73, blind = False)`
     - **Sector 10 (`1579.06 BTJD`):** `SAP_FLUX = 2,973.8 ppm (SNR = 14.62, blind = True)` vs `DET_FLUX = 208.1 ppm (SNR = 1.02, blind = False)`
     - **Sector 34 (`2238.20 BTJD`):** `SAP_FLUX = 2,515.3 ppm (SNR = 19.79, blind = True)` vs `DET_FLUX = 128.6 ppm (SNR = 0.90, blind = False)`
   - **Adaptive BLS Injection-Recovery (`TIC 124102183`, `800 ppm` injected @ `P = 14.99599 d` half-bin off Wave 2 grid):** Wave-2 coarse 3,500-pt grid recovered `76.1%` (`SNR = 14.89`, wrong half-period alias `7.4925 d`); Wave-3 `autoperiod` adaptive grid (`118,892` pts) recovered **`99.4%`** (`SNR = 19.45` vs exact `19.56`, `P = 14.99524 d`).

2. **Phase 2: Detached Prsa EB Circumbinary Hunt (`SAP_FLUX` + `DET_FLUX` Dual Search):**
   - Swept **287 fresh well-detached Prsa et al. (2022) eclipsing binaries** (`222` usable; `597` QLP light curves downloaded with both `SAP_FLUX` and `DET_FLUX`; strictly excluding all `400` Wave 2 EBs plus all `14,510` ExoFOP TOI, CTOI, and NEA TICs).
   - `51` raw threshold crossings -> `10` survived initial harmonic/eccentric-secondary/arXiv triage -> `1` high-confidence crossing (`TIC 197887879`, `11,431 ppm`, `3.0 h` at `2168.146 BTJD`) was deep-vetted across 9 sectors and cleanly eliminated as a **Prsa catalog period error** (true binary period `15.1011 d` vs catalog `14.5286 d`, a `3.94%` offset on a `2.2"` equal-brightness Gaia visual binary).
   - **Phase 2 Result:** `0` uncataloged circumbinary planet candidates (calibrated null backed by 3/3 `TOI-1338 b` SAP positive control).

3. **Phase 3: Fresh Quiet QLP FFI Dwarf Sweep (`RUWE < 1.2`) + Adaptive BLS + Borderline `SNR >= 7.5` Multi-Sector Escalation:**
   - Peeked **95,000 fresh QLP FITS headers** (HTTP 206, excluding all ExoFOP TOI/CTOI, NEA, Prsa EB, SPOC 2-min, and Wave 2 Niche A/A2 TICs) -> `244` bright dwarfs (`Tmag < 11.5`, `R* < 1.65 R_sun`) -> filtered via MAST Gaia DR3 to **156 `RUWE < 1.2` quiet bright dwarfs** (`153` usable; `312` dual-sector 200-sec QLP light curves).
   - First-pass Adaptive BLS escalated `19` `SNR >= 7.5` hits across all historical sectors (`5` raw survivors, all eliminated as `11-16 d` TESS orbit-edge scattered-light artifacts with `med_det <= 88 ppm` or negative SAP).
   - Gap-masked short-period rescan (`0.55 d` orbit-edge mask, `P = 0.5-12 d`) escalated `13` clean `SNR >= 7.5` hits across all historical sectors -> `4` multi-sector survivors:
     - `TIC 277800662` and `TIC 419611428`: single-event outlier dominated (`med_det = 90-109 ppm` vs `max_det = 4,065-22,506 ppm`).
     - `TIC 469693408`: eliminated in Phase 4 (`31.05"` PRF offset, `T14 = 7.47 h`, `SNR = 7.24`).
     - **`TIC 320785801`** (`P = 8.7135299 d`, `7` sectors, escalated from 2-sector `SNR = 8.94` to `Joint SNR = 15.49`): advanced to full Phase 4 PRF vetting and Phase 5 Adversarial Court.

4. **Phase 4 & 5: Full Blue Team (`claude-opus-5-6`) / Red Team (`gpt-6.3-astra high`) / Blind Arbiter (`claude-fable-5-2`) Adversarial Court:**
   - **`TIC 454591748` (Wave 2 Rescue, Re-Vetted in Wave 3):** **`VERDICT: CONDITIONAL_CANDIDATE`** (unanimous). Independent Red Team pixel photometry confirmed `88/111` positive events across all 8 sectors (`0` catalog/arXiv matches). All three judges corrected the follow-up strategy: **LCOGT 1m Sinistro resolved transit photometry** (`i'`/`z_s`, `<= 1.5"` seeing) MUST precede **SOAR HRCam Speckle** to separate the Gaia-resolved `5.96"` (`G = 13.644`, `0.84%` diluted NEB) and `7.10"` (`G = 15.282`, `3.80%` diluted NEB) NW neighbors.
   - **`TIC 320785801` (New Wave 3 Borderline Escalation):** **`VERDICT: CONDITIONAL_CANDIDATE` (Archival-Gate Hold)**. Red Team's independent `1.8 px` aperture pixel extraction measured `-11 +/- 164 ppm` vs QLP `DET_FLUX` `431 +/- 149 ppm` (with `BTJD 4179.8177` rim background rising `146 -> 544 e-/s/px`), and `T14 = 5.503 h` exceeds the `~3.3 h` circular maximum. Placed on **Archival-Gate Hold** before requesting any telescope time.

---

## Reproducible Artifacts

- Observing Packet: `FOLLOWUP_TARGETS.md` (zero em dashes)
- Calibration JSONs & Plot: `results/positive_control_toi1338b.json`, `plots/toi1338b_positive_control.png`, `results/bls_injection_calibration.json`
- Sweep Tables: `results/w3_cb_eb_sweep.csv`, `results/w3_qlp_fresh_sweep.csv`, `results/w3_qlp_gapmasked_survivors.json`
- Candidate Dossiers & Plots: `results/dossier_TIC454591748.json`, `plots/vet_TIC454591748.png`, `results/dossier_TIC320785801.json`, `plots/vet_TIC320785801.png`, `results/dossier_TIC469693408.json`, `results/dossier_TIC197887879.json`
- Adversarial Court Transcripts: `court/TIC454591748_{blue_opus56,red_astra,arbiter_fable52}.md`, `court/TIC320785801_{blue_opus56,red_astra,arbiter_fable52}.md`
