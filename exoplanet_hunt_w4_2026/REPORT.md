# Roots Exoplanet Hunt Wave 4 (2026-12-28): Deep Multi-Sector TESS + Gaia DR3 Sweep (2,350 Fresh Systems)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25706089.svg)](https://doi.org/10.5281/zenodo.25706089)

**Date:** 2026-12-28
**Repository:** `rpinho/space/exoplanet_hunt_w4_2026`
**Zenodo DOI:** [`10.5281/zenodo.25706089`](https://doi.org/10.5281/zenodo.25706089) (Concept DOI [`10.5281/zenodo.25706088`](https://doi.org/10.5281/zenodo.25706088))
**Swarm Stack:** Native `$0` `claude-opus-5-6` (Blue Team) + `codex exec -m gpt-6.3-astra -c model_reasoning_effort="high"` (Red Team) + `claude-fable-5-2` (Blind Arbiter). Strictly `$0.00` OpenRouter spend.
**Data Provenance:** 100% real public NASA MAST HLSP QLP FFI light curves, NASA TESSCut FFI cutouts, STScI TESS PRF models, Prsa et al. (2022) TESS Eclipsing Binary Catalog, IRSA & MAST Gaia DR3, ExoFOP-TESS, NASA Exoplanet Archive, MAST SPOC DVR/TCE, and arXiv API.
**Publication Status:** Public unrefereed calibrated null release in `rpinho/space/exoplanet_hunt_w4_2026` (full Blue/Red/Blind adversarial court transcripts included in `court/`).

---

## Executive Summary

Wave 4 scaled our calibrated Wave 3 pipeline to a deep multi-hour sweep of **2,350 strictly fresh TESS systems** (**1,800** bright quiet QLP FFI dwarfs + **550** detached Prsa et al. 2022 eclipsing binaries) across **8,643 QLP light curves**:

1. **Strict Exclusion Gate (`65,227` TICs excluded from Track A; `30,936` from Track B):**
   - Excluded all `29,918` Wave 1 TICs, `702` Wave 2 TICs, `445` Wave 3 TICs, `7,856` ExoFOP TOIs, `4,936` ExoFOP CTOIs, `3,703` NASA Exoplanet Archive confirmed planets, plus `31,993` SPOC 2-min targets and `4,578` Prsa EBs from Track A.
   - Cross-matched `503,191` IRSA Gaia DR3 bright quiet dwarfs (`RUWE < 1.2`) against `1,452,256` fresh dual-sector QLP stars (`S101+102`, `S103+104`) and verified `1,800` dwarfs (`Tmag = 6.93-10.74`, `0.15 < R* < 1.65 R_sun`, `3000 <= Teff <= 6600 K`, `RUWE < 1.2`) via HTTP 206 FITS header peeks.

2. **Track A (1,800 Fresh Bright Quiet QLP FFI Dwarfs):**
   - Downloaded **3,600** initial dual-sector QLP light curves (`1,760` usable after noise/quality cuts) and ran dual-channel (`DET_FLUX` + `SAP_FLUX`) Adaptive BLS (`autoperiod`, `0.55 d` orbit-edge masking).
   - Escalated **538** borderline `SNR >= 7.5` hits across **ALL available historical TESS sectors** (**3,753** additional multi-sector QLP light curves downloaded and analyzed; `7,353` Track A light curves total).
   - **19** targets passed strict multi-sector escalation (`Joint SNR >= 10`, `Hist SNR >= 4.5`, `OE < 3.5 sigma`, `Sec < 3.5 sigma`, `pos_ev >= 65%`, `SAP > 100 ppm`). Of these, `15` were TESS `6.85 / 13.7 / 27.4 d` spacecraft orbit-harmonic scattered-light artifacts and `4` were clean non-orbit-harmonic candidates (`TIC 372040789`, `TIC 367824039`, `TIC 381647722`, `TIC 394556883`), alongside `4` additional high-SNR non-harmonic targets checked for completeness (`TIC 453601725`, `TIC 423021847`, `TIC 292295246`, `TIC 402086049`).

3. **Track B (550 Fresh Detached Prsa et al. 2022 Eclipsing Binaries):**
   - Downloaded **1,290** QLP light curves (`SAP_FLUX` + `DET_FLUX`, up to 4 sectors per EB; `323` usable) and ran our TOI-1338 b-calibrated `2.5 d` binary-masked `SAP_FLUX` + `DET_FLUX` aperiodic boxcar and non-harmonic Adaptive BLS search.
   - `82` raw crossings -> `24` triage survivors -> `1` deep-inspection survivor (`TIC 71546916`, `t0 = 3768.175 BTJD`, `T14 = 6.67 h`, `1,007 ppm` SAP), which was cleanly eliminated in Phase 3 TPF + PRF inspection as a spacecraft momentum-dump pointing jitter adjacent to a 5-hour egress data gap (`PRF = 17.78"` S, `r_3.0/r_1.5 = 0.22`).
   - **Track B Result:** Calibrated null (`0` uncataloged circumbinary planet candidates).

4. **Phase 3 (TESSCut Raw-Pixel Multi-Aperture + STScI PRF + Gaia DR3 42" Vetting) & Phase 4 (3-Model Adversarial Court):**
   - Of `8` Track A targets deep-vetted with TESSCut TPFs, `5` were immediately eliminated in Phase 3 (`TIC 372040789`, `TIC 367824039`, `TIC 423021847` as `17-19"` on-neighbor NEBs; `TIC 292295246` as a raw-pixel non-detection `-20 ppm`; `TIC 402086049` as an unphysical `7.69 h` vs `1.80 h` duration / `8.58"` offset blend).
   - The `3` cleanest finalists were convened before the full **3-model Blue (`claude-opus-5-6`) / Red (`gpt-6.3-astra` high) / Blind Arbiter (`claude-fable-5-2`) Adversarial Court** and **all 3 were decisively `KILLED`**:
     - **`TIC 453601725` (`P = 5.5666748 d`, `7` secs):** **`VERDICT: KILLED`** (98%). Red Team independently queried `gaiadr3.nss_two_body_orbit` and found an exact SB2 orbital match (`K1 = 77.87 km/s`, `K2 = 76.03 km/s`, `P = 5.56674 d`, matching to `5.67 s`), extracted an eccentric `31,128 ppm` secondary eclipse at phase `0.51602`, and found Villanova EB staging.
     - **`TIC 381647722` (`Tmag = 7.676`, `P = 3.2291769 d`, `6` secs):** **`VERDICT: KILLED`** (96%). Red Team identified `TIC 381647770` (`Gaia DR3 5963381461354359168`), a known Gaia DR3 EB at `44.75"` NE (just outside our `42"` cone search) with `P = 0.379903289 d` whose `8.5x` alias matches to `0.091 s`; Fourier harmonic subtraction collapsed the `3.0 px` depth from `261.3 +/- 21.8` to `15.5 +/- 21.0 ppm`, confirmed by SPOC S1-69 DVR.
     - **`TIC 394556883` (`Tmag = 9.745`, `P = 34.9826029 d`, `10` secs):** **`VERDICT: KILLED`** (85%). Red Team discovered that the Sector 94 `BTJD 3874.7385` event is a field-wide systematic (all `97` cached S94 escalation targets dim simultaneously by `1,701-4,013 ppm`); removing S94 drops nominal SNR `7.21 -> 4.46`, and `3.0 px` raw-pixel depth collapses to `-31.4 +/- 88.5 ppm`.

![Wave 4 Sweep Summary](plots/w4_sweep_summary.png)

---

## Reproducible Artifacts

- Ground Follow-Up & Kill Summary: `FOLLOWUP_TARGETS_W4.md`
- Exclusion Audit: `results/w4_excluded_tics_summary.json`
- Sweep Tables: `results/w4_qlp_fresh_sweep.csv`, `results/w4_qlp_escalated_all.json`, `results/w4_qlp_multisector_survivors.json`, `results/w4_cb_eb_sweep.csv`, `results/w4_cb_eb_deep_inspect.json`
- Deep-Vetted Dossiers & Plots: `results/dossier_TIC*.json` and `plots/vet_TIC*.png` for all 9 TPF+PRF vetted targets (`TIC 453601725`, `TIC 381647722`, `TIC 394556883`, `TIC 372040789`, `TIC 367824039`, `TIC 423021847`, `TIC 292295246`, `TIC 402086049`, `TIC 71546916`)
- Adversarial Court Transcripts: `court/TIC{453601725,381647722,394556883}_{blue_opus56,red_astra,arbiter_fable52}.md`
