# Cosmic Hunt #8 Report: Pre-Luminous Red Novae (`V1309 Sco`-Class Accelerating Stellar Mergers)

**Verdict:** CLEAN NULL RESULT (0 verified pre-merger candidates passing simultaneous monotonic optical period decay `dP/dt < -1e-6 d/yr` and `> 4 sigma` emerging mid-IR dust brightening).
**95% Poisson Upper Limit:** `< 0.53%` (`< 3.0 / 568`, 95% CL) of clean ultra-short-period Gaia DR3 contact binaries (`P = 0.20-0.26 d`, `G < 15.5`, `RUWE < 1.4`) exhibit active `V1309 Sco`-class emerging mid-IR dust (`dW2/dt <= -0.025 mag/yr` or `d(W1-W2)/dt >= +0.015 mag/yr`) paired with rapid monotonic orbital decay.

## 1. Positive Control & Injection-Recovery (Kill Rule: PASS)
Executed via `python3 -O /tmp/cosmic-hunt-8-mergers/step1_injection_recovery.py` (`ast.Assert == 0` across all scripts).

- **Optical Quadratic-Ephemeris `dP/dt` Fitter (`N = 200` signal + `N = 200` null):**
  - Method: Direct unbinned 4-harmonic WLS phase optimization over `(P0, dP/dt)` centered at `t_mid` (immune to cycle-count wrapping even when `|O-C| > P0`).
  - Injected signal: `dP/dt = -5.0e-6 d/yr` across 6-year seasonal ZTF-like sampling (`P0 in [0.20, 0.32] d`).
  - Recovered median: `-5.0025e-6 d/yr` (IQR `8.52e-8 d/yr`).
  - **Recall: 100.0% (200/200)** | **False Alarm Rate: 0.0% (0/200)**.
- **NEOWISE-R 10-Year Mid-IR Trend Detector (`N = 200` signal + `N = 200` null):**
  - Method: Visit-binned (30-day clusters) robust median + MAD standard error with Leave-One-Out (`LOO`) z-score monotonicity gating.
  - Injected signal: `dW2/dt = -0.025 mag/yr`, `d(W1-W2)/dt = +0.015 mag/yr` on contact-binary-modulated W1/W2 exposures.
  - **Recall: 100.0% (200/200)** | **False Alarm Rate: 0.0% (0/200)**.

## 2. Multi-Archive Screening & Instrumental Calibration Finding
1. **Gaia DR3 Contact Binary Sample:** Selected 4,114 clean northern (`Dec > -25`) short-period contact binaries (`P = 0.18-0.32 d`, `G < 15.5`, `RUWE < 1.4`, `global_ranking > 0.55`, `ELLIPSOIDAL` morphology) from `gaiadr3.vari_eclipsing_binary` joined with `gaiadr3.gaia_source`.
2. **NEOWISE-R 10-Year Screen (`step2_neowise_screen.py`):**
   - Screened the **600** shortest-period systems (`P = 0.201-0.256 d`); **568 / 600** yielded clean 10-year NEOWISE-R light curves (`>= 6` visits, `qual_frame > 0`, `qi_fact > 0`, `saa_sep > 5`, `moon_masked == '00'`, `nb <= 2`, `rchi2 < 50`).
   - **Population-Level Calibration Finding:** Measured a systematic NEOWISE-R spacecraft W2 fading drift of `+0.00316 mag/yr` (population median `w2_z = +1.06`) and `W1-W2` bluing drift of `-0.00148 mag/yr` (population median `col_z = -1.09`).
   - **Raw `> 4 sigma` IR brightening/reddening hits:** `0 / 568`.
   - After subtracting the empirical NEOWISE-R drift, selected the **34** strongest brightening/reddening tail candidates for ZTF DR24 O-C follow-up.
3. **All-Sky Northern Red-AllWISE Excess Census (`step3b_red_allwise_check.py`):**
   - Queried ALL northern Gaia DR3 contact binaries with red AllWISE `W1 - W2`: **9** short-period systems (`P = 0.18-0.35 d`, `G < 16.0`, `W1 - W2 > 0.15`) and **5** `V1309 Sco`-period subgiant systems (`P = 0.32-2.0 d`, `G < 15.5`, `W1 - W2 > 0.25`).
   - **Result:** `0 / 14` exhibit simultaneous rapid orbital decay (`dP/dt < -1e-6 d/yr`) and NEOWISE-R mid-IR brightening.

## 3. Case Study of Top Impostor Caught by Multi-Archive Stitching: `Gaia DR3 1853475754860880256`
Among the 34 drift-corrected NEOWISE-R tail candidates (`27` with full ZTF DR24 light curves), exactly **1** system passed the ZTF-only rapid decay cut: **`Gaia DR3 1853475754860880256`** (`AllWISE J212353.40+313712.4`, `RA = 320.9725 deg`, `Dec = +31.6201 deg`, `G = 14.56`, `P = 0.252008 d`, isolated Gaia field with nearest neighbor 9.4 arcsec away at `G = 18.50`).

- **ZTF DR24 Only (7.45 yr, 2018-2025) Looked Like a Textbook Merger:**
  - `ZTF-r` (`N = 1,119`): `dP/dt = -2.538 +/- 0.055e-6 d/yr` (`-44.8 sigma`, `Delta BIC = 993.5`, `-4,272 s` phase advance).
  - `ZTF-g` (`N = 609`): `dP/dt = -2.583 +/- 0.084e-6 d/yr` (`-29.9 sigma`, `Delta BIC = 823.0`, `chi2_quad = 3.96` on 5 dof).
- **VETOED by 11-Year Multi-Instrument Stitching (`Gaia DR3 2014-2017` + `ZTF 2018-2025`, `step4_deep_verify_1853475754860880256.py`):**
  - Instantaneous orbital period by epoch:
    - `2016.18` (Gaia DR3 G, `N = 81`): `P = 0.25200817 +/- 3.29e-7 d`
    - `2019.54` (ZTF-r, `N = 731`): `P = 0.25201677 +/- 1.96e-7 d` (**+8.6e-6 d INCREASE, > +22 sigma**)
    - `2021.86` (ZTF-r, `N = 172`): `P = 0.25200961 +/- 4.63e-7 d` (decrease)
    - `2024.57` (ZTF-r, `N = 216`): `P = 0.25200539 +/- 2.66e-7 d` (decrease)
  - Joint 11-year cubic vs quadratic improvement: `Delta chi2 / red_chi2 = 967.4`.
  - **Mid-IR Audit:** NEOWISE-R trend is only marginal (`w2_z_corr = -2.21`, `col_z_corr = +1.69`, Spearman `rho = 0.03-0.05`) and AllWISE carries a halo contamination flag (`cc_flags = hh00`, `W1 - W2 = -0.032`).
  - **Classification:** Vetoed as a ~10-12 yr **Applegate magnetic cycle or Light-Travel-Time Effect (LTTE) third-body binary**, demonstrating why 7-year single-survey ZTF O-C searches require archival Gaia DR3 / pre-2018 stitching to avoid `KIC 9832227`-style false positives.

## 4. Reproducible Artifacts in `/tmp/cosmic-hunt-8-mergers/`
- `step1_injection_recovery.py` & `step1_injection_recovery.json`
- `gaia_ew_catalog.csv`, `gaia_ew_allwise_red.csv`, `gaia_ew_v1309_red.csv`
- `step2_neowise_screen.py`, `neowise_screen_results.csv`, `neowise_top_candidates.csv`
- `step3_optical_oc_and_veto.py`, `step3_vetted_candidates.csv`, `step3_details.json`
- `step3b_red_allwise_check.py`, `step3b_red_allwise_vetted.csv`, `step3b_red_allwise_details.json`
- `step4_deep_verify_1853475754860880256.py`, `step4_1853475754860880256.json`, `gaia_ep_1853475754860880256.csv`
