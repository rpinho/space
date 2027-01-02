# A Previously Unreported Second Mid-IR Flare (dt = 5.46 yr) in the LINER TDE-Candidate Host SDSS J141036.81+265425.0

**Date:** 2027-01-02
**Target:** `SDSS J141036.81+265425.0` (`WISEA J141036.80+265424.9`, `RA = 212.65337 deg`, `Dec = +26.90694 deg`, `z = 0.107115`)
**Archives Audited:** AllWISE MEP (2010 to 2011), NEOWISE-R Single-Exposure (2014 to June 2024), ZTF DR24 (2018 to July 2025), Pan-STARRS DR2 (2010 to 2014), SDSS DR17 spectroscopy, FIRST / NVSS 1.4 GHz radio catalogs, and IRSA L1b WISE FITS cutouts (138 frames).

![14-year AllWISE and NEOWISE-R light curve of SDSS J141036.81+265425.0 showing Flare #1 (Jan 2011), the prior archive cutoff, the previously unreported Flare #2 (Jun 2016), and the 75-field-star instrumental control band.](sdss_j141036_repeat_mir_flare_v1.png)

---

## 1. Executive Summary & Honest Physical Taxonomy

During a multi-archive archival scan of 169 published tidal disruption event (TDE) and TDE-candidate host galaxies, we identified a **previously unreported second mid-infrared brightening** in **`SDSS J141036.81+265425.0`** (`WISEA J141036.80+265424.9`) on **2016 June 26 to 27 (`MJD 57565.9`)**, occurring **`dt = 1,994.7 days` (`5.46 yr` observer-frame; `1,801.7 d` rest-frame)** after its published January 2011 mid-IR flare (Wang et al. 2018, MNRAS 477, 2943).

- **Verified Observational Claim:** Two isolated, dual-band (`W1` + `W2`) mid-IR brightenings occurred 5.46 years apart, coincident with the central region of the same `z = 0.1071` dusty LINER/starburst galaxy. Both events survive registered FITS image subtraction, 75 local field-star controls, `qual_frame = 10` subset checks, and moving-body / asteroid vetoes.
- **Physical Taxonomy (Open):** Archival mid-IR photometry alone cannot uniquely classify the physical origin. Viable interpretations include:
  1. A **compact-dust-region repeating partial TDE (pTDE) echo** (requiring dust near the line of sight or at compact radius to satisfy the `< 177.2 d` rest-frame return to quiescence after Flare #2),
  2. **Episodic LINER nuclear accretion or synchrotron flaring** (both excess colors `W1 - W2 ~ 0.95 to 0.96 mag` are equally consistent with `~1,040 to 1,050 K` hot dust and a power-law synchrotron spectrum `F_nu proportional to nu^-0.96`), or
  3. An **unresolved circumnuclear transient** (e.g., an obscured supernova, since difference-image centroids have `0.20 to 0.76"` offsets, or `~0.4 to 1.5 kpc` at `z = 0.1071`, before PSF/WCS systematics).
- **Exact Periodicity Ruled Out:** A strictly periodic `1,994.7 d` (`5.46 yr`) cycle predicts a third flare near `MJD 59560.6` (December 2021). The NEOWISE-R visit **`+28.2 d` later (`MJD 59588.8`, 2022 January 9)** is completely quiescent (`W1 = 14.324`, `W2 = 13.796`), ruling out an identical, months-long strictly periodic echo.
- **No Population Upper Limits Claimed:** Because survey coverage is incomplete (`24/169` hosts lack WISE visits; `64/169` lack ZTF exposures) and WISE injection-recovery efficiency at `0.35 mag` amplitude is only `3.5%` (`7/200`), we report this work strictly as a discovery and forensic audit of `SDSS J141036.81+265425.0`, not as a population upper limit on repeating TDEs.

---

## 2. Photometry, Significances, and Timescales

All values below match [`scan_results.json`](scan_results.json) and the raw IRSA Gator AllWISE MEP + NEOWISE-R single-exposure tables identically. Across **25 total semi-annual WISE visits** (`2` pre-Flare #1, Flare #1, `5` quiescent visits between Flare #1 and Flare #2, Flare #2, and `16` quiescent visits post-Flare #2 through June 2024), the iteratively clipped pipeline baseline is `W1 = 14.308 mag` (`sigma_clipped = 0.029 mag`) and `W2 = 13.765 mag` (`sigma_clipped = 0.095 mag`).

> **Statistical Note:** Pipeline `sigma` values are detection/selection scores measured against an iteratively clipped MAD baseline; they are **not** calibrated Gaussian astrophysical false-alarm probabilities. For full transparency, we also report significance relative to the ordinary sample standard deviation of the 23 off-peak visits (`SD_W1 = 0.0474 mag`, `SD_W2 = 0.0958 mag`) and with an added `0.05 mag` systematic floor.

| Event | UT Date (MJD) | Exposures (Span) | `W1` (mag) | `dW1` (mag) | `W1` Pipeline / Off-Peak SD / +0.05 Floor | `W2` (mag) | `dW2` (mag) | `W2` Pipeline / Off-Peak SD / +0.05 Floor | `W1 - W2` (Obs / Excess) |
|---|---|---|---:|---:|---|---:|---:|---|---|
| **Flare #1** (Wang+2018) | 2011-01-10 (`55571.2`) | 14 AllWISE MEP (`30.15 hr`) | `13.882` | `+0.426` | `13.06 sigma` / `8.97 sigma` / `7.11 sigma` | `13.186` | `+0.579` | `5.92 sigma` / `6.04 sigma` / `5.27 sigma` | `+0.696` / `+0.959` |
| **Quiescent Valley** | 2014-01 to 2016-01 (`56668.9 to 57397.9`) | 5 visits (`75 exp`) | `14.245 to 14.288` | ... | Quiescent | `13.620 to 13.846` | ... | Quiescent | `+0.442 to +0.652` |
| **Flare #2 (NEW)** | 2016-06-26/27 (`57565.9`) | 14 NEOWISE-R (`26.73 hr`) | `13.945` | `+0.363` | **`11.13 sigma`** / `7.64 sigma` (`7.3 sigma` comb.) / **`6.07 sigma`** | `13.269` | `+0.496` | **`5.04 sigma`** / `5.18 sigma` / `4.49 sigma` | `+0.676` / `+0.953` |
| **Next Visit (`V07`)** | 2017-01-09 (`57762.1`) | 13 NEOWISE-R (`26.72 hr`) | `14.324` | `-0.016` | `-0.48 sigma` (quiescent) | `13.637` | `+0.128` | `1.25 to 1.5 sigma` (not a confirmed tail) | `+0.687` |
| **Predicted 3rd Cycle** | 2022-01-09 (`59588.8`, `+28.2 d`) | 15 NEOWISE-R (`26.66 hr`) | `14.324` | `-0.016` | Quiescent (exact periodicity ruled out) | `13.796` | `-0.031` | Quiescent | `+0.528` |

### Key Timescale & Baseline Findings
1. **Flare #1 decay is unconstrained:** The WISE hibernation gap places the next observation **`1,097.7 d`** (`991.5 d` rest-frame) after Flare #1. Calling Flare #1 a "single-visit" event is purely a sampling statement.
2. **Flare #2 decay constraint (`< 177.2 d` rest-frame):** Flare #2 is bracketed by quiescent visits `168.0 d` (`151.7 d` rest-frame) before (`MJD 57397.9`) and `196.2 d` (`177.2 d` rest-frame) after (`MJD 57762.1`, `V07`), implying a `W1` e-folding decay time `< ~65 d`. At `V07`, the `W2` excess (`+0.128 mag`) is only `1.25 to 1.5 sigma` and is **not** evidence of a confirmed cooling dust tail.
3. **Secular baseline drift and W2 scatter:** The off-peak light curve is not strictly flat. Off-peak `W1` fades slowly by `~0.01 mag/yr` (`SD = 0.0474 mag`, adjacent-visit lag-1 autocorrelation `r = 0.64`), and post-flare `W2` spans `0.36 mag` (`13.64 to 14.00 mag`, `SD = 0.0958 mag`).
4. **Black hole mass and host properties:** SDSS DR17 classifies `SDSS J141036.81+265425.0` as `GALAXY / STARBURST` (`z = 0.107115`), while Wang et al. (2018, Table 1) classify it as a non-Seyfert **LINER** (`B/T = 0.09`). Its bulge mass `log(M_bulge/M_sun) = 9.88` implies **`M_BH ~ 2 x 10^7 M_sun`** (Kormendy & Ho 2013 scaling); the SDSS velocity dispersion `sigma_* = 48 +/- 11 km/s` lies below the SDSS spectrograph resolution (`~70 km/s`) and cannot be used to claim a `10^6 M_sun` SMBH. The quiescent color `W1 - W2 = +0.544` sits outside the Stern/Assef `> 0.8` AGN box, which rules out an unextincted luminous quasar but does **not** exclude a host-diluted LINER/AGN.

---

## 3. Prior-Art Audit & Why Flare #2 Was Missed

- **Wang et al. (2018, `arXiv:1802.05105`, MNRAS 477, 2943):** Lines 344 to 348 discuss only the single elevated January 2011 `W1` point (*"only one data point is notably above the quiescent level in the W1-light curve"*). Their plotted light-curve axis ends near `~MJD 57480` (with partly clipped points for other hosts reaching `~MJD 57538` and their stated `2300`-day window ending prior to Flare #2 at day `2357`). Flare #2 is **neither plotted nor discussed** in Wang et al. (2018).
- **OTTER (`astro-otter/otter-backups`, 2026-12-29 archive):** Lists `J141036` with an optical/catalog discovery date of `2009-04-24` (pre-dating Flare #1) and WISE/NEOWISE photometry ending at **`MJD 57398.0`** (2016 January 10), exactly one semi-annual visit before Flare #2.
- **Subsequent MIR Flare & TDE Catalogs:** Zero matches to the June 2016 flare in Jiang et al. (2021, MIRONG), Dodd et al. (2023), Masterson et al. (2024), Yao et al. (2025, `arXiv:2503.10053`), or the 823-object Flaires catalog (VizieR `J/A+A/695/A228`).

---

## 4. Forensic Artifact, Localization, Asteroid & Multi-Wavelength Checks

### 4.1 Registered FITS Image Subtraction (138 WISE L1b Cutouts)
Independent pixel-level registration, zero-point calibration, and difference imaging across **138 IRSA L1b WISE cutouts** (using January 2010 and summers 2015+2017 as quiescent references) confirm that both brightenings are genuine aperture-independent flux increases:
- **Flare #1 (2011):** `5.5"` aperture gain `+0.338 mag` (`W1`) / `+0.606 mag` (`W2`); `8.25"` aperture gain `+0.322 mag` / `+0.570 mag`.
- **Flare #2 (2016):** `5.5"` aperture gain `+0.346 mag` (`W1`) / `+0.482 mag` (`W2`); `8.25"` aperture gain `+0.353 mag` / `+0.491 mag`.
- **Localization caveat:** Simple Gaussian difference-image centroids lie `0.20 to 0.76"` from the SDSS optical position (bootstrap SE `0.17 to 0.31"` before PSF/WCS systematics), corresponding to `~0.4 to 1.5 kpc` at `z = 0.1071`. This confirms coincidence with the central galaxy region but does not uniquely establish a sub-parsec nuclear origin.

### 4.2 Field-Star Controls & Frame-Quality (`qual_frame`) Audit
- **75 local field stars within `10'` (June 2016 epoch):** Median `dW1 = -0.001 mag` (scatter `0.030 mag`, max `+0.074 mag`) vs. target `+0.361 mag` (`~5x` the largest field-star excursion). Across 55 `W2` field stars, median `dW2 = +0.008 mag` vs. target `+0.472 mag`.
- **20 same-frame pixel-level controls:** Median brightening `+0.003 mag` (`W1`) and `+0.005 mag` (`W2`).
- **`qual_frame = 10` subset check:** The 14 June 2016 exposures consist of `9` frames with `qual_frame = 5` and `5` frames with `qual_frame = 10` (spanning `23.59 hr`). The `5` `qual_frame = 10` exposures alone yield `W1 = 13.939` (`dW1 = +0.38`) and `W2 = 13.257` (`dW2 = +0.52`), matching the `9` `qual_frame = 5` exposures (`13.951 / 13.273`).
- **Telemetry & contamination flags:** `cc_flags = '0000'`, `nb = 1`, `na = 0`, `sso_flg = 0`, `moon_masked = '00'`, minimum SAA separation `33.66 deg`, Moon separation `133 to 141 deg`, normal sky background (`w1sky = 13.96`, `w2sky = 39.37`), median reduced `chi^2 = 0.83` (`W1`) / `0.64` (`W2`), opposite scan rotations (`335 deg` in Jan 2011 vs. `155 deg` in Jun 2016), preceding anneals `>= 101 d` and `>= 2,096 d` earlier, zero documented resonant-ring overlaps, and nearest AllWISE neighbor `15.5"` away (`W1 = 17.09`).

### 4.3 Moving-Body / Asteroid Veto
- **Astrometric motion across 26.73 hr:** Eastward drift `-0.0026 +/- 0.0043 "/hr`, northward drift `+0.0069 +/- 0.0091 "/hr` (consistent with zero).
- **Parallax curvature:** Fitted flux-diluted curvature along the projected Sun vector is `0.13 +/- 0.16"`, compared to `0.79 to 1.44"` expected even for an instantaneously stationary 2 to 3.5 AU main-belt asteroid.
- **Thermal color:** Observed excess color implies `~944 K` vs. `<= 279 K` blackbody subsolar equilibrium at `>= 2 AU`.
- **Catalog checks:** `sso_flg = 0` on all 14 exposures; archived JPL Small-Body Identification API queries ([`forensic_query_receipts.json`](forensic_query_receipts.json)) at both flare epochs confirm zero known solar-system objects coincident with the target down to `V = 23.0`.

### 4.4 Multi-Wavelength Archive Coverage (Optical & Radio)
- **ZTF DR24 (2018-03-25 to 2025-07-03):** **`1,670` exposures** (`658 zg`, `844 zr`, `168 zi`), completely quiescent (`zg = 18.37`, `zr = 17.88`, `zi = 17.50`).
- **Pan-STARRS DR2 (2010-04-18 to 2014-07-29):** **`52` valid PSF detections** (`MJD 55304.55 to 56867.25`, saved in [`refetched_ps1.json`](refetched_ps1.json)), quiescent; nearest detection is `80.4 d` from Flare #1 (`MJD 55571.2`).
- **2016 optical coverage gap:** Neither ZTF (starts 2018) nor Pan-STARRS DR2 (ends 2014) covers Flare #2 (June 2016). Forced photometry from ATLAS, ASAS-SN, iPTF, CRTS, or Gaia and a new optical spectrum are recommended next steps.
- **Radio constraints (FIRST & NVSS at 1.4 GHz):** Archived HEASARC cone searches ([`forensic_query_receipts.json`](forensic_query_receipts.json)) at `(212.653375, +26.906944)` return **`0` matches in FIRST** (`30"` cone; survey catalog limit `~1.0 mJy` at 1.4 GHz) and **`0` matches in NVSS** (`45"` cone; catalog limit `~2.5 mJy` at 1.4 GHz). This rules out a persistently radio-loud jet above `~1 mJy` (`L_1.4 GHz < ~3 x 10^22 W/Hz` at `z = 0.1071`), though weak or transient synchrotron emission during the 2011/2016 epochs cannot be excluded from archival radio alone.

---

## 5. Pipeline Verification, Coverage, and Honest Null Calibration

All scripts ([`build_catalog.py`](build_catalog.py), [`tde_scanner.py`](tde_scanner.py), [`verify_mc_inj.py`](verify_mc_inj.py), [`make_hero_figure.py`](make_hero_figure.py)) are pure Python stdlib (with Chrome/ffmpeg only for figure rendering), have `ast.Assert == 0`, and run cleanly under `python3 -O`.

### 5.1 Survey Completeness & Deterministic WISE Adjudication (169 Cataloged TDE Hosts)
- Missing WISE coverage (`0` visits): **`24 / 169`** hosts
- Missing ZTF coverage (`0` exposures): **`64 / 169`** hosts
- Missing PS1 detections in initial cached run: **`29 / 169`** hosts (`12` lie outside the `Dec > -30.5 deg` PS1 footprint; `17` returned empty/failed queries in the initial cached run; [`tde_scanner.py`](tde_scanner.py) is fixed so failed HTTP queries are never cached as `[]`)
- Raw non-control repeat flags: **`41 / 164`**, deterministically partitioned by `python3 -O tde_scanner.py vet` (using archived WISE light curves in `wise_valleys/`):
  - `4` WISE AGN box vetoes (`W1 - W2 > 0.8`: `D23H-1`, `J094806`, `PS1-10adi`, `SDSSJ1350`),
  - `1` NEOWISE end-of-mission `MJD >= 60450` `W2`-only thermal artifact (`TDE2021nwa`),
  - `2` single-event monotonic multi-year WISE decays (`J233454`, `SDSSJ0748`, both with `0` quiescent `W1` valley visits between peaks),
  - `33` optical-only or single-WISE-peak flags triaged outside the dual-band WISE repeat channel (extended-galaxy ZTF winter-seeing PSF artifacts plus Galactic LMXB `MAXI J1807+132`; note that the `+/-25 d` coherence metric in `tde_scanner.py` is recorded as a diagnostic rather than a universal hard cut, because enforcing `>= 70%` drops positive control `TDE2020afhd`'s fainter 2020 peak),
  - **`1` surviving discrete two-peak WISE repeat candidate:** **`SDSS J141036.81+265425.0`** (`5` quiescent visits between Flare #1 and Flare #2).

### 5.2 Positive Controls (Optical ZTF Channel Only)
Inside the northern optical footprint (`Dec > -30 deg`), `3/3` known repeating TDEs (`AT 2020vdq`, `AT 2022dbl`, `TDE2020afhd`) are recovered in ZTF optical photometry under `python3 -O tde_scanner.py controls` (`enforce_coherence=False`; `AT 2018fyk` and `ASASSN-14ko` lie at `Dec < -44 deg`, outside ZTF/PS1). Note that these controls validate the **optical ZTF channel only** and do not independently calibrate the WISE mid-IR channel.

### 5.3 Synthetic Injection-Recovery & Monte Carlo Nulls
Executed via `python3 -O verify_mc_inj.py` ([`verification_mc_inj.json`](verification_mc_inj.json)):
- **WISE mid-IR repeat injection-recovery (`200` trials/bin, fixed peak timing):**
  - `0.35 mag`: **`3.5%` (`7 / 200`)** (and `0.4%`, `12 / 3,000`, in an independent randomized-phase 60-day-decay stress test)
  - `0.55 mag`: **`53.5%` (`107 / 200`)**
  - `0.90 mag`: **`98.0%` (`196 / 200`)**
- **ZTF `zg` repeat injection-recovery (`200` trials/bin, with 125-day seasonal solar gaps):** `0.4 mag = 2.0%`, `0.6 mag = 19.5%`, `0.9 mag = 44.0%`, `1.5 mag = 61.0%`.
- **10,000-Trial Monte Carlo Nulls:**
  - ZTF (`zg`, Gaussian noise + 1% single-night outliers): `81 / 10,000` single-flare FA (`0.81%`), **`0 / 10,000`** repeat-flare FA.
  - WISE (**independent Gaussian white noise in `W1` only**; no `W2`, no red noise, no outliers): `0 / 10,000` single-flare FA, `0 / 10,000` repeat-flare FA.
- **Stochastic Red-Noise Caveat:** Independent damped-random-walk / Ornstein-Uhlenbeck (OU) tests strongly reject stationary Gaussian red noise for producing two isolated peaks at fixed or union-bounded dates (`0 / 40,000` across 16 DRW parameter settings; OU `tau = 180 d, RMS = 0.10 mag` union bound `1.25 x 10^-4`). However, conditioning on an already-selected flaring host across `169 x 22` visits at `0.10 mag` RMS yields a `41%` chance of one additional `>= 0.363 mag` excursion, and neither Gaussian null calibrates non-Gaussian episodic AGN flaring.

---

## 6. Reproducible Artifacts
- [`tde_scanner.py`](tde_scanner.py) - Multi-archive scanner and deterministic `vet` mode (`ast.Assert == 0`)
- [`verify_mc_inj.py`](verify_mc_inj.py) - Synthetic injection-recovery and 10,000-trial Gaussian-null verifier (`ast.Assert == 0`)
- [`make_hero_figure.py`](make_hero_figure.py) - Reproducible `2400x1800` `pal256` Warm Editorial figure generator (`ast.Assert == 0`)
- [`build_catalog.py`](build_catalog.py) - 169-host TDE catalog builder (`ast.Assert == 0`)
- [`master_tde_catalog.json`](master_tde_catalog.json), [`scan_results.json`](scan_results.json), [`verification_mc_inj.json`](verification_mc_inj.json), [`refetched_ps1.json`](refetched_ps1.json), [`forensic_query_receipts.json`](forensic_query_receipts.json) - Machine-readable datasets and archived provenance receipts
- [`sdss_j141036_repeat_mir_flare_v1.png`](sdss_j141036_repeat_mir_flare_v1.png) - Publication-grade `2400x1800` `pal256` hero light curve
