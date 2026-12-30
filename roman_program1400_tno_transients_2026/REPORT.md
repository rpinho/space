# Multi-Epoch Moving-Object & 4-Band Difference-Imaging Pilot Pipeline Audit of NASA Roman Space Telescope Program 1400 (035m06, XMM-LSS)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25804677.svg)](https://doi.org/10.5281/zenodo.25804677)


**Author:** Ricardo Pinho, PhD (ORCID: 0009-0006-2744-2599)  
**Date:** December 30, 2026  
**Primary Archive:** STScI MAST `roman_wfi`, Program `1400` (*Roman High-Latitude Wide-Area Survey*, PI Thomas Barclay, `romancal 1.2.0`)  
**Prior-Art Cross-Check:** `WoshuaJolk/skydex` (`98au-object` / `R1400-S059`, `77au-object`, `roman-1400-xmm-lss-tnos`, and `136` additional XMM-LSS Skydex entries)  
**Repository:** `rpinho/space/roman_program1400_tno_transients_2026/`

---

## Executive Summary

We conducted a targeted pilot pipeline and artifact audit of NASA's **Nancy Grace Roman Space Telescope (`WFI`) Program 1400** in `XMM-LSS` across a contiguous `48`-skycell block (`035m06`, `x=40..45, y=50..57`, `RA = 34.95..35.39 deg`, `Dec = -5.92..-5.33 deg`, nominal non-overlapping grid area **`0.2580 deg^2`** / **`928.8 arcmin^2`**), intentionally centered on `R1400-S059` (`98au-object`) as a known positive control. Restricting strictly to **dithered Level-3/4 coadds (`exposure_time >= 350s`)** across Passes `61, 62, 63, 72, 73, 75, 76` (`2026-12-23 07:07 UTC` to `2026-12-27 17:56 UTC`, `4.45 days`, bands `F087, F106, F129, F146, F213`), we analyzed **`646` `*_cat.parquet` catalogs (`885.0 MB`, `1,662,870` clean interior detections)** and **`32` calibrated `5000 x 5000` `float32` `*_coadd.asdf` images (`15.84 GB`)** across a `2 x 2` core (`035m06x43y53, x43y54, x44y53, x44y54`, `0.02150 deg^2` nominal area).

All candidates were cross-matched against an `8,700`-row prior-art table compiled from `139` `WoshuaJolk/skydex` entries overlapping XMM-LSS (note: live IMCCE SkyBoT returned `HTTP 403` during this run, so known-body deduplication relies on the Skydex catalog, which incorporates Dec 25-28 MPC/SkyBoT checks). Both Round 1 independent cross-lab blind reviews recommended rejection and drove a full methodological reconstruction. The central defensible findings characterize this specific pipeline and field **without claiming population-level astrophysical rate constraints**:

1. **Track A (Multi-Epoch Moving-Object Pilot Search, `0.5-5.0 arcsec/hr`, `48` Skycells):** From `32,124` PSF-filtered non-stationary orphans (`SNR >= 5.5`, `0.20 <= fwhm <= 0.55"`, stationary veto `r <= 0.25"` at `dt >= 1.0 h`), our vectorized quadratic/linear linker (`>= 4` detections, `>= 4` distinct `>= 2h` time groups, `span >= 8 h`, `RMS <= 0.05"`, `std(mag) <= 0.75`) returned **`4` survivors, all `4/4` matching previously published Skydex Program 1400 TNOs**: `R1400-S056` (`0.40"`), **`R1400-S059` (`98au-object`, `0.02"`, `RMS = 0.0140"`, `5` groups over `53.40 h`)**, `R1400-S062` (`0.13"`), and `R1400-S063` (`0.36"`), all linked over Passes `61-73` (`39.8-53.4 h`). Of the `6` accepted Skydex `roman-1400-xmm-lss-tnos` objects inside our `48`-skycell interior footprint, the pipeline recovered **`4/6` (`66.7%`, Clopper-Pearson 95% CI `22.3%-95.7%`)** overall, **`3/3` (`100%`, 95% CI `29.2%-100%`) at `AB <= 26.0`**, and **`1/3` (`33.3%`, 95% CI `0.8%-90.6%`) at `AB > 26.0`** (`R1400-S059` recovered; `R1400-S058` and `R1400-S060` unrecovered, traced in Section 2). **No new moving-object candidates passed the stated `n_groups >= 4` cuts** (and `0` of the `8` discarded `n_groups == 3` linkages matched Skydex, compared with `9` exact `n_groups == 3` linkages in the sign-flipped control). Ten full-linker catalog-timestamp-permuted null runs produced **`0.40` false tracklets per search** (`[0,0,0,3,1,0,0,0,0,0]`, consistent with `1` survivor at `n_groups >= 4` in the real-sky sign-flipped `+v_ra` control). Linker-stage injection under an assumed post-veto detection model (`0.6-3.0"/hr`, `25%` dropout) yields `92%-96%` (`AB 23.0-25.5`), `81%` (`26.0`), `40%` (`26.5`), and `1%` (`27.0`).
2. **Track B (4-Band Direct Space-PSF Pixel Difference-Imaging Audit, `4` Core Skycells, `32` ASDF Coadds):** Across `16` multi-epoch pairs (`F087` `61->62` [`~19h`], `F129` `72->73` [`18.5h`], `F146` `61->63` [`100.5h`], `F213` `75->76` [`13.2-18.8h`]), inter-epoch empirical stellar PSF widths agree to `max |Delta sigma| = 0.024 px` (below our `0.05 px` matching threshold, so all subtractions are direct space-PSF differences followed by Gaussian matched-filter detection). Visual pixel auditing and pre-mask injection diagnostics exposed **three concrete `romancal 1.2.0` Level-3 coadd difference-imaging failure modes**:
   - **(i) Detector chip-gap weight boundaries (`weight < 0.50 * median`)**, which caused `11/12` initial multi-band (`F087+F146`) coincidences (`7.42-60.00 sigma`, e.g., `MB_CL1197` at `9.94 sigma`).
   - **(ii) Pass 61 `2 x 2` negative bad-pixel holes (`E1 < -4.5 sigma` while `E2 ~ 0`)**, which produced fake `+7` to `+19 sigma` brightening peaks in naive `E2 - E1` images despite zero Epoch 2 flux (`MB_CL1192`, `ISO_CL761`).
   - **(iii) Bright-transient self-masking under naive `OR` bright-star masks:** Idealized pre-mask 4-skycell PSF injections revealed that masking `(E1 > 40 sigma) OR (E2 > 40 sigma)` self-masks appearing transients brighter than band-dependent cutoffs near **`AB ~ 24.7` (`F087`), `24.6` (`F129`), `25.2` (`F146`, `0%` even at `AB 25.0`), and `23.4` (`F213`, `38%` at `AB 24.0`)**, blinding the joint `F087+F146` search brighter than `AB ~ 25.2`. Future Roman pipelines should test masking static bright stars via `(E1 > 40 sigma) AND (E2 > 40 sigma)` instead.
   
   Enforcing weight-map masking (`weight >= 0.50 * median`, dilated `6 px`), negative-hole masking (`< -4.5 sigma`, dilated `4 px`), and epoch flux gates (`SNR_bright >= 5.0`, `SNR_faint >= -3.0`) reduced raw single-band detections from `1,331` to `140` (`139` unique positions within `0.35"`; `89.5%` raw count reduction, `~80%` per unit unmasked area) and yielded **`0` multi-band (`>= 2` IR bands within `0.35"`) stationary coincidences** over an exact pixel-wise `>= 2`-band usable area of **`0.013994 deg^2`** (`65.05%` of the central `4800 x 4800` 4-cell grid; **`0.006957 deg^2`** for the shared-Pass-61 `F087+F146` overlap). We also disclose (`scripts/11_trace_s059_pass61_pass63.py`, `results/s059_positive_control_trace.json`) that the clean Track B pipeline rejected its own `R1400-S059` positive control in both epochs: at Pass 63 (`Dec 27`) because the adjacent `035m06x43y53` edge fell in a `w1 = 0.0` chip gap while the overlapping `035m06x43y54` detection `D-x43y54-F146-571` (`w1 = 1.032, w2 = 0.933`) was excluded by `6 px` mask dilation from a nearby low-weight pixel; and at Pass 61 (`Dec 23`, `(2089, 4519)`, cleanly unmasked with `w1 = 0.922, w2 = 0.955`, `snr_diff = -10.42`, `snr_e1 = +10.69`) because its aperture compactness (`C = 0.577`, `z = -3.615`) fell marginally outside the `|z_comp| <= 3.5` static-star cut (trailing, noise, or background structure may contribute). Across `100,000` distinct (without-replacement) clean matched-filter pixels evaluated with Step 9's global-MAD diagnostic, `std = 1.0281`, `p99.9(|SNR|) = 3.898`, `50/100,000` reach `|SNR| >= 5.0`, and `34/100,000` (`3.4 x 10^-4`) reach `|SNR| >= 6.5` (under production Step 7's local-tiled MAD map, the heavy-tail excess is comparable, documenting a strong non-Gaussian heavy tail).

---

![NASA Roman Program 1400 035m06 TNO & 4-Band Difference-Imaging Audit](figures/roman_p1400_tno_transient_audit_v3.png)

---

## 1. Dataset, Survey Geometry & Prior-Art Deduplication

All products were retrieved from STScI MAST (`astroquery.mast.MastMissions(mission="roman")`, Program `1400`, `productLevel="3, 4"`). The `6 x 8 = 48`-skycell `035m06` block (`x=40..45, y=50..57`) was selected to enclose `R1400-S059` (`98au-object`) as a known positive control; Track A recoveries are therefore **independent algorithmic recoveries**, not blind-field discoveries.

| Parameter | Track A (48-Skycell Moving-Object Search) | Track B (4-Skycell 4-Band Pixel Differencing) |
|---|---|---|
| Skycells Analyzed | `48` contiguous (`035m06x40..45y50..57`) | `4` core (`035m06x43y53, x43y54, x44y53, x44y54`) |
| Nominal Grid Area | `0.2580 deg^2` (`928.8 arcmin^2`) | `0.02150 deg^2` (`0.013994 deg^2` exact `>=2`-band usable; `0.006957 deg^2` `F087+F146`) |
| Primary Products | `646` dithered (`>=350s`) `*_cat.parquet` (`885.0 MB`) | `32` dithered (`>=350s`) `5000x5000` `*_coadd.asdf` (`15.84 GB`) |
| Passes & Span | `61, 62, 63, 72, 73, 75, 76` (`4.45 d`; recovered arcs `39.8-53.4 h` on `61-73`) | `F087` (`61->62`, `~19h`), `F129` (`72->73`, `18.5h`), `F146` (`61->63`, `100.5h`), `F213` (`75->76`, `13.2-18.8h`) |
| Prior-Art Cross-Match | `8,700` rows from `139` `WoshuaJolk/skydex` entries (capped at `5,000` rows/CSV); live IMCCE SkyBoT returned `HTTP 403` | Same `8,700`-row Skydex table + visual pixel cutout inspection |

---

## 2. Track A: Multi-Epoch Moving-Object Pilot Search (`0.5-5.0 arcsec/hr`)

### Method, Recoveries & Stage-by-Stage Loss Trace
From `1,662,870` clean interior detections (`SNR >= 5.5`, `warning_flags == 0`, `50 < x,y < 4950`), we applied a stationary veto (`r <= 0.25"` at `dt >= 1.0 h`) and PSF width filter (`0.20 <= fwhm <= 0.55"`), leaving `32,124` orphans. Vectorized pair seeding (`4 <= dt <= 30 h`, `249,192` ecliptic-retrograde seed pairs, `-5.0 <= v_ra <= -0.35"/hr`, `-1.5 <= v_dec <= +2.0"/hr`, `0.5 <= |v| <= 5.0"/hr`) associated detections within `0.65"`, refined via linear (`span < 36 h`) or quadratic (`span >= 36 h`, `>= 4` groups) fits with `0.12"` outlier clipping, and enforced `>= 4` unique catalogs, `n_groups >= 4` (`>= 2h` separation), `span >= 8.0 h`, `RMS <= 0.05"`, and `std(kron_abmag) <= 0.75`.

All values below match `results/trackA_tracklets.csv` identically:

| Tracklet ID | RA (deg) | Dec (deg) | Det / Grp | Span (h) | `v_ra` (`"/h`) | `v_dec` (`"/h`) | RMS (`"`) | Med AB | `std_mag` | Bands | Passes | Skydex Match (`sep`) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `R1400-T001` | `35.087585` | `-5.504190` | `6 / 5` | `40.29` | `-1.4249` | `+0.4987` | `0.0345` | `25.035` | `0.326` | `F087,F106,F129,F146` | `61,62,72` | `R1400-S056` (`0.40"`) |
| `R1400-T002` | `35.130715` | `-5.633745` | `5 / 5` | `53.40` | `-0.6886` | `+0.2137` | `0.0140` | `26.174` | `0.104` | `F106,F129,F146` | `61,62,72,73` | **`R1400-S059` (`98au-object`, `0.02"`)** |
| `R1400-T003` | `35.195501` | `-5.410603` | `5 / 4` | `39.84` | `-1.4554` | `+0.6528` | `0.0370` | `26.030` | `0.292` | `F087,F129,F146` | `62,72,73` | `R1400-S063` (`0.36"`) |
| `R1400-T004` | `35.182645` | `-5.353726` | `4 / 4` | `39.89` | `-1.5277` | `+0.7009` | `0.0411` | `25.252` | `0.746` | `F106,F129,F146` | `62,72,73` | `R1400-S062` (`0.13"`) |

*(Note: `R1400-T004` sits near the `std_mag <= 0.75` boundary at `0.746` with 4 points fitted by a quadratic; its median position matches `R1400-S062` within `0.13"`.)*

**Stage-by-stage trace of all `6` accepted Skydex `roman-1400-xmm-lss-tnos` objects inside the `48`-skycell interior (`results/trackA_6skydex_stage_trace.csv`; `1.5"` cone around linear propagation may include unrelated background hits):**

| Skydex ID | Skydex AB | Dist (AU)* | Rate (`"/h`) | Hits (`<=1.5"`) | Post-Stat Veto | Post-FWHM Cut | Unique `2h` Groups | Recovered? |
|---|---|---|---|---|---|---|---|---|
| `R1400-S056` | `24.839` | `39.64` | `1.508` | `9` | `8` | `7` | `6` | Yes |
| `R1400-S062` | `25.540` | `42.73` | `1.716` | `9` | `7` | `6` | `5` | Yes |
| `R1400-S063` | `25.837` | `37.50` | `1.618` | `12` | `11` | `8` | `6` | Yes |
| `R1400-S060` | `26.116` | `48.21` | `1.510` | `12` | `8` | `5` | `5` | **No** (cause inside linker undetermined) |
| `R1400-S059` | `26.142` | `102.00` | `0.728` | `10` | `7` | `5` | `5` | Yes |
| `R1400-S058` | `26.360` | `21.89` | `2.555` | `12` | `5` | `3` | `3` | **No** (`7` removed by stationary veto, `2` by FWHM -> `3` groups) |

*\*Note on `R1400-S059` distance:* `@lbillings-pixel`'s Dec 25 catalog (`skydex_objects.csv`) lists `102.00 AU` from the initial arc; `@WoshuaJolk`'s 4.4-day arc confirmation (`98au-object`, Figure Panel A) refines this to `98.5 AU` (`97-101 AU`).

- **Empirical Recovery with Binomial 95% CIs:** `4/6` (`66.7%`, `22.3%-95.7%`) overall; `3/3` (`100%`, `29.2%-100%`) at `AB <= 26.0`; `1/3` (`33.3%`, `0.8%-90.6%`) at `AB > 26.0`. Note that `R1400-S058` lost `7/12` nearby hits to the stationary veto (which may include unrelated background sources within `1.5"`) and `2` more to the FWHM cut, leaving only `3` groups; `R1400-S060` retained `5` orphan detections across `5` groups, and the exact internal linker cut that rejected it was not logged (cause undetermined).
- **All `12` `n_groups >= 3` Linkages Cross-Matched (`results/trackA_all12_g3_crossmatch.csv`):** All `8` discarded exact `n_groups == 3` linkages returned `NONE` against the `8,700`-row Skydex prior-art table, comparable to the `9` exact `n_groups == 3` linkages (`10` total at `n_groups >= 3`, minus `1` at `n_groups >= 4`) in the sign-flipped control.
- **False-Alarm & Linker-Stage Calibration (`results/trackA_round2_audit.json`):**
  - **Primary Null Controls:** Ten full-linker catalog-timestamp-permuted null runs (permuting timestamps across the `646` catalog files) produced **`[0, 0, 0, 3, 1, 0, 0, 0, 0, 0]`** (`mean = 0.40` false tracklets per search), consistent with `1` survivor at `n_groups >= 4` in the real-sky sign-flipped `+v_ra` control.
  - **Approximate Pair-Seed Diagnostic:** `100,000` catalog-permuted pair-seed trials using the `0.65"` association radius (without the production `0.12"` outlier-clipping/refit rescue step) yielded `2,678` pre-cut `>= 4`-hit linkages and `0 / 100,000` final survivors (`FAR_95 < 3.0 x 10^-5` per seed; over `249,192` seeds this diagnostic alone does not bound full-search false alarms below `~7.5`, so the `10` full-linker permutations above are the primary calibration).
  - **Linker-Stage Recovery under an Assumed Detection Model:** Injecting `700` synthetic moving TNOs (`100` per magnitude bin across `AB 23.0-27.0`, speeds `0.6-3.0"/hr`, post-stationary-veto and post-FWHM, with an assumed `0.75` visit-availability factor and `85`th-percentile catalog depth) directly into the real `32,124`-orphan stream and running `run_linker_core` yields **`96%` (`23.0`)**, **`92%` (`24.0`)**, **`96%` (`25.0`)**, **`93%` (`25.5`)**, **`81%` (`26.0`)**, **`40%` (`26.5`)**, and **`1%` (`27.0`)**.
- **Conditional Geometric Reference:** For `0` unmatched `n_groups >= 4` tracklets over `0.2580 deg^2`, the conditional geometric `95% CL` Poisson reference (unit efficiency) is `2.9957 / 0.2580 = 11.6 deg^-2`. Because pre-linker losses (`S058`) and faint-end linker losses (`S060`) are not modeled from raw pixels, we do not claim a population-level astrophysical TNO surface-density limit.

---

## 3. Track B: 4-Band Direct Space-PSF Pixel Difference Imaging (`32` ASDF Coadds)

### Exact Joint Area, Forensic Artifact Modes & Idealized Pre-Mask Injections
Across the `16` multi-epoch pairs on our `2 x 2` core (`035m06x43y53, x43y54, x44y53, x44y54`), empirical bright-star Gaussian PSF widths span `1.496-1.837 px` with `max |Delta sigma| = 0.024 px < 0.05 px`, so Gaussian PSF-matching convolution was not triggered; all subtractions are direct space-PSF differences followed by Gaussian matched-filter detection (`|SNR_diff| >= 6.5`, anti-dipole `opp_peak < 3.5 sigma` within `0.08"-0.47"`, compactness `|z_comp| <= 3.5`).

Visual pixel inspection of the unmasked run (`1,331` single-band peaks, `12` `F087+F146` coincidences spanning `7.42-60.00 sigma`) and idealized pre-mask injections exposed three concrete `romancal 1.2.0` Level-3 coadd failure modes:
1. **Chip-Gap Weight Boundaries (`11/12` initial multi-band coincidences):** Static sources/pedestals across `weight < 0.50 * median` boundaries mimic `7.42-60.00 sigma` transients (`MB_CL1197` at `9.94 sigma`).
2. **Pass 61 `2 x 2` Negative Bad-Pixel Holes (`MB_CL1192`, `ISO_CL761`):** Negative-flux holes (`E1 < -4.5 sigma`) paired with flat zero-flux background in `E2` create fake `+7` to `+19 sigma` peaks in `E2 - E1` despite zero Epoch 2 flux.
3. **Bright-Transient Self-Masking (`OR` Bright-Star Mask Pitfall):** Idealized pre-mask 4-skycell PSF injections (`results/trackB_round2_audit.json`, using a matched Gaussian PSF at known positions for brightening-only sources and global MAD noise) revealed that our production bright-star mask `(E1 > 40 sigma) OR (E2 > 40 sigma)` self-masks appearing transients brighter than band-dependent cutoffs near **`AB ~ 24.7` (`F087`), `24.6` (`F129`), `25.2` (`F146`, `0%` even at `AB 25.0`), and `23.4` (`F213`, `38%` at `AB 24.0`)**, blinding the joint `F087+F146` search brighter than `AB ~ 25.2`. Future Roman transient pipelines should test masking static bright stars via `(E1 > 40 sigma) AND (E2 > 40 sigma)` instead.

| Metric / Band (`results/trackB_round2_audit.json`, idealized pre-mask) | `AB 23.0` | `AB 24.0` | `AB 25.0` | `AB 25.5` | `AB 26.0` | `AB 26.5` | `AB 27.0` |
|---|---|---|---|---|---|---|---|
| `F087` pre-mask 4-cell recovery (`OR`-masked `<= ~24.7`) | `0%` | `0%` | `42%` | `36%` | `33%` | `23%` | `1%` |
| `F129` pre-mask 4-cell recovery (`OR`-masked `<= ~24.6`) | `0%` | `0%` | `53%` | `42%` | `35%` | `20%` | `2%` |
| `F146` pre-mask 4-cell recovery (`OR`-masked `<= ~25.2`) | `0%` | `0%` | `0%` | `44%` | `38%` | `40%` | `12%` |
| `F213` pre-mask 4-cell recovery (`OR`-masked `<= ~23.4`) | `0%` | `38%` | `32%` | `7%` | `0%` | `0%` | `0%` |
| **Joint `F087+F146` persistent-step transient (`OR`-masked `<= ~25.2`)** | `0%` | `0%` | `0%` | **`24%`** | **`18%`** | **`16%`** | `0%` |

- **Exact Pixel-Wise Usable Overlap Area (`4800 x 4800` non-overlapping central grid across `4` skycells):** `0` bands usable: `0.002213 deg^2`; `1` band: `0.005305 deg^2`; `2` bands: `0.006636 deg^2`; `3` bands: `0.005266 deg^2`; `4` bands: `0.002091 deg^2`; **`>= 2` bands usable: `0.013994 deg^2` (`65.05%`)**; **shared-Pass-61 `F087+F146` usable overlap: `0.006957 deg^2`**.
- **Clean Detections, Positive-Control Rejection & Heavy Tail:** Under the clean mask, raw single-band detections drop from `1,331` to `140` (`139` unique positions within `0.35"`; `89.5%` raw reduction, `~80%` per unit unmasked area), with **`0` multi-band (`>= 2` bands within `0.35"`) stationary coincidences**. Visual cutouts of the `6` highest-SNR single-band peaks (`11.10-15.53 sigma`, `figures/trackB_top6_clean_singleband_audit.png`) show single-epoch detections in the detection band (unclassified without Level-2 ramp inspection; e.g., `CD-x43y54-F213-088` at `+15.53 sigma, AB 24.25` is a well-formed point-like single-epoch source). Tracing `R1400-S059` (`98au-object`, `scripts/11_trace_s059_pass61_pass63.py`, `results/s059_positive_control_trace.json`) confirms it moved `~71"` from Pass 61 (`RA=35.1375, Dec=-5.6358`, peak at `x=2089, y=4519`, cleanly unmasked `w1 = 0.922, w2 = 0.955`, shown in Panel C) to Pass 63 (`RA=35.1187, Dec=-5.6294`). The clean Track B pipeline rejected both epochs: at Pass 63, `035m06x43y53` (`x=3312, y=4933`) fell in a `w1 = 0.0` chip gap while the overlapping `035m06x43y54` detection `D-x43y54-F146-571` (`x=3312, y=133`, `w1 = 1.032, w2 = 0.933`) was excluded by `6 px` mask dilation from a nearby low-weight pixel; at Pass 61 (`snr_diff = -10.42`, `snr_e1 = +10.69`, `snr_e2 = -0.34`, `opp_peak = 0.54` under global MAD), its aperture compactness (`C = 0.577`, `z = -3.615`) fell marginally outside the `|z_comp| <= 3.5` static-star cut (trailing, noise, or background structure may contribute). Across `100,000` distinct (without-replacement) clean matched-filter difference pixels under Step 9's global-MAD diagnostic, `std = 1.0281`, `p99.9(|SNR|) = 3.898`, `50/100,000` reach `|SNR| >= 5.0`, and `34/100,000` (`3.4 x 10^-4`) reach `|SNR| >= 6.5` (both this global-MAD diagnostic and production Step 7's local-tiled MAD map confirm a strong non-Gaussian heavy tail compared to `8 x 10^-11` for a unit Gaussian).
- **Conditional Geometric References (No Population Rate Claimed):** With `0` clean multi-band coincidences, the conditional geometric `95% CL` Poisson reference (unit efficiency) is `214.1 deg^-2` over the `0.013994 deg^2` `>= 2`-band usable area (`430.6 deg^-2` over the `0.006957 deg^2` `F087+F146` overlap). Because the `4` band pairs probe non-overlapping pass windows and the `OR` bright-star mask blinds `AB <= ~24.6-25.2` (`~23.4` in `F213`), we claim no population-level astrophysical fast-transient rate limit.

---

## 4. Limitations & Methodological Caveats

1. **Positive-Control Field Selection:** The `035m06` block was intentionally centered on `R1400-S059` (`98au-object`), so Track A's `4/4` Skydex recoveries validate the linker algorithmically rather than constituting a blind-field discovery.
2. **External Query Outage & CSV Truncation:** Live IMCCE SkyBoT returned `HTTP 403` during this run, and `scripts/03_build_skydex_master_catalog.py` capped CSV reads at `5,000` rows per file; known-object checks therefore rely on the `8,700`-row Skydex table (`139` entries).
3. **Track A Pre-Linker Losses & Timing:** Linker-stage injections (`0.6-3.0"/hr`) enter after the stationary veto and FWHM cut and do not model raw pixel coadd trailing (`S058` lost `7` hits to the stationary veto and `2` to FWHM; `S060` missed for undetermined reasons inside the linker). Mid-exposure timestamps use `exposure_start_time + 0.5 * exposure_time`, which can differ by up to `~2-3 min` from weighted ASDF mean times.
4. **Track B Bright-End Self-Masking, Idealized Injections & Unclassified Single-Band Peaks:** The production `OR` bright-star mask blinds appearing transients brighter than `AB ~ 24.6-25.2` (`~23.4` in `F213`); pre-mask injections are idealized (matched Gaussian PSF, known positions, brightening-only, global MAD noise); and the `139` unique clean single-band peaks (`11.10-15.53 sigma` top 6) cannot be uniquely classified without Level-2 single-read ramp inspection.

---

## Reproducibility, Prior-Art Credit & AI Disclosure

All core analysis and figure scripts (`scripts/01_select_skycells_and_inventory.py` through `scripts/11_trace_s059_pass61_pass63.py`, with `scripts/10_render_final_figure_v3.py` reproducibly generating `figures/roman_p1400_tno_transient_audit_v3.png` from local repository files via portable relative paths) and machine-readable tables (`results/`) are reproducible from public STScI MAST Roman Program 1400 products and the local `raw_sources/skydex_objects.csv` table. We credit Joshua Wolk (`@WoshuaJolk`, Skydex), `@lbillings-pixel` (`roman-1400-xmm-lss-tnos`, `R1400-S059`), and Matthew Mullin (`@matthewwmullin`) for pioneering open-science Roman Program 1400 workflows. This work was conducted with AI-assisted coding, multi-round blind cross-lab peer review (Claude Opus 5.6 + GPT-6.3 Astra; both Round 1 reviews recommended rejection prior to this methodological reconstruction), and deterministic execution under human scientific supervision.
