# Wide-Field Compact Extreme-Red Source Catalog & Multi-Epoch Moving-Object Audit of NASA Roman Program 1400 (Wave 2: 60 Skycells, XMM-LSS)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25755605.svg)](https://doi.org/10.5281/zenodo.25755605)

**Author:** Ricardo Pinho, PhD (ORCID: 0009-0006-2744-2599)  
**Date:** December 29, 2026  
**Primary Archive:** STScI MAST `roman_wfi`, Program `1400` (*Roman High-Latitude Wide-Area Survey*, PI Thomas Barclay, `romancal 1.2.0`)  
**Builds On:** Wave 1 Audit (`rpinho/space/roman_program1400_discovery_2026`, DOI `10.5281/zenodo.25735908`)  
**Repository:** `rpinho/space/roman_program1400_wave2_2026/`

---

## Executive Summary

Scaling our Wave 1 six-skycell baseline by 10x in skycell count, we downloaded and analyzed **568 strictly-dithered (`exposure_time >= 350s`, range `350.0-749.9s`) multi-epoch 5-band `*_cat.parquet` catalogs** across **60 edge-connected NASA Nancy Grace Roman Space Telescope (`WFI`) Program 1400 skycells** in `XMM-LSS` (`035m03`, index bounds `x=45..52, y=31..41`; nominal non-overlapping grid area **`0.3225 deg²` / `1,161.0 arcmin²`**, spherical polygon union `0.3272 deg²`, 50-px edge-shrunk union `0.3249 deg²`). Restricting strictly to `exposure_time >= 350s` mitigates the `romancal 1.2.0` single-exposure (`294.1s`) non-dithered detector artifacts identified in Wave 1, though it does not eliminate all coadd-level profile anomalies (`W2-LRD-01` below). To verify every photometric candidate directly on pixels, we downloaded `27` calibrated `5000 x 5000` `float32` `*_coadd.asdf` images (`13.35 GB`) and reused `3` Wave 1 coadds (`035m03x47y31`, total **`30` ASDF coadds, `14.82 GB`**, exact GWCS pixel scale `0.054975-0.054994"/px`).

Our two-track Wave 2 investigation yields:

1. **Track 2 (Multi-Skycell Pixel-Verified Compact Extreme-Red Source Catalog):** From `1,284,126` clean interior catalog rows (`SNR >= 6`, `warning_flags == 0`, `50 < x,y < 4950`), spatial clustering (`0.25"`) yielded `132,285` groups with `>= 4` catalog rows (`129,682` with `>= 4` distinct visits). Our compact red selection (`ext_frac < 0.35`, `fwhm_med < 0.40"`, `SNR_F213 >= 15`, `n_F213 >= 2`, `n_F146 >= 2`, `F146 - F213 > 1.3` Kron, astrometric RMS `< 0.08"`) returned **12 candidates** across `10` skycells (all verified to have `>= 2` distinct visits in both `F146` and `F213`). All 12 candidates and local clean bright stellar controls (`20.5 < mag < 23.0`, `ellipticity < 0.15`, `is_extended == False`, excluding target self-inclusion within `5 px`) were remeasured identically using **subpixel-centroided, 8x-oversampled fractional-pixel circular apertures (`r = 0.15"`, `0.30"`, `0.40"`)** in `F087`, `F146`, and `F213`, combining propagated candidate compactness uncertainty in quadrature with local stellar MAD scatter:
   - **1 candidate rejected (`REJECTED_ANOMALOUS_F213`: `W2-LRD-01`):** `C_F213 = 0.9321` (`+7.97 sigma` sharper than the clean `F213` stellar locus, while `F146` is normal at `C_F146 = 0.6116`, `-1.33 sigma`). Its two distinct `F213` dithered visits (`4` catalog rows across overlapping skycells) sit `0.10"` offset from a faint `F146`/`F129` source, and MAST CAOM records `7` HST observation overlaps at this position. Without Level-2 pixel/DQ tracing, its detector origin remains unresolved.
   - **11 retained compact extreme-red photometric candidates across 9 skycells (`9` Wave 2 + `2` Wave 1 positive controls `W2-LRD-03`/`LRD-1` and `W2-LRD-10`/`LRD-2`):** All `11/11` have `F213` compactness consistent with the clean `F213` stellar locus (`|z_F213| <= 2.59 sigma`). Evaluating `F146` against the tighter `F146` clean stellar locus (`C_med = 0.6829`, MAD `0.0093`) divides the 11 retained sources into **`6` `COMPACT_BOTH_BANDS`** (`|z| <= 3.0` in both `F146` and `F213`: `W2-LRD-02, 03, 06, 09, 10, 12`) and **`5` `COMPACT_F213_RESOLVED_F146`** (`|z_F213| <= 2.59`, `z_F146 = -3.06` to `-9.26`: `W2-LRD-04, 05, 07, 08, 11`, consistent with a compact red core plus resolved shorter-wavelength host/companion). Nine of the 11 (`W2-LRD-02` through `W2-LRD-10`: `7` Wave 2 + `2` Wave 1 controls) exceed `F146 - F213 > 1.30 mag` in **both** STScI Kron and subpixel-centroided `r = 0.30"` apertures. Over the nominal `0.3225 deg²` grid area, the raw areal yield is **`34.1 (+13.7 / -10.1) / deg²`** (`0.0095 / arcmin²`, Gehrels 1-sigma Poisson) for all 11 retained candidates and **`27.9 (+12.7 / -9.1) / deg²`** for the 9-object dual-cut subsample (faintest retained Kron `F213 = 24.10`; no uniform completeness limit is claimed).
2. **Track 1 (Multi-Epoch Moving-Object Audit & Skydex Cross-Check):** Using two distinct orphan streams across the `568` strictly-dithered (`>= 350s`) catalogs (`1,400,057` clean rows at `SNR >= 5.5` -> `27,392` compact orphans `0.22 <= fwhm <= 0.52"` for the deep ecliptic-retrograde search; `983,016` clean rows at `SNR >= 8` -> `36,440` compact orphans `SNR >= 9, 0.08 <= fwhm <= 0.55"` for the fast search), our `cKDTree` tracklet finder independently recovered **2 published Skydex Program 1400 TNOs** (`R1400-S027` and `R1400-K003` / `XMM35B`), **0 unmatched tracklets** passing our final cuts (`>= 3` `>=2h` time groups, `RMS <= 0.03"`, `std_mag < 0.6`), and **0 fast tracklets (`15-120"/h`)** under the tested compact-source configuration. A saved velocity-sign-flipped null control (`results/track1_null_control.json`, `+v_ra in [+0.4, +4.0]"/h`) produced **`6` pre-cut linkages and `0` final survivors**. Within the exact 60-skycell interior union, **`4` Skydex entries** overlap (`R1400-K003`, `R1400-S027`, `R1400-S033`, `R1400-S024`): **`2` were recovered (`R1400-K003`, `R1400-S027`)** and **`2` were unrecovered (`R1400-S033`, `R1400-S024`)**.

---

## 1. Wave 2 Dataset & Area Calibration

| Parameter | Wave 1 Baseline (`035m03`) | Wave 2 Wide-Field (`035m03`) |
|---|---|---|
| Skycells Analyzed | `6` (+ `1` adjacent late-epoch) | **`60` edge-connected (`x=45..52, y=31..41`)** |
| Nominal Non-Overlapping Grid Area | `~0.032 deg²` | **`0.3225 deg²` (`1,161.0 arcmin²`)** (`263.95" x 263.92"` pitch; polygon union `0.3272 deg²`, 50-px shrunk `0.3249 deg²`) |
| Catalogs (`*_cat.parquet`) | `146` (mixed single + dithered) | **`568` strictly dithered (`350.0-749.9s`)** |
| Optical Elements | `F087, F106, F129, F146, F213` | `F087, F106, F129, F146, F213` (`>=2` `F146` & `>=2` `F213` catalogs per cell) |
| Catalog Detections / Groups | `263,766` raw rows (`15,100` stationary) | **`1,284,126` clean rows (`SNR>=6`)** / `132,285` `>=4`-row groups (`129,682` `>=4`-visit groups) |
| Calibrated ASDF Coadds Verified | `8` cited (`9` unique cached, `3.56 GB`) | **`30` (`27` Wave 2 = `13.35 GB` + `3` reused Wave 1 = `14.82 GB` total; `0.054975-0.054994"/px`)** |

---

## 2. Track 2: Pixel-Verified Compact Extreme-Red Source Catalog (`60` Skycells)

![NASA Roman Program 1400 Wave 2 Compact Red Sources](figures/roman_p1400_wave2_lrd_census_v2.png)

### Subpixel-Centroided Fractional-Pixel Photometry, PSF Controls & FWHM Scaling

All `12` catalog candidates and local clean bright field stars (`20.5 < mag < 23.0`, `ellipticity < 0.15`, `is_extended == False`, excluding any star within `5 px` of a target) were measured identically in `scripts/10_unified_final_rebuild.py` using subpixel-centroided, 8x-oversampled fractional-pixel circular apertures (`r = 0.15"`, `0.30"`, `0.40"`, sky annulus `1.0"-1.5"`, non-PSF-matched; aperture S/N uses background MAD with independent-pixel scaling and is approximate on resampled coadds). All values in the table below match `results/wave2_lrd_master_table.csv` and `results/wave2_clean_psf_controls.csv` identically:

- **Subpixel-centroided clean stellar locus (medians of per-skycell medians and MADs across all 10 skycells):**
  - **`F146` clean stars:** `C_med = 0.6829` (MAD SD `0.0093`).
  - **`F213` clean stars:** `C_med = 0.6186` (MAD SD `0.0440`, range up to `0.085` in individual cells; consistency with the `F213` stellar locus does not by itself prove a source is unresolved). Note also that `W2-LRD-04` (`z_F146 = -3.06σ`) sits right at the `3σ` boundary between the two compact classes.
- **Magnitude-matched catalog FWHM explanation:** In `romancal 1.2.0` `F213` catalogs, bright clean stars (`20.5-23.0 mag`, `n=336`) have median catalog `fwhm = 0.418"`, whereas magnitude-matched faint clean stars (`23.2-24.3 mag`, `n=687`, matching `10` of the `11` retained sources; `W2-LRD-03` is brighter at `F213 = 22.57`) shrink to median **`fwhm = 0.288"`** due to faint-end isophotal/segmentation truncation. This directly matches our candidates' all-band `fwhm_med = 0.238-0.329"` and explains why the `< 0.40"` catalog cut retains faint point sources while rejecting many bright stars.

| ID | Pixel Status (`wave2_lrd_master_table.csv`) | Visits (`F146/F213`) | RA (deg) | Dec (deg) | `F146-F213` Kron | `F087` (`0.30"`) | `F087-F146` (`0.30"`) | `F146-F213` (`0.30"`) | `C_F146` (`z`) | `C_F213` (`z`) | Recorded Audit (`Gaia/PS1/CAOM`) | Skycell |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| **W2-LRD-01** | `REJECTED_ANOMALOUS_F213` | `2 / 2` | `34.505530` | `-3.820867` | `+3.11` | `26.80` (`10.6σ`) | `-0.24` | `+3.35` | `0.612` (`-1.33σ`) | **`0.932` (`+7.97σ`)** | `0 / 0 / 7 HST` | `035m03x51y38` |
| **W2-LRD-02** | `COMPACT_BOTH_BANDS` | `2 / 2` | `34.843402` | `-3.824250` | **`+1.95`** | `26.27` (`18.7σ`) | `+0.17` | **`+1.67`** | `0.707` (`+0.70σ`) | `0.607` (`-0.43σ`) | `0 / fail / 0` | `035m03x47y38` |
| **W2-LRD-03** | `COMPACT_BOTH_BANDS` (W1) | `2 / 2` | `34.832704` | `-4.313031` | **`+1.93`** | `25.87` (`25.9σ`) | `+1.22` | **`+1.84`** | `0.672` (`-2.09σ`) | `0.625` (`-0.04σ`) | `0 / 0 / 0` | `035m03x47y31` |
| **W2-LRD-04** | `COMPACT_F213_RESOLVED_F146` | `2 / 2` | `34.461732` | `-4.034613` | **`+1.90`** | `>28.15` (`3σ` lim) | `>+2.14` (`3σ`) | **`+1.51`** | `0.612` (`-3.06σ`) | `0.551` (`-1.44σ`) | `0 / 0 / 0` | `035m03x52y35` |
| **W2-LRD-05** | `COMPACT_F213_RESOLVED_F146` | `2 / 2` | `34.652826` | `-3.632390` | **`+1.86`** | `26.79` (`7.6σ`) | `+1.54` | **`+1.53`** | `0.561` (`-8.52σ`) | `0.546` (`-0.82σ`) | `0 / fail / 0` | `035m03x49y41` |
| **W2-LRD-06** | `COMPACT_BOTH_BANDS` | `2 / 3` | `34.876281` | `-3.927573` | **`+1.79`** | `26.97` (`10.3σ`) | `+1.53` | **`+1.42`** | `0.645` (`-2.01σ`) | `0.630` (`+0.43σ`) | `0 / 0 / 0` | `035m03x46y37` |
| **W2-LRD-07** | `COMPACT_F213_RESOLVED_F146` | `2 / 2` | `34.664213` | `-4.248159` | **`+1.78`** | `27.34` (`4.8σ`) | `+1.68` | **`+1.50`** | `0.527` (`-9.26σ`) | `0.557` (`-2.59σ`) | `0 / fail / 0` | `035m03x49y32` |
| **W2-LRD-08** | `COMPACT_F213_RESOLVED_F146` | `2 / 2` | `34.689242` | `-4.284575` | **`+1.76`** | `26.27` (`18.6σ`) | `+1.09` | **`+1.61`** | `0.642` (`-3.84σ`) | `0.638` (`+0.48σ`) | `0 / 0 / 0` | `035m03x49y32` |
| **W2-LRD-09** | `COMPACT_BOTH_BANDS` | `3 / 2` | `34.671760` | `-3.762527` | **`+1.70`** | `26.16` (`14.0σ`) | `+0.47` | **`+1.49`** | `0.705` (`+0.68σ`) | `0.705` (`+1.27σ`) | `0 / 0 / 0` | `035m03x49y39` |
| **W2-LRD-10** | `COMPACT_BOTH_BANDS` (W1) | `3 / 2` | `34.844490` | `-4.363451` | **`+1.60`** | `>28.29` (`3σ` lim) | `>+2.87` (`3σ`) | **`+1.37`** | `0.661` (`-2.21σ`) | `0.632` (`+0.06σ`) | `0 / fail / 0` | `035m03x47y31` |
| **W2-LRD-11** | `COMPACT_F213_RESOLVED_F146` | `2 / 2` | `34.734436` | `-3.856614` | `+1.47` | `25.92` (`23.1σ`) | `+1.06` | `+1.20` | `0.633` (`-3.25σ`) | `0.617` (`+0.01σ`) | `0 / fail / 0` | `035m03x48y37` |
| **W2-LRD-12** | `COMPACT_BOTH_BANDS` | `3 / 4` | `34.738327` | `-3.584815` | `+1.43` | `26.42` (`15.4σ`) | `+1.03` | `+1.01` | `0.709` (`+1.56σ`) | `0.615` (`-0.41σ`) | `0 / fail / 0` | `035m03x48y41` |

*Note on `F087` upper limits:* At `r = 0.30"`, `W2-LRD-04` and `W2-LRD-10` fall below `3 sigma` (`2.7 sigma` and `1.9 sigma` point estimates in `wave2_lrd_master_table.csv`), so the table reports their calibrated `3 sigma` upper limits (`F087 > 28.15` and `> 28.29`, giving `F087 - F146 > +2.14` and `> +2.87`). In `wave2_lrd_pixel_photometry_all12.csv`, both show compact peaks (`6.5 sigma` and `5.1 sigma`) in the smaller `r = 0.15"` aperture.

### Scientific Interpretation & Archival Caveats
- **SED Diversity:** Because no blue-continuum criterion was imposed, `9/11` retained sources (`F087 - F146 > +1.0` at `r = 0.30"`) are red across `0.87 -> 2.13 μm` (consistent with dusty/evolved compact galaxies, reddened AGN, or LRD candidates; `7` of those `9` have `F087 > 3 sigma` detections and `2` — `W2-LRD-04` and `W2-LRD-10` — are supported by `3 sigma` `F087` upper limits). Only **`W2-LRD-02`** (`F087 - F146 = +0.17`, `F146 - F213 = +1.67`) and **`W2-LRD-09`** (`+0.47`, `+1.49`) exhibit flat or mildly red short-wavelength continua. With `F146` (`0.93-2.00 μm`) and `F213` (`1.95-2.30 μm`), `[OIII]+Hbeta` enters `F213` at `z ~ 2.9-3.7` (requiring extreme rest-frame EW `~ 1,900 A` if lines alone drove `+1.3 mag`), a `3646 A` Balmer break crosses the `1.95-2.00 μm` boundary at **`z ~ 4.35-4.49`**, and `Halpha` enters `F213` at `z ~ 2.0-2.5`.
- **Recorded Archival Query Outcomes:** In `results/wave2_lrd_archival_audit.csv`, Pan-STARRS DR2 recorded `0` on **6/12** queries and query failures on **6/12** (`W2-LRD-02, 05, 07, 10, 11, 12`); CDS SIMBAD TAP recorded failure codes on all `12/12` queries; MAST Gaia DR3 recorded `0/12`; and MAST CAOM 5" JWST/HST footprint queries recorded `0/11` on retained candidates (`7` HST observation records on `W2-LRD-01`). Because the MAST client accepted HTTP 200 without verifying completion flags and all 11 retained sources have `F087 >= 25.8` (fainter than Gaia, Pan-STARRS, and uncalibrated Legacy Survey DR10 JPEGs where `ls_peak_sig = 0.84-3.62`), these are reported strictly as recorded query outcomes pending full archival cross-matching against VISTA VIDEO, Spitzer SERVS, HSC-DR3, and XMM-Newton, plus proper-motion limits and spectroscopy.

---

## 3. Track 1: Multi-Epoch Moving-Object Audit (`60` Strictly-Dithered Skycells)

Two separate orphan streams were constructed from the `568` strictly-dithered (`>= 350s`) catalogs after removing stationary sources (`r <= 0.35"`, `dt >= 0.40 h`; note that this stationary veto can also remove real movers slower than `0.35"/0.40 h = 0.875"/h` when adjacent visits are separated by `~0.4 h`):
1. **Deep ecliptic-retrograde search (`06_deep_tno_search_and_mba_check.py`):** `1,400,057` clean interior rows (`SNR >= 5.5`) -> `27,392` compact PSF-filtered orphans (`0.22 <= fwhm <= 0.52"`), searched over `v_ra in [-4.0, -0.4]"/h`, `v_dec in [-0.6, +1.8]"/h`, `span >= 4 h`, `>= 4` epochs, `RMS <= 0.08"`.
2. **Fast-mover search (`02_track1_moving_objects.py`):** `983,016` clean interior rows (`SNR >= 8`) -> `36,440` compact orphans (`SNR >= 9`, `0.08 <= fwhm <= 0.55"`), searched over `15-120"/h`, `dt <= 8 h`, returning **`0` fast tracklets** (`results/track1_null_control.json`).

Cross-matching all `9` deep ecliptic-retrograde tracklets against Skydex's `245`-row `objects.csv` (`164` accepted search + `50` accepted development + `23` provisional + `1` failed + `7` known):

| Tracklet | Skydex Match | Det / Epochs / `>=2h` Groups | Bands | Span (h) | Velocity (`"/h`) | RMS (`"`) | Population `std(mag)` (uncorrected) | Verdict |
|---|---|---|---|---|---|---|---|---|
| `W2-TNO-01` | **`R1400-S027`** (`0.10"`) | `5 / 5 / 3` | `F087, F106, F129, F146` | `41.15` | `(-1.500, +0.522)` | **`0.0129"`** | `0.130` | **Confirmed TNO (Skydex)** |
| `W2-TNO-02` | **`R1400-K003`** (`2.78"`*) | `6 / 5 / 3` | `F106, F129, F213` | `39.02` | `(-1.455, +0.627)` | **`0.0142"`** | `0.282` | **Confirmed TNO (`XMM35B` late + `F213`)** |
| `W2-TNO-03` | **`R1400-K003`** (`0.15"`) | `5 / 5 / 3` | `F087, F106, F129, F146` | `44.95` | `(-1.572, +0.560)` | **`0.0156"`** | `0.392` | **Confirmed TNO (`XMM35B` early)** |
| `W2-TNO-04` | None | `4 / 4 / 4` | `F087, F106, F129, F146` | `60.0` | `(-2.61, +0.40)` | `0.0494"` | `2.117` | Rejected (`RMS > 0.03"`, `std_mag > 0.6`) |
| `W2-TNO-05` | None | `4 / 4 / 2` | `F106, F129, F213` | `37.9` | `(-0.44, +0.12)` | `0.0523"` | `0.632` | Rejected (2-pass link, `RMS > 0.03"`) |
| `W2-TNO-06` | None | `4 / 4 / 4` | `F087, F106, F146` | `63.7` | `(-0.71, -0.16)` | `0.0581"` | `1.423` | Rejected (`RMS > 0.03"`, `std_mag > 0.6`) |
| `W2-TNO-07` | None | `4 / 4 / 3` | `F087, F106, F129, F146` | `44.9` | `(-0.63, +0.45)` | `0.0630"` | `0.938` | Rejected (`RMS > 0.03"`, `std_mag > 0.6`) |
| `W2-TNO-08` | None | `4 / 4 / 2` | `F106, F146` | `40.2` | `(-0.54, -0.40)` | `0.0653"` | `0.595` | Rejected (2-pass link, `RMS > 0.03"`) |
| `W2-TNO-09` | None | `4 / 4 / 2` | `F146, F213` | `58.1` | `(-0.67, -0.08)` | `0.0683"` | `0.997` | Rejected (2-pass link, `RMS > 0.03"`) |

*\*Note on `W2-TNO-02` (`2.78"` linear offset) & combined `R1400-K003` arc:* The `2.78"` linear extrapolation offset for `W2-TNO-02` arises from propagating Skydex's early linear rate (`MJD 61398.26`) forward by `~2.4 days` to the Dec 26 `F213` epoch without orbital/parallax curvature (`a_ra ~ +0.0028"/h²`). Deduplicating `W2-TNO-02` + `W2-TNO-03` gives `9` catalog detections across `8` epochs (`5` `>= 2h` groups across `4` Roman passes, `82.53 h` span); a combined 3-parameter quadratic refit over the full `82.53 h` arc gives `0.0363"` RMS (slightly above the per-tracklet `0.03"` linear/short-arc selection cut due to higher-order parallax curvature over 3.4 days), reproducing the `F213` detections first reported in Wave 1.

- **Exact 60-Skycell Footprint Overlap & Null Control:** Using the exact interior union of the 60 analyzed skycells (`±134.71"` around each skycell center), **`4` Skydex entries** fall inside our footprint (`R1400-K003` at `23.07 mag`, `R1400-S027` at `25.21 mag`, `R1400-S033` at `26.47 mag`, and `R1400-S024` at `26.72 mag`): **`2` were recovered (`R1400-K003`, `R1400-S027`)** and **`2` were unrecovered (`R1400-S033`, `R1400-S024`)**. Our saved velocity-sign-flipped null control (`results/track1_null_control.json`, `+v_ra in [+0.4, +4.0]"/h`) returned **`6` pre-cut linkages and `0` final survivors** under the same cuts (`>= 3` `>=2h` groups, `RMS <= 0.03"`, `std_mag < 0.6`). Because synthetic-source injections and Level-2 single-exposure recovery tests were not performed, we report simply **two Skydex TNO recoveries, zero unmatched survivors, and zero fast tracklets under the tested compact-source configuration**.

---

---

## 4. Pure-Data Cinema Animations & Seamless Loop (100% Real NASA Roman Pixels)

All motion graphics are rendered directly from calibrated STScI MAST Roman Program 1400 `5000 x 5000` `*_coadd.asdf` pixels (`scripts/11_extract_roman_cinema_assets.py` + `scripts/12_render_roman_cinema_videos.py`, logged in `figures/provenance.json`, zero AI b-roll):

- **16:9 Cinema Cut (`27.0s`, `162.2 WPM` Charon VO, `1920x1080`):** [`figures/roman_program1400_wave2_cinema_16x9.mp4`](figures/roman_program1400_wave2_cinema_16x9.mp4): Continuous zoom from the real `035m03x47y38` Roman starfield into `W2-LRD-02`, side-by-side `0.87 um -> 2.13 um` blink comparison (`W2-LRD-04` vs normal field star), pixel-by-pixel audit showing the rejected `+7.97 sigma` detector glitch (`W2-LRD-01`), and multi-epoch real Roman tracking of Kuiper Belt object `XMM35B` (`R1400-K003`) over its `82.5 h` arc.
- **9:16 Vertical Reels/TikTok Cut (`27.0s`, `162.2 WPM` Charon VO, `1080x1920`, `99.4%` vertical fill):** [`figures/roman_program1400_wave2_cinema_9x16.mp4`](figures/roman_program1400_wave2_cinema_9x16.mp4)
- **12s Seamless Silent Loop (`1920x1080`, 30 fps):** [`figures/roman_wave2_lrd_blink_loop_16x9.mp4`](figures/roman_wave2_lrd_blink_loop_16x9.mp4): Cycles smoothly through `W2-LRD-02`, `W2-LRD-03`, `W2-LRD-04`, `W2-LRD-08` (3-band RGB + live `0.87 um <-> 2.13 um` blink) and the moving Kuiper Belt object `XMM35B`.

---

## Reproducibility & AI Disclosure

All scripts (`scripts/01_select_and_download_60_skycells.py` through `scripts/10_unified_final_rebuild.py`) and derived tables (`results/`) are reproducible from public STScI MAST Roman Program 1400 products. This analysis was conducted with AI-assisted coding and verification (Gemini, Claude, Codex) under human scientific supervision; all catalog queries, GWCS aperture photometry, PSF compactness controls, and pixel verifications were executed deterministically on primary STScI MAST calibrated ASDF and Parquet data.
