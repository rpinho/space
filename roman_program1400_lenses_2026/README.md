# Search for Morphological Strong Gravitational Lens Candidates in NASA Roman Space Telescope Program 1400 (XMM-LSS)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25772612.svg)](https://doi.org/10.5281/zenodo.25772612)


**Author:** Ricardo Pinho (ORCID: 0009-0006-2744-2599)  
**Date:** December 29, 2026  
**Data:** NASA Nancy Grace Roman Space Telescope, Wide Field Instrument (WFI), Program 1400 (XMM-LSS, Level-3/4 calibrated skycell coadds, 0.054975 arcsec/px coadd sampling [0.11"/px native detector], filters F087, F146, F213)  
**Status:** Preliminary Morphological Candidate Catalog (no spectroscopic redshifts or parametric lens models yet; archival novelty provisional)

---

## 1. Executive Summary

Following Matt Mullin's (`@matthewwmullin`) December 29, 2026 demonstration extracting 16 previously cataloged SuGOHI/SL2S strong lenses from NASA Roman Space Telescope Program 1400, we searched 22 deep three-band (`F087`, `F146`, `F213`) Program 1400 skycells in XMM-LSS (`0.110-0.117 deg^2` WCS-corrected area after 110-pixel border and finite-pixel masking) for morphological strong gravitational lens candidates not listed in major published strong-lens catalogs.

We calibrated a two-stage deflector-subtraction and tangential-arc scoring pipeline on the known Einstein arc **`SL2S J021737-051329`**, then scanned **3,426 extended galaxy cutouts** across two heterogeneous batches (`1,973` in Batch 1; `1,453` in Batch 2; `2,560` with `F087 - F213 > 1.15`). We visually inspected **84 top-ranked red-galaxy candidates** on 3-panel contact sheets and **9 finalists** on 6-panel 4.6"x4.6" native cutouts alongside the positive control, retaining **5 morphological lens candidates** with calibrated grades:

- **1 Lead Candidate (`RLENS-01`, Grade B+)**: A compelling, detached, curved blue tangential arc (`r_arc = 1.62"`, radial RMS `0.12"`, PA `282 deg` [West], azimuthal span `60 deg`, 231 valid pixels) separated by a clean gap from a smooth red elliptical galaxy (`F146 = 21.40`, `F087 - F213 = +2.00 mag`). On the PSF-matched (`sigma = 1.00 px`) color-difference map after invalid-pixel masking and empirical correlated-noise calibration (250 valid random sky placements in a nearby 33" patch), the western arc is detected at `SNR_col = 27.7` (unmatched single-band arc `F087 - F213 = -0.03 mag`, `Delta = +2.03 mag`). Ground-based Legacy Surveys DR10 imaging shows only an unresolved orange smudge. No secure counter-image is yet confirmed (though a faint eastern residual at `~0.6"` warrants lens-model testing), and NED (`HTTP 200`) lists `WISEA J021856.23-035538.5` (`type = G`, photometric redshift `z_phot = 1.148`, flag `PUN`).
- **1 Probable Candidate (`RLENS-02`, Grade B)**: After uniform threshold deblending (`10 sigma`) from both an unrelated `1.78"` northwestern neighbor and surrounding clumps, the isolated southwestern curved blue arc (`r_arc = 0.64"`, radial RMS `0.10"`, PA `221 deg`, span `112 deg`, 146 pixels) is detected at empirical `SNR_col = 54.8` (`Arc F087 - F213 = -0.40 mag`, `Delta = +2.34 mag`). Because of the tight separation and nearby peaks, a clumpy merger or asymmetric star-forming ring remains a viable alternative.
- **1 Diffuse Asymmetric Blue Excess (`RLENS-03`, Grade C+)**: A smooth, round red elliptical (`F087 - F213 = +2.17 mag`, NED `WISEA J021814.81-035512.2`, `z_phot = 0.811`, flag `PUN`) with a sub-arcsecond (`r_arc = 0.87"`) blue excess spanning `339 deg` (flagged as **not an isolated arc**; stronger to the west, consistent with either a compact ring or an intrinsic color gradient / faint blue disk).
- **2 Lower-Confidence Candidates (`RLENS-04`, `RLENS-05`, Grade C)**: Marginal or multi-component systems (`r_arc = 0.70"` N/NE with `175 deg` span and `0.85"` N with `107 deg` span) where a faint companion, radial color gradient, or compact interacting group is a strong competing hypothesis.

We found **0 positional matches** for all 5 candidates within `10"` across **14 individually verified VizieR strong-lens catalogs** (12 with active XMM-LSS coverage, including SL2S, SuGOHI II/V/VI, DESI Huang+2020/2021, Stein+2022, DES Jacobs+2019, and HOLISMOKES IV/VI/XVI [Canameras+2020/2021/2025]), whereas `SL2S J021737-051329` returned **8/14 hits**. Because CDS SIMBAD returned HTTP 404 during our audit window and some recent non-VizieR catalogs (e.g., SuGOHI X, Storfer+2024) were not available on the VizieR mirror, archival novelty remains **provisional**.

---

## 2. Data, Skycell Geometry & Positive-Control Calibration

All imaging consists of publicly released NASA Roman WFI Program 1400 calibrated skycell coadds (`*_coadd.asdf`, resampled to `0.054975"/px` from `~0.11"/px` native WFI detector pixels; `5000x5000 px` per skycell including overlapping borders) retrieved from STScI MAST in `F087` (0.87 um), `F146` (1.46 um, ultra-wide), and `F213` (2.13 um). Local WCS derivatives confirm `+x` decreases RA (West) and `+y` increases Dec (North), so `origin="lower"` displays have **North up, East left**; astronomical position angles below are measured East of North (`PA = atan2(-dx, dy)`).

Cross-matching our initial VizieR XMM-LSS lens compilation (92 deduplicated known lenses/candidates, including SuGOHI Grade C systems) against the actual `s_region` polygons of Program 1400 skycells yields **70 entries** inside `>=3`-band skycells (**66** inside skycells containing all three search filters `F087/F146/F213`). We downloaded skycell `035m06x53y59` (~495-531s exposure) containing **`SL2S J021737-051329`** (`z_l = 0.646`, HST-modeled `theta_E = 1.27 +/- 0.06"`, Gavazzi et al. 2012). Centered on the F213 flux-weighted centroid, our calibrated pipeline recovers the eastern arc at `r_arc = 1.42"` (radial RMS `0.10"`, PA `101 deg`, span `118 deg`), empirical `SNR_col = 75.5` (219 valid sky placements), deflector `F087 - F213 = +1.51 mag`, and unmatched arc `F087 - F213 = -0.30 mag` (`Delta = +1.81 mag`).

---

## 3. Search Footprint, Selection Function & Calibrated Photometry

### 3.1 Footprint & Selection
We searched **22 deep 3-band skycells** (`0.128 deg^2` gross nominal; `0.117 deg^2` WCS-corrected inside the 110-pixel border exclusion; `0.110-0.111 deg^2` after finite-cutout masking):
- **Batch 1 (10 existing on-disk skycells)**: `035m03x46y37`, `035m03x47y31`, `035m03x47y38`, `035m03x48y37`, `035m03x48y41`, `035m03x49y32`, `035m03x49y39`, `035m03x49y41`, `035m03x51y38`, `035m03x52y35` (`1,973` objects scanned; `237` missing-color entries; `964` with `F087 - F213 > 1.30`; `175` passing strict red-elliptical cuts).
- **Batch 2 (12 LRG-enriched skycells)**: An initial NOIRLab Data Lab LS DR10 query failed with a JDBC pool timeout (`raw_sources/ls_dr10_xmmlss_massive_lrgs.csv`). We instead ranked the 50 unsearched 3-band skycells with on-disk Program 1400 catalogs by bright red galaxy count (`16.5 < F146 < 21.8`, `F087 - F213 > 1.5`, `ellipticity < 0.45`), selecting the top 12 (`035m03x51y39`, `035m03x46y34`, `035m03x51y37`, `035m03x49y37`, `035m03x47y39`, `035m03x48y33`, `035m03x47y40`, `035m03x47y35`, `035m03x48y38`, `035m03x49y40`, `035m03x50y36`, `035m03x47y34`; `1,453` objects scanned with `F087 - F213 > 1.15`).

Across both batches (`3,426` cutouts scanned; `~2,560` with `F087 - F213 > 1.15`), **84 top-ranked red candidates** were inspected on 3-panel contact sheets and **9 finalists** on 6-panel 4.6"x4.6" cutouts (4 rejected as tight spirals, barred disks, or low-contrast rings). Because no synthetic lens injection-recovery or multi-grader blank-field test has been run yet, completeness and false-positive rate are uncalibrated.

### 3.2 Calibrated Photometry & Uniform Arc Deblending (`scripts/10_calibrated_photometry_and_audit.py`)
1. **Common Validity Masking**: Non-finite pixels in any band are dilated by 2 pixels and excluded from convolution (with boundary normalization), subtraction, and photometry.
2. **Flux-Weighted F213 Deflector Centroid**: All radial distances, apertures, and reported deflector coordinates are centered on the F213 flux-weighted centroid (within `~1 px` of the F213 peak).
3. **PSF-Matched Color-Difference Detection**: To suppress chromatic PSF rings during detection, `F087` is convolved with a `sigma = 1.00 px` Gaussian kernel (matching empirical coadd star FWHMs `~0.165"` to `~0.210"`) before computing `F087_psf - alpha * F213` and `SNR_col`. Single-band deflector and arc magnitudes (`Def F146`, `Def 087-213`, `Arc F087`, `Arc F213`, `Delta(col)`) are measured on the **unmatched** native coadds.
4. **Uniform Connected-Component Deblending**: Applied identically to all 6 objects: segment `>3.0 sigma` in `0.48" <= r <= 2.00"` (`<= 1.35"` for `RLENS-02` to exclude the separate `1.78"` NW galaxy); if the brightest component spans `> 180 deg`, step up to `10.0 sigma` to test whether an isolated tangential arc (`span <= 180 deg`, `>= 30 px`) separates cleanly. Anything remaining `> 180 deg` is flagged `No (diffuse/ring)`.
5. **Empirical Correlated-Noise Aperture Uncertainties**: Each candidate's exact arc pixel mask is translated to 300 attempted random placements (yielding `219-300` valid finite-pixel draws, without source masking) in a nearby `33"x33"` patch on the same coadd; `SNR_col` uses the robust MAD scatter across those draws.

---

## 4. Calibrated Master Candidate Table (Generated Directly from `results/master_lens_candidates_v3.csv`)

| ID | Grade | Skycell | Deflector RA, Dec (deg) | Thresh | `r_arc` (") | `r_rms` (") | PA (deg) | Span (deg) | Isolated Arc? | Pix | Def `F146` | Def `087-213` | Arc `F087` | Arc `F213` | `Delta(col)` | Emp `SNR_col` (draws) | NED Status / Match (`z`, src) | VizieR (14 ver.) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: |
| **CTRL-SL2S** | **Control (Known)** | `035m06x53y59` | 34.404817, -5.224862 | 3s | 1.42 | 0.10 | 101 | 118 | Yes | 429 | 19.94 | +1.51 | 22.15 | 22.45 | +1.81 | 75.5 (219) | HTTP 200: `WISEA J021737.15-051329.4` (0.647350, NED_SLS) | **8** |
| **RLENS-01** | **B+ (Lead)** | `035m03x48y37` | 34.734357, -3.927483 | 3s | 1.62 | 0.12 | 282 | 60 | Yes | 231 | 21.40 | +2.00 | 23.61 | 23.64 | +2.03 | 27.7 (250) | HTTP 200: `WISEA J021856.23-035538.5` (1.147830, NED_PUN) | **0** |
| **RLENS-02** | **B** | `035m03x50y36` | 34.596986, -3.974429 | 10s | 0.64 | 0.10 | 221 | 112 | Yes | 146 | 21.60 | +1.94 | 23.46 | 23.86 | +2.34 | 54.8 (290) | HTTP 503: `HTTP_503_ERROR` (QUERY_FAILED, QUERY_FAILED) | **0** |
| **RLENS-03** | **C+** | `035m03x51y37` | 34.561747, -3.920047 | 3s | 0.87 | 0.22 | 294 | 339 | No (diffuse/ring) | 989 | 20.85 | +2.17 | 23.95 | 23.69 | +1.91 | 27.8 (299) | HTTP 200: `WISEA J021814.81-035512.2` (0.811340, NED_PUN) | **0** |
| **RLENS-04** | **C** | `035m03x48y37` | 34.747703, -3.865006 | 3s | 0.70 | 0.17 | 358 | 175 | Yes | 185 | 21.99 | +2.59 | 25.03 | 24.73 | +2.29 | 14.5 (300) | HTTP 503: `HTTP_503_ERROR` (QUERY_FAILED, QUERY_FAILED) | **0** |
| **RLENS-05** | **C** | `035m03x49y39` | 34.682671, -3.719724 | 3s | 0.85 | 0.16 | 352 | 107 | Yes | 277 | 23.18 | +1.58 | 23.24 | 22.91 | +1.25 | 33.2 (250) | HTTP 503: `HTTP_503_ERROR` (QUERY_FAILED, QUERY_FAILED) | **0** |

*Notes:* (1) On `RLENS-01` mass plausibility: using `astropy.cosmology.Planck18` at `r_arc = 1.62"` and NED photometric redshift `z_phot = 1.148` (`WISEA J021856.23-035538.5`, flag `PUN`), an indicative SIS model requires `sigma_v = 437 km/s` (`z_s = 2.0`), `389 km/s` (`z_s = 2.5`; `388 km/s` in CSV from unrounded `r_arc`), or `364 km/s` (`z_s = 3.0`), which is high for an isolated galaxy, suggesting either a group-scale halo, a lower true `z_l`, or a singly imaged/asymmetric arc with smaller `theta_E` (~1.1" if the faint eastern residual at `~0.59"` is a real counter-image). (2) On `RLENS-04`: the `Yes` isolated-arc flag is fragile (`175 deg` span against a `180 deg` threshold, and PA shifts from `358 deg` to `~30 deg` at `4 sigma`), reinforcing its Grade C classification. (3) On NED HTTP 503 retries: NED's backend (`nedexec`) returned server errors during our v3 batch on `RLENS-02/04/05`; earlier archived (`novelty_audit_all5.json`) and independent referee NED lookups confirmed photometric-redshift WISEA/SSTSL2 galaxies near `RLENS-02` (`1.239`), `RLENS-04` (`0.879`), and `RLENS-05` (`0.995`, flag `PUN`), none typed as a gravitational lens.

---

## 5. Archival Novelty Audit & Limitations

Each candidate was queried within `10"` on VizieR (CfA Harvard mirror) across **14 individually verified strong-lens catalogs** (`raw_sources/novelty_audit_v2.json`), of which **12 have active XMM-LSS entries**: `J/ApJ/749/38` (SL2S More+2012), `J/ApJ/777/97` (SL2S Sonnenfeld+2013), `J/ApJ/867/107` (SuGOHI II Wong+2018), `J/MNRAS/495/1291` (SuGOHI V Jaelani+2020), `J/A+A/642/A148` (SuGOHI VI Sonnenfeld+2020), `J/ApJ/894/78` (DESI Huang+2020), `J/ApJ/909/27` (DESI Huang+2021), `J/A+A/644/A163` (HOLISMOKES IV Canameras+2020), `J/A+A/653/L6` (HOLISMOKES VI Canameras+2021), `J/ApJS/243/17` (DES Jacobs+2019), `J/A+A/662/A4` (DESI Stein+2022), and `J/A+A/699/A350` (HOLISMOKES XVI / HSC-PDR3 Canameras+2025), plus 2 verified catalogs without XMM-LSS coverage (`J/A+A/668/A73` DES Rojas+2022, `J/MNRAS/484/3879` KiDS Petrillo+2019). All 5 candidates returned **0 hits**; `CTRL-SL2S` returned **8 hits**.

**Explicit Limitations:**
1. **Incomplete archival coverage**: CDS SIMBAD returned HTTP 404 during our audit; non-VizieR tables (e.g., SuGOHI I/IV/X, Storfer+2024, Euclid Q1 2025) were not queried on the mirror.
2. **No spectroscopy or forward lens modeling**: Confirmation requires spectroscopic redshifts (`z_s > z_l`) and PSF-convolved SIE+Sersic lens modeling (e.g., `lenstronomy`), plus inspection of available `F106` and `F129` bands.
3. **No statistical yield extrapolation**: With 5 unconfirmed morphological candidates from an LRG-enriched 0.11 deg^2 sample, Poisson errors exceed +/-45%, precluding quantitative comparison against Roman WFI strong-lens forecasts (e.g., Weiner et al. 2020; Wedig et al. 2025).

---

## 6. Reproducibility & File Manifest

- `scripts/lens_utils.py`, `scripts/01_query_known_lenses.py`, `scripts/02_scan_existing_10_skycells.py`, `scripts/05_batch2_download_and_scan.py`: Initial discovery pipeline.
- `scripts/10_calibrated_photometry_and_audit.py`: Referee-hardened PSF-matched detection, validity-masked, uniform threshold-deblended photometry, empirical correlated-noise calibration, and individually validated VizieR/NED audit.
- `results/master_lens_candidates_v3.csv`, `results/master_table_v3.md`, `raw_sources/novelty_audit_v2.json`: Final calibrated table and raw archival receipts.
- `results/referee_opus.txt`, `results/referee_codex.txt`, `results/referee_opus_final.txt`, `results/referee_codex_final.txt`: Independent cross-lab blind referee reports.
- `figures/all_finalists_6panel_zoom.png`, `figures/roman_lenses_card_v2.png`: High-zoom diagnostic sheet and 4:3 lossless showcase card.
