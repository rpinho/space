# Multi-Epoch Photometric & Calibration Audit of NASA Roman Space Telescope Program 1400 (XMM-LSS, Dec 2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25735908.svg)](https://doi.org/10.5281/zenodo.25735908)

**Author:** Ricardo Pinho, PhD (ORCID: 0009-0006-2744-2599)  
**Date:** December 28, 2026  
**Primary Archive:** STScI MAST `roman_wfi`, Program `1400` (*Roman High-Latitude Wide-Area Survey*, PI Thomas Barclay, `romancal 1.2.0`)  
**Repository:** `rpinho/space/roman_program1400_discovery_2026/`

---

## Executive Summary

We audited NASA's newly released **Nancy Grace Roman Space Telescope (`WFI`) Program 1400** (`XMM-LSS`, Dec 17–28, 2026) directly from STScI MAST, enumerating `26,340+` Level-2 detector frames (`WFI01–WFI18`) and `30,000+` Level-3/4 skycells (`5,126` unique skycells across 6 near-IR bands: `F087`, `F106`, `F129`, `F146`, `F158`, `F213`). We downloaded `146` multi-epoch `*_cat.parquet` catalogs spanning `6` contiguous multi-band skycells (`263,766` raw detections; `15,100` unique interior stationary sources over `3.46 days`), `6` adjacent late-epoch catalogs (`035m03x48y33`), and `8` calibrated `5000 × 5000` `float32` `*_coadd.asdf` images (`~3.5 GB`, WCS pixel scale `0.054975"/px`) for direct pixel verification.

Astrometric cross-matching of skycell `035m03x47y32` against **Gaia DR3** (without proper-motion propagation to 2026.98) matches `22/28` stars within `1.0"` (median offset `0.128"`, `~2.3` skycell pixels; the `6` unmatched sources were not individually audited), confirming real-sky on-orbit coordinates (`telescope=ROMAN`, `origin=STSCI/SOC`). Our three-track audit yields:

1. **Track C — Two Compact Extreme-Red Candidates (`035m03x47y31`):** From `15,100` unique interior stationary sources, `4` passed our compact red cut (`ext_frac < 0.35`, `fwhm_med < 0.40"`, `SNR_F213 >= 15`, `n_F213 >= 2`, `F146 − F213 > 1.5` Kron); two (`LRD-1` and `LRD-2`) reside on `035m03x47y31` with `< 0.03"` multi-band centroid stability. Both are visually undetected in **Subaru HSC-DR3** and **Legacy Survey DR10** optical cutouts and returned `0` **Gaia DR3** or **MAST 5" JWST/HST** hits, while showing steep `F146 − F213` colors (`+1.96` and `+1.55` mag Kron; `+1.84` and `+1.37` mag in WCS-calibrated `r = 0.30"` apertures, with `LRD-2` passing the `> 1.5 mag` cut in Kron only) and `F213` compactness `C = F(0.15")/F(0.30")` consistent with unresolved field PSF stars (`+0.07σ` and `+0.30σ` in units of control-sample scatter). *(Archival caveat: CDS VizieR/SIMBAD, NED, and NOIRLab Data Lab TAP were unreachable during this run, so VISTA VIDEO, Spitzer SERVS, and X-ray archival cross-matches remain unverified, and local optical depth limits were not measured from FITS images.)*
2. **Track B — Single-Exposure Detector-Artifact Warning (`romancal 1.2.0`):** Two catalog-level repeating multi-band variability candidates in `035m03x47y33` (`RA=34.842606°, Dec=-4.153011°` at `22.9σ–30.3σ` variability significance and `RA=34.856852°, Dec=-4.173532°` at `11.3σ`, both with `warning_flags=0`, `psf_flags=0`) brightened exclusively in the same two single-exposure (`294.1s`, `WFI16`) non-dithered coadds taken at essentially the same pointing, and weakened sharply in the dithered `F106` comparison (`460.5s`). This strongly favors an unmasked detector artifact (though exact mechanism confirmation requires Level-2 dark/DQ inspection). Restricting strictly to the `54` multi-exposure dithered coadds (`exposure_time >= 350s`) returned `4` lower-amplitude variability hits, with **zero** exceeding `1.5 mag` in both `psf_flux` and `aper04_flux`.
3. **Track A — Independent Recovery & 5th-Band `F213` Measurements of TNO `XMM35B` (`R1400-K003`):** Our blind linear tracklet finder independently recovered the ~35 AU trans-Neptunian object **`XMM35B = GCT0191`** (originally discovered in Rubin/DECam data by Nassim Louissi, `https://skydex.org/xmm35b`; Skydex ID **`R1400-K003`**, `dist_best = 34.95 AU`; zero matches in MPC MPChecker/SkyBoT), with `0.0757"` quadratic self-fit RMS over 11 epochs (`45.0 h`) and `0.49"` agreement with Skydex's reference position. Downloading adjacent skycell `035m03x48y33` recovered three `21.5σ–26.1σ` 5th-band `F213` detections (`0.31"–0.37"` from the early-track extrapolation), bringing the total exposure-midpoint span of this study's Roman measurements to **82.63 hours (`3.443 days`)** across 5 bands.

---

## 1. Live Program 1400 Archive Inventory & Downloaded Dataset

| Metric | Live MAST Inventory (Program 1400) | Downloaded Targeted Subset |
|---|---|---|
| Observation Dates (UTC) | `2026-12-17` to `2026-12-28` | `2026-12-23 06:10` to `2026-12-26 17:04` (`3.46 d`) |
| Optical Elements | `F087`, `F106`, `F129`, `F146`, `F158`, `F213` | 5 bands (`F087`, `F106`, `F129`, `F146`, `F213`; `F158` not downloaded in this 6-skycell subset) |
| Level-2 Detector Frames | `26,340+` (`WFI01–WFI18`) | Metadata + L2 spacecraft ephemeris (`ICRS/BCRS`) |
| Level-3/4 Skycells | `30,000+` (`5,126` unique skycell IDs) | `146` catalogs (`6` skycells) + `6` (`035m03x48y33`) + `8` ASDF coadds (`0.054975"/px`) |
| Raw / Stationary Sources | — | `263,766` raw detections / `15,100` unique interior stationary sources |

---

## 2. Track C: Compact Extreme-Red Candidates (`035m03x47y31`)

![Roman Program 1400 Compact Red Candidates](figures/roman_p1400_lrd_discovery_v1.png)

### WCS-Calibrated Direct Photometry & Empirical PSF Compactness

Direct circular-aperture photometry (`r = 0.15"`, `0.30"`, and `0.40"`, local sky annulus `1.0"–1.5"`) was computed directly from the calibrated dithered `*_coadd.asdf` `float32` science arrays (`exposure_time = 488.7–597.0s`), reading the exact resampled skycell pixel scale from each ASDF `wcsinfo["pixel_scale"]` (**`0.054975"/px`**, flux conversion `71.036 nJy / (MJy/sr · px)`). Our independent `r = 0.40"` aperture magnitudes agree with the STScI MAST `kron_abmag` catalog to `0.01–0.15 mag` across all four bands of `LRD-1` and `F146`/`F213` of `LRD-2`; however, `LRD-2 F129` shows a `0.65 mag` offset (`25.30` Kron vs `25.95` at `r = 0.40"`, shifting `F129 − F146` from `-0.10` Kron to `+0.65` at `r = 0.30"`), whose cause is undetermined without inspecting the `F129` Kron segmentation map. Empirical PSF compactness `C = F(0.15") / F(0.30")` was measured identically on `n = 24` clean unsaturated field stars (`20.5 < F213 < 23.8`, `is_extended == False`, excluding `LRD-1` and `LRD-2`) on the same skycell:

- **Empirical `F146` PSF star locus (`n=24`):** `C = 0.6289 ± 0.1017` (median ± sample std, `ddof=1`)
- **Empirical `F213` PSF star locus (`n=24`):** `C = 0.5644 ± 0.1018` (median ± sample std, `ddof=1`)

| Candidate | ICRS Coordinates (`RA, Dec`) | Epoch Breakdown (`035m03x47y31`) | `F087` (0.87 μm) Kron / `0.30"` / `0.40"` | `F106` (1.06 μm) Kron | `F129` (1.29 μm) Kron / `0.30"` / `0.40"` | `F146` (1.46 μm) Kron / `0.30"` / `0.40"` | `F213` (2.13 μm) Kron / `0.30"` / `0.40"` | `F146 − F213` Kron / `0.30"` | `C_F213` (control-scatter offset) | Optical / MAST Archival |
|---|---|---|---|---|---|---|---|---|---|---|
| **LRD-1** (`oid=1139`) | `34.832703°, -4.313031°` (`02h19m19.85s -04d18m46.9s`) | 10 epochs across 5 bands (8 dithered `>=422s`, 2 single `294s`) | `25.70` / `25.87` / `25.85` (`33.9σ` at `0.15"`) | `25.73` (`9–13σ`, 2 dithered) | `25.00` / `25.08` / `25.02` (`62.0σ` at `0.15"`) | `24.53` / `24.65` / `24.57` (`156σ` at `0.15"`) | `22.57` / `22.80` / `22.61` (`156σ` at `0.15"`) | **`+1.96` / `+1.84` mag** | **`0.5720` (`+0.07σ`)** | Visually absent in HSC-DR3 & LS-DR10 cutouts; 0 PS1/Gaia/MAST JWST-HST hits (5") |
| **LRD-2** (`oid=199598`) | `34.844491°, -4.363451°` (`02h19m22.68s -04d21m48.4s`) | 11 epochs (`F129–F213`: 6 dithered `>=404s`, 5 single `294s`; single-exp `F106` omitted) | `—` / `28.85` (`1.7σ`) / `28.16` (`2.4σ`); `28.43` (`5.4σ` at `0.15"`) | *Omitted* (only 1 single `294s` exp) | `25.30` / `26.05` / `25.95` (`24.7σ` at `0.15"`) | `25.40` / `25.40` / `25.33` (`94.6σ` at `0.15"`) | `23.84` / `24.03` / `23.85` (`37.4σ` at `0.15"`) | **`+1.55` / `+1.37` mag** | **`0.5948` (`+0.30σ`)** | Visually absent in HSC-DR3 & LS-DR10 cutouts; 0 Gaia/MAST JWST-HST hits (5"; nearest PS1 source is `2.97"` away) |

### Physical Interpretation & Honest Caveats
- **Filter Context:** `F146` is a wide bandpass (`~0.93–2.0 μm`) overlapping `F106`, `F129`, and `F158`, so `F146 − F213` measures a broad short-to-long near-IR break rather than a narrow continuum step; `F158` was not included in this 6-skycell download and will further sharpen the SED.
- **Working Hypotheses:** **LRD-1** shows a flat `F087 − F106 = -0.03 mag` (Kron) continuum followed by a `+1.96 mag` Kron (`+1.84 mag` unrounded in `0.30"` aperture) rise into `F213`, consistent with a compact obscured AGN ("Little Red Dot") or compact Balmer-break galaxy at `z ~ 3.0–4.5` (where the Balmer break at `3645–4000 Å` lies between `1.46` and `2.13 μm`), or strong rest-optical emission lines (`Hβ+[OIII]` at `z ~ 3.0–3.6` or `Hα` at `z ~ 2.0–2.5`) boosting `F213`. The flat `F087 − F106` color disfavors a standard Galactic L-dwarf. **LRD-2** shows a steep `F087 − F213 = +3.83 mag` color in the `r = 0.15"` aperture (`5.4σ` in `F087`; at `r = 0.30"`, `F087` is only `1.7σ`, corresponding to a `3σ` limit `F087 − F213 > 4.2 mag`) and `F213` compactness consistent with unresolved (`+0.30σ` of control scatter, though `LRD-2` at `23.84 mag` lies just outside the `20.5–23.8 mag` control-star range and the 18% control scatter limits size rejection to `C < 0.36` at `2σ`).
- **Archival Limitations:** CDS VizieR/SIMBAD, NED, and NOIRLab Data Lab TAP were unreachable during this run; archival VISTA VIDEO (`Ks`), Spitzer SERVS (`3.6/4.5 μm`), and XMM-Newton/Chandra X-ray cross-matches remain unverified. Local photometric depth limits were not measured from HSC-DR3/LS-DR10 FITS images, and JWST/HST absence reflects MAST 5" cone search results. Without mid-IR photometry, proper-motion limits, or spectroscopy, both objects remain **photometric compact red candidates**.

---

## 3. Track B: Single-Exposure Detector-Artifact Warning (`romancal 1.2.0`)

Our strict interior variability scan (`psf_flags == 0`, `warning_flags == 0`, `> 50 px` from skycell edges, centroid shift `< 1.0 px`, both `psf_flux` and `aper04_flux` agreeing) flagged two repeating multi-band variability candidates in skycell `035m03x47y33`:
- **B1** (`RA = 34.842606°, Dec = -4.153011°`, `x=2062.5, y=4658.1`): jumped from `AB = 25.4` baseline to `23.47` (`F129`, `2026-12-24T22:28`, detection S/N `41.3`, variability significance `30.3σ`) and `23.14` (`F106`, `2026-12-25T06:50`, detection S/N `31.6`, variability significance `22.9σ`), with `ellipticity = 0.013–0.032` and `psf_flags = 0`.
- **B3** (`RA = 34.856852°, Dec = -4.173532°`, `x=1132.8, y=3313.5`): brightened in the exact same two visits (`F129` `2026-12-24T22:28` at `11.3σ` variability significance, and `F106` `2026-12-25T06:50`).

Direct pixel inspection of the calibrated `*_coadd.asdf` cutouts (`figures/trackB_cutout_audit.png`) showed that **both bright visits (`v01072001001018_f129` and `v01072001002015_f106`) are single-exposure (`294.1s`, `WFI16`) non-dithered skycell coadds taken at essentially the same telescope pointing**, and both peaks weaken sharply in the multi-exposure dithered `F106` comparison (`2026-12-25T03:10`, `460.5s`, taken 3.7 h before the `F106` peak). This strongly favors an unmasked detector artifact (confirming the exact detector mechanism requires Level-2 pixel/DQ inspection). Restricting Track B to the `54` multi-exposure dithered coadds (`exposure_time >= 350s`, `Δm >= 0.45`, `>= 8σ`) returned `4` lower-amplitude hits (`F146` `34.8505, -4.2562`; `F129`/`F106` `34.8994, -4.3513`; `F087` `34.8719, -4.2304`), with **zero** exceeding `1.5 mag` in both `psf_flux` and `aper04_flux`. Transient pipelines using Program 1400 Level-3 catalogs should check multi-pointing/dither coincidence rather than relying solely on `psf_flags == 0`.

---

## 4. Track A: Independent Recovery & 5th-Band `F213` Measurements of TNO `XMM35B` (`R1400-K003`)

Our blind moving-object search independently recovered `11` high-SNR (`41σ–78σ`) detections across `4` bands (`F087`, `F106`, `F129`, `F146`) spanning `45.0 hours` (`2026-12-23T06:10` to `2026-12-25T03:10`) with quadratic self-fit RMS `0.0757"` (at reference epoch `MJD 61397.25912`: `v_ra = -1.631"/h`, `a_ra = +0.00280"/h^2`; `v_dec = +0.538"/h`, `a_dec = +0.00125"/h^2`), matching a `~35–38 AU` prograde TNO. Cross-matching against IMCCE SkyBoT (`1.0°` cone, 82 objects) and MPC MPChecker (`15'` cone, `V <= 26`) returned zero matches, while prior-art verification against Skydex's published Program 1400 TNO catalog (`objects.csv`) identified it as known TNO **`XMM35B = GCT0191`** (originally discovered in Rubin/DECam data by Nassim Louissi, `https://skydex.org/xmm35b`; Skydex ID **`R1400-K003`**, `dist_best = 34.95 AU`; our fit agrees within `0.49"` of Skydex's reference position). Downloading adjacent skycell `035m03x48y33` recovered three `21.5σ–26.1σ` 5th-band `F213` detections on Dec 26 (`15:19 UTC`: `34.798587, -4.220066`, `23.51 mag`, `26.1σ`; `15:48 UTC`: `34.798418, -4.219987`, `23.54 mag`, `21.5σ`; `16:46 UTC`: `34.798019, -4.219803`, `23.72 mag`, `25.1σ`), lying `0.31"–0.37"` from the early-track extrapolation (with curvature `a_ra = +0.00280"/h^2` reducing the RA rate from `-1.63"/h` on Dec 23 to `~ -1.41"/h` on Dec 26), bringing the total exposure-midpoint span of this study's Roman measurements to **82.63 hours (`3.443 days`)** across 5 bands.

---

## Reproducibility & AI Disclosure

All scripts (`scripts/01_scout_program1400.py` through `scripts/21_make_publication_figure.py`) and derived tables (`results/`) are reproducible from public STScI MAST Roman Program 1400 products. This analysis was conducted with AI-assisted coding and verification (Gemini, Claude, Codex) under human scientific supervision; all photometric measurements, PSF compactness controls, and pixel-level verifications were executed deterministically on primary STScI MAST calibrated ASDF and Parquet data.
