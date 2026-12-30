# Addendum v2: Barycentric 3D Binding Posterior, DPAC NSS Validation, Blending Injection-Recovery, and 100,000-Trial Poisson Missingness Audit

**Target:** `WDS 21179+2630 AB` (`Gaia DR4 1847647484240503808` / `1847647479943626752`)  
**Author:** Ricardo Pinho, PhD (ORCID: `0009-0006-2744-2599`)  
**Date:** December 30, 2026  
**Reproducible Scripts:** `scripts/16_archival_rv_and_barycentric_posterior.py`, `scripts/17_nss_blending_injection_recovery.py`, `scripts/18_100k_mc_poisson_missingness.py`  
**Primary Cached Outputs:** `results/wds21179_dr4_primary_archive_v2.json`, `results/wds21179_vizier_rv_receipts.json`, `results/v2_test1_barycentric_binding_posterior.json`, `results/v2_test2_nss_blending_injection_recovery.json`, `results/v2_test3_100k_mc_poisson_missingness.json`

---

## Executive Summary

Following three constructive peer-review critiques on v1: (1) that literal v1 catalog RVs exceed the 960 AU escape velocity and conditional binding relied on the disputed Gaia DR3 `gamma_A`, (2) that the v1 shifted-sky Monte Carlo tested only positional chance alignments rather than NSS solution validity or companion-blending false positives, and (3) that the chance-alignment null control should exceed 50,000 Monte Carlo trials with exact Poisson bounds accounting for missing catalog entries: we harvested all primary archival RVs, VizieR query receipts, and ESA Gaia DR4 DPAC validation tables, and ran three reproducible stress tests:

1. **Test 1 (Archival RVs & 3D Velocity Escape-Speed Fractions: *Favored Conditionally, Not Dynamically Closed*):**
   - **External RV archives (reproducible VizieR CfA receipts in `results/wds21179_vizier_rv_receipts.json`, verified HTTP 200 with zero error comments):** Zero ground-based spectroscopic RVs exist in LAMOST DR5/DR7, APOGEE DR17, RAVE DR6, GALAH DR3/4, SB9, ORB6, or INT4. All radial velocities come from ESA Gaia DR2/DR3/DR4 RVS.
   - **v1 Critique Confirmed:** Using v1's literal catalog RVs (A `all_source_rvs = -40.342 ± 0.727 km/s` vs B's 9.36 d inner `SB1` `gamma_B = -42.511 ± 0.619 km/s`), `|dRV| = 2.169 ± 0.955 km/s` and `v_3D = 2.35 [1.52, 3.25] km/s`, yielding conditional escape-speed fractions of only **`41.1%`** (projected `960 AU`) and **`30.2%`** (3D-deprojected) at `2.5 M_sun` (`38.1% / 28.0%` marginalized over `M = 2.35 ± 0.25 M_sun`).
   - **Astrometry-Conditioned DR4 Outer-Orbit RVS Fit (`gaiadr4.rvs_two_body_orbit`):** Per ESA Gaia DR4 CU6 documentation, `gaiadr4.rvs_two_body_orbit` inherits its orbital period and geometry (`P = 681.64 ± 0.99 d`, `e = 0.058`, `i = 134.1°`) from preliminary astrometry and fits `gamma` and `K1` to the RVS transits (`21` combined, `2` deblended). It is therefore not an independent spectroscopic discovery of B's outer orbit nor a full 3-body triple barycenter, but it provides an astrometry-conditioned systemic velocity of **`gamma_B,outer = -40.595 ± 0.940 km/s`** (`K_1,out = 3.30 ± 0.96 km/s`) without relying on the disputed DR3 `gamma_A`. Comparing A's DR4 `all_source_rvs` (`-40.342 ± 0.727 km/s`) against B's `rvs_two_body_orbit` (`-40.595 ± 0.940 km/s`) gives `|dRV| = 0.253 ± 1.188 km/s` (`0.21 sigma`) and conditional escape-speed fractions of **`89.0%` projected / `79.3%` 3D-deprojected** at `2.5 M_sun` (`87.4% / 77.2%` mass-marginalized). After marginalizing over both radial and tangential (`sigma = 0.40 km/s` per axis) unmodeled orbital-reflex motion on A, the conditional escape-speed fraction is **`74.7%` projected / `62.9%` 3D-deprojected** at `2.5 M_sun` (`72.3% / 60.3%` mass-marginalized).
   - **Honest Caveat:** Because `rvs_two_body_orbit` has strong parameter correlation (`corr(gamma, K1) = 0.985`), both stars have `rv_nb_deblended_transits = 2`, A shows a `2.92 sigma` (`1.96 km/s`) scan-angle RV trend (`radial_velocity_scan_angle` gives `62.2%` proj / `53.2%` 3D-deproj due to B's `2.13 km/s` error), and A's true 3-body barycenter and tangential reflex remain unmodeled, **gravitational binding is conditionally favored (~60%–79% 3D-deprojected under adopted priors) but not dynamically closed** pending spatially resolved ground-based epoch RVs.

2. **Test 2 (DPAC NSS Validation + 1,000-Trial H2/H3 Blending & Fixed-Period Recovery Stress Tests):**
   - **Official ESA DPAC Validation Tables:**
     - **Subsystem B (`nss_orbital_alternative_validation_criteria_k2_a0`):** Passes DPAC's **`strict_sample = true`**, `dbic_k0 = 435.48`, `dbic_k1 = 31.96`, `periodogram_log10fap = -70.50` (`682.0 d`), `periodogram2_log10fap = -2.15` (`9.35 d`), **`scanangle_ampl_h3 = 0.0114 ± 0.0112 mas` (`1.02 sigma`, consistent with zero 3rd-harmonic scan-angle blending)**. Caveat: `reduced_chi2_with_jitter = 89.66` in `k2_a0` and `phot_bp_n_contaminated_transits = 90` / `phot_rp_n_contaminated_transits = 90` (expected for `3.5" x 2.1"` BP/RP prism windows at `5.79"` separation) require epoch-astrometry follow-up.
     - **Subsystem A (`nss_orbital_alternative_validation_criteria_k1_a23`):** `dbic_k0 = 20.25`, `dbic_k1_a0_h0 = 28.14`, `dbic_k1_a2_h0 = 40.39`, `reduced_chi2_with_jitter = 1.371`, **`scanangle_ampl_h3 = 0.0131 ± 0.0218 mas` (`0.60 sigma`, consistent with zero 3rd-harmonic scan-angle blending)**, and `semi_major_axis_h3 = 0.1611 ± 0.0261 mas` (`6.18 sigma`).
     - **Zero Astrometric Blending Flags:** Both A and B have `blended = 0`, `blended_transits = 0`, `matched_multi_peak_transits = 0`, `ipd_frac_multi_peak = 0`, `ipd_frac_odd_win = 0`, `ipd_frac_high_gof = 0`, `visibility_periods_used = 36`, `matched_semesters = 11`, `sea_env_flag = 0`. Caveat: DR4 `ipd_gof_harmonic_amplitude = 0.218` (A) and `0.194` (B) vs `0.005` in DR3.
   - **1,000-Trial Synthetic 1D AL H2/H3 Blending Stress Test:** Injecting 2nd and 3rd scan-angle harmonics (`cos(2 dpsi), cos(3 dpsi)`, avoiding 1st-harmonic position degeneracy) with amplitudes set to DPAC's measured 3rd-harmonic value `scanangle_ampl_h3 = 0.0131 mas` (noting that `scanangle_ampl_h3` directly constrains the 3rd harmonic rather than serving as a DPAC upper bound on H2) yields **`0 / 1,000` (`0.0%`, 95% UL `< 0.3%`)** false positives for A's observed acceleration (`|a| >= 0.769 mas/yr^2`), jerk (`|j| >= 0.512 mas/yr^3`), and `41.1 d` orbit (`>= 5 sigma` approximate equivalent Gaussian Wald significance, both unscaled and empirically chi2-rescaled; rescaled Wald significance remains approximate under transit-correlated residuals). The same `0 / 1,000` result holds for pure noise and a `1.80"` 2D AF-wing stress test. Only under extreme adversarial H2+H3 perturbations (`0.20 mas` and `1.00 mas`) do unmodeled transit-correlated residuals produce significant false positives (`41.1 d` rescaled FPR `22.1%` at `0.20 mas` and `53.9%` at `1.00 mas`; acceleration `3/1,000` = `0.3%` and jerk `460/1,000` = `46.0%` at `1.00 mas`).
   - **Fixed-Period Parameter-Recovery Sanity Check (1,000 trials each):** Under DPAC-anchored `0.0131 mas` H2/H3 blending and Gaussian per-CCD noise (`sigma_AL = 0.18 mas`), fixed-period face-on circular injections recover all five signals at `>= 5 sigma` equivalent Gaussian significance (`100.0%` for A accel, A jerk, A 41.1 d, B 686 d; `99.8%` for B 9.35 d). Because period is fixed and noise is independent per CCD, this serves as a parameter-recovery sanity check and upper bound rather than a blind-search DPAC completeness curve.

3. **Test 3 (100,000-Trial Monte Carlo Sky-Shuffles + Exact Poisson Missingness Bounds):**
   - Auditing all `12,422` parent `nss_multiple_orbits` sources (`results/pilot_b_nss_multi.csv`) shows **`0` missing parallax or proper-motion entries (`100.0%` complete)** and **`1,664 / 12,422` (`13.40%`) missing radial velocities** (pair completeness `75.00%`, missingness inflation factor `1.333x`).
   - Scaling the shifted-sky Monte Carlo **100x to `100,000` exact trials** resolves the compact (`< 1,500 AU`) rare tail:
     - **Astrometry-only (`100%` complete):** `18` directed matches in `100,000` trials = **`0.000090` unordered false pairs/sky** (`9.0 x 10^-5`), exact Garwood Poisson **95% UL = `0.000133`**, **99% UL = `0.000153`** (vs `13` observed compact pairs).
     - **Complete-case `|dRV| < 5 km/s`:** `8` directed matches in `100,000` trials = **`0.000040` unordered false pairs/sky**, Poisson **95% / 99% UL = `0.000072` / `0.000087`**; a sensitivity scaling by `1 / f_RV^2 = 1.333x` (assuming independent RV missingness) gives **`0.000096` / `0.000116`**.
     - **Permissive missing-RV upper bound** (every pair with a missing RV passes): `15` directed matches in `100,000` trials = **`0.000075` unordered false pairs/sky**, Poisson **95% / 99% UL = `0.000115` / `0.000134`** (vs `11` observed compact pairs under the same permissive policy).

---

## 1. Test 1 Details: Archival RV Harvest & 3D Velocity Escape-Speed Fractions

### 1.1 Complete Archival Radial Velocity Table

All external spectroscopic catalogs queried via VizieR CfA within `10"` of `(319.746855°, +26.551460°)` (`ORB6`, `INT4`, `LAMOST DR5/DR7`, `APOGEE DR17`, `RAVE DR6`, `GALAH DR3/4`, `SB9`) returned **0 rows** (live HTTP 200 receipts with zero error comments archived in `results/wds21179_vizier_rv_receipts.json`; `WDS` returned `2` rows and `El-Badry 2021` returned `1` row). All multi-epoch radial velocities derive from ESA Gaia DR2, DR3, and DR4 RVS:

| Archive / Table | Component A (`1847647484240503808`) | Component B (`1847647479943626752`) | `\|Delta RV\|` (km/s) | Notes |
| :--- | :---: | :---: | :---: | :--- |
| Gaia DR2 `gaia_source` | `-40.025 ± 0.736` | `-39.682 ± 1.689` | `0.343 ± 1.842` | `0.19 sigma` |
| Gaia DR3 `gaia_source` | `-40.170 ± 0.802` (31 tr) | `-38.449 ± 1.513` (12 tr) | `1.721 ± 1.713` | `1.00 sigma` |
| Gaia DR4 `all_source_rvs` (`radial_velocity_single`) | `-40.342 ± 0.727` (30 tr) | `-39.981 ± 0.626` (21 tr) | `0.361 ± 0.959` | `0.38 sigma`; 2 deblended tr each |
| Gaia DR4 `all_source_rvs` (`rv_mean`) | `-41.197` (`std=3.14`, `amp=14.90`) | `-41.243` (`std=9.18`, `amp=28.51`) | `0.046` | Both strongly RV-variable (`p ~ 0`) |
| Gaia DR4 `all_source_rvs` (`radial_velocity_scan_angle`) | `-41.491 ± 0.520` (`sig=2.92`) | `-41.509 ± 2.134` (`sig=1.91`) | `0.017 ± 2.196` | Removes scan-angle RV trend |
| **Gaia DR4 `rvs_two_body_orbit` (B 681.6 d astrometry-conditioned) vs A `all_source_rvs`** | **`-40.342 ± 0.727`** | **`-40.595 ± 0.940`** (`K1=3.30±0.96`) | **`0.253 ± 1.188`** | **`0.21 sigma`; inherits astrometric orbit (`corr=0.985`)** |
| v1 Literal Catalog (A `all_source_rvs` vs B 9.36 d `SB1`) | `-40.342 ± 0.727` | `-42.511 ± 0.619` (20 tr) | `2.169 ± 0.955` | `2.27 sigma`; omits B's 682 d outer orbit |

### 1.2 Monte Carlo Conditional Escape-Speed Fractions (`N = 100,000` Trials)

Using Gaia DR4 `nss_multiple_orbits` astrometry (`dv_tan = 0.910 ± 0.008 km/s` at `s_perp = 960.0 AU`; tangential-reflex-marginalized median `dv_tan = 0.997 km/s` in Regimes 5a/5b) and isotropic 3D deprojection `r_3D = s_perp / sin(theta)`:

| RV Regime | `v_3D` Median `[16%, 84%]` (km/s) | `f(v_3D < v_esc)` Proj (`2.5 M_sun`) | `f(v_3D < v_esc)` 3D-Deproj (`2.5 M_sun`) | `f(v_3D < v_esc)` 3D-Deproj (`M = 2.35 ± 0.25 M_sun`) |
| :--- | :---: | :---: | :---: | :---: |
| **1. v1 Literal (`A_med` vs `B_9d_SB1`)** | `2.35 [1.52, 3.25]` | `41.1%` | `30.2%` | `28.0%` |
| **2. DR4 `B_682d_rvs_two_body` vs `A_med`** | **`1.23 [0.94, 1.94]`** | **`89.0%`** | **`79.3%`** | **`77.2%`** |
| **3. DR4 Homogeneous `all_source_rvs`** | `1.14 [0.93, 1.70]` | `94.4%` | `85.9%` | `84.0%` |
| **4. DR4 Scan-Angle-Detrended RVs** | `1.75 [1.02, 3.22]` | `62.2%` | `53.2%` | `51.3%` |
| **5a. Radial + Tangential Reflex-Marginalized (from v1 Literal)** | `2.47 [1.33, 4.13]` | `41.3%` | `33.4%` | `31.6%` |
| **5b. Radial + Tangential Reflex-Marginalized (from DR4 `B_682d`)** | **`1.58 [1.01, 2.51]`** | **`74.7%`** | **`62.9%`** | **`60.3%`** |

---

## 2. Test 2 Details: Gaia NSS Quality Audit & 1,000-Trial Blending Stress Tests

### 2.1 Gaia DR4 / DR3 Astrometric, Photometric & DPAC Validation Audit

| Metric | Subsystem A (`1847647484240503808`) | Subsystem B (`1847647479943626752`) | Interpretation |
| :--- | :---: | :---: | :--- |
| DR4 `ruwe` (5-param) / DR3 `ruwe` | `2.020` / `1.872` | `5.492` / `5.733` | Elevated as expected for multi-body motion |
| DR4 `astrometric_excess_noise` (mas) | `0.477` | `0.736` | Unmodeled orbital/acceleration residuals in 5p fit |
| DR4 `visibility_periods_used` / `matched_semesters` | `36` / `11` | `36` / `11` | Full 66-month DR4 coverage |
| DR4 `blended` / `blended_transits` / `matched_multi_peak_transits` | `0` / `0` / `0` | `0` / `0` / `0` | Zero astrometric blending or multi-peak transits |
| DR4 `ipd_frac_multi_peak` / `ipd_frac_odd_win` / `ipd_frac_high_gof` | `0` / `0` / `0` | `0` / `0` / `0` | Clean 1D AL single-PSF windows |
| DR4 / DR3 `ipd_gof_harmonic_amplitude` | `0.218` / `0.0048` | `0.194` / `0.0056` | Elevated in DR4 relative to DR3 (caveat noted) |
| DR3 `phot_bp_rp_excess_factor` | `1.210` | `1.221` | Normal for K-dwarfs |
| DR4 `phot_bp_n_contaminated` / `phot_rp_n_contaminated` | `0` / `0` | `90` / `90` | Expected for 3.5" BP/RP prism windows at 5.79" |
| **DPAC `scanangle_ampl_h3` (mas)** | **`0.0131 ± 0.0218` (`0.60 sigma`)** | **`0.0114 ± 0.0112` (`1.02 sigma`)** | **Consistent with zero 3rd-harmonic scan-angle blending** |
| **DPAC Validation Summary** | `dbic_k1_a2_h0=40.39`, `chi2_red=1.371`, `a_h3=0.161±0.026 mas` | **`strict_sample=true`**, `dbic_k0=435.5`, `dbic_k1=32.0`, `chi2_red=89.66` | B in strict sample (high `chi2_red` caveat); A accel+jerk validated |

### 2.2 1,000-Trial Synthetic 1D AL H2/H3 Blending False-Positive Stress Test

Simulated 773 AL CCD observations across 88 transits and 36 visibility periods over 5.5 yr (`sigma_AL = 0.18 mas/CCD`), injecting 2nd and 3rd scan-angle harmonics (`cos(2 dpsi), cos(3 dpsi)`) and evaluating exact 2-dof / 4-dof Wald statistics converted to equivalent 1D Gaussian sigma (both unscaled and empirically `chi2_red`-rescaled):

| Null / H2+H3 Blending Scenario | Max `\|a\|` (`mas/yr^2`) | FPR (`\|a\| >= 0.769`) | Max `\|j\|` (`mas/yr^3`) | FPR (`\|j\| >= 0.512`) | `41.1 d` FPR (`>= 5 sigma`, unscaled / rescaled) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Pure Gaussian AL noise | `0.0544` | **`0 / 1000` (`0.0%`)** | `0.1557` | **`0 / 1000` (`0.0%`)** | `0.0%` / `0.0%` |
| DPAC H3-anchored (`0.0131 mas` at `5.79"`) | `0.0716` | **`0 / 1000` (`0.0%`)** | `0.1271` | **`0 / 1000` (`0.0%`)** | `0.0%` / `0.0%` |
| Close-pair `1.80"` 2D AF wing model | `0.0639` | **`0 / 1000` (`0.0%`)** | `0.1070` | **`0 / 1000` (`0.0%`)** | `0.0%` / `0.0%` |
| Adversarial `0.20 mas` H2+H3 (`15x` DPAC) | `0.2279` | **`0 / 1000` (`0.0%`)** | `0.4828` | **`0 / 1000` (`0.0%`)** | `60.2%` / `22.1%` |
| Extreme `1.00 mas` H2+H3 (`76x` DPAC) | `0.9287` | `3 / 1000` (`0.3%`) | `2.0957` | `460 / 1000` (`46.0%`) | `99.7%` / `53.9%` |

### 2.3 1,000-Trial Fixed-Period Parameter-Recovery Sanity Check (DPAC-Anchored `0.0131 mas` Blending)

*Scope note:* Face-on circular fixed-period injections with independent per-CCD Gaussian noise (`sigma_AL = 0.18 mas`) and empirically `chi2_red`-rescaled Wald equivalent Gaussian significance; this is an upper-bound parameter-recovery sanity check, not a full blind-search DPAC completeness simulation.

| Injected Component Signal | True Value | Recovered Median | Median Equiv. Gaussian `sigma` | Recovery Rate (`>= 5 sigma`) |
| :--- | :---: | :---: | :---: | :---: |
| Subsystem A Acceleration (`\|a\|`) | `0.7689 mas/yr^2` | `0.7682 mas/yr^2` | `71.4` | **100.0%** |
| Subsystem A Jerk (`\|da/dt\|`) | `0.5123 mas/yr^3` | `0.5111 mas/yr^3` | `22.1` | **100.0%** |
| Subsystem A `41.12 d` Inner Orbit (fixed-period) | `0.1554 mas` | `0.1567 mas` | `14.4` | **100.0%** (upper bound on blind search) |
| Subsystem B `686.01 d` Outer Orbit | `1.3155 mas` | `1.3158 mas` | `126.1` | **100.0%** |
| Subsystem B `9.353 d` Inner Orbit | `0.0894 mas` | `0.0918 mas` | `8.6` | **99.8%** |

---

## 3. Test 3 Details: 100,000-Trial Shifted-Sky Monte Carlo & Exact Poisson Missingness Audit

Across all `12,422` parent `nss_multiple_orbits` sources (`results/pilot_b_nss_multi.csv`), parallax and proper motion are **`100.0%` complete (`0` missing)**, whereas `1,664 / 12,422` (`13.40%`) lack a Gaia DR4 radial velocity (`75.00%` pair RV completeness; sensitivity inflation factor `1 / f_RV^2 = 1.3333x` under independent missingness). Running **`100,000` shifted-sky trials** (`scripts/18_100k_mc_poisson_missingness.py`, seed `20261230`, using a small-angle `cos(Dec)` separation metric on `197` shift-invariant candidate directed pairs; independent exact spherical matching reproduces all compact `< 1,500 AU` counts `18 / 8 / 15` identically and changes wider astrometry-only totals by `< 0.1%`) resolves the compact-pair tail and yields exact Garwood Poisson 95% and 99% upper bounds:

| Separation Cut & Missing-RV Policy | Raw Directed Matches (`100,000` Trials) | Unordered False Pairs / Sky | Exact Poisson 95% UL (Unord / Sky) | Exact Poisson 99% UL (Unord / Sky) | Observed Real Pairs |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `< 50,000 AU` (astrometry-only, 100% complete) | `17,097` | `0.085485` | `0.086568` | `0.087018` | `21` |
| `< 50,000 AU` + `\|dRV\| < 5` (complete-case / RV-inflated) | `8,679` | `0.043395` | `0.044169` (`0.058890` infl.) | `0.044491` (`0.059319` infl.) | `17` |
| `< 50,000 AU` + `\|dRV\| < 5` (permissive missing-RV) | `16,243` | `0.081215` | `0.082271` | `0.082710` | `19` |
| `< 15,000 AU` (astrometry-only, 100% complete) | `1,785` | `0.008925` | `0.009280` | `0.009429` | `21` |
| `< 15,000 AU` + `\|dRV\| < 5` (complete-case / RV-inflated) | `844` | `0.004220` | `0.004467` (`0.005956` infl.) | `0.004570` (`0.006094` infl.) | `17` |
| `< 15,000 AU` + `\|dRV\| < 5` (permissive missing-RV) | `1,702` | `0.008510` | `0.008857` | `0.009002` | `19` |
| **`< 1,500 AU` (astrometry-only, 100% complete)** | **`18`** | **`0.000090`** | **`0.000133`** | **`0.000153`** | **`13`** |
| **`< 1,500 AU` + `\|dRV\| < 5` (complete-case / RV-inflated)** | **`8`** | **`0.000040`** | **`0.000072` (`0.000096` infl.)** | **`0.000087` (`0.000116` infl.)** | **`10`** |
| **`< 1,500 AU` + `\|dRV\| < 5` (permissive missing-RV)** | **`15`** | **`0.000075`** | **`0.000115`** | **`0.000134`** | **`11`** |

Even under the most permissive missing-RV policy, the expected chance-alignment contamination for compact (`< 1,500 AU`) pairs across the entire sky is `0.000075` unordered false pairs/sky (exact Garwood 99% Poisson upper bound `< 0.000134` false pairs/sky, compared with `11` observed real pairs under the same policy), confirming that random positional coincidence is negligible (while reiterating that sky-shuffle null controls test positional coincidence only, not internal NSS orbit validity).

---

## 4. Bottom-Line Classification Update

- **What is strongly supported:** (i) Random positional chance alignment is ruled out across `100,000` Monte Carlo trials + exact Poisson missing-RV bounds (`9.0 x 10^-5` false pairs/sky at `< 1,500 AU`, 99% UL `< 1.53 x 10^-4`); (ii) Subsystem B is in ESA DPAC's `strict_sample = true` with `scanangle_ampl_h3 = 0.0114 ± 0.0112 mas` (`1.02 sigma`, noting high `reduced_chi2_with_jitter = 89.66` as an open caveat); (iii) Subsystem A's `55.9 sigma` acceleration and `16.5 sigma` jerk pass DPAC `k1_a23` (`dbic_k1_a2_h0 = 40.39`, `reduced_chi2_with_jitter = 1.371`, `scanangle_ampl_h3 = 0.0131 ± 0.0218 mas`, `0.60 sigma`) with **`0 / 1,000`** H2/H3 blending false positives under DPAC-anchored and close-pair `1.80"` models (and `0 / 1,000` for acceleration up to `0.20 mas`, `15x` DPAC; rising only to `3 / 1,000` accel and `460 / 1,000` jerk under extreme `1.00 mas`, `76x` DPAC perturbations); and (iv) B's astrometry-conditioned DR4 `rvs_two_body_orbit` systemic velocity (`-40.595 ± 0.940 km/s`) removes reliance on DR3's disputed `gamma_A`, giving conditional 3D-deprojected escape-speed fractions of **`60.3%–79.3%`** (`72.3%–89.0%` projected).
- **What remains open (candidate status preserved):** (i) 3D gravitational binding is conditionally favored rather than dynamically closed pending spatially resolved ground-based epoch RVs; and (ii) Subsystem A's inner period (`41.12 d` DR4 astrometry vs `4.36 d` DR3 `SB1`) remains unresolved, keeping `WDS 21179+2630 AB` transparently classified as a **candidate `(3+3)` six-body system** (with `(2+3)` quintuple as the conservative fallback).
