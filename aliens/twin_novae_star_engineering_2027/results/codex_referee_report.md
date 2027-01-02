# Referee report — G1 & G2

**Overall verdict: REVISE (major revisions).** Both searches are worthwhile exploratory analyses. The principal null findings survive scrutiny, but the quantitative upper limits, acceleration sensitivities and several astrophysical interpretations require revision.

I reran both scripts against the cached catalogs and reproduced **both JSON outputs exactly**. I also independently reproduced all six Monte Carlo statistics.

## 1. G1 — Monte Carlo null models

**Verdict: Sound exploratory tests, with incomplete selection modeling.**

| Window | Observed | Global MC mean | Global p | RA-stratified mean | RA p |
|---|---:|---:|---:|---:|---:|
| <365 d | 13 | 10.419 | 0.229 | 10.617 | 0.251 |
| <30 d | 2 | 1.007 | 0.267 | 1.690 | 0.503 |
| <7 d | 1 | 0.251 | 0.223 | 0.424 | 0.348 |

The permutation implementation and finite-simulation correction `(k+1)/(N+1)` are correct. Ten thousand realizations suffice for these p-values.

- Global shuffling destroys seasonal visibility. Prefer the RA-stratified result.
- The claim that 30° bins preserve *exact* seasonal visibility is overstated. Declination, field cadence, weather, magnitude, SN subtype and survey evolution remain confounders. BTS changed its targeting substantially during 2025–26. [BTS survey description](https://sites.astro.caltech.edu/ztf/bts/bts.php)
- Account for the look-elsewhere effect across time windows, angular cuts, redshift cuts and host selections using a maximum-statistic permutation test.

**Fix:** Stratify by actual observing field, survey phase and detection properties. Report global and stratified results as correlated sensitivity tests.

## 2. G1 — Same-host Poisson model

**Verdict: Correct geometric formula, incorrect statistical characterization.**

For two independent uniform arrival times over \(T\),

\[
P(|t_1-t_2|<W)=1-(1-W/T)^2,\qquad 0\le W\le T.
\]

However, lines 395–411 implement no explicit SFR weighting or time-dependent Poisson intensity.

Moreover, conditioning on 45 independent pairs would give a **binomial** distribution. The actual catalog contains 45 pairs involving 87 distinct events, including a three-SN group with shared pair members.

Accounting for that dependence under uniform arrivals gives:

| Window | Reported Poisson p | Corrected uniform-null p |
|---|---:|---:|
| 365 d | 0.19158 | 0.16563 |
| 30 d | 0.21020 | 0.20954 |
| 7 d | 0.18099 | 0.18136 |

The scientific conclusion remains unchanged.

**Fix:** Rename this a conditional uniform-arrival benchmark. A genuine population model should include host-dependent stellar mass, SFR, SN subtype and detection efficiency. Expected sibling counts scale approximately with \(\sum_h\lambda_h^2\), making high-SFR hosts disproportionately important. Conditioning on the observed pair graph already captures much of this spatial heterogeneity.

## 3. G1 — NGC 1418, causality and completeness

**Major concern.** The spectacular 0.05-day coincidence requires substantially more caution.

- BTS `peakt` records the brightest observed detection in any filter. The two events peaked observationally in different filters, \(r\) and \(g\). Their explosion times remain uncertain. [BTS documentation](https://sites.astro.caltech.edu/ztf/bts/explorer_info.html)
- My additional RA-stratified test found \(p\simeq0.042\) for a pair within 0.055 days. This is exploratory, post-selection and sensitive to observing cadence.
- **2,353 of 7,130 SNe** are fainter than 18.5 mag. Applying that brightness cut to both members eliminates the only sub-seven-day pair.
- Projected separation divided by observed peak-time difference cannot establish invariant spacelike separation. Unknown line-of-sight separation, differential light-travel time, cosmological dilation and explosion-time uncertainty matter.

**Fix:** Obtain forced-photometry explosion-time posteriors, verify host associations, and veto blended photometry, duplicate transients, lensing and starburst siblings. Rename `spacelike_separated` to a descriptive projected-separation statistic.

## 4. G1 — Volumetric upper limit

**Reject the current quantitative limit.**

The arithmetic yielding \(27.72\ \mathrm{Gpc^{-3}\,yr^{-1}}\) is correct under the assumed exposure. The exposure itself is unvalidated.

- Joint detection efficiency of 0.65 is assumed.
- Zero quiescent detections is hard-coded.
- Unknown hosts default to non-quiescent.
- The four successful injections test catalog matching only.
- Single-SN spectroscopic completeness does not establish pair completeness.

**Fix:** Estimate joint recovery efficiency through realistic light-curve injections, include host classification completeness and integrate effective spacetime volume with the source-frame \(1/(1+z)\) factor. Until then, label 27.72 an assumption-dependent illustrative limit.

## 5. G2 — Perspective correction and acceleration physics

**Verdict: Correct leading-order mathematics. Physical exactness is overstated.**

| Quantity | Assessment |
|---|---|
| J1991.25 → J2017.5 | Correct, 26.25 years |
| 3D backward propagation | Appropriate inertial perspective correction |
| PMa residual sign | Correct |
| \(v_\perp=4.74047\,\Delta\mu/\varpi\) | Correct in km/s |
| \(a_\perp=2\Delta v_\perp/T\) | Correct for constant transverse acceleration with instantaneous endpoint motion |
| Direct angular acceleration conversion | Correct dimensionally |
| UVW + solar peculiar motion | Correct |

The [Gaia DR4 data model](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) confirms the reference epoch. I independently verified the UVW calculation against Astropy's GalacticLSR transformation to numerical precision.

Important limitations:

- Gaia proper motions are finite-duration fitted quantities. Orbital curvature and jerk invalidate a universal factor-of-two acceleration interpretation.
- **28 quiet matched stars lack RVs**, including two of the 24 PMa detections. Assigning zero RV leaves perspective contamination possible.
- The 0.15 mas/yr floor is uncalibrated. Position–proper-motion covariance, reference-frame rotation and effective epochs are omitted.
- The PMa significance is a two-dimensional statistic. Under ideal Gaussian errors, its square follows \(\chi^2_2\). The quoted \(5\sigma\) sensitivity also combines both component errors in quadrature, creating an approximately \(\sqrt2\) discrepancy with the implemented detection threshold.

**Fix:** Use covariance propagation and empirical frame calibration following [Brandt’s HGCA methodology](https://arxiv.org/abs/1811.07283). Validate nearby controls against Gaia DR4’s [nearest_stars_dynamics](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_performance_verification/ssec_dm_nearest_stars_dynamics.html) catalog.

Groombridge 1830’s residual of **0.028 mas/yr** is an encouraging sanity check.

## 6. G2 — Stellar-engine benchmarks

Both numerical evaluations are correct for their stated assumptions.

| Benchmark | Acceleration (m/s²) | Reported median sensitivity / benchmark |
|---|---:|---:|
| Shkadov \(L/(2Mc)\) | \(3.211\times10^{-13}\) | 1.48 million |
| Ideal ejector \(\dot Mv_{\rm ej}/M\) | \(9.506\times10^{-8}\) | 5.0 |
| Reported median sensitivity | \(4.746\times10^{-7}\) | — |

Shkadov thrust depends on mirror geometry, reflectivity and radiation redistribution. The Caplan-style expression assumes perfectly directed net ejecta momentum. Neither is a universal engine acceleration. See [Caplan 2019](https://www.sciencedirect.com/science/article/pii/S0094576519312457) and the [subsequent correction](https://www.sciencedirect.com/science/article/pii/S0094576520307062).

**Fix:** Include stellar \(L/M\), orientation, efficiency and acceleration-history distributions. The present search cannot meaningfully exclude conventional Shkadov thrusters.

## 7. G2 — Natural impostors and robustness

Three concrete findings materially affect interpretation.

1. **Direct accelerations:** Only **2 of 5** low-RUWE acceleration sources pass the script’s full quiet-star selection. One already has an orbital solution. All five are `JerkColour` solutions, explicitly associated with unresolved binary modeling in the [Gaia documentation](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_astrobin/ssec_cu4nss_astrobin_models.html). Apply identical vetoes across channels, inspect jerk and search for companions beyond the FGK-only neighbor catalog.

2. **High-velocity stars:** The reported 0.00084 upper limit uses all 3,564 stars with RV and metallicity. Restricting the denominator to the 2,439 metal-rich stars gives a nominal 95% bound of **0.00123**. Neither establishes a population-wide limit on engineered kicks. Model halo/thick-disk contamination, dynamical ejection, binary disruption and selection efficiency.

3. **Chemistry:** The script uses uncalibrated element abundances despite calibrated columns being available. **Recomputing with calibrated values while retaining the same 917 stars and element masks reduces 11 outliers to three.** Apply [GSP-Spec quality flags](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu8par/sec_cu8par_apsis/ssec_cu8par_apsis_gspspec.html), abundance uncertainties, matched stellar controls and refractory-versus-volatile comparisons before interpreting anomalies.

## 8. Final recommendation

| Claim | Verdict |
|---|---|
| No significant excess of synchronized SN pairs | **ACCEPT** |
| Validated quiescent-host volumetric limit | **REVISE** |
| Perspective-corrected PMa screening | **ACCEPT with caveats** |
| Physically exact acceleration measurements | **REVISE** |
| Quantitative exclusion of stellar engines | **REVISE** |
| Chemical engineering candidates | **REVISE** |

**Overall: REVISE.** The defensible conclusion is that neither search currently establishes evidence for artificial intervention. The strongest contribution is a reproducible exploratory search with identifiable natural explanations and explicitly measurable sensitivity limitations.