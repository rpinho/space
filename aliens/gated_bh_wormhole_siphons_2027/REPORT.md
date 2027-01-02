# Sci-Fi Technosignature Forensics #2: Gated Black Holes and Wormhole Star-Siphons

**Primary-data astrophysical audit of two megastructure / relativistic-weapon signatures across live 2026/2027 public sky surveys (HEASARC, IRSA, MAST).**

## Executive Summary

We translated two iconic science-fiction concepts into falsifiable, multi-wavelength astrophysical searches using live public catalogs, positive controls, 10,000-trial Monte Carlo calibrations, and an independent cross-lab red-team audit (`gpt-6.3-astra`, high reasoning effort):

1. **Search H1 (Gated / Cloaked Black Holes, inspired by Alastair Reynolds's *House of Suns*):** Across **356** clean 10-year NEOWISE-R light curves of bright Type 1 AGNs and quasars from Milliquas v8 (**239** nearby Seyferts/AGNs at `13.0 < r < 16.5`, `0.02 < z < 0.60` plus **117** pure point-source quasars at `14.5 < r < 16.8`, `0.15 < z < 0.60`), **zero (0/356)** non-blazar AGNs exhibit an extreme monotonic shutoff (`Delta W1 >= 1.0 mag`, `Delta W2 >= 1.0 mag`, `Spearman rho_W1 >= 0.75`). The only two objects crossing `Delta W1 >= 1.0 mag` (`PKS 1222+21` and `3C 279`) are well-known flat-spectrum radio quasar (FSRQ) blazars whose mid-IR light is dominated by relativistic synchrotron jets. Excluding those FSRQs, the single strongest simultaneous mid-IR and optical monotonic fader is **`RXS J16083+6018`** (`FIRST J160820.5+601828`, cataloged as uncertain-type `5BZU J1608+6018` in Roma-BZCAT; `Delta W1 = +0.772 mag`, `Delta W2 = +0.895 mag`, `W1-W2` cooling by `-0.131 mag`, `rho_W1 = +0.874`, and `1,628`-epoch ZTF `zg` fade of `+0.867 mag` with `rho_g = +0.898`). While its 10.99-year rest-frame excursion time is **416x faster** than a thin-disk Shakura-Sunyaev viscous timescale (`t_visc = 4,569 yr` at `H/R = 0.01, alpha = 0.1`), it is fully explained by natural magnetically thickened/thermal disk state transitions or radio-loud core/jet variability.
2. **Search H2 (Wormhole Star-Siphon Exit Portals, inspired by Iain M. Banks's *Look to Windward*):** From the complete **7,195-source** Fermi-LAT 4FGL-DR4 catalog, we isolated **3,942** high-Galactic-latitude (`|b| > 20 deg`) sources, **860** unassociated sources, and **505** clean point-like sources (`Flags = 0`, `a_95 <= 9'`). Cross-matching the **60 brightest** clean unassociated sources (`F_E >= 2.86e-12 erg cm^-2 s^-1`) plus **16 positive controls** inside exact 95% confidence error ellipses across **7 live surveys** (NVSS, SUMSS, FIRST, eROSITA eRASS1, Swift 2SXPS, 5XMM-DR15, and AllWISE Blazar Strip) yields **zero query failures** and **16/16 (100%)** positive-control recovery (**8/8** blazars and **8/8** millisecond pulsars). **56/60 (93.3%)** bright unassociated fields contain live radio, X-ray, or WISE Blazar Strip counterparts (including **31/60** with live X-ray detections: 22 eRASS1, 11 2SXPS, 2 5XMM-DR15). Only **4/60** fields have zero cataloged hits across all three channels (**5/60** if a poor-quality Swift detection in `4FGL J2133.1-6432` is excluded): **3** are textbook curved, steady millisecond-pulsar candidates (`4FGL J0953.6-1509`, `J1816.4-6405`, `J1106.7-1742`, curvature `5.0-12.5 sigma`), and **1** is a strongly variable orphan blazar candidate (`4FGL J1120.1-2645`, `TS_var = 36.17`). **Zero (0/60)** steady, hard, uncurved power-law hostless gamma-ray sources survive.

![Gated Black Holes and Wormhole Exit Portals Summary](gated_bh_wormhole_siphons_v1.png)

---

## 1. Search H1: Gated / Cloaked Black Holes

### 1.1 Physical Hypothesis and Timescale Framework

In a standard thin Shakura-Sunyaev accretion disk around a supermassive black hole (SMBH) of mass $M_{\rm BH}$, angular momentum transport proceeds on the viscous inflow timescale:

$$t_{\rm visc}(R) = \frac{1}{\alpha \Omega_K(R)} \left(\frac{H}{R}\right)^{-2} \approx 1{,}561\text{ yr} \left(\frac{\alpha}{0.1}\right)^{-1} \left(\frac{H/R}{0.01}\right)^{-2} \left(\frac{M_{\rm BH}}{10^8 M_\odot}\right) \left(\frac{R}{100\,R_g}\right)^{3/2}$$

whereas the local thermal timescale is $t_{\rm th} = (\alpha \Omega_K)^{-1} \approx 0.156\text{ yr}\,(M_{\rm BH}/10^8 M_\odot)$ at $100\,R_g$, and the dust-torus sublimation radius light-crossing time is $t_{\rm torus} = R_{\rm sub}/c \approx 1.305\text{ yr}\,(L_{\rm bol}/10^{45}\text{ erg s}^{-1})^{1/2}$ (Nenkova et al. 2008).

If a civilization instantaneously "gated" or occluded an SMBH accretion flow (or if a disk underwent an extreme intrinsic shutoff), optical/UV continuum and mid-IR torus emission must **both fade precipitously and stay dark**, with the mid-IR color $W1 - W2$ becoming **bluer** as hot dust cools. By contrast, simple line-of-sight dust obscuration dims the optical continuum while leaving mid-IR torus emission bright or reddening it.

We estimate bolometric luminosity from peak rest-frame W1 flux density using the exact spectral relation $\nu_{\rm em} L_{\nu_{\rm em}} = 4\pi D_L^2 \nu_{\rm obs} F_{\nu_{\rm obs}}$ (with WISE Vega zero-point $F_{\nu,0} = 309.54\text{ Jy}$ and flat $\Lambda$CDM $H_0 = 70\text{ km s}^{-1}\text{ Mpc}^{-1}$, $\Omega_m = 0.3$), applying a rough mid-IR bolometric proxy $L_{\rm bol} \approx 8\,\nu L_\nu(W1)$ (Runnoe et al. 2012 give $8.4 \pm 0.7$ at rest $3\,\mu\text{m}$ for unbeamed quasars) and fiducial Eddington ratio $\lambda_{\rm Edd} = 0.05$ (bracketed over $0.01\text{--}0.30$).

### 1.2 Live Catalog Sample and Selection

- **Sample H1a (Bright Nearby Type 1 AGNs/Seyferts):** Top 250 Milliquas v8 targets (`broad_type LIKE 'Q%' OR 'A%'`, `13.0 < r < 16.5`, `0.02 < z < 0.60`, `Dec > -28 deg`, `|b| > 15 deg`, ordered by `rmag`), yielding **239** clean `>= 12`-epoch NEOWISE-R light curves (2014-2024).
- **Sample H1b (Host-Minimized Pure Type 1 Quasars):** Top 120 Milliquas v8 point-source quasars (`broad_type LIKE 'Q%'`, `14.5 < r < 16.8`, `0.15 < z < 0.60`, `Dec > -28 deg`, `|b| > 20 deg`), yielding **117** clean `>= 12`-epoch NEOWISE-R light curves.
- **Combined Clean Sample:** **356** distinct bright AGNs/QSOs (>3,500 AGN-years of semi-annual mid-IR monitoring), with live IRSA ZTF DR23/24 (`zg`, `zr`) optical light curves fetched for the top persistent faders and positive controls.
- **Positive Controls:** Well-known changing-look AGNs `Mrk 1018` (`22` epochs, `peakDrop = 0.693 mag`, `dCol = -0.240`), `NGC 2617` (`21` epochs, `peakDrop = 0.820 mag`, `dW1_persist = +0.430`, `dCol = -0.230`, `rho = +0.84`, ZTF `dr = +0.394`), and `1ES 1927+654` (which exhibits a `> 1.5 mag` post-2018 fade from `W1 = 13.19` at MJD 58293 to `14.75` at MJD 59389, though its extended host + quality cuts leave only 13 clean single exposures within 3").

### 1.3 Key Findings and Astrophysical Vetting

| Source | Sample | $z$ | $\Delta W1$ | $\Delta W2$ | $\Delta(W1-W2)$ | $\rho_{W1}$ | ZTF $\Delta g$ / $\Delta r$ | $t_{\rm visc}$ (yr) | $S_{\rm visc}$ | Classification & Vetting |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **PKS 1222+21** | H1b (Q) | 0.433 | +1.322 | +1.246 | +0.075 | +0.936 | +0.248 / +0.360 | 246,466* | 46,241x* | Known FSRQ blazar (`4C +21.35`, `5BZQ`); synchrotron jet decay (*beamed $L_{\rm bol}$ inflates $t_{\rm visc}$). |
| **3C 279** | H1b (Q) | 0.538 | +1.075 | +1.111 | -0.037 | +0.336 | N/A | 1,060,566* | 1.3e6x* | Famous FSRQ blazar (`5BZQ`); `peakDrop = 2.67 mag` jet flare decay, fails monotonicity cut. |
| **RXS J16083+6018** | H1b (Q) | 0.178 | +0.772 | +0.895 | -0.131 | +0.874 | +0.867 / +0.503 | 4,569 | 416x | Strongest simultaneous MIR+ZTF fader (`1,628` `zg` pts, `rho_g = +0.898`, `FIRST = 56.4 mJy`, Roma-BZCAT `5BZU J1608+6018`). Credible radio-loud jet contamination or super-viscous disk state transition; retains 49% of early W1 flux. |
| **PKS 2349-01** | H1b (Q) | 0.174 | +0.502 | +0.498 | +0.004 | +0.790 | -0.323 / -0.173 | 24,840 | 1,817x | Radio-loud quasar; ZTF optical brightened while MIR faded (fails simultaneous shutoff). |
| **MS 13173-1213** | H1b (Q) | 0.329 | +0.348 | +0.293 | +0.055 | +0.724 | +1.056 / +0.618 | 13,720 | 1,523x | Radio-quiet `QX` optical fader (`24/21` ZTF pts over 2.9 yr), but red-team audit found `138/157` NEOWISE exposures carry `h000` (possible W1 halo flag); requires forced photometry. |
| **NGC 2617** | Control | 0.014 | +0.430 | +0.674 | -0.230 | +0.840 | +0.394 (r) | 281 | 31x | Positive CL-AGN control (Shappee et al. 2014); host starlight dilutes persistent W1 amplitude. |

### 1.4 Two-Band 10,000-Trial Monte Carlo Calibration

We simulated 10,000 correlated two-band (`W1` and `W2`) light curves at the 21-epoch NEOWISE-R cadence (seed `20270102`):

- **Stochastic DRW Null (Standard AGN, $\tau = 400\text{ d}, \sigma = 0.15\text{ mag}$):** False-positive counts passing both-band persistence + W1 monotonicity are **24/10,000** (`0.24%`) at Tier 1 (`>= 0.50 mag, rho >= 0.65`), **2/10,000** (`0.02%`) at Tier 2 (`>= 0.80 mag, rho >= 0.70`), and **0/10,000** (`< 0.030%` at 95% CL) at Tier 3 (`>= 1.00 mag, rho >= 0.75`).
- **Aggressive DRW Null ($\tau = 500\text{ d}, \sigma = 0.22\text{ mag}$):** False-positive rates are `1.90%` (Tier 1), `0.13%` (Tier 2), and `0.02%` (Tier 3).
- **Synthetic Gated-BH Injection-Recovery** (instantaneous disk cut at $t_{\rm gate} \in [1.5, 8.5]\text{ yr}$, torus light echo $\tau_{\rm torus} \in [0.3, 1.5]\text{ yr}$, host floor $f_{\rm host} \in [0.05, 0.25]$): Two-band recovery efficiencies are **81.42%** (Tier 1), **76.29%** (Tier 2), and **70.28%** (Tier 3).

**Conditional Exploratory Bounds (with Explicit Caveats):** Under the toy homogeneous host-floor model (`5-25%`) and conditioning on post-selection blazar exclusion (`N_obs = 0` non-blazar Tier-3 shutoffs in 356 AGNs), an illustrative one-sided 95% Poisson bound is `2.996 / (356 * 0.7028) = 1.20%` per monitoring window (`1.89%` if `PKS 1222+21` is retained as unvetted). As highlighted by our cross-lab red-team audit, this is **not** a population-wide gate rate: host-galaxy fractions exceeding 50% (common in low-z Seyferts like H1a) cap total mid-IR fading below 0.75 mag, and gate onsets near the baseline edges (`< 1.5 yr` or `> 8.5 yr`) have reduced sensitivity.

---

## 2. Search H2: Wormhole Star-Siphon Exit Portals

### 2.1 Live 4FGL-DR4 Sample and Exact 95% Ellipse Cross-Matching

We downloaded the entire live **Fermi-LAT 4FGL-DR4** catalog (`fermilpsc`, **7,195** sources) from HEASARC TAP:
- High Galactic latitude (`|b| > 20 deg`, solid angle $\Omega = 4\pi(1 - \sin 20^\circ) = 8.2684\text{ sr}$): **3,942** sources.
- Unassociated (`source_type == ''` and `assoc_name == ''`): **860** sources.
- Clean point-like localization (`analysis_flags == 0`, not extended, `semi_major_axis_95 <= 0.15 deg`): **505** sources.
- **Analyzed Flux-Ranked Sample:** Top **60 brightest** clean high-latitude unassociated sources ($F_{0.1-100\text{ GeV}} \ge 2.862 \times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$, with **12** sources above $5.0 \times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$) plus **16 positive controls** (**8** high-latitude blazars and **8** high-latitude MSPs including spider pulsars `4FGL J1311.7-3430` and `4FGL J2339.6-0533`).

For every target, we tested exact tangent-plane elliptical containment $q^2 = [(E\sin\theta + N\cos\theta)/a]^2 + [(E\cos\theta - N\sin\theta)/b]^2 \le 1$ (wrapping $\Delta\text{RA}$ into $[-180^\circ, +180^\circ]$ prior to $\cos\delta$ projection, with fail-closed query error tracking) across **7 live surveys**:
- **Radio:** NVSS (`Dec > -40 deg`), SUMSS (`Dec < -30 deg`), FIRST (`Dec > -10 deg`).
- **X-ray:** eROSITA eRASS1 (`erass1main`, western Galactic hemisphere $180^\circ \le \ell < 360^\circ$), Swift-XRT 2SXPS (`swift2sxps`), and 5XMM-DR15 (`xmmssc`).
- **Mid-IR:** AllWISE (`allwise_p3as_psd`) + conservative Massaro et al. (2012) WISE Blazar Strip (`W1-W2 >= 0.55`, `W2-W3 >= 1.80`, `W3 SNR >= 3`, `cc_flags == '0000'`).

### 2.2 Positive Controls and Counterpart Breakdown

- **Query Reliability:** **0/60** failed queries across all 7 catalogs (fail-closed verified).
- **Positive Controls:** **8/8 (100%)** blazars AND **8/8 (100%)** millisecond pulsars recovered with live multi-wavelength counterparts inside their 95% error ellipses.
- **Top 60 Unassociated Sources:** **56/60 (93.3%)** have live counterparts (**31/60** have live X-ray detections: **22** eRASS1, **11** 2SXPS, **2** 5XMM-DR15). Notably, `4FGL J2159.6-4620` (a hard, steady power-law source that initially looked isolated before the X-ray schema fix) is directly matched inside its 95% ellipse by both **`1eRASS J215935.9-461956`** ($q = 0.285$) and **`2SXPS J215935.9-461951`** ($q = 0.295$), corroborating its published targeted Swift-XRT + ASKAP/RACS blazar identification (`SwXF4-DR4 J215935.9-461955` + `RACS J215935.9-461953`, 5.54 mJy).

### 2.3 The 4 Remaining Survey-Hostless Survivors

| 4FGL-DR4 Source | $b$ (deg) | $F_\gamma$ ($10^{-12}$ cgs) | Signif. | $a_{95}$ | $\Gamma_{\rm PL}$ | Max Curv. ($\sigma$) | $TS_{\rm var}$ | Physical Classification |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **4FGL J0953.6-1509** | +29.6 | 6.759 | 34.85 | 2.09' | 2.097 | 12.52 | 11.97 | Curved, steady log-parabola; classic MSP candidate |
| **4FGL J1816.4-6405** | -20.5 | 3.982 | 15.78 | 3.35' | 2.409 | 5.05 | 13.73 | Curved, steady log-parabola; classic MSP candidate |
| **4FGL J1106.7-1742** | +38.5 | 3.390 | 17.94 | 3.25' | 2.237 | 5.25 | 16.81 | Curved, steady log-parabola; classic MSP candidate |
| **4FGL J1120.1-2645** | +31.8 | 3.363 | 13.25 | 2.65' | 1.940 | 0.34 | 36.17 | Variable power-law ($TS_{\rm var} > 27.69$); orphan/faint blazar candidate |

*(Note: `4FGL J2133.1-6432`, also a curved $8.68\sigma$ steady MSP candidate, contains a poor-flag Swift source `2SXPS J213314.8-643224` at $q = 0.179$; excluding poor Swift flags yields 5/60 survey-hostless sources, still with **0/60** steady uncurved power-law sources.)*

### 2.4 10,000-Trial MC Chance-Coincidence Calibration and Illustrative Horizon

Across **24** offset control ellipses (shifted by `0.75 deg` in Dec preserving catalog PA, total area `0.2176 deg^2`), empirical high-latitude background densities are `78.12 deg^-2` (radio), `4.60 deg^-2` (X-ray, 1 hit in 24 fields), and `147.05 deg^-2` (WISE Blazar Strip). In **10,000** Monte Carlo draws from our exact 60-field area distribution, a genuinely empty-space gamma-ray source has a **16.42%** chance of avoiding all random background coincidences across Radio + X-ray + WISE-Blazar (**42.24%** across Radio + X-ray alone). For 60 random fields, `9.85` would be empty by chance; our observed `4` is well below random expectation because the majority of bright unassociated sources have genuine astrophysical counterparts.

**Illustrative Flux-Distance & Sky-Density Benchmarks:**
- For an isotropic-equivalent $0.1\text{--}100\text{ GeV}$ gamma-ray beam of $L_\gamma = 1\,L_\odot = 3.828 \times 10^{33}\text{ erg s}^{-1}$, the flux horizon $d = \sqrt{L_\gamma / (4\pi F_\gamma)}$ is **$3.34\text{ kpc}$** at our rank-60 threshold ($2.862 \times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$) and **$2.53\text{ kpc}$** at $5.0 \times 10^{-12}\text{ erg cm}^{-2}\text{ s}^{-1}$ (scaling as $\sqrt{B\,\eta_\gamma}$ for beaming factor $B$ and gamma-ray conversion efficiency $\eta_\gamma$).
- Treating `N_obs = 0` steady power-law hostless sources over $\Omega = 8.2684\text{ sr}$ with chance-veto survival $\epsilon = 0.1642$ gives an illustrative one-sided 95% density benchmark of `2.996 / (8.2684 * 0.1642) = 2.21 sr^-1` (or `~28` over an isotropic $4\pi$ sky). Because LAT detection sensitivity varies with sky position and spectrum, eRASS1 covers only the western Galactic hemisphere ($180^\circ \le \ell < 360^\circ$), and Swift/XMM are pointed surveys, this is reported strictly as a conditional exploratory benchmark rather than a uniform all-sky population limit.

---

## 3. Cross-Lab Red-Team Audit (`gpt-6.3-astra`) and Fixes Applied

An independent adversarial audit (`raw_sources/codex_redteam_audit.md`) caught two P0 bugs and several P1 subtleties in our initial pass, all of which were fixed and re-verified before finalizing this report:
1. **H2 X-Ray Schema Failure (P0 -> Fixed):** Initial queries requested `flux_1`/`flux` columns absent from HEASARC `erass1main`/`swift2sxps`/`xmmssc`, causing silent `-1` exceptions masked as `0`. Fixed to query verified schema columns with fail-closed error tracking; live re-run achieved **0/60** query errors, recovered **31/60** X-ray fields (including `1eRASS` + `2SXPS` inside `4FGL J2159.6-4620`), and boosted MSP positive-control recovery from `2/8` to **8/8 (100%)**.
2. **H1 Extra `(1+z)` Luminosity Factor & Single-Band MC (P0 -> Fixed):** Removed the erroneous extra `/(1+z)` division in $\nu L_\nu$ (updating `RXS J16083+6018` to $L_{\rm bol} = 1.84 \times 10^{45}\text{ erg s}^{-1}$, $t_{\rm visc} = 4{,}569\text{ yr}$, $S_{\rm visc} = 416\times$) and upgraded the 10,000-trial MC to simulate correlated two-band (`W1 + W2`) selection.
3. **RA-Wrap Order, Peak-Drop Loop & Interpretation Discipline (P1/P2 -> Fixed):** Wrapped $\Delta\text{RA}$ before $\cos\delta$, preserved catalog PA in offset/Pan-STARRS checks, fixed the final adjacent epoch pair in peak-drop search, identified `RXS J16083+6018` as Roma-BZCAT `5BZU J1608+6018`, flagged `h000` halo contamination in `MS 13173-1213`, and framed all upper limits strictly as conditional exploratory benchmarks.

---

## 4. Reproducibility

All scripts run cleanly under `python3 -O` (`ast.Assert == 0`) with zero proprietary dependencies beyond Python 3 and `numpy`:
- `scripts/search_h1_gated_bh.py` (H1a Milliquas + NEOWISE-R + ZTF + two-band 10k MC)
- `scripts/search_h1b_pure_qsos.py` (H1b pure Type 1 quasars + ZTF optical follow-up)
- `scripts/search_h2_wormhole_siphons.py` (H2 4FGL-DR4 + 7-survey exact 95% ellipse cross-match + 10k MC)
- `scripts/render_figure.py` (`2400x1800` `pal256` summary figure)
- `raw_sources/` (all primary TAP/Gator/ZTF JSON/CSV caches and `codex_redteam_audit.md`)
