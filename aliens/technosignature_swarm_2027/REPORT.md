# Gaia DR4 Technosignature Audit (2027): SETI Ellipsoids, Project Hephaistos, and 100-pc Mid-IR Excesses

**Bottom Line:** Across live queries of **ESA Gaia DR4**, **IRSA AllWISE & 10-year NEOWISE-R (2014-2024)**, **Gaia Science Alerts (27,076 alerts)**, and **ALeRCE ZTF**, this two-prong audit established **zero convincing technosignatures**. Every candidate was subjected to an independent adversarial red-team review (`GPT-6.3 Astra`, `results/codex_redteam_audit.md`), and all statistical claims below reflect the referee-verified bounds and explicit observing-completeness caveats.

![Gaia DR4 Technosignature Audit Summary](technosignature_hunt_2027_v3.png)

---

## 1. Prong 1: SETI Ellipsoid Real-Time Synchronization Search (SN 1987A & SN 2023ixf)

Following Davenport et al. (2022, AJ 164, 117) and Cabrales et al. (2024), a light-speed beacon transmitted by a civilization immediately upon observing a bright supernova arrives at Earth with exact geometric delay:

$$\Delta t = \frac{d_1 + d_2 - d_{\rm SN}}{c} = d_1 + \frac{d_1^2 - 2 d_1 d_{\rm SN} \cos\theta}{d_2 + d_{\rm SN}}$$

where $d_1 = 3261.563777 / \varpi_{\rm mas}$ (in light-years), $d_2 = \sqrt{d_1^2 + d_{\rm SN}^2 - 2 d_1 d_{\rm SN}\cos\theta}$, and the rationalized form avoids catastrophic floating-point cancellation when $d_{\rm SN} \gg d_1$. Independent half-angle verification by the red-team referee confirmed agreement to $< 10^{-12}\text{ yr}$ across all saved targets.

### Target Supernovae & Gaia DR4 Full-Shell Counts (`parallax_over_error >= 100`, `< 1%` distance error)

| Supernova | Coordinates (ICRS) | Reference Epoch ($t_0$) | Distance ($d_{\rm SN}$) | Gaia DR4 Cut | Full Shell ($N$) | On-Ellipsoid 2024-2027 ($N_{\rm on}$) | Median $\sigma_t$ | Gaia Alerts (On / Ctrl) | 95% Recorded-Alert Bound ($1 - 0.05^{1/N}$) |
| :--- | :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **SN 1987A** | `83.86675, -69.26974` | `1987-02-23.316` (neutrino burst) | `49.59 kpc` (Pietrzynski+2019) | $\varpi \ge 5\text{ mas}$ (`< 200 pc`) | `53,209` (initial `50,000` TAP cap + full split rerun) | **`13,657`** (`12,882` saved) | `+/- 64.1 d` | **`0`** / `1` (in `24,520` ctrl) | `< 0.0219%` |
| **SN 2023ixf** | `210.91067, +54.31165` | `2023-05-19.727` (discovery) | `6.85 Mpc` (Riess+2022) | $\varpi \ge 2\text{ mas}$ (`< 500 pc`) | `26,834` | **`9,992`** (`9,990` north) | `+/- 2.1 d` | **`0`** / `0` (in `10,207` ctrl) | `< 0.0300%` |
| **Combined** | All-sky + M101 cone | 2024.0-2027.0 window | Above | `< 1%` parallax error | `80,043` | **`23,649`** | `2.1-64.1 d` | **`0`** / `1` | `< 0.0127%` |

### ALeRCE ZTF Northern-Sky Sample & Referee-Verified Caveats

- **ZTF New-Onset Check (`250` queried on-ellipsoid stars: `100` SN 1987A + `150` SN 2023ixf):** `0 / 250` stars exhibited a new ZTF alert onset inside their ellipsoid-crossing tolerance (`+/- max(0.5 yr, 2*sigma_t)`). All `18` ZTF objects whose historical alert spans overlapped the 2024-2027 crossing window (`8` objects on `4` SN 1987A stars; `10` objects on `10` SN 2023ixf stars) began alerting in **2018-2019** (persistent variable stars, eclipsing binaries, background AGN, or bright-star subtraction artifacts).
- **Important Methodological Caveats (from GPT-6.3 Astra Red-Team Audit):**
  1. **Gaia Mission End Date:** Gaia ceased science observations on **15 January 2025**. Consequently, the Gaia Science Alerts null covers `2024.0-2025.04`, not the full `2024-2027` window.
  2. **Interpretation of 95% Bounds:** The binomial values (`< 0.0219%`, `< 0.0300%`, `< 0.0127%`) bound the probability of a *recorded Gaia Science Alert hit* per star under equal-sensitivity trials, not a completeness-calibrated astrophysical occurrence rate of optical beacons.
  3. **ZTF Monte Carlo Comparison Withdrawn:** Because the initial script compared time-windowed on-ellipsoid ZTF spans against all-epoch control alert counts (`13/100` and `91/150`), the ZTF Monte Carlo $p$-value is withdrawn as non-comparable.
  4. **Parallax Zeropoint Sensitivity:** Applying a `+0.017 mas` parallax zeropoint shift alters median crossing times by `13.20 days` (SN 1987A) and `2.17 days` (SN 2023ixf) and changes `409` / `45` boundary memberships; Gaia DR4 documentation (§4.6.3) notes a `-46 uas` quasar median offset.

---

## 2. Prong 2A: Project Hephaistos (Suazo et al. 2024) Gaia DR4 + 10-Year NEOWISE-R Re-Audit

We cross-matched all **7** published Project Hephaistos M-dwarf Dyson-sphere candidates (Table 5 of Suazo et al. 2024, `arXiv:2405.02927`) against **Gaia DR4** (`gaia_source`, `nss_two_body_orbit`, `nss_acceleration_astro`, `nss_multiplicity`, `nss_resolved_pair`, `optical_pair`, `galaxy_candidates`, `qso_candidates`, and `< 6"` optical neighbors) and the complete **10-year NEOWISE-R L1b single-exposure archive (2014-2024)** (`208-685` exposures per target).

| Cand | Gaia DR4 Source ID | Dist DR4 (pc) | RUWE (DR3 -> DR4) | DR4 NSS / `<6"` nb | NEOWISE $N_{\rm exp}$ (yr) | W1 $\chi^2_\nu$ | Clean W2 $\chi^2_\nu$ | PM Co-Moving Ratio $R$ | Independent Literature / Multi-Wavelength Status |
| :---: | :--- | ---: | :---: | :---: | :---: | ---: | ---: | ---: | :--- |
| **A** | `3496509309189181184` | `146.3` | `1.03 -> 1.007` | `0 / 0` | `208` (`10.44 yr`) | `0.445` | `0.781` | `0.939` | VLASS/RACS/NVSS radio Hot DOG (`~4.9"` offset, Ren+2024) |
| **B** | `4843191593270342656` | `213.3` | `1.06 -> 1.042` | `0 / 0` | `292` (`9.95 yr`) | `1.220` | `1.049` | `0.842` | VLASS/RACS radio Hot DOG (`0.4"` offset, Ren+2024); archival blend (`arXiv:2607.03619`) |
| **C** | `4649396037451459712` | `218.6` | `1.21 -> 0.968` | `0 / 0` | `685` (`9.99 yr`) | `1.213` | **`0.791`** *(raw `16.13`)* | `0.977` | Archival `3.75"` interloper (`arXiv:2607.03619`); raw W2 spike = single-frame PSF outlier |
| **D** | `2660349163149053824` | `220.1` | `0.96 -> 0.973` | `0 / 0` | `281` (`10.51 yr`) | `1.745` | `0.522` | `0.844` | JWST resolved as background contamination (`arXiv:2607.09460`) |
| **E** | `3190232820489766656` | `275.8` | `1.05 -> 1.029` | `0 / 0` | `241` (`9.97 yr`) | `0.728` | `1.516` | `0.823` | JWST resolved as background contamination (`arXiv:2607.09460`) |
| **F** | `2956570141274256512` | `270.8` | `1.01 -> 1.025` | `0 / 0` | `236` (`9.97 yr`) | `0.502` | `1.008` | `1.265` | Lowest W3/W4 S/N (`5.7 / 4.5`); no published JWST/radio resolution yet |
| **G** | `2644370304260053376` | `260.5` | `1.01 -> 1.022` | `0 / 0` | `285` (`10.50 yr`) | `1.043` | `0.879` | `0.955` | VLASS/FIRST radio Hot DOG (`~5.0"` offset, Ren+2024) |

### Key Findings from the Hephaistos DR4 + NEOWISE-R Audit

1. **Gaia DR4 Confirms Single, Clean Foreground M-Dwarfs:** All 7 targets remain astrometrically single in Gaia DR4 (`RUWE = 0.968-1.042`; Candidate C improved from `1.21` in DR3 to `0.968` in DR4), with zero DR4 NSS/optical-pair entries and zero Gaia DR4 optical neighbors within `6"`. This rules out bright optical companions but cannot exclude optically faint ($G > 21$) background Hot DOGs.
2. **10-Year NEOWISE-R W1/W2 Co-Moves with the M-Dwarf and Is Non-Variable:** Across `9.95-10.51 yr`, every candidate shows a proper-motion projection ratio $R = (\boldsymbol{\mu}_{\rm NEO} \cdot \boldsymbol{\mu}_{\rm Gaia}) / |\boldsymbol{\mu}_{\rm Gaia}|^2 \in [0.823, 1.265]$ and flat W1/W2 photometry (`chi2_nu = 0.45-1.75`; Candidate D's W1 has nominal $p = 0.0185$ before multiple-testing correction). Physically, this confirms that the `3.4-4.6 um` (W1/W2) light is dominated by the foreground M-dwarf photosphere, whereas the anomalous excess lives at `12-22 um` (W3/W4), where NEOWISE-R had no cryogenic bands.
3. **Impostor Vetting Case Study (Candidate C, MJD `59117.2450`):** Unfiltered inverse-variance epoch binning produced an apparent `W2 chi2_nu = 16.13` flare at epoch `2020.74` (`W2 = 13.549`). Direct inspection of the 42 individual L1b exposures revealed a single bad frame (`21023r010`, MJD `59117.24500089`, `W2 = 11.772 +/- 0.050`, poor profile fit `w2rchi2 = 9.676`, nearby bit-28 outliers, flanked `3.14 h` before and after by `W2 = 13.927` and `14.183`). Removing only that single frame restores the visit to `14.189` and reduces 21-visit `W2 chi2_nu` from `16.130` to **`0.791`** (`20 dof`).

---

## 3. Prong 2B: Fresh 100-pc Gaia DR4 + AllWISE Mid-IR Excess Scan

We executed a fresh, un-truncated scan of **67,781** W3-selected, high-latitude nearby stars (`parallax >= 10 mas`, `parallax_over_error >= 20`, `|b| > 20 deg`, DR3 `RUWE < 1.4`, `W3 err < 0.155 mag`, `cc_flags = '0000'`, `ext_flag = 0`).

- **Vetting Funnel:**
  - `67,781` clean 100-pc parent stars
  - `55` raw candidates with `W1 - W3 >= 1.5 mag`
  - `33` after Gaia DR4 astrometry/crowding/CMD screening (`10` Gaia DR4 `< 6"` neighbors, `6` Gaia DR4 NSS binaries, `2` DR4 ID reassignments, `1` bright saturated star, `1` white dwarf, `1` ultracool brown dwarf, `1` AllWISE offset)
  - `26` after removing W1-saturated stars (`W2 - W3 < 1.0` or `W1 < 8`) and L/T brown dwarfs (`M_G >= 15.0`):
    - **`20`** flagged `VARIABLE` in Gaia DR4 (dominated by young M-dwarf protoplanetary / "Peter Pan" disks, e.g., `5480730048994706816`, a known Sgro & Song 2021 disk star, plus TW Hydrae members).
    - **`1`** flagged `POSSIBLE` (`3016344300643637760`, `d = 91.9 pc`, `W1 - W3 = 2.03`).
    - **`5`** flagged `NON_VARIABLE` in Gaia DR4 (`6333851600704199424`, `782416734933323904`, `2343338455960680064`, `2267256164034074112`, `1332229208029677696`), all faint M-dwarfs (`G = 17.57-19.11`) sitting at `W3 = 11.13-11.53 mag`.
- **Honest Status:** Because those 5 quiet faint-W3 M-dwarfs (and 1 `POSSIBLE` star) have not yet been imaged at sub-arcsecond mid-IR resolution (e.g., JWST/MIRI or deep optical/radio cross-matching) and no completeness function $\epsilon_i$ was calibrated across `W3`, **we do not claim a completeness-calibrated 100-pc Dyson-sphere occurrence upper limit**. They are staged in `results/prong2_dyson_hephaistos_results.json` as clean archival targets for sub-arcsecond follow-up.

---

## 4. Reproducibility & Verification

- **Static Code Verification:** Recursive AST check verified `ast.Assert == 0` across all 5 Python modules (`tap_client.py`, `prong1_seti_ellipsoid.py`, `prong2_dyson_hephaistos_audit.py`, `prong2b_100pc_scan.py`, `make_charts.py`).
- **Independent Adversarial Audit:** Full referee report preserved verbatim at `results/codex_redteam_audit.md` (`GPT-6.3 Astra`, high reasoning effort).
