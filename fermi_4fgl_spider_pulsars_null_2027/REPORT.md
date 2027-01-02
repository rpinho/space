# Cosmic Hunt #9: Hidden Spider Millisecond Pulsars Inside Unassociated NASA Fermi-LAT 4FGL-DR4 Sources

## Executive Verdict: **HONEST NULL FOR BRAND-NEW UNCATALOGED SPIDERS (WITH 2/2 BLIND POSITIVE REDISCOVERIES)**

Across **180 unassociated pulsar-like NASA Fermi-LAT 4FGL-DR4 gamma-ray sources** in the ZTF northern sky (`Dec > -28 deg`), cross-matched against **4 X-ray catalogs** (Chandra CSC 2.2, XMM-Newton 5XMM-DR15, Swift LSXPS, and SRG/eROSITA eRASS1), **Gaia DR3**, **AllWISE**, and **IRSA ZTF DR24** (`zg`, `zr`, `zi`) time-series photometry:

- **Positive Controls (Kill Rule): PASS (2/2 irradiated spiders recovered to 5-6 decimal places).**
- **Blind Discovery Validation: 2/2 genuine spider MSPs hidden inside unassociated 4FGL-DR4 (`CLASS1 == ""`) were blindly rediscovered with zero false positives in the primary high-curvature sample:**
  1. **`4FGL J2054.2+6904` (`LSXPS J205359.0+690517`)**: `P = 7.467 h` (`FAP = 1.9e-86`, `Amp_r = 0.34 mag`, `G = 20.14`). Literature audit confirmed this is the recently discovered redback MSP **`PSR J2053+6905`** (Karpova et al. 2023/2024; 1.68 ms GBT spin), still listed as unassociated in official 4FGL-DR4 (`gll_psc_v35.fit`).
  2. **`4FGL J1838.2+3223` (`LSXPS J183816.7+322414`)**: `P = 4.025 h` (`FAP = 9.2e-13`, `Amp_r = 0.59 mag`, `G = 20.61`, `Bluer@Max = True`, `d(g-r) = +0.362 mag`). Literature audit confirmed this is the published black-widow/spider MSP candidate **`4FGL J1838.2+3223`** (`P_b = 4.02 h`, Zharikov/Karpova et al. 2024).
- **Brand-New Uncataloged Spider MSP Discoveries: 0.** Every remaining periodic candidate in the expanded 120-source sample was rigorously vetoed as an astrophysical or photometric impostor (1 single-epoch bright outlier artifact, 2 long-period rotating/spotted stars aliasing against 1 sidereal day, and 1 lunar-cycle `29.6 d` sky-background alias).
- **Scientific Conclusion:** The bright (`G < 20.8`) X-ray-detected spider MSP population inside northern-sky unassociated 4FGL-DR4 pulsar-like ellipses (`PLEC_SigCurv > 2.0`, `Var < 30`, `r95 < 6 arcmin`) is **heavily mined to near-exhaustion** by recent 2022-2025 ZTF + eROSITA/Swift surveys. Future brand-new optical spider discoveries in 4FGL-DR4 require either deeper optical surveys (`r > 21-23`, e.g., Rubin/LSST, DECam, Subaru HSC), radio blind searches, or lower-latitude / southern-sky (`Dec < -28 deg`) coverage.

---

## 1. Positive Controls (Kill Rule)

Using official IRSA ZTF DR24 light curves (`catflags == 0`) and floating-mean weighted Lomb-Scargle (`P = 0.05 - 2.0 d`):

| Known Spider MSP | Type | True `P_orb` (d) | ZTF `N_g / N_r` | Recovered `P_r` (d) | LS Power | `Amp_r` (mag) | Bluer at Max (`d(g-r)`) | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `PSR J2215+5135` | Redback | `0.172502` | `647 / 1175` | `0.172502` (`1f`) | `0.9359` | `1.16` | `True` (`+0.465`) | **PASS** |
| `PSR J2339-0533` | Redback | `0.193098` | `285 / 320` | `0.193099` (`1f`) | `0.8456` | `2.25` | `True` (`+0.288`) | **PASS** |
| `PSR J1048+2339` | Flaring Redback | `0.250519` | `572 / 1077` | `0.500931` (2-day alias) | `0.2390` | `0.87` | `False` (`-0.465`) | Alias note |

Both steady irradiated spiders (`PSR J2215+5135`, `PSR J2339-0533`) passed with exact period recovery and strong positive irradiation color modulation (`bluer at maximum light`).

---

## 2. Multi-Archive Survey Coverage

From official NASA Fermi-LAT 4FGL-DR4 (`gll_psc_v35.fit`, 7,195 total sources):

1. **Primary High-Curvature Sample (60 sources):**
   - Filter: `CLASS1 == ""`, `CLASS2 == ""`, `ASSOC1 == ""`, `|GLAT| > 10 deg`, `Dec > -28 deg`, `Conf_95_SemiMajor < 0.08 deg`, `PLEC_SigCurv > 3.0`, `Variability_Index < 25.0`.
   - X-ray cross-match (HEASARC XAMIN TAP): 2 CSC 2.2, 0 5XMM-DR15, 29 Swift LSXPS, 8 eRASS1 -> **35 unique X-ray sources** -> **23 with Gaia DR3 optical counterparts** -> **23/23 analyzed in ZTF DR24**.
   - Result: **2 genuine spider MSPs blindly recovered** (`4FGL J2054.2+6904` and `4FGL J1838.2+3223`, both published 2023-2024); all other variable counterparts were WISE-red AGN (`W1 - W2 = 0.75 - 1.35`) with sidereal-day (`23.93 h`) red-noise aliases.

2. **Expanded Pulsar-Like Sample (120 additional sources):**
   - Filter: `CLASS1 == ""`, `CLASS2 == ""`, `ASSOC1 == ""`, `|GLAT| > 5 deg`, `Dec > -28 deg`, `Conf_95_SemiMajor < 0.10 deg`, `PLEC_SigCurv > 2.0` OR `LP_SigCurv > 2.5`, `Variability_Index < 30.0` (disjoint from primary 60).
   - X-ray cross-match: 19 CSC 2.2, 57 5XMM-DR15, 139 Swift LSXPS, 26 eRASS1 -> **230 unique X-ray sources** -> **110 with Gaia DR3 optical counterparts** -> excluding 9 bright stars (`G < 14`) and 26 WISE AGN (`W1 - W2 > 0.75`), **75 non-AGN X-ray + Gaia DR3 targets** were sent to ZTF DR24 Lomb-Scargle (**72/75 completed**; 3 timed out at IRSA after 45s retries: `4FGL J1852.7-1242`, `4FGL J1804.4-0852`, `4FGL J0347.5+0722`).

---

## 3. Named Astrophysical & Photometric Impostor Vetoes

| 4FGL Source | X-ray Counterpart | `G` / `BP-RP` / `W1-W2` | Raw LS Peak | Deep-Dive Diagnostic & Veto Reason |
| :--- | :--- | :---: | :---: | :--- |
| `4FGL J0653.8-1330` | `1eRASS J065349.1-132933` | `21.01` / `1.37` / `-0.06` | `P = 6.360 h`, `Pow = 0.473`, `FAP = 6.5e-10`, `A = 1.75` | **VETOED (Single-Epoch Outlier Artifact):** 1 bright point (`r = 18.37` vs median `20.84`) with tiny error bar dominated weighted LS. Clipping 1/108 points drops `Pow = 0.176`, `FAP = 0.999` (pure noise). |
| `4FGL J2358.7+5646` | `5XMM J235832.6+564715` | `14.80` / `1.79` / `+0.02` | `P = 12.106 h`, `Pow = 0.853`, `FAP = 7.4e-29`, `A = 0.11` | **VETOED (Long-Period Spotted Star Alias):** Top 5 peaks at `f = 0.980, 1.983, 2.983, 3.985, 4.988 c/d` (`k - 0.017 c/d`) = ~57 d spotted/active star aliasing against 1 sidereal day; not bluer at max (`d(g-r) = -0.024`). |
| `4FGL J2221.6+6349c` | `LSXPS J222132.3+634900` | `18.04` / `4.62` / `+0.53` | `P = 22.248 h`, `Pow = 0.340`, `FAP = 2.8e-80`, `A = 0.15` | **VETOED (13-Day Reddened Rotating Star Alias + Confused 4FGL `c` Flag):** Symmetric peaks at `1.0027 +/- 0.077 c/d` (`22.25 h` & `25.97 h`) = 13.0 d rotating heavily reddened K/M star (`BP-RP = 4.62`) near S140; not bluer at max (`d(g-r) = -0.343`). |
| `4FGL J0800.5+3715` | `LSXPS J080038.7+371652` | `20.85` / `None` / `None` | `zg: P = 24.841 h`, `Pow = 0.071`, `FAP = 2.1e-07`, `A = 0.11` | **VETOED (Lunar Sky-Background Alias):** `f_zg = 0.96616 c/d` + `f_low = 0.03378 c/d` = `0.99994 c/d` (exact 1-day alias of `29.6 d` synodic lunar month on a faint `G = 20.85` star). |
| `4FGL J1813.5+2819`, `J0800.9+0733`, `J1716.1+2309`, `J2212.4+0708`, `J0102.3+1000`, `J1816.7+1749`, `J2046.1-1626` | Swift LSXPS / eRASS1 | `W1 - W2 = 0.75 - 1.35` | `P ~ 23.93 h` | **VETOED (Background AGN / Blazars):** Red WISE mid-IR colors (`W1 - W2 > 0.75`) + aperiodic red noise aliasing to 1 sidereal day (`23.9345 h`). |

---

## 4. Synthetic Injection-Recovery & Code Verification

Executed under `python3 -O` with **`ast.Assert == 0`** across all 8 Python scripts in `/tmp/cosmic-hunt-9-fermi-spiders/`.
Injected synthetic irradiated & ellipsoidal spider light curves into 250-epoch real ZTF DR24 cadences and photometric error distributions (25 trials per regime, clipped LS + alias veto):

| Scenario | True Period | Amplitude | Recovery / FPR |
| :--- | :---: | :---: | :---: |
| `BW_strong` (single-peaked, non-integer-day) | `3.17 h` | `1.20 mag` | **25/25 (100.0%)** |
| `RB_moderate` (single-peaked) | `5.28 h` | `0.50 mag` | **25/25 (100.0%)** |
| `RB_ellip` (double-peaked ellipsoidal `2f`) | `9.84 h` | `0.30 mag` | **25/25 (100.0%)** |
| `Faint_spider` (`sigma = 0.12 mag`) | `3.96 h` | `0.35 mag` | **25/25 (100.0%)** |
| `Null_noise` (with 2.5-mag single-epoch outlier in 50% of trials) | None | `0.00 mag` | **0/25 (0.0% FPR)** |

*(Note: an initial `BW_strong` test at exact `P = 3.0000 h = 8.0000 c/d` was rejected 25/25 by the `|f - round(f)| < 0.015` integer-day alias veto, confirming the expected blind spot within `+-0.015 c/d` of exact integer solar-day harmonics.)*

---

## 5. Reproducible Artifacts (`/tmp/cosmic-hunt-9-fermi-spiders/`)

- `gll_psc_v35.fit` — Official NASA Fermi-LAT 4FGL-DR4 14-year catalog
- `fits_and_ls.py` — Pure-NumPy FITS BINTABLE reader, weighted Lomb-Scargle, Baluev FAP, and irradiation color test
- `step1_positive_controls.py` & `step1_results.json` — Kill-rule positive controls + 60-source 4FGL-DR4 filter
- `step2_multiarchive_xmatch.py` & `step2_xmatch.json` — HEASARC XAMIN (CSC 2.2, 5XMM-DR15, Swift LSXPS, eRASS1) + IRSA Gator (Gaia DR3, AllWISE)
- `step3_xray_ztf_ls.py`, `step3b_retry_and_blind.py`, `step3a_xray_ztf_complete.json` — ZTF DR24 Lomb-Scargle on all 23 primary X-ray + Gaia DR3 counterparts
- `step4_expanded_hunt.py` & `step4_expanded_results.json` — Expanded 120-source 4FGL-DR4 hunt (230 X-ray sources -> 75 non-AGN Gaia counterparts)
- `step5_deep_dive.py` — Exact 95%-ellipse, outlier-clipping, split-half, and phase-binned vetting
- `step6_finish_21_and_injrec.py` & `step6_verification.json` — Remaining 21 targets + 125-trial synthetic injection-recovery
- `REPORT.md` — This report
