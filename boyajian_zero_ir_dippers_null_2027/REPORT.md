# Cosmic Hunt #3: Boyajian-Class Zero-IR-Excess Anomalous Dippers & Exoring/Exomoon Transit Anomalies

**Verdict:** **HONEST NULL (`0` surviving uncataloged Boyajian-class zero-IR-excess dippers or exoring/exomoon anomalies)** across `19,253` mined ASAS-SN variable stars (`261` main-sequence, zero-IR-excess stars vetted with full ZTF DR24 or TESS light curves). Every apparent deep (`> 5%`) dipper in the vetted sample was cleanly resolved as either a PSF/centroid-shift blend artifact or a periodic (often eccentric, long-period, or 1-day-aliased) detached eclipsing binary missed by ASAS-SN's automated periodogram.

## 1. Search Scope & Multi-Archive Pipeline

We mined the **ASAS-SN Variable Stars Database** (`VAR`, `YSO`, `GCAS`, `EA`, `L`, `RCB`, `ROT`, `SR`) across two waves (`V = 8.5 - 16.5`, `amplitude >= 0.06 - 0.10 mag`, `parallax_over_error >= 10`), cross-filtered on **Gaia EDR3/DR3** + **AllWISE**, and downloaded full time-series photometry from **IRSA ZTF DR24** (`zg`, `zr`, `zi`) and **MAST TESS** (`SPOC`, `TESS-SPOC`, `QLP` FITS light curves):

| Stage | Count | Selection / Veto Criterion |
|---|---:|---|
| Unique ASAS-SN variable stars queried | `19,253` | Wave 1 faint (`10,876`) + Wave 1 bright (`2,257`) + Wave 2 expanded (`6,120`) |
| Main-Sequence + Zero-IR-Excess + Aperiodic/Long-P | `376` | Gaia MS/subgiant CMD (`RUWE < 1.5`, `plx/err >= 10`), AllWISE `W1-W2 in [-0.15, 0.20]`, `W1-W3 < 0.30` (or clean W3 non-detection), `W1-W4 < 0.50`, `P = None` or `P > 15-20 d` |
| Vetted with full light curves | `261` | `115` ZTF DR24 multi-band (`N >= 40`, `catflags == 0`) + `146` MAST TESS FITS LCs |
| Apparent deep (`> 5%`) skewed dippers investigated | `31` | `19` ZTF PSF/centroid-shift artifacts + `12` detached/eccentric/aliased eclipsing binaries |
| **Surviving uncataloged Boyajian-class / exoring anomalies** | **`0`** | **Honest null** |

## 2. Resolved Astrophysical & Instrumental False Positives

Every deep dipper candidate that passed the Gaia MS + AllWISE zero-IR-excess cuts was decisively explained by pixel/centroid vetting or multi-sector/multi-year periodicity analysis:

### A. Instrumental / PSF-Blend Artifacts (ZTF DR24)
- **ASASSN-V J063853.22+274858.9 (`TIC 101450747`)**: Apparent `1.72 mag` (`zg`) and `2.13 mag` (`zr`) dips (`skew = +5.27`, `N_dip5 = 93/0`), killed by extreme centroid-magnitude correlation `corr(mag, RA) = -0.929`, `centroid_shift = 0.27"`, and `corr(mag, chi) = +0.586` (PSF blend/bad-column drift near a 3.8" offset source).
- **ASASSN-V J224050.05+481456.2 (`TIC 420194745`)**: Apparent `0.11 mag` `zr` dips (`skew = +2.79`, `N_dip5 = 10/0`), killed by `PSF chi = 3.58 - 5.15` and `sharp = +0.20..+0.61` on every dip epoch (`corr(mag, chi) = +0.464`).
- 17 additional ZTF stars vetoed by `CENTROID_BLEND` (`shift > 0.15"` or `|corr(mag, RA/Dec)| > 0.45`) or `PSF_ARTIFACT` (`|corr(mag, chi/limitmag)| > 0.45`).

### B. Detached, Eccentric, Long-Period, or Aliased Eclipsing Binaries (Missed by ASAS-SN)
| ASAS-SN Designation | TIC ID | `V` | `M_G` | `W1-W3` | Survey | Dip Depth | Resolved Period & Nature |
|---|---|---:|---:|---:|---|---:|---|
| `ASASSN-V J045852.37+401127.0` | `TIC 121375824` | 13.23 | 5.48 | +0.12 | ZTF DR24 | 0.37 mag | `P = 1.005 d` / `2.010 d` detached EB (1-day sidereal alias) |
| `ASASSN-V J070941.34-052410.4` | `TIC 4927724` | 13.32 | 4.30 | UL | ZTF DR24 | 0.53 mag | `P = 2.03202 d` detached EB (`phase_RMS = 0.0214`, 5.5 yr) |
| `ASASSN-V J073327.60-134901.0` | `TIC 259072365` | 13.86 | 2.79 | UL | ZTF DR24 | 0.48 mag | `P = 2.36336 d` detached EB (`phase_RMS = 0.0277`, 6.5 yr) |
| `ASASSN-V J075754.61-630401.3` | `TIC 372911013` | 11.41 | 2.94 | -0.01 | TESS | 17.3% | `P = 8.187 d` detached EB (17% pri, 3.5% sec at ph 0.5) |
| `ASASSN-V J173320.91-514426.8` | `TIC 303375163` | 11.82 | 0.88 | -0.04 | TESS | 40.8% | `P = 3.41 d` detached EB (40.6% pri, 29.4% sec) |
| `ASASSN-V J232025.64-192505.5` | `TIC 9057422` | 11.81 | 5.43 | +0.07 | TESS | 26.3% | `P = 2.276 d` detached EB (25.8% pri, 4.1% sec) |
| `ASASSN-V J104920.03+023428.0` | `TIC 281707644` | 10.80 | 4.41 | -0.01 | TESS | 47.8% | `P = 8.0285 d` **eccentric** EB (47.5% pri, 39.5% sec at ph 0.416) |
| `ASASSN-V J155600.90-515336.0` | `TIC 289691552` | 10.17 | 2.68 | -0.21 | TESS | 15.3% | `P = 22.009 d` long-period detached EB (5 TESS sectors) |
| `ASASSN-V J094435.82-555034.9` | `TIC 442458019` | 12.53 | 3.94 | -0.09 | TESS | 28.2% | `P = 24.77 d` long-period detached EB (4 TESS sectors) |
| `ASASSN-V J103339.34-545238.5` | `TIC 457864064` | 10.58 | 1.06 | +0.01 | TESS | 33.5% | `P = 76.3225 d` **long-period eccentric** EB (33.5% pri, 18.3% sec, sep 25.83 d) |
| `ASASSN-V J030827.49+182146.7` | `TIC 113799193` | 12.07 | 3.91 | -0.11 | TESS | 43.2% | `P = 4.618 d` detached EB (42.5% pri, 31.5% sec) |
| `ASASSN-V J174102.13-484904.1` | `TIC 96759867` | 12.49 | 4.18 | +0.18 | TESS | 62.2% | `P = 0.3594 d` short-period eclipsing binary / CV |

## 3. Synthetic Injection-Recovery & 100k Monte Carlo Upper Limit

Validated via `python3 -O /tmp/cosmic-hunt-3-dippers/injection_recovery_mc.py` (`ast.Assert == 0`):
- **Synthetic Boyajian-class dipper recovery** (asymmetric fast-ingress/slow-egress dips injected into realistic ZTF 6.5-yr and TESS 25-d cadences, `1,000` trials per depth):
  - **TESS**: `100.0%` at `5%`, `10%`, `20%`, and `40%` dip depths.
  - **ZTF DR24**: `0.0%` at `5%`, `22.9%` at `10%`, `50.5%` at `20%`, `64.4%` at `40%`.
- **Null false-alarm rate** (`10,000` pure-noise trials): `0.0000` (ZTF) and `0.0000` (TESS).
- **95% CL Poisson upper limit** (at `20%` dip depth, `N_eff = 204.07` across `261` vetted light curves): **`f_95 < 1.47%`** among dust-free main-sequence ASAS-SN variables (`100,000`-trial MC check: `P(k=0 | f_95) = 0.0501`).

## 4. Reproducible Artifacts (`/tmp/cosmic-hunt-3-dippers/`)
- `deep_hunt.py`: Wave 1 ASAS-SN server-filtered sweep + ZTF DR24 multi-band + centroid/PSF/LS vetting.
- `recover_and_bright.py` & `vet_bright_tess.py`: Wider-cone ZTF recovery + bright (`V = 8.5 - 12.0`) MAST TESS pure-Python FITS vetting.
- `wave2_hunt.py`: Wave 2 expanded ASAS-SN (`asassn_discov_only=false`) + ZTF + TESS vetting.
- `injection_recovery_mc.py`: Synthetic injection-recovery + 100k MC Poisson upper-limit validation (`python3 -O`, `ast.Assert == 0`).
- `deep_hunt_results.json`, `bright_tess_vetted.json`, `wave2_results.json`, `wave2_tess_remaining.json`, `injection_recovery_mc.json`: Full machine-readable vetting outputs.
