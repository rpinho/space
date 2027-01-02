# COSMIC HUNT #5: Multi-Archive Search for Uncataloged Planet-Shredding White Dwarfs (Gaia DR3 + AllWISE + NEOWISE-R + ZTF DR24)

**Verdict:** **HONEST NULL (0 uncataloged survivors)** with strong positive-control recovery (**3/3** known transiting-debris white dwarfs recovered in targeted checks; **3** known systems blindly recovered in all-sky sweeps) and tight 95% upper limits on uncataloged active optical-dipping debris disks among bright (`G < 18.5`) Northern/Equatorial (`Dec > -28 deg`) white dwarfs.

## 1. Positive Control Verification (Kill Rule: PASS)
Before running any blind sky search, our public archive pipeline (`Gaia DR3` ESA TAP + `IRSA Gator` AllWISE/NEOWISE-R + `IRSA ZTF DR24` light curves) was tested against three benchmark transiting-debris white dwarfs (`01_positive_controls.py`):

| Benchmark System | Gaia DR3 `source_id` | `G` (mag) | `BP-RP` | `M_G` | AllWISE `W1-W2` | ZTF `zg` `red_chi2` / `skew` / `n_dip(>5sig)` | ZTF `zr` `red_chi2` / `skew` / `n_dip(>5sig)` | Recovered? |
|---|---|---:|---:|---:|---:|---|---|---|
| **WD 1145+017** | `3796414192429498880` | 17.15 | -0.17 | 11.33 | +0.489 | `8.75` / `+2.79` / `15` (max dip 0.42 mag) | `5.27` / `+3.33` / `19` (max dip 0.55 mag) | **YES** |
| **ZTF J0139+5245** | `407197396840413696` | 18.44 | +0.19 | 12.19 | faint/unmatched | `3.29` / `+2.71` / `18` (max dip 0.51 mag) | `2.99` / `+3.03` / `20` (max dip 0.58 mag) | **YES** |
| **ZTF J0328-1219** | `5161807767825277184` | 16.62 | +0.29 | 13.43 | +0.290 | `9.93` / `+1.03` / `39` (max dip 0.27 mag) | `10.74` / `+0.90` / `44` (max dip 0.22 mag) | **YES** |

All three positive controls pass our optical dipping selection (`red_chi2 >= 2.2`, `skew >= +0.5`, `n_dip(>5sig) >= 3`, `dip_asymmetry >= 1.2`) across ~7.2-year ZTF DR24 baselines.

## 2. Synthetic Injection-Recovery & Impostor Rejection (`04_injection_recovery.py`)
Executed under `python3 -O` with `ast.Assert == 0` (`injection_recovery.json`):

- **Irregular Debris Transit Recovery (500 trials per grid cell, 350 ZTF epochs, `med_err = 0.025 mag`):**
  - Amplitude `0.25 - 0.60 mag`, duty cycle `4% - 12%`: **100.0% recovery** in all 9 grid cells.
  - Amplitude `0.15 mag`, duty cycle `8% - 12%`: **100.0% recovery** (`62.2%` at `4%` duty cycle).
- **False-Positive Rates (FPR):**
  - Pure Gaussian photometric noise (`N = 2,000` trials): **0.000% (0/2,000)**.
  - Cataclysmic Variable (CV) upward outbursts (`-0.3` to `-2.0 mag`, `N = 500`): **0.000% (0/500)**.
  - ZZ Ceti sinusoidal pulsators (`0.04 - 0.12 mag`, `4 - 22 min` periods, `N = 500`): **0.000% (0/500)**.
- **NEOWISE-R Secular Dust Brightening (10 yr, 20 visits, `N = 500` per slope):**
  - Flat baseline (`0.00 mag/yr`): **0.0% FPR**.
  - Secular brightening `-0.02` to `-0.08 mag/yr`: **100.0% recovery**.

## 3. All-Sky Multi-Archive Sweeps

### Sweep A: All-Sky Gaia DR3 x AllWISE Mid-IR Excess White Dwarfs (`02_gaia_allwise_wd_query.py`, `03_ztf_scan_all_ir_wds.py`)
- **Selection:** `Dec > -28 deg`, `G < 18.5`, `parallax > 1 mas`, `parallax/err > 5`, `RUWE < 1.4`, `BP-RP in [-0.6, 0.65]`, `M_G > 5.0*(BP-RP) + 9.8` (`< 16.5`), AllWISE match `< 2.5"`, `G - W1 > 0.9*(BP-RP) + 0.25`, `W1 - W2 >= 0.25`, clean `cc_flags = '00*'` and point-source `ext_flag = 0`.
- **Sample Size:** `313` clean IR-excess white dwarfs across the full ZTF footprint (`313/313` scanned in ZTF DR24).
- **Raw Dipper Survivors (`6` objects):**
  - **3 KNOWN transiting-debris white dwarfs blindly recovered:**
    1. `Gaia DR3 817461778282929664` = **ZTF J0923+4236** (Guidry et al. 2021; Aungwerojwit et al. 2024): `zg red_chi2 = 31.18`, `skew = +1.51`, `178` dips (`>5sig`) across `139` nights, `max_dip = 0.71 mag`, `W1-W2 = +0.58`.
    2. `Gaia DR3 5161807767825277184` = **ZTF J0328-1219** (Vanderbosch et al. 2021): `zg/zr red_chi2 = 9.93 / 10.74`, `39 / 44` dips (`>5sig`), `W1-W2 = +0.29`, NEOWISE-R `w1_ptp = 0.581 mag` (`red_chi2 = 3.33`).
    3. `Gaia DR3 3796414192429498880` = **WD 1145+017** (Vanderburg et al. 2015): `zg/zr red_chi2 = 8.75 / 5.27`, `15 / 19` dips (`>5sig`), `max_dip = 0.55 mag`, `W1-W2 = +0.49`.
  - **3 Impostors cleanly vetoed by multi-archive & frame-quality forensics (`05_deep_vet_candidates.py`, `06_inspect_candCD_and_borderline.py`):**

| Candidate | Gaia DR3 `source_id` | Coordinates (ICRS) | Raw ZTF Signal | Astrophysical / Instrumental Veto Cause | Status |
|---|---|---|---|---|---|
| `J0219+1236` | `73126873390979072` | `34.9316, +12.6070` | `zg/zr red_chi2 = 11.7/28.1` | **Blended background galaxy / close pair:** ZTF `sharp = +0.25 to +0.32` (extended), Pan-STARRS `iPSF - iKron = +0.651` (extended) + `2.05"` red neighbor (`i=18.54, z=18.69, y=18.37`), AGN-like `W1-W2 = +1.12`. | **VETOED** |
| `J0049+3841` | `367949367212923392` | `12.3002, +38.6915` | `zg red_chi2 = 2.75`, `6` dips | **Single-frame PSF / bad-pixel artifacts:** All 6 `zg` and 4 `zr` dips have anomalous `sharp = -0.14 to -0.73` and `chi = 5.9 to 10.1`; same-night frames return `med_dip = -0.002 mag`. | **VETOED** |
| `J1237-0151` | `3683330284801785344` | `189.2694, -1.8566` | `zg red_chi2 = 2.59`, `3` dips (`0` in `zr`) | **Cloudy / high-airmass shallow frames:** All 3 isolated `zg` points have `limitmag = 18.77 - 18.92` (~2 mag shallower than clear ZTF) and `airmass = 1.40 - 2.56`. | **VETOED** |

### Sweep B: Unbiased High-Variability Gaia DR3 White Dwarfs (No AllWISE Pre-Cut; `07_gaia_highvar_wds.py`, `08_ztf_neowise_highvar_wds.py`)
- Designed to catch **post-2010 planetary disruptions** or AllWISE-faint debris WDs missed by Sweep A.
- **Selection:** `Dec > -28 deg`, `14.0 <= G <= 18.0`, `parallax > 2 mas`, `parallax/err > 10`, `RUWE < 1.3`, `BP-RP in [-0.5, 0.55]`, `M_G > 5.0*(BP-RP) + 10.5`, `phot_g_n_obs > 100`, `gaia_scatter > 0.045` (`N = 72` clean WDs).
- **ZTF DR24 scan with strict quality cuts (`catflags == 0`, `|sharp| < 0.15`, `chi < 3.0`, `limitmag > med + 1.5`):**
  - **1 clean survivor:** `Gaia DR3 5161807767825277184` = **ZTF J0328-1219** (already known).
  - **0 uncataloged survivors.**

## 4. Quantitative Upper Limits & Conclusion
- **Uncataloged active dippers (`>= 0.25 mag`, duty cycle `>= 4%`, 100% completeness) among bright (`G < 18.5`) AllWISE IR-excess WDs (`W1-W2 >= 0.25`) in the ZTF footprint (`Dec > -28 deg`):** `0 / 310` -> **95% Poisson upper limit `< 0.97%`**.
- **Total active transiting-debris occurrence rate among `G < 18.5` AllWISE `W1-W2 >= 0.25` WDs:** `3 / 313 = 0.96%` (`95% Clopper-Pearson CI: [0.20%, 2.78%]`).
- **Uncataloged active dippers among high-Gaia-scatter clean WDs (`G < 18.0`, no AllWISE cut):** `0 / 71` -> **95% Poisson upper limit `< 4.2%`**.
- **Scientific Takeaway:** The bright (`G < 18.5`) Northern/Equatorial sky of AllWISE IR-excess white dwarfs has been thoroughly mined by ZTF-era surveys (`WD 1145+017`, `ZTF J0923+4236`, `ZTF J0328-1219`), leaving zero uncataloged bright (`G < 18.5`) IR-excess dippers above `0.25 mag`. Future discoveries in this class will require either (a) fainter targets (`18.5 < G < 20.5`, matching `ZTF J0139+5245` and upcoming Rubin/LSST depth) or (b) Southern-hemisphere (`Dec < -28 deg`) Atlas/TESS/LSST optical coverage paired with unWISE/NEOWISE-R forced photometry.

## 5. Reproducible Artifacts (`/tmp/cosmic-hunt-5-wd-debris/`)
- `01_positive_controls.py` -> `positive_controls.json`
- `02_gaia_allwise_wd_query.py` -> `gaia_allwise_wd_excess.csv`
- `03_ztf_scan_all_ir_wds.py` -> `ztf_scanned_ir_wds.csv`, `ztf_ir_dipper_candidates.csv`
- `04_injection_recovery.py` -> `injection_recovery.json`
- `05_deep_vet_candidates.py` -> `candidate_deep_vet.json`
- `06_inspect_candCD_and_borderline.py`
- `07_gaia_highvar_wds.py` -> `gaia_highvar_wds.csv`
- `08_ztf_neowise_highvar_wds.py` -> `ztf_scanned_highvar_wds.csv`, `highvar_dippers_neowise.json`
