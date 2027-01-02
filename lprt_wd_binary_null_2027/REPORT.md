# COSMIC HUNT #7: Multi-Archive Search for Long-Period Radio Transients (LPRTs) and Radio-Active WD/M-Dwarf Binaries

## Executive Verdict: HONEST NULL (with 95% CL Upper Limit + 2 Low-Significance LoTSS DR3 Follow-Up Targets)

Across three independent multi-archive radio + optical/astrometric cross-matching channels covering **221 all-southern-sky RACS-low2 Stokes V circularly polarized sources**, **6,635 clean northern Gaia DR3 white dwarfs and WD-MS bridge stars (`d < 100 pc`)**, and **9,848 northern Gaia DR3 confirmed non-single-star (`non_single_star > 0`) low-mass binaries (`M_G > 8`, `d < 300 pc`)** cross-matched against **LoTSS DR3 (144 MHz, 88% of northern sky)**, **LoTSS DR2**, **RACS-low1/low2/mid**, **MAST TIC v8.2**, **Pan-STARRS DR2**, and **ZTF DR24**, we find **zero uncataloged, high-significance (`> 5 sigma`) LPRT or radio-pulsing WD/M-dwarf binary discoveries**.

We establish a clean **95% CL upper limit** on the local (`d < 100 pc`) 144 MHz radio-loud (`S_144MHz > 0.5 mJy`) white-dwarf / WD-MS bridge LPRT fraction of **`f_LPRT < 0.0513%`** (less than 1 in 1,949) and local space density **`rho_LPRT < 1.63e-6 pc^-3`** (consistent with the `arXiv:2604.18688` population lower limit of `> 1e-8 pc^-3`).

---

## 1. Positive Control Verification (Kill Rule: PASS)

Before scanning for new candidates, we verified end-to-end catalog recovery on known WD pulsars and LPRTs:
1. **`AR Sco`** (WD + M5V pulsar, 1.97 min spin, 3.56 hr orbit): Recovered in CASDA `AS110.racs_low2_v02` (`RACS_1618-25_4256`, `peak_flux = 2.215 mJy`, `total_flux = 2.491 mJy`) and in ESA `gaiadr4.gaia_source` (`source_id = 6050296829033196032`, `ref_epoch = 2017.5`, `d = 117.7 pc`, `G = 15.05`, `BP-RP = 1.33`, `M_G = 9.70`, `RUWE = 1.33`).
2. **`ILT J1101+5521`** (LPRT WD + M4.5V binary, 125.5 min period): Recovered in ASTRON VO `lotss_dr3.main_sources` (`ILTJ110150.50+552119.8`, `peak_flux = 0.376 mJy/beam`, `total_flux = 0.543 mJy`, `isl_rms = 0.032 mJy/beam`, `SNR = 11.8`).
3. **RACS-low2 Stokes V Benchmarks (`AS110.racs_low2_v_v01`)**: Recovered known circularly polarized variable/pulsing sources including `UV Ceti` (`+9.31 sigma`), `PSR B0950+08` (`-6.50 sigma`), `PSR B1133+16` (`-10.58 sigma`), `UX Ari` (`-8.46 sigma`), `CF Tuc` (`+7.78 sigma`), and `PSR J0523-7125` (`+6.79 sigma`).

---

## 2. Channel-by-Channel Results and Astrophysical Impostor Vetoes

### Channel 1: All 221 RACS-low2 Stokes V Circularly Polarized Sources (`AS110.racs_low2_v_v01`)
- **Method:** Downloaded all 221 Stokes V detections from CASDA, joined against RACS-low2 Stokes I (2022-2023), RACS-low1 (2019-2020), and RACS-mid (2020-2022) to isolate high circular polarization (`|V|/I >= 20%`) and transient or `> 5 sigma` multi-epoch variability (`52` sources, including `37` absent in both RACS-low1 and RACS-mid). Cross-matched all 52 against MAST TIC v8.2 with J2000.0 -> 2022.5 proper-motion propagation, then ran ZTF DR24 Lomb-Scargle periodograms (`5 min - 6 hr` and `6 hr - 5 d`, masking sidereal-day harmonics) and LoTSS DR3 checks on all 30 northern/equatorial (`Dec > -28 deg`) compact/M-dwarf/unmatched targets.
- **Prior-Art & Impostor Vetoes:**
  - Literature check confirmed that the 221-source `AS110.racs_low2_v_v01` catalog was already published and classified by Duchesne, Rose, Murphy, Driessen, Pritchard et al. (June 2026, PASA, RACS VIII: 61 radio stars, 85 pulsars, 43 AGN/leakage, 1 unassociated).
  - Detailed flare-clipped multi-band (`zg` vs `zr`) ZTF periodogram checks eliminated every apparent short-period optical signal as ordinary flaring dMe starspot rotation or small-N flare aliasing:
    - `RACS-LOW2 J110309.6+363908` (`d = 22.8 pc`): 2.056 d (`49.35 hr`, `FAP = 1.05e-84`) starspot rotation.
    - `RACS-LOW2 J084028.3+182356` (`d = 13.6 pc`, M6/7): 6/28 `zg` points are flare outliers; clipping shifts period from 72.97 min to 118.69 min (small-N flare alias).
    - `RACS-LOW2 J192649.6+164257` (`d = 20.9 pc`): discordant `zg` (`22.45 hr`) vs `zr` (`5.79 hr`) periods after clipping 47 flare outliers.
    - `RACS-LOW2 J150939.1-133213` (`d = 52.6 pc`): discordant `zg` (`4.59 hr`, `FAP = 0.034`) vs `zr` (`1.77 hr`, `FAP = 2.48e-4`).
- **Channel 1 Verdict:** 0 uncataloged LPRTs / WD+M-dwarf binaries.

### Channel 2: 6,635 Clean Northern Gaia DR3 White Dwarfs & WD-MS Bridge Stars (`d < 100 pc`) x LoTSS DR3 (144 MHz)
- **Method:** Queried ESA Gaia DR3 (`parallax > 10 mas`, `plx/err > 10`, `G < 19.5`, `BP-RP < 2.2`, `M_G > 9.0`, `M_G > 3*(BP-RP) + 5.0`, covering pure WDs and the `AR Sco` WD-MS bridge locus), propagated proper motions to epoch 2020.0, and cross-matched server-side via ASTRON VO `TAP_UPLOAD` against `lotss_dr3.main_sources`.
- **Results:** 3 matches within `2.0"` at `SNR >= 5` vs **4.60 expected** from 100,000-trial Monte Carlo Poisson chance alignment (`P_MC(>=3) = 0.8362`).
  - `ILTJ135409.51+012038.0` (`sep = 1.348"`): Vetoed as resolved background radio galaxy (`dc_maj = 12.75"`).
  - `ILTJ022633.52+645921.9` (`sep = 1.786"`): Vetoed as multi-component extended radio galaxy (`s_code = M`, `dc_maj = 7.22"`).
  - `ILTJ001306.17+373402.9` (`Gaia DR3 2877506527862323200`, `sep = 1.710"`, `RUWE = 6.97`): Vetoed as non-variable steady source; detected in LoTSS DR2 at `0.651 +/- 0.107 mJy` (`dc_maj = 6.58"`) vs DR3 `0.605 mJy` (`0.4 sigma`), with completely flat ZTF photometry (`N = 2,051`, `zr std = 0.019 mag`, no periodicity).
- **95% CL Upper Limit (`N_eff = 5,839` WDs/bridge stars inside the 88% northern LoTSS DR3 footprint):**
  - `f_LPRT < 0.0513%` (less than 1 in 1,949).
  - `rho_LPRT (S_144MHz > 0.5 mJy, d < 100 pc) < 1.63e-6 pc^-3`.

### Channel 3: 9,848 Northern Gaia DR3 Confirmed NSS Binaries (`non_single_star > 0`, `M_G > 8`, `d < 300 pc`) x LoTSS DR3 (144 MHz)
- **Method:** Propagated all 9,848 northern Gaia DR3 astrometric/spectroscopic binaries (`M_G > 8`, `d < 300 pc`) to epoch 2020.0 and cross-matched server-side against `lotss_dr3.main_sources`.
- **Results:** Yielded 3 sub-arcsecond (`< 0.82"`) matches (zero extended background galaxies in Pan-STARRS DR2 within `5.4"`, `i_psf - i_kron ~ -0.05`):
  1. `ILTJ010336.87+363716.0` (`Gaia DR3 363590357659847296`, `sep = 0.287"`, `SNR = 17.8`, `d = 92.7 pc`, `RUWE = 6.54`): Vetoed as steady slightly extended source (`dc_maj = 3.5"`, LoTSS DR2 `1.584 mJy` vs DR3 `1.573 mJy`, flat ZTF `N = 3,893`, `zr std = 0.020 mag`, only 1-day sidereal alias).
  2. `ILTJ171742.84+501019.8` (`Gaia DR3 1414401454345851904`, `sep = 0.769"`, `dc_maj = 0.0"`, `peak = 0.666 mJy`, `SNR = 7.8`, `d = 78.2 pc`, `P_orb = 819 d`): New LoTSS DR3 sky area (`n_dr2 = 0`), flat ZTF (`N = 3,601`, `zr std = 0.011 mag`).
  3. `ILTJ153450.53+180004.9` (`Gaia DR3 1209432042883668480`, `sep = 0.818"`, `dc_maj = 0.0"`, `peak = 0.429 mJy`, `SNR = 5.4`, `d = 17.09 pc`, `M_G = 12.72`, `BP-RP = 3.36`, `RUWE = 2.56`): New LoTSS DR3 sky area (`n_dr2 = 0`), absent in RACS-low2/RACS-mid, no coherent multi-band ZTF periodicity (`FAP > 7e-3`, discordant across `zg/zr/zi`).
- **Statistical Assessment:** 100,000-trial MC Poisson chance alignment for compact LoTSS DR3 sources (`~320 / deg^2`) within `r <= 0.82"` over 9,848 stars predicts `0.514` background hits (`P_MC(>=2) = 0.0951`). Without a second 144 MHz epoch or Stokes V confirmation, `ILTJ171742.84+501019.8` and `ILTJ153450.53+180004.9` do not clear a `> 5 sigma` discovery threshold and are logged strictly as low-significance follow-up targets (plausible background alignments or quiescent ECMI M-dwarf binaries).

---

## 3. Reproducible Artifacts in `/tmp/cosmic-hunt-7-lprt/`
- `racs_low2_v.csv`: All 221 RACS-low2 Stokes V sources from CASDA.
- `channel1b_racsv_multiepoch.py` & `channel1_racsv_multiepoch.csv`: Multi-epoch RACS-low1/low2/mid join.
- `match_52_mast_tic.py` & `channel1_52_stokesv_tic.csv`: MAST TIC v8.2 PM-aligned cross-match of the 52 transient/variable Stokes V sources.
- `ztf_period_scan_stokesv.py` & `channel1_stokesv_ztf_period_scan.csv`: ZTF DR24 Lomb-Scargle periodogram scan (`5 min - 6 hr` & `6 hr - 5 d`).
- `gaia3_allsky_wd_bridge_100pc.csv`, `channel2_crossmatch_lotss_racs.py`, `channel2_lotss_dr3_wd_hits.csv`: Channel 2 WD/bridge x LoTSS DR3 cross-match.
- `gaia3_nss_faint_300pc.csv`, `channel3_nss_lotss_dr3.py`, `channel3_nss_lotss_dr3_hits.csv`: Channel 3 NSS binary x LoTSS DR3 cross-match.
- `final_vet_and_mc.py`: Flare-clipped ZTF multi-band vetting + 100,000-trial MC Poisson & 95% CL upper-limit computation.
