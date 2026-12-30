# NASA X-Ray Timing Audit: Independent Confirmation of 4 Skydex AMXP Candidates (Including the Record 647.69 Hz MAXI J1807+132) & Blind 100-1200 Hz Search of 8 NICER Neutron-Star LMXBs

**Date:** 2026-12-30  
**Author:** Ricardo Pinho, PhD (independent zero-shared-code re-analysis & archival search)  
**Data Sources:** Public NASA HEASARC NICER XTI and RXTE PCA archives (`nasa-heasarc.s3.amazonaws.com` / `heasarc.gsfc.nasa.gov`)

---

## Executive Summary

We executed a two-part, zero-shared-code X-ray timing investigation using raw public NASA HEASARC event and spacecraft orbit FITS files:

1. **Part 1 (Independent Zero-Shared-Code Verification of Hendrik's `@ginandstocks` 4 Skydex AMXP Submissions):** **4/4 ASTROPHYSICAL PULSATIONS INDEPENDENTLY REPRODUCED** on the public NASA archival data (2/2 with unambiguous counterpart localization: MAXI J1807+132 and MXB 1658-298; 2/2 with probable source association inside RXTE PCA's non-imaging 1 deg FoV: SAX J1753.5-2349 and SAX J1747.0-2853). All statistical significances below are reported as **exact one-sided Gaussian-equivalent sigma** computed directly from the $\chi^2$ survival function (`norm.isf(chi2.sf(...))`), avoiding the upward bias of moment-based chi-square z-scores:
   - **MAXI J1807+132 (647.68721 Hz, NICER 2023):** **INDEPENDENTLY CONFIRMED** at **28.29 sigma** single-trial (**27.30 sigma** post-trials after a conservative $10^{12}$ trials budget covering $1.1 \times 10^6$ 1 mHz bins across 100-1200 Hz $\times 10^6$ orbital-template/source trials; summed Leahy $Z^2_1 = 1979.15$ across 247 segments vs. Poisson expectation $494.0 \pm 31.4$, $\log_{10} p_{\text{single}} = -175.7$, $\log_{10} p_{\text{global}} = -163.7$). Independent orbital fitting of 40 un-demodulated raw segments recovers $f_0 = 647.68712 \pm 0.00014$ Hz, $P_{\text{orb}} = 7645.04 \pm 0.17$ s (2.1236 hr), and $a\sin i = 34.87 \pm 0.34$ lt-ms (residual RMS 0.77 mHz), matching Hendrik's ephemeris within 1 sigma on $(f_0, P_{\text{orb}}, a\sin i)$ and within 54 s (~2.2 sigma on our coarse segment-peak fit) on $T_{\text{asc}} = \text{MJD } 60133.05992$ vs. $60133.05930$. The fractional RMS rises monotonically with energy from 0.61% (0.5-1.5 keV) to 2.17% (6-10 keV), the textbook Comptonized AMXP signature. Although NICER is a non-imaging concentrator (~3-5 arcmin FoV), the 2.1236 hr X-ray orbital period matches the published 2.129 +/- 0.004 hr optical modulation of the Gaia counterpart, securely anchoring the counterpart identification and resolving the optical period as the true orbital period rather than half of a 4.258 hr ellipsoidal period. At 647.69 Hz, MAXI J1807+132 beats IGR J00291+5934 (599 Hz) as the fastest known accreting millisecond X-ray pulsar.
   - **MXB 1658-298 (567.93340 Hz, RXTE PCA Layer 1, 2001):** **INDEPENDENTLY CONFIRMED** at **9.34 sigma** single-trial ($Z^2_1 = 93.52$, $\log_{10} p = -20.3$; 2nd harmonic $Z^2_1(2f) = 22.59$) in `60048-04-01-00` using an independently measured Layer-1 eclipse midpoint ($T_{\text{ecl}} = \text{MJD } 52131.469062$). Crucially, the pulsation is **undetected during the X-ray eclipse** ($Z^2_1 = 0.71$ in 32,272 in-eclipse counts), collapses to noise on the anti-phase orbit (max $15.69$ across 601 trial frequencies in $\pm 30$ mHz, Bonferroni $p = 0.235$), and repeats at the exact same frequency in `60048-04-02-00` ($Z^2_1 = 27.92$ at 567.93340 Hz) and 3.5 months earlier in `60048-02-01-00` ($Z^2_1 = 32.30$ at 567.93320 Hz).
   - **SAX J1753.5-2349 (431.70077 Hz, RXTE PCA, Mar 2010):** **INDEPENDENTLY CONFIRMED** at **21.55 sigma** single-trial (fundamental + 2nd harmonic summed power $Z^2_1(f) + Z^2_1(2f) = 400.7 + 402.9 = 803.6$ across 29 segments vs. noise $116$, $\log_{10} p = -102.6$). Collapses to noise without orbital demodulation ($109.1$) or on the anti-phase orbit ($104.4$), and decisively beats the RXTE satellite orbital period control ($P_{\text{RXTE}} = 5642.3$ s reaches max $320.4$ vs. $803.6$ at $5655.35$ s). **Localization caveat:** RXTE PCA is non-imaging (1 deg FWHM), so association with SAX J1753.5-2349 remains probable pending imaging confirmation.
   - **SAX J1747.0-2853 (329.06355 Hz, RXTE PCA, Oct 2007):** **INDEPENDENTLY CONFIRMED** coherently across 3 OBSIDs (12.51M photons) at **12.35 sigma** single-trial ($Z^2_1 = 159.3$, $\log_{10} p = -34.6$). Collapses to noise without orbital demodulation (max $16.8$ across 601 trial frequencies) and on the anti-phase orbit (max $17.3$ across 601 trial frequencies). **Localization caveat:** RXTE PCA's 1 deg FoV near the crowded Galactic Center leaves the source identification probable rather than final.

2. **Part 2 (Blind 100-1200 Hz Acceleration Search Across 8 Public NASA NICER NS-LMXBs):** Across **41.57 million photons** and **67.84 ks** of burst-free exposure (265 coherent 256 s segments) on 8 bright neutron-star LMXBs (5 known thermonuclear burst-oscillation sources and 3 bright persistent atoll/ultracompact sources not among known AMXPs or Hendrik's targets), we find **0 new persistent AMXP detections** ($p_{\text{global}} < 0.001$). Every target is consistent with pure Poisson noise, yielding exact Groth (1975, ApJS 29, 285) noncentral $\chi^2$ 95% CL fractional RMS upper limits of **1.24%-4.99%** (256 s accelerated, $|z| \le 16$) and **0.28%-1.09%** (idealized un-accelerated semi-coherent stack).

![Diagnostic Figure](figures/amxp_audit_2026_v1.png)

---

## Part 1: Independent Zero-Shared-Code Audit of Hendrik's 4 Skydex AMXPs

### Methodology & Scope
All FITS ingestion, Solar System Barycentric (SSB) correction, orbital demodulation, and Rayleigh ($Z^2_1$) power spectra were written from scratch (`scripts/audit_maxi_j1807_648hz.py` and `scripts/audit_rxte_3targets.py`) without reusing Hendrik's code. Because this audit analyzes the same public NASA archival datasets, it establishes independent software and statistical verification of the archival signals (not new independent telescope observations):
- **Barycentric Correction:** Raw photon `TIME + TIMEZERO` (TT) converted to MJD(TT) via FITS `MJDREFI + MJDREFF`. Earth SSB vector $\vec{r}_\oplus(t)$ computed via `astropy.coordinates.get_body_barycentric('earth', t)` on a 10 s grid (ICRS) and combined with linearly interpolated spacecraft ECI vectors `(X, Y, Z)` from NICER `ni*.orb.gz` or RXTE `FPorbit_*` files. Total TDB time includes both Roemer delay $(\vec{r}_\oplus + \vec{r}_{\text{sc}})\cdot\hat{n}/c$ and Einstein/clock correction $\Delta t_{\text{TT}\to\text{TDB}}$. (Solar Shapiro delay ~10-20 us and mission fine-clock drift are negligible for semi-coherent 256-512 s segments; full phase-connected timing over weeks should use HEASARC `barycorr` with iterative binary emission-time inversion.)
- **Circular Orbital Demodulation:** First-order binary delay $t_{\text{em}} = t_{\text{TDB}} - (a\sin i/c)\sin(2\pi(t_{\text{TDB}} - T_{\text{asc}})/P_{\text{orb}})$.
- **Kill-Tests:** Anti-phase orbit ($T_{\text{asc}} + P_{\text{orb}}/2$), un-demodulated raw comparison, sub/super-harmonics ($f_0/2$, $2f_0$), 60-100 random control frequencies (100-1200 Hz), energy-band dependence, split-epoch persistence, and satellite-orbit period rejection.

### Summary Table (Part 1)

| Target | Instrument & Data | Spin Freq (Hz) | $P_{\text{orb}}$ (s) | $a\sin i$ (lt-ms) | Primary Statistic (Exact Gaussian $\sigma$) | Anti-Phase Control | Control Freqs Max | Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **MAXI J1807+132** | NICER XTI (40 OBSIDs, 11.45M ph) | 647.68721 | 7645.04 | 34.87 | $Z^2_1 = 1979.2$ (**28.29$\sigma$**, $p=10^{-175.7}$) | 498.3 at $f_0$ (noise 494) | 558.8 (100 freqs) | **INDEPENDENTLY CONFIRMED** |
| **MXB 1658-298** | RXTE PCA L1 (3 OBSIDs, 0.40M ph peak) | 567.93340 | 25618.0 | 729.0 | $Z^2_1 = 93.5$ (**9.34$\sigma$**, $2f=22.6$) | 15.7 max/601 (in-ecl: 0.71) | 9.2 (100 freqs) | **INDEPENDENTLY CONFIRMED** |
| **SAX J1753.5-2349** | RXTE PCA (5 OBSIDs, 1.17M ph) | 431.70077 | 5655.35 | 74.1 | $Z^2_1(f)+Z^2_1(2f) = 803.6$ (**21.55$\sigma$**) | 104.4 at $f_0$ (sat: 320.4) | 153.1 (60 freqs) | **INDEPENDENTLY CONFIRMED*** |
| **SAX J1747.0-2853** | RXTE PCA (3 OBSIDs, 12.51M ph) | 329.06355 | 9958.8 | 207.8 | $Z^2_1 = 159.3$ (**12.35$\sigma$**, coherent) | 17.3 max/601 (raw: 16.8) | 8.4 (60 freqs) | **INDEPENDENTLY CONFIRMED*** |

*\*Non-imaging RXTE PCA (1 deg FWHM) confirms the astrophysical binary AMXP pulsation in the pointed field; imaging X-ray follow-up (Chandra/XMM/Swift-XRT + NICER) during a future outburst is needed for 100% spatial association.*

### Deep-Dive Diagnostics for MAXI J1807+132 (647.69 Hz Record Holder)
- **Independent Orbital Fit (40 un-demodulated segments with raw $Z^2_1 \ge 18$):**
  - $f_0 = 647.687120 \pm 0.000137$ Hz (Hendrik: $647.68721 \pm 0.00002$ Hz; 0.65$\sigma$)
  - $P_{\text{orb}} = 7645.04 \pm 0.17$ s (Hendrik: $7645.09 \pm 0.02$ s; 0.30$\sigma$)
  - $a\sin i = 34.87 \pm 0.34$ lt-ms (Hendrik: $35.11 \pm 0.05$ lt-ms; 0.71$\sigma$)
  - $T_{\text{asc}} = \text{MJD } 60133.05992 \pm 0.00028$ TDB (Hendrik: $60133.05930$; 54 s offset, 2.2$\sigma$ on coarse segment-peak fit); residual RMS = **0.77 mHz**.
- **Energy Dependence (NICER PI bands):**
  - 0.5-1.5 keV: $N = 13.13\text{M}$, $Z^2_1 = 979.9$ (noise 488), **0.61% rms**
  - 1.5-3.0 keV: $N = 3.39\text{M}$, $Z^2_1 = 1338.6$ (noise 460), **1.61% rms**
  - 3.0-6.0 keV: $N = 0.86\text{M}$, $Z^2_1 = 786.4$ (noise 448), **1.99% rms**
  - 6.0-10.0 keV: $N = 0.12\text{M}$, $Z^2_1 = 490.1$ (noise 434), **2.17% rms**
- **Outburst Persistence (228 segments within Days 0-35 of MJD 60133; 19 additional segments fall in pre-MJD-60133 or post-Day-35 tail, total 247):**
  - Days 0-8 (112 segs): $Z^2_1 = 839.9$ vs. noise 224
  - Days 8-14 (57 segs): $Z^2_1 = 650.2$ vs. noise 114
  - Days 14-35 (59 segs): $Z^2_1 = 447.2$ vs. noise 118
  - Individual OBSIDs with $p < 0.01$: **25 / 40**.
- **Harmonics:** $f_0/2 = 495.5$, $2f_0 = 511.8$ (vs. noise $494.0$), consistent with 647.69 Hz being the fundamental spin frequency (though a symmetric two-pole geometry with a suppressed subharmonic cannot be excluded on harmonic power alone).

---

## Part 2: Blind 100-1200 Hz Acceleration Search of 8 Public NICER NS-LMXBs

### Search Configuration & Upper-Limit Method
- **Band:** 100-1200 Hz, $\Delta t = 1/4096$ s ($f_{\text{Nyq}} = 2048$ Hz), $T = 256$ s coherent windows ($2^{20}$ bins, $\Delta f = 3.90625$ mHz), 0.8-10.0 keV (PI 80-1000). Type-I X-ray bursts automatically excised (max 2 s rate $> 5\times$ median).
- **Fourier-Domain Acceleration Search (Ransom et al. 2002):** 17 finite-drift convolution kernels $z = \dot{f} T^2 \in [-16, +16]$ in steps of 2 ($|\dot{f}| \le 2.44 \times 10^{-4}$ Hz/s), plus semi-coherent stacking across all segments and targeted $\pm 5$ Hz checks around known burst-oscillation frequencies.
- **95% CL Upper Limits:** Computed by noncentral $\chi^2$ inversion (Groth 1975, ApJS 29, 285), solving $P(\chi^2_{2M}(\lambda_{95}) > P_{\text{obs}}) = 0.95$ and converting $A_{\text{rms,95}} = \sqrt{\lambda_{95} / N_{\text{phot}}} / 0.976$ (evaluated at the 500 Hz binning response $\text{sinc} = 0.976$; limits are ~13% higher at 1200 Hz where $\text{sinc} = 0.865$, background-uncorrected total-count RMS, idealized for constant-frequency stack and $|\dot{f}| \le 2.44 \times 10^{-4}$ Hz/s accelerated segments assuming negligible template mismatch).

### Results Table (Part 2)

| Target | Known Burst Osc (Hz) | Segments (256 s) | Photons (0.8-10 keV) | Max Accel $P$ ($z$, Freq) | $p_{\text{global}}$ (Accel) | Stack $P / 2M$ ($p_{\text{global}}$) | 95% UL Accel / Stack (RMS %) | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **4U 1636-536** | 581 | 40 | 3,055,045 | 40.6 ($z=-8$, 982.57 Hz) | 0.296 | 150.9 / 80 (0.797) | 2.95% / 0.61% | Null UL |
| **4U 1728-34** | 363 | 40 | 2,785,788 | 40.7 ($z=-16$, 155.28 Hz) | 0.273 | 163.7 / 80 (0.029) | 3.09% / 0.68% | Null UL |
| **4U 1608-52** | 619 | 40 | 1,966,343 | 36.3 ($z=-8$, 432.14 Hz) | 1.000 | 152.4 / 80 (0.560) | 3.51% / 0.77% | Null UL |
| **4U 1702-429** | 329 | 40 | 994,594 | 37.4 ($z=0$, 140.69 Hz) | 1.000 | 152.9 / 80 (0.490) | 4.99% / 1.09% | Null UL |
| **GS 1826-238** | 611 | 40 | 14,470,850 | 40.9 ($z=+16$, 487.41 Hz) | 0.246 | 149.7 / 80 (1.000) | 1.36% / 0.28% | Null UL |
| **4U 1735-44** | none | 40 | 9,102,940 | 35.1 ($z=0$, 805.17 Hz) | 1.000 | 155.8 / 80 (0.237) | 1.61% / 0.36% | Null UL |
| **Ser X-1** | none | 14 | 5,020,733 | 39.0 ($z=+14$, 540.22 Hz) | 0.222 | 77.6 / 28 (0.426) | 1.34% / 0.41% | Null UL |
| **4U 1820-30** | none | 11 | 4,175,881 | 34.8 ($z=-14$, 852.45 Hz) | 1.000 | 67.2 / 22 (0.519) | 1.24% / 0.43% | Null UL |

All 8 targets are consistent with pure Poisson noise after trials-factor correction. No targeted $\pm 5$ Hz excess was detected around the known burst-oscillation frequencies of 4U 1636-536, 4U 1728-34, 4U 1608-52, 4U 1702-429, or GS 1826-238.

---

## Reproducibility & Files
- `scripts/audit_maxi_j1807_648hz.py`: Independent NICER barycentering, orbital fit, and kill-tests for MAXI J1807+132.
- `scripts/audit_rxte_3targets.py`: Independent RXTE PCA barycentering, Layer-1 eclipse timing, and satellite-orbit controls for MXB 1658-298, SAX J1753.5-2349, and SAX J1747.0-2853.
- `scripts/part2_blind_amxp_hunt.py`: Blind 100-1200 Hz acceleration search across 8 NICER NS-LMXBs.
- `scripts/build_summary_and_figure.py`: Generates `results/amxp_audit_summary.json` and `figures/amxp_audit_2026_v1.png`.
