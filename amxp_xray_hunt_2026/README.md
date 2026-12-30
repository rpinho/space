# NASA X-Ray Timing Audit: 4 Skydex AMXP Confirmations & 8-Source NICER Blind Hunt

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25773560.svg)](https://doi.org/10.5281/zenodo.25773560)

Independent zero-shared-code verification of four accreting millisecond X-ray pulsar (AMXP) candidates from public NASA HEASARC NICER and RXTE FITS archives, plus a blind 100-1200 Hz Fourier-domain acceleration search across 8 bright NICER neutron-star LMXBs (41.57M photons, 67.84 ks).

## Key Results

- **MAXI J1807+132 (647.68721 Hz, NICER 2023, 40 OBSIDs):** Independently confirmed at **28.29 sigma** exact one-sided Gaussian (**27.30 sigma** post-$10^{12}$-trials; $Z^2_1 = 1979.15$ vs. noise $494.0 \pm 31.4$). Beats IGR J00291+5934 (599 Hz) as the fastest known AMXP. Independent orbital fit to 40 raw segments recovers $P_{\text{orb}} = 7645.04 \pm 0.17$ s (2.1236 hr) and $a\sin i = 34.87 \pm 0.34$ lt-ms (RMS 0.77 mHz), matching the published 2.129 hr optical modulation.
- **MXB 1658-298 (567.93340 Hz, RXTE PCA Layer 1):** Independently confirmed at **9.34 sigma** ($Z^2_1 = 93.52$, 2nd harmonic $22.59$); undetected during X-ray eclipse ($Z^2_1 = 0.71$); repeats across 3 OBSIDs spanning 3.5 months.
- **SAX J1753.5-2349 (431.70077 Hz, RXTE PCA):** Independently confirmed at **21.55 sigma** ($Z^2_1(f)+Z^2_1(2f) = 803.6$ vs. noise $116$), decisively beating the RXTE 5642.3 s satellite-orbit control (max $320.4$). Probable source association within RXTE's non-imaging 1 deg FoV.
- **SAX J1747.0-2853 (329.06355 Hz, RXTE PCA):** Independently confirmed coherently at **12.35 sigma** ($Z^2_1 = 159.3$, 12.51M photons). Probable source association within RXTE's non-imaging 1 deg FoV.
- **Part 2 Blind Search (8 NICER NS-LMXBs):** 0 new detections across 4U 1636-536, 4U 1728-34, 4U 1608-52, 4U 1702-429, GS 1826-238, 4U 1735-44, Ser X-1, and 4U 1820-30, with noncentral $\chi^2$ 95% CL upper limits of 1.24%-4.99% (accelerated) and 0.28%-1.09% (stack) at 500 Hz binning response.

See [REPORT.md](REPORT.md) and [results/amxp_audit_summary.json](results/amxp_audit_summary.json) for full details and reproduction instructions.

![Diagnostic Figure](figures/amxp_audit_2026_v1.png)
