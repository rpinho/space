# TIC 320785801 | RED TEAM | CONDITIONAL

**The signal itself is in doubt.** An extraction or background artifact is the strongest kill hypothesis. No specific false positive is proven. Withhold planet status and the 2.27 Earth-radius claim.

### 1. Independent pixel test

The dossier reports 529.5 ppm detrended versus 213.5 ppm SAP, with 14/19 positive events.

I fitted the dossier trapezoid plus a local linear baseline to 12 events with ≥90% coverage in transit and on both flanks, using identical good cadences and QLP timestamps.

| Extraction | Mean depth ± event SEM |
|---|---:|
| QLP DET | 431 ± 149 ppm |
| Independent 1.8-pixel aperture | −11 ± 164 ppm |
| Same aperture, quadratic baseline | 69 ± 117 ppm |

Injecting a 629.6 ppm target PRF transit before extraction increased the linear fit by **634 ppm**.

At BTJD 4179.8177, QLP gives a 1,356 ppm dip while the independent aperture brightens by 1,289 ppm. Rim background spans 146 to 544 electrons/s/pixel within ±11 hours. Scattered light is plausible. No flagged momentum dump coincides with transit.

The historical BLS S/N of 9.61 reoptimizes phase after a joint period search, so it cannot establish independent recurrence.

### 2. Blended EB and centroid

The dossier incorrectly counts the 0.53″ entry, which is the target itself. Five of nine genuine Gaia neighbors pass its full-flux G-band dilution test.

| Separation | Required eclipse |
|---|---:|
| 13.44″ | 15.39% |
| 17.33″ | 20.80% |
| 25.32″ | 14.65% |
| **28.41″ southwest** | **2.15%** |
| 36.31″ | 87.09% |

Actual TESS throughput and colors matter. The PRF offset (E −7.02 ± 3.06″, N +2.89 ± 4.08″) identifies none conclusively.

### 3. Geometry and prior art

T14 is **5.503 h versus a 3.32 h circular central maximum** for the stated star and planet. Grazing worsens this discrepancy. Eccentricity could rescue it.

T23/T14 = 0.761, odd/even 1.05σ and secondary −0.83σ provide no compelling grazing, EB or harmonic-alias verdict.

No TOI, CTOI, confirmed planet, catalog EB or arXiv/web match surfaced. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=320785801) shows no TOI. TCE coverage remains unverified.

### 4. Decisive test

Obtain two full seeing-limited red-band transit sequences at BTJD 1661.6076 + 8.7135299 N, with flanking baselines, timing margin and ≤100 ppm target depth uncertainty. Monitor all nine neighbors.

- **KILL:** Synchronous neighbor eclipse accounting for the flux loss, or repeated clean nulls excluding the reported transit.
- **CONDITIONAL:** Repeated target-only dips establish localization. Speckle and RVs must still address unresolved binaries.

Prioritize resolved photometry over TESS DDT.

[Saved Red Team brief](court/TIC320785801_red_astra.md)