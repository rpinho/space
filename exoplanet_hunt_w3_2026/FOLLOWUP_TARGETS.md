# Wave 3 Exoplanet Follow-Up Observing Target Sheet

**Program:** Roots Exoplanet Hunt Wave 3 (Circumbinary SAP + QLP Adaptive-BLS Multi-Sector Swarm)
**Date:** 2026-12-28
**Repository:** `rpinho/space/exoplanet_hunt_w3_2026`
**Status:** Unrefereed observing target sheet. No candidate listed below is a confirmed or validated exoplanet.

---

## Summary Table of Surviving Candidates

| Priority | TIC ID | Gaia DR3 ID | RA, Dec (ICRS deg) | `Tmag` / `Vmag` (est) | `P` (d) | `T0` (BTJD) | `T14` (h) | Depth (`DET` / `SAP` / Trap, ppm) | Nearest Viable NEB Neighbor | Adversarial Court Verdict | Primary Recommended Instrument |
|---|---|---|---|---|---:|---:|---:|---|---|---|---|
| **1 (Active Follow-Up)** | `TIC 454591748` | `5874573945896702720` | `226.926958, -61.890119` | `11.333` / `12.041` | `1.7513866` | `4101.88062` | `2.535` | `658` / `743` / `907` | `5.96"` NW (`PA 317.8 deg`, `dG=1.805`, `0.84%` diluted NEB) & `7.10"` NW (`PA 326.7 deg`, `dG=3.443`, `3.80%` diluted NEB) | `CONDITIONAL_CANDIDATE` (Blue: Conditional, Red: Conditional, Blind: Conditional) | **Step 1:** LCOGT 1m Sinistro (`i'`/`z_s`, `<=1.5"` seeing) PSF transit photometry; **Step 2 (if on target):** SOAR HRCam Speckle + recon spectroscopy |
| **2 (Archival-Gate Hold)** | `TIC 320785801` | `6447127789725323136` | `298.569121, -58.949582` | `11.366` / `12.223` | `8.7135299` | `1661.60760` | `5.503` | `530` / `214` / `630` | `13.44"` SE (`dG=5.923`, `15.39%`); brightest `28.41"` SW (`dG=3.785`, `2.15%`) | `CONDITIONAL_CANDIDATE` (Archival-Gate Hold; Blue: Conditional, Red: Conditional, Blind: Conditional) | **Step 0 (No telescope time yet):** Multi-aperture archival pixel re-extraction; **Step 1 (only if passes):** LCOGT 1m Sinistro (`i'`/`z_s`) -> SOAR Speckle |

---

## Target 1: `TIC 454591748` (Priority 1: Ready for Ground-Based Resolved Transit Photometry)

### Coordinates, Identifiers, and Stellar Parameters
- **TIC ID:** `TIC 454591748`
- **Gaia DR3 Source ID:** `5874573945896702720`
- **Coordinates (ICRS J2000):** `RA = 226.926958 deg` (`15h 07m 42.47s`), `Dec = -61.890119 deg` (`-61d 53m 24.4s`)
- **Magnitudes:** `Tmag = 11.333`, `Gaia G = 11.839`, `Vmag (Riello+ 2021 est) = 12.041`, `BP-RP = 0.969`
- **Host Star Properties:** Solar-type G5V dwarf (`Teff = 5615 K`, `log g = 4.445`, `R_* = 0.987 R_sun`, `M_* = 0.99 M_sun`, `parallax = 4.421 mas` / `d ~ 226 pc`, `RUWE = 1.188`)
- **Prior Art:** ExoFOP TOI: `False`; ExoFOP CTOI: `False`; ExoFOP TCE: `False`; NASA Exoplanet Archive: `False`; Prsa EB: `False`; arXiv: `0` hits; nearby Gaia VEB (`36.94"`, `P = 0.2986461 d`) has mismatched period.

### Multi-Sector Ephemeris and Transit Model (8 TESS Sectors: `S12, S38, S39, S65, S99, S100, S101, S102`)
- **Period (`P`):** `1.7513866 d`
- **Reference Epoch (`T0`):** `4101.88062 BTJD` (`BJD_TDB = 2461101.88062`)
- **Transit Duration (`T14`):** `2.535 h` (`T23 = 0.481 h`, `T23/T14 = 0.190`, V-shaped / high impact parameter or blended)
- **Transit Depth:** `906.7 ppm` (constrained trapezoid), `657.5 ppm` (QLP `DET_FLUX`), `742.6 ppm` (QLP `SAP_FLUX`)
- **Implied Planet Radius (if on target):** `3.24 R_earth` (undiluted), `4.29 R_earth` (42" dilution-corrected)
- **Detection Statistics:** Nominal 8-sector SNR = `14.68`; `80/95` positive individual transits in QLP (`88/111` positive in Red Team's independent quality-0 pixel extraction across all 8 sectors); Odd/Even = `1.36 sigma` (`738.5` vs `616.2 ppm`); Secondary eclipse = `104.7 ppm` (`2.40 sigma`).

### Crowding, Gaia DR3 42" Dilution Budget, and STScI PRF Photocenter
- **Galactic Plane Crowding:** `234` Gaia DR3 neighbors within `42"` (`2` TESS pixels); total flux dilution factor `D = 1.7565`.
- **STScI TESS PRF Photocenter (8/8 sectors, rim background-subtracted):** Mean dip minus OOT shift `Delta E = -1.62 +/- 1.71"`, `Delta N = +0.20 +/- 1.33"` (total offset `1.64"`, within `1 sigma` of zero, though sector scatter is large and mean dip position `(-2.33" E, +2.25" N)` sits between target and the NW neighbors).
- **Key Viable NEB Neighbors (using exact dilution-corrected `D = 1.7565`):**
  1. `Gaia DR3 5874573945848131584`: `5.96"` NW (`PA = 317.8 deg`, `dE = -4.01"`, `dN = +4.41"`), `G = 13.644` (`dG = 1.805`), `RUWE = 1.563`, required diluted NEB depth = **`0.84%`** (leading blend suspect).
  2. `Gaia DR3 5874573945896705024`: `7.10"` NW (`PA = 326.7 deg`, `dE = -3.90"`, `dN = +5.93"`), `G = 15.282` (`dG = 3.443`), `RUWE = 1.605`, required diluted NEB depth = **`3.80%`** (only `1.52"` from the `5.96"` neighbor).
  3. `Gaia DR3 5874573739738269696`: `8.19"` SE (`PA = 153.3 deg`), `G = 16.638` (`dG = 4.799`), required diluted NEB depth = `13.2%`.
  4. `Gaia DR3 5874573945896832256`: `2.89"` SE (`PA = 121.2 deg`), `G = 18.937` (`dG = 7.098`, pushes >100% once full dilution is included).

### Adversarial Court Verdict and Recommended Observing Strategy
- **Court Verdicts:** Blue (`claude-opus-5-6`): `CONDITIONAL_CANDIDATE` | Red (`gpt-6.3-astra high`): `CONDITIONAL` (no decisive kill; confirmed signal independently in pixels across all 8 sectors) | Blind Arbiter (`claude-fable-5-2`): **`CONDITIONAL_CANDIDATE`**.
- **Critical Instrument Guidance:** **SOAR Speckle alone does NOT resolve the dominant blend risk** because the two primary NEB suspects are already Gaia-resolved at `5.96"` and `7.10"` NW (and speckle imaging does not measure which star dims in transit). Similarly, TESS DDT 2-min cadence cannot spatially separate `5.96"` neighbors in `21"/px` pixels.
- **Recommended Sequence:**
  1. **Step 1 (Decisive): Seeing-Limited Resolved Transit Photometry (LCOGT 1m Sinistro at CTIO, SAAO, or Siding Spring; `Dec = -61.89 deg`).** Observe two complete opposite-parity transit windows (`BTJD 4101.88062 + 1.7513866 * N`) with `>= 1 h` pre/post-transit baselines in `i'` or `z_s` band under `<= 1.0-1.5"` seeing, using PSF photometry to separate the `5.96"` and `7.10"` NW stars (`1.52"` apart) from `TIC 454591748`.
  2. **Step 2 (Only if neighbors are flat and dip is confirmed on target): SOAR HRCam Speckle Imaging** (`I`-band, 4.1m SOAR) to clear sub-arcsecond bound companions (`< 1.5"` and `2.89"`), followed by reconnaissance spectroscopy to rule out SB1/SB2.

---

## Target 2: `TIC 320785801` (Priority 2: Archival-Gate Hold Before Telescope Time)

### Coordinates, Identifiers, and Stellar Parameters
- **TIC ID:** `TIC 320785801`
- **Gaia DR3 Source ID:** `6447127789725323136`
- **Coordinates (ICRS J2000):** `RA = 298.569121 deg` (`19h 54m 16.59s`), `Dec = -58.949582 deg` (`-58d 56m 58.5s`)
- **Magnitudes:** `Tmag = 11.366`, `Gaia G = 11.952`, `Vmag (Riello+ 2021 est) = 12.223`, `BP-RP = 1.144`
- **Host Star Properties:** Isolated quiet K2V dwarf (`Teff = 4958 K`, `log g = 4.535`, `R_* = 0.810 R_sun`, `M_* = 0.82 M_sun`, `parallax = 6.357 mas` / `d ~ 157 pc`, `RUWE = 0.961`)
- **Prior Art:** ExoFOP TOI: `False`; ExoFOP CTOI: `False`; ExoFOP TCE: `False`; NASA Exoplanet Archive: `False`; Prsa EB: `False`; arXiv: `0` hits.

### Multi-Sector Ephemeris and Transit Model (7 TESS Sectors: `S13, S27, S67, S94, S101, S103, S104`)
- **Period (`P`):** `8.7135299 d` (discovered via Wave 3 borderline escalation from 2-sector `SNR = 8.94` to 7-sector `Joint SNR = 15.49`)
- **Reference Epoch (`T0`):** `1661.60760 BTJD` (`BJD_TDB = 2458661.60760`)
- **Transit Duration (`T14`):** `5.503 h` (`T23 = 4.188 h`, `T23/T14 = 0.761`; exceeds circular central maximum `~3.3 h` for this K-dwarf unless eccentric or systematic)
- **Transit Depth:** `629.6 ppm` (trapezoid), `529.5 ppm` (QLP `DET_FLUX`), `213.5 ppm` (QLP `SAP_FLUX`)
- **Implied Planet Radius (withheld pending archival gate):** `2.22 R_earth` undiluted / `2.27 R_earth` diluted
- **Detection Statistics:** Nominal 7-sector SNR = `11.44` (BLS `15.49`); `14/19` positive individual transits; Odd/Even = `1.05 sigma`; Secondary = `-0.83 sigma`.

### Crowding, Dilution Budget, and Red Team Pixel Audit Caveat
- **Crowding:** Very clean field (`9` genuine Gaia DR3 neighbors within `42"` after removing the `0.53"` self-match; total dilution `D = 1.0445`; `5` viable NEB neighbors, led by `28.41"` SW `G = 15.737`, `dG = 3.785`, required NEB depth = `2.15%`, plus `13.44"` SE `G = 17.875`, `15.39%`).
- **STScI PRF Photocenter (7/7 sectors):** Mean shift `Delta E = -7.02 +/- 3.06"`, `Delta N = +2.89 +/- 4.08"` (`7.59"` offset, large scatter `> 20"` across sectors).
- **Critical Red Team Finding (`gpt-6.3-astra`):** Independent `1.8 px` aperture pixel photometry on 12 clean events measured **`-11 +/- 164 ppm`** (quadratic baseline `+69 +/- 117 ppm`) versus QLP `DET_FLUX` `431 +/- 149 ppm`, despite recovering an injected `629.6 ppm` PRF transit at `634 ppm`. At `BTJD 4179.8177`, rim background rose from `146` to `544 e-/s/px`.

### Adversarial Court Verdict and Recommended Strategy
- **Court Verdicts:** Blue (`claude-opus-5-6`): `CONDITIONAL_CANDIDATE` | Red (`gpt-6.3-astra high`): `CONDITIONAL` (extraction/scattered-light artifact is strongest kill hypothesis) | Blind Arbiter (`claude-fable-5-2`): **`CONDITIONAL_CANDIDATE` (bottom of conditional tier; Archival-Gate Hold)**.
- **Recommended Sequence:**
  1. **Step 0 (Mandatory Archival Gate, zero telescope time):** Perform multi-aperture custom TPF pixel re-extraction with multiple background models, leave-one-sector-out SNR, and scattered-light audit around `BTJD 4179.8177`.
  2. **Step 1 (Only if Step 0 confirms real astrophysical depth):** LCOGT 1m Sinistro (`i'`/`z_s`) covering two full `5.503 h` windows plus baselines, monitoring all 9 genuine Gaia neighbors (prioritizing `28.41"` SW `G = 15.737`), followed by SOAR HRCam Speckle. Do NOT request TESS DDT before Step 0 passes.
