# Wave 4 Ground Follow-Up Target Sheet (2026-12-28)

**Repository:** `rpinho/space/exoplanet_hunt_w4_2026`
**Status:** Calibrated Null (0 new Wave 4 targets recommended for telescope allocation)

## Executive Disposition

After sweeping **2,350 fresh TESS systems** (1,800 bright quiet QLP FFI dwarfs with `Tmag < 11.5`, `RUWE < 1.2` plus 550 detached Prsa et al. 2022 eclipsing binaries) across **8,643 light curves** and convening the full 3-model Adversarial Court (`claude-opus-5-6` Blue Team, `gpt-6.3-astra` high Red Team, `claude-fable-5-2` Blind Arbiter) on all three finalists that survived TESSCut raw-pixel extraction and STScI PRF centroiding, **0 new Wave 4 candidates survived to `CONDITIONAL_CANDIDATE` or `FOLLOWUP_READY_CANDIDATE`**.

No ground-based telescope time (LCOGT, SOAR Speckle, or reconnaissance spectroscopy) is requested for any Wave 4 target. **Wave 3's `TIC 454591748` (`P = 1.7513866 d`, `rpinho/space/exoplanet_hunt_w3_2026/FOLLOWUP_TARGETS.md`) remains the active LCOGT 1m Sinistro priority target.**

---

## Court-Audited Wave 4 Finalists (All 3 Decisively Killed)

| TIC | Tmag | Vmag | Period (d) | T0 (BTJD) | Sectors | Court Verdict | Decisive Kill Mechanism | Telescope Action |
|---|---:|---:|---:|---:|---:|---|---|---|
| `TIC 453601725` | 10.436 | 11.040 | 5.5666748 | 1605.66203 | 7 | `KILLED` (98%) | Confirmed Gaia DR3 `nss_two_body_orbit` SB2 (`K1=77.87 km/s`, `K2=76.03 km/s`, `P=5.56674 d`, 5.67 s match) + eccentric `31,128 ppm` secondary eclipse at phase `0.51602` (2.14 h past phase 0.5) + Villanova EB staging | None (retire) |
| `TIC 381647722` | 7.676 | 8.136 | 3.2291769 | 1631.45118 | 6 | `KILLED` (96%) | `8.5x` harmonic alias of known Gaia DR3 EB `TIC 381647770` (`Gaia DR3 5963381461354359168`, `P=0.379903289 d`) at `44.75"` NE (matching to `0.091 s`); Fourier subtraction collapsed 3.0 px depth from `261.3 +/- 21.8` to `15.5 +/- 21.0 ppm`; confirmed by SPOC S1-69 DVR | None (retire) |
| `TIC 394556883` | 9.745 | 10.367 | 34.9826029 | 1355.99033 | 10 | `KILLED` (85%) | Sector 94 `BTJD 3874.7385` event is a field-wide systematic (all 97 cached S94 escalation stars dim by `1,701-4,013 ppm`); excluding S94 drops SNR `7.21 -> 4.46`, and 3.0 px raw-pixel depth collapses to `-31.4 +/- 88.5 ppm` | None (archival hold only) |

---

## Phase 3 TPF + STScI PRF Eliminations (6 Additional Deep-Vetted Targets)

| TIC | Track | Period (d) | RawPix 1.8 px Depth | STScI PRF Offset | Elimination Reason |
|---|---|---:|---:|---:|---|
| `TIC 372040789` | Track A (QLP) | 10.2668229 | `549.5 +/- 50.9 ppm` | `18.55"` | On-neighbor NEB centered directly on `dG = 4.0` neighbor at `17.77"` E |
| `TIC 367824039` | Track A (QLP) | 0.4228070 | `524.6 +/- 20.2 ppm` | `17.31"` | Contact binary NEB centered directly on NW neighbor across all 5 sectors |
| `TIC 423021847` | Track A (QLP) | 4.0622875 | `452.0 +/- 29.3 ppm` | `18.58"` | Off-target NEB (`18.58"` N) with `OE = 4.85 sigma` and `Sec = 4.47 sigma` |
| `TIC 292295246` | Track A (QLP) | 4.8782851 | `-20.0 +/- 18.2 ppm` | `2.43"` | Raw-pixel non-detection (`SNR = -1.1`) |
| `TIC 402086049` | Track A (QLP) | 0.8460176 | `237.9 +/- 9.6 ppm` | `8.58"` | Unphysical duration (`T14 = 7.69 h` vs `T_circ_max = 1.80 h`) + `8.58"` PRF offset |
| `TIC 71546916` | Track B (CB EB) | Aperiodic | `2295.3 +/- 78.3 ppm` | `17.78"` | Momentum-dump pointing jitter adjacent to a 5-hour egress data gap (`r_3.0/r_1.5 = 0.22`) |

---

## Concrete Pipeline Upgrades Identified for Wave 5

The Wave 4 Adversarial Court exposed four concrete archival filters that should be codified before Wave 5:
1. **Gaia DR3 `nss_two_body_orbit` and `vari_eclipsing_binary` 63" pre-filter:** Automatically cross-match both the target and all neighbors within `63"` (3 TESS pixels) against Gaia DR3 non-single-star and eclipsing-binary tables, including half-integer harmonic aliases (`k/2 * P_EB`).
2. **Full-phase eccentric secondary scan:** Search phases `[0.15, 0.85]` instead of a fixed `0.50 +/- 0.45*T14` window so moderately eccentric EBs (`e cos omega ~ 0.025`) cannot hide their secondary eclipse.
3. **Wider PRF fit bounds (`+/- 3.5 px`):** Prevents out-of-bounds NEBs at `40-65"` from saturating the `+/- 1.5 px` box edge and averaging to a spurious small mean offset.
4. **Ensemble per-sector systematic check:** Flag any candidate transit epoch where >= 20% of cached field stars in the same TESS sector dim simultaneously.
