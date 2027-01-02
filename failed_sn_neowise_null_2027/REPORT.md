# Cosmic Hunt #4: Archival Failed Supernova / Vanishing Massive Star Search (LMC, SMC, M31, M33)

## Verdict: Honest Null Result + Quantitative Upper Limit

- **Sample Scanned:** 850 kinematically confirmed luminous Local Group supergiants (Gaia DR3 proper-motion + parallax members across LMC, SMC, M31, and M33), yielding **827 valid multi-epoch NEOWISE-R light curves** spanning 2014.04 to 2024.55 (**8408.6 total star-years**; **6754.6 effective collapse-sensitive star-years** allowing a 2.0-year post-collapse confirmation window).
- **Uncataloged Failed Supernova Survivors:** **0**.
- **95% CL Rate Upper Limit (100,000-trial MC, completeness-adjusted):** `< 0.00044 events / luminous-supergiant-year` (90% CL: `< 0.00034 / star-yr`), equivalent to `< 0.44` unblended failed-SN collapses per 1,000 luminous supergiants per year (or `< 0.43%` over a decade).

## 1. Positive Control & Synthetic Injection-Recovery (Kill Rule: PASSED)

- **Real Positive Control (`M31-2014-DS1`, RA `11.306146`, Dec `+41.542542`):** Cleanly recovered from public IRSA NEOWISE-R single-exposure PSD (`neowiser_p1bs_psd`) via Gator (`mode = blended_outburst_collapse`). Even though `M31-2014-DS1` is blended with a bright foreground star (`J004513.80+413227.6`, `G = 14.64`, `7.2"` away), its 2014-2017 mid-IR outburst produces a `1.959"` NEOWISE centroid pull toward the star, `+0.312 mag` `W1-W2` reddening, and a monotonic `0.539 mag` W2 fade from 2017.01 to 2024.55 (`post_peak_rho_w2 = 0.847`, `post_peak_rho_w1 = 0.912`, `recovery_frac_w2 = 0.214`).
- **1,000-Trial Synthetic Injection-Recovery (`python3 -O`, `ast.Assert == 0`):**
  - Injected outburst-then-collapse failed SNe: **250/250 (100.0%)**
  - Injected monotonic >1.5 mag dimmers: **250/250 (100.0%)**
  - Periodic Mira / OH-IR pulsator impostors: **1/250 (0.4%)** false positive
  - R CrB / Great Dimming dust-dip impostors: **0/250 (0.0%)** false positive

## 2. Per-Galaxy Survey Breakdown (2014-2024 NEOWISE-R)

| Galaxy | Scanned | Valid Multi-Epoch | Mira Vetoed | Too Few Epochs | Full Star-Years | Effective Star-Years | Survivors | 95% CL UL (/star-yr) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| LMC | 350 | 350 | 25 | 0 | 3527.0 | 2827.0 | 0 | `< 0.00106` |
| SMC | 200 | 200 | 7 | 0 | 1998.9 | 1598.9 | 0 | `< 0.00187` |
| M31 | 150 | 133 | 6 | 17 | 1371.1 | 1105.1 | 0 | `< 0.00271` |
| M33 | 150 | 144 | 5 | 6 | 1511.6 | 1223.6 | 0 | `< 0.00245` |

## 3. Forensic Veto of Raw Pipeline Hit

- **`M31 Gaia 375296132111416192` (`RA 11.40214`, `Dec +41.77940`, `G = 17.04`):** Flagged by the raw `5.5"` cone detector as `total_disappearance` (6 binned epochs from 2015.55 to 2019.55, none after 2019.55). A wider `12"` NEOWISE-R forensic check immediately vetoed it as a **WISE crowding / neighbor-edge artifact**: a constant `W1 = 14.3-14.5`, `W2 = 14.4-14.6` source sits `7.1"` away across all 22 epochs (2014.04-2024.55), and its near-limit astrometric scatter only dipped inside `5.5"` during 2015-2019.

## 4. Top Sub-Threshold Monotonic Dimmers (Not Failed SNe)

Across all 827 valid multi-epoch supergiants, no unvetoed star dimmed by more than `0.48 mag` in W1 or W2 over the decade. Two mild secular dimmers (`0.46-0.48 mag`, consistent with slow long-secondary-period RSG dust evolution rather than core collapse) are logged for reference:
- `M31 Gaia 381305998254302336` (`11.11858, +41.85853`, `G=17.49`, `W1=11.64`, `dW1=+0.471`, `dW2=+0.476`, `rho2=0.923`)
- `SMC Gaia 4688965850370232704` (`12.76610, -72.72164`, `G=10.42`, `W1=6.11`, `dW2=+0.458`, `rho2=0.943`)

## 5. Limitations & Next Steps

- **Optically bright Gaia selection:** Selecting targets via Gaia DR3 (`G < 13.4` in LMC, `G < 14.0` in SMC, `G < 18.7` in M31, `G < 18.8` in M33) guarantees clean kinematic host-galaxy membership and zero foreground M-dwarf contamination, but excludes heavily dust-enshrouded optically faint progenitors (`G > 19` in M31/M33) and crowded inner-disk stars requiring unWISE/unTimely difference imaging (as used by De et al. 2024/2026).
- **Reproducibility:** All scripts, catalogs, raw scan logs, and verification outputs are saved in `/tmp/cosmic-hunt-4-failed-sn/` with `ast.Assert == 0` verified under `python3 -O`.
