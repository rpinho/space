# Falling Into a Black Hole: Interstellar vs. Real Observed Black Holes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25733774.svg)](https://doi.org/10.5281/zenodo.25733774)

![Interstellar vs. Real Black Hole Physics](assets/social_preview.png)

A real-data-anchored General Relativity audit and exact Kerr / Painleve-Gullstrand C ray-tracing visualization (zero AI-generated imagery), cross-checked against primary observational data from the **Event Horizon Telescope (EHT)** (`M87*`, `Sagittarius A*`), the **LIGO/Virgo/KAGRA GWOSC GWTC catalog** (340 unique non-marginal binary black hole remnants), and James, von Tunzelmann, Franklin & Thorne (2015, *Class. Quantum Grav.* 32, 065001, `arXiv:1502.03808`).

Read the full report in [REPORT.md](REPORT.md).

## Key Verified Findings

- **Horizon Survival Split (Real Data):** Along a principal-null-aligned equatorial infall ($E = 1, K = 0$), the $10g$ critical spaghettification mass for a $1.80\text{ m}$ astronaut is $13{,}753\,M_\odot$ (Schwarzschild) to $38{,}899\,M_\odot$ (extremal Kerr).
  - **LIGO `GW150914` (`61.5 M_sun`, `a* = 0.68`):** Shredded **`6,534 km` outside** the event horizon (`768,000 g` tidal pull at $r_+$). Across all **340/340 (100%)** GWOSC binary black hole remnants (`11.94-222.0 M_sun`), spaghettification occurs thousands of kilometers outside the horizon.
  - **EHT `Sagittarius A*` (`4.297e6 M_sun`):** Imperceptible `0.0003 g` tide at $r_+$; **`9.5 to 28.2 seconds`** alive inside on your wristwatch.
  - **EHT `M87*` (`6.5e9 M_sun`):** `1.2e-10 g` tide at $r_+$; **`4.0 to 11.9 hours`** alive inside the event horizon.
- **Hollywood Compromises vs. Real GR (`James et al. 2015`, pp. 26-29):** Slowing Gargantua's visual spin from $a_* = 0.999$ to $a_* = 0.60$ and turning off relativistic $g^4$ Doppler beaming removed a `>100x` approaching-to-receding brightness asymmetry and flattened D-shaped Kerr shadow.
- **Zero-Glitch Horizon Plunge:** Unlike Boyer-Lindquist coordinates (singular at $r = r_+$), our C ray-tracers (`scripts/kerr_raytrace.c` and `scripts/nolan_kerr_cinema.c`) integrate Schwarzschild Painleve-Gullstrand geodesics smoothly across $r = 2M$ down to $r = 0.25M$ (max $|H| = 7.76 \times 10^{-11}$, horizon shadow half-angle error `1.06e-6 deg`).

## Summary Card

![Falling Into a Black Hole Comparison Card](figures/interstellar_vs_real_bh_card_pal256.png)

## Repository Layout

- `REPORT.md`: Complete General Relativity derivation, primary data provenance, and ray-tracing diagnostics.
- `scripts/nolan_kerr_cinema.c`: 16-thread C exact Kerr Boyer-Lindquist + Painleve-Gullstrand cinema ray-tracer (Planck CIE 1931 blackbody, $g^4$ Doppler beaming, Keplerian sheared turbulent plasma, optical Gaussian bloom + ACES filmic tonemapping; zero AI imagery).
- `scripts/kerr_raytrace.c`: Standalone verification ray-tracer writing `results/raytrace_diagnostics.json`.
- `scripts/bh_gr_audit.py`: Exact `scipy.integrate.quad` (`epsrel = 1e-13`) tidal and proper-time audit against EHT VLBI and LIGO GWOSC primary data.
- `scripts/build_card_and_video.py` & `scripts/compose_nolan_cinema.py`: Editorial `pal256` card and `16:9` / `9:16` cinema compositors.
- `results/`: `bh_plunge_real_data_audit.json`, `raytrace_diagnostics.json`.
- `provenance.json`: Complete media and data provenance declaration (`ai_broll: false`).

## Verification & AI Disclosure

Independently audited by dual cross-lab blind AI referees (Anthropic Claude Opus + OpenAI GPT), both returning `VERDICT: ACCEPT` after four iterative verification rounds. AI coding assistants assisted with C ray-tracer implementation, Python quadrature scripts, and report drafting under human direction; all physical constants, equations, and numerical diagnostics were independently verified in code.
