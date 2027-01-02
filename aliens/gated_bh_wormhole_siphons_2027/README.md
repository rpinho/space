# Gated Black Holes & Wormhole Star-Siphons (2027 Forensics)

Live primary-data astrophysical audit testing two sci-fi megastructure / relativistic-weapon signatures across public 2026/2027 catalogs (HEASARC, IRSA, MAST), calibrated with positive controls, 10,000-trial Monte Carlo simulations, and an independent cross-lab red-team audit (`gpt-6.3-astra`).

![Gated Black Holes and Wormhole Exit Portals](gated_bh_wormhole_siphons_v1.png)

## Headline Results

- **Search H1 (Gated / Cloaked Black Holes, *House of Suns*):** **0 / 356** non-blazar bright Milliquas v8 AGNs/QSOs (239 nearby Seyferts + 117 pure Type 1 quasars) show an extreme monotonic 10-year NEOWISE-R shutoff (`Delta W1 >= 1.0 mag`, `Delta W2 >= 1.0 mag`, `rho_W1 >= 0.75`). The only two `>= 1.0 mag` faders (`PKS 1222+21`, `3C 279`) are known FSRQ blazars. The strongest simultaneous mid-IR + ZTF optical fader is **`RXS J16083+6018`** (`5BZU J1608+6018`, `Delta W1 = +0.772 mag`, `Delta W2 = +0.895 mag`, ZTF `Delta g = +0.867 mag` over 1,628 epochs, `416x` faster than thin-disk `t_visc = 4,569 yr`), consistent with radio-loud jet variability or natural super-viscous disk state transitions.
- **Search H2 (Wormhole Star-Siphon Exit Portals, *Look to Windward*):** From all **7,195** Fermi-LAT 4FGL-DR4 sources (`3,942` at `|b| > 20 deg`, `505` clean unassociated), **56 / 60** brightest clean high-latitude unassociated sources (`F_E >= 2.86e-12 erg cm^-2 s^-1`) have live Radio (NVSS/SUMSS/FIRST), X-ray (eROSITA eRASS1/Swift 2SXPS/5XMM-DR15), or AllWISE Blazar Strip counterparts inside their exact 95% error ellipses, with **16 / 16 (100%)** positive-control recovery (`8/8` blazars, `8/8` MSPs). The **4 / 60** survey-hostless survivors consist of **3** curved, steady MSP candidates (`4FGL J0953.6-1509`, `J1816.4-6405`, `J1106.7-1742`) and **1** variable blazar candidate (`4FGL J1120.1-2645`), leaving **0 / 60** steady uncurved power-law hostless sources.

## Files

- [REPORT.md](REPORT.md): Full scientific methodology, physics equations, candidate tables, 10k MC calibration, and red-team audit resolutions.
- [scripts/search_h1_gated_bh.py](scripts/search_h1_gated_bh.py): H1a Milliquas + NEOWISE-R + ZTF + two-band 10k MC pipeline.
- [scripts/search_h1b_pure_qsos.py](scripts/search_h1b_pure_qsos.py): H1b pure point-source quasar + ZTF optical follow-up pipeline.
- [scripts/search_h2_wormhole_siphons.py](scripts/search_h2_wormhole_siphons.py): H2 4FGL-DR4 + 7-survey exact 95% ellipse cross-match + 10k MC pipeline.
- [scripts/render_figure.py](scripts/render_figure.py): Generates `gated_bh_wormhole_siphons_v1.png` (`2400x1800` `pal256`).
- `raw_sources/`: Cached primary catalog downloads, JSON results, and `codex_redteam_audit.md`.

## Quick Reproduce

```bash
python3 -O scripts/search_h1_gated_bh.py
python3 -O scripts/search_h1b_pure_qsos.py
python3 -O scripts/search_h2_wormhole_siphons.py
python3 -O scripts/render_figure.py
```
