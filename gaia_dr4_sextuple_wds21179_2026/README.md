# WDS 21179+2630 AB: A Candidate Compact 960 AU (3+3) Six-Body Hierarchical System in Gaia DR4

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25757711.svg)](https://doi.org/10.5281/zenodo.25757711)

**Author:** Ricardo Pinho, PhD ([ORCID 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))  
**Status:** Dual blind cross-lab refereed (`Claude Opus: ACCEPT`, `Codex GPT-6.3 Astra: ACCEPT`)  
**Data:** ESA Gaia DR4 (`gaia_source`, `nss_multiple_orbits`, `nss_two_body_orbit`, `nss_masses`), Gaia DR3, WDS (`B/wds/wds`), Tokovinin MSC (`J/ApJS/235/6`), El-Badry et al. (2021)

![Discovery Card](figures/wds21179_6star_sextuple_card_v4.png)

## Key Findings

1. **All-Sky Census of 12,422 Nearby Gaia DR4 `nss_multiple_orbits` Systems:** Identifies 21 co-moving pairs within 50,000 AU (all 21 within 15,000 AU), including 5 pairing a two-period `OrbitalAlternativeMultiple` triple with an `OrbitalAlternativeAcceleration` or `OrbitalAlternativeJerk` companion.
2. **Hero Candidate: `WDS 21179+2630 AB` (`Gaia DR4 1847647484240503808` + `1847647479943626752`):**
   - Cataloged since 1897 purely as a visual double (`J 3134 AB`, `5.79"` = `960 AU` at `165.7 pc` / `540 light-years`) and verified absent from Tokovinin's Multiple Star Catalog (`0` rows, verified with live Mizar positive control).
   - **Subsystem B (`1847647479943626752`):** Corroborated 3-star triple (`SB1` `9.364 d`, `17.63 sigma`, `gof = 0.638` + `Orbital` `682.5 d`, `75.95 sigma`, `gof = 10.97`, `flags = 1` + joint `OrbitalAlternativeMultiple` `9.353 d` / `686.01 d`, `122 sigma`, `12.83x` Mardling-Aarseth stability margin).
   - **Subsystem A (`1847647484240503808`):** `55.93 sigma` covariance-corrected acceleration (`991.5x` above maximum wide-companion pull from B) + `16.45 sigma` covariance-corrected jerk (`Ac` heuristic mass `0.065-0.091 M_sun`, allowing either a very-low-mass M-dwarf or brown dwarf), plus an unresolved inner-period conflict (`DR4 41.12 d` astrometric vs `DR3 4.36 d` SB1) that motivates ground-based epoch RV follow-up.
   - **Direct `DAM 228 AC` Background Exclusion:** Identified directly in Gaia DR4 (`1847647484240504448`, `parallax = 0.795 ± 0.027 mas`, `1,257 pc`), showing it is an unrelated background star.
3. **1,000-Trial Shifted-Sky Monte Carlo Null Control:** `0` directed compact matches (`< 1,500 AU`) across 1,000 trials (`< 0.003` false pairs/sky at 95% CL).

## Full Report & Visuals
- Scientific Report: [REPORT.md](REPORT.md)
- Complete Reproducible Audit JSON: [results/sextuple_full_physics_audit.json](results/sextuple_full_physics_audit.json)
- 16:9 Narrated 3D Keplerian Animation v4 (Charon + Captions, plain English): [figures/wds21179_6star_sextuple_narrated_16x9_v4.mp4](figures/wds21179_6star_sextuple_narrated_16x9_v4.mp4)
- 9:16 Narrated Vertical Animation v4 (Charon + Captions, plain English): [figures/wds21179_6star_sextuple_narrated_9x16_v4.mp4](figures/wds21179_6star_sextuple_narrated_9x16_v4.mp4)
- 16:9 3D Keplerian Orbital Loop (silent base): [figures/wds21179_6star_sextuple_16x9_v1.mp4](figures/wds21179_6star_sextuple_16x9_v1.mp4)
- 9:16 Vertical Orbital Loop (silent base): [figures/wds21179_6star_sextuple_9x16_v1.mp4](figures/wds21179_6star_sextuple_9x16_v1.mp4)

## AI Disclosure
Automated catalog screening, orbital element conversion, Monte Carlo null control code, and manuscript drafting were assisted by AI agents under human scientific oversight, with all primary Gaia DR4/DR3 and VizieR archive measurements verified programmatically and audited via dual blind cross-lab refereeing.
