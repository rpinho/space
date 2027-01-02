# Twin Novae & Star-Engineering Forensics (2027)

Rigorous, falsifiable real-data astrophysical searches for two iconic hard-sci-fi megascale engineering signatures using live 2026/2027 public catalogs (**ZTF Bright Transient Survey**, **ESA Gaia DR4**, and **Hipparcos-2**):

1. **Search G1 ("The Twin Novae", *The Culture*):** 3D space-time pair-clustering test across **7,130 unique classified ZTF BTS supernovae** (8.63 yr baseline, after scrubbing 7 duplicate-IAUID ZTF pipeline artifacts) against 10,000 global and RA-stratified seasonal Monte Carlo nulls.
   - **Result:** 13 sibling pairs (`dt < 365 d`, `p = 0.251`), 2 within `30 d` (`p = 0.503` vs seasonal null), including the confirmed `dt = 0.05 d` spiral-host pair **`SN 2026aadx` + `SN 2026zyh`** in **NGC 1418**. **0** anomalous twins in quiescent/elliptical hosts (illustrative 95% CL rate limit `< 27.7 Gpc^-3 yr^-1`). **4/4 (100%)** synthetic lensed/starburst injection-recovery.
2. **Search G2 ("Star-Engineering & Thrusters", *House of Suns*):** Multi-channel audit of **3,604 quiet, isolated Gaia DR4 FGK dwarfs within 50 pc**, combining 26.25-yr perspective-corrected Hipparcos-2 to Gaia DR4 Proper Motion Anomaly (`2,808` stars), 66-month Gaia DR4 direct accelerations (`nss_acceleration_astro`), 3D Galactic `(U, V, W)` kinematics vs calibrated `[M/H]` (`3,564` stars), and calibrated RVS refractory abundances (`1,343` cold thin-disk stars).
   - **Result:** Perspective-acceleration control **Groombridge 1830** drops from `16.5 sigma` to **`0.18 sigma`**. Exoplanet positive control **`eps Ind A`** recovered at **`14.2 sigma`**. **0** unexplained active Caplan thrusters (`a >= 10^-6 m s^-2`, `< 0.11%`) and **0 / 2,439** kicked metal-rich thin-disk stars (`v_LSR > 180 km/s`, `< 0.123%`; all 18 high-velocity stars are metal-poor Galactic halo stars).

![Twin Novae & Star-Engineering Forensics](twin_novae_star_engineering_v2.png)

## Files
- [REPORT.md](REPORT.md): Full scientific report, referee audit summary, and physical caveats.
- [search_g1_twin_novae.py](search_g1_twin_novae.py): Reproducible ZTF BTS pair-clustering, 10k MC null, and injection-recovery pipeline.
- [search_g2_star_engineering.py](search_g2_star_engineering.py): Reproducible Gaia DR4 + Hipparcos-2 3D perspective-corrected PMa, kinematics, and RVS chemistry pipeline.
- [fetch_g2_data.py](fetch_g2_data.py): ESA Gaia DR4 async TAP + NOIRLab Data Lab fetcher.
- [make_chart.py](make_chart.py): Warm Editorial 2400x1800 `pal256` figure generator.
- `results/g1_twin_novae_results.json`, `results/g2_star_engineering_results.json`, `results/codex_referee_report.md`: Machine-readable results and independent `gpt-6.3-astra` referee report.
