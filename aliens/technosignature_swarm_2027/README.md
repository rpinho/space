# Gaia DR4 Technosignature Audit (2027)

Reproducible two-prong archival technosignature search using **ESA Gaia DR4**, **IRSA AllWISE & 10-year NEOWISE-R (2014-2024)**, **Gaia Science Alerts**, and **ALeRCE ZTF**, paired with an independent adversarial referee audit (`GPT-6.3 Astra`).

## Summary of Results

1. **Prong 1 (SETI Ellipsoids: SN 1987A & SN 2023ixf, 2024-2027):**
   - Full Gaia DR4 shells (`< 1%` parallax error): **13,657** on-ellipsoid stars for SN 1987A (`< 200 pc`, median timing precision `+/- 64.1 days`) and **9,992** for SN 2023ixf (`< 500 pc`, median precision `+/- 2.1 days`).
   - **0** synchronized Gaia Science Alerts across **23,649** combined on-ellipsoid stars (note: Gaia ceased science observations on 15 January 2025), yielding 95% binomial recorded-alert hit-rate bounds of `< 0.0219%` (SN 1987A), `< 0.0300%` (SN 2023ixf), and `< 0.0127%` (combined).
   - **0 / 250** queried northern-sky stars showed a new ZTF alert onset inside their crossing tolerance.
2. **Prong 2A (Project Hephaistos A-G Re-Audit):**
   - All 7 Suazo et al. (2024) M-dwarf candidates are astrometrically single in Gaia DR4 (`RUWE = 0.968-1.042`, `0` NSS hits, `0` optical neighbors `< 6"`), with flat 10-year NEOWISE-R W1/W2 light curves co-moving with the foreground M-dwarfs (`R = 0.823-1.265`).
   - Candidate C's raw `W2 chi2_nu = 16.13` spike is isolated to a single poor-PSF exposure (`21023r010`, MJD `59117.2450`, `w2rchi2 = 9.676`); removing that exposure restores `W2 chi2_nu = 0.791` across all 21 visits.
3. **Prong 2B (Fresh 100-pc Gaia DR4 + AllWISE Scan):**
   - Scanned **67,781** W3-selected nearby high-latitude stars (`|b| > 20 deg`, `d <= 100 pc`). `55` raw `W1 - W3 >= 1.5` candidates narrow to `26` after Gaia DR4, saturation, and brown-dwarf cuts (`20` DR4 `VARIABLE` young disks, `1` `POSSIBLE`, `5` faint-W3 `NON_VARIABLE` M-dwarfs at `W3 = 11.13-11.53 mag` staged for sub-arcsecond follow-up).

## Files

- `REPORT.md`: Full technical report, tables, and referee-verified caveats.
- `technosignature_hunt_2027_v3.png`: `2400x1800` `pal256` summary figure.
- `tap_client.py`: Resilient ESA Gaia DR4 async TAP, IRSA TAP, ALeRCE ZTF, Gaia Alerts, and Simbad clients.
- `prong1_seti_ellipsoid.py`: SETI Ellipsoid search and positive-control harness.
- `prong2_dyson_hephaistos_audit.py`: Project Hephaistos Gaia DR4 + 10-year NEOWISE-R audit.
- `prong2b_100pc_scan.py`: Fresh 100-pc Gaia DR4 + AllWISE mid-IR excess scan.
- `make_charts.py`: Reproducible figure renderer (`ffmpeg` 256-color quantization).
- `results/`: Machine-readable JSON outputs and `codex_redteam_audit.md`.

## Reproducing

```bash
python3 prong1_seti_ellipsoid.py
python3 prong2_dyson_hephaistos_audit.py
python3 prong2b_100pc_scan.py
python3 make_charts.py
```
