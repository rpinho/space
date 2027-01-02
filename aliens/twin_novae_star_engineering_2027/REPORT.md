# Sci-Fi Technosignature Forensics #1: Twin Novae & Star-Engineering (2027)

**Verdict:** Zero statistically significant anomalies attributable to megascale astrophysical engineering across **7,130** live ZTF Bright Transient Survey (BTS) supernovae (8.63 yr baseline, 2018-2026) and **3,604** quiet, isolated Gaia DR4 FGK main-sequence stars within 50 pc (paired with Hipparcos-2 over a 26.25-yr baseline). All apparent short-timescale supernova twins, high-significance proper-motion anomalies, and extreme space-velocity stars are accounted for by star-forming host galaxies, known wide binaries/exoplanets, 3D perspective acceleration, or ancient metal-poor Galactic halo stars.

![Twin Novae & Star-Engineering Forensics](twin_novae_star_engineering_v2.png)

---

## 1. Search G1: "The Twin Novae" (ZTF Bright Transient Survey)

Inspired by Iain M. Banks' *Culture* motif of synchronized twin stellar detonations, we tested whether real extragalactic supernovae exhibit anomalous space-time pair clustering beyond natural host-galaxy star-formation rates and seasonal survey cadence.

### 1.1 Live Dataset & Instrumental Impostor Scrub
- **Source:** Live ZTF Bright Transient Survey (BTS) catalog downloaded 2027-01-02 (`raw_sources/ztf_bts.csv`, **10,635** total transients).
- **Classified Sample:** **7,137** spectroscopically classified SNe/SLSNe with valid redshift (`z > 0`) and peak time (`peakt`).
- **Pipeline Artifact Veto:** Auditing `IAUID` uncovered **7 duplicate-IAUID entries** assigned two ZTF internal IDs (`SN2024led`, `SN2024vuy`, `SN2025acau`, `SN2025bzk`, `SN2025fds`, `SN2025oxy`, `SN2026aeyn`). Without deduplication, 6 of these produce false `dt <= 8 d` "twin" detections at `< 2"`. Removing duplicates yields **7,130 unique classified SNe** (**5,344** SN Ia; **1,786** core-collapse and SLSNe) spanning **8.63 years** (`peakt` 242.77 to 3394.71, JD - 2458000).

### 1.2 Space-Time Pair Clustering & Null Models
We searched all pairs with angular separation `< 60"` and `|dz| < 0.005`, finding **45 all-time sibling pairs** (involving 87 distinct supernovae):

| Time Window | Observed Pairs | Global MC Mean (10k) | Global MC p | RA-Stratified Seasonal MC Mean (10k) | RA-Stratified p | Conditional Uniform-Arrival Expected (Binomial p) |
|---|---:|---:|---:|---:|---:|---:|
| `dt < 365 d` | **13** | 10.42 | 0.229 | 10.62 | **0.251** | 9.82 (p = 0.166) |
| `dt < 30 d` | **2** | 1.01 | 0.267 | 1.69 | **0.503** | 0.85 (p = 0.210) |
| `dt < 7 d` | **1** | 0.25 | 0.223 | 0.42 | **0.348** | 0.20 (p = 0.181) |

- **Key Result:** Respecting ZTF's RA-dependent seasonal visibility raises the random `dt < 30 d` expectation from `1.01` to `1.69`, yielding **`p = 0.503`** for the 2 observed pairs. There is zero statistical excess of synchronized supernovae.
- **Bright Completeness Cut (`peakmag <= 18.5`):** Restricting to the 4,777 brightest SNe leaves 31 all-time siblings, 8 within 365 d, 1 within 30 d, and **0 within 7 d** (`SN 2026aadx` peaks at `18.57 mag`).
- **Positive Controls:** Synthetic catalog injection-recovery recovers **4 / 4 (100%)** benchmark twin classes (`SN Refsdal`-like lensed pair, `SN H0pe`-like lensed pair, `Arp 299`-like starburst twin, and a synthetic quiescent-host Culture twin). The real strongly lensed `SN Zwicky` (`SN2022qmx`, `z = 0.35`, unresolved at `0.17"` in ZTF) is confirmed present in the live BTS table.

### 1.3 Host-Galaxy Audit of the 13 Sibling Pairs (`dt < 365 d`)
- **12 of 13 pairs** contain at least one core-collapse supernova (`SN II`, `SN IIP`, `SN IIn`, `SN Ib`, `SN Ic`), confirming active star-forming spiral hosts.
- **Closest-in-time real sibling pair:** **`SN 2026aadx` (SN IIP) + `SN 2026zyh` (SN Ia)** in barred spiral **NGC 1418** (`z = 0.01402`, discovered 2026 Aug 25-26), separated by `5.54"` (`1.58 kpc` = `5,167 ly` projected) with `dt = 0.05 d` between BTS `peakt` values (recorded in different filters, `g` vs `r`; explosion-time posteriors require forced photometry, and projected separation divided by observed `peakt` difference is a projected-separation statistic rather than an invariant 4D spacelike proof).
- **Second `dt < 30 d` pair:** **`SN 2019bvs` (SN II) + `SN 2019dod` (SN II)** in star-forming spiral **LEDA 46980** (`z = 0.03422`, `dt = 20.06 d`, `sep = 23.8"`, `16.2 kpc` projected).
- **Single Ia + Ia pair (`dt < 365 d`):** **`SN 2020uk` + `SN 2020rov`** in **LEDA 1781684** (`dt = 218.2 d`, well outside `dt < 30 d`).
- **Quiescent-Host Anomalies (`dt < 30 d`):** **0 detections.** Under an illustrative assumption-dependent exposure (`z <= 0.05`, `f_sky = 0.4848`, `T = 8.63 yr`, assumed joint efficiency `0.65`, `VT_eff = 0.108 Gpc^3 yr`), 0 detections correspond to an illustrative 95% CL upper limit of **`< 27.7 Gpc^-3 yr^-1`** (`< 0.11%` of the local SN Ia rate). Full light-curve injection efficiency and source-frame `(1+z)` volume integration are deferred to future work.

---

## 2. Search G2: "Star-Engineering, Star-Lifting & Thrusters" (Gaia DR4 + Hipparcos-2)

Inspired by Alastair Reynolds' *House of Suns*, we queried live **ESA Gaia DR4** (Dec 2026 release) and **Hipparcos-2** (`J1991.25`) for `< 50 pc` FGK main-sequence stars (`parallax > 20 mas`, `parallax_over_error > 10`, `0.5 <= BP-RP <= 1.5`, `2.5 <= M_G <= 8.5`).

### 2.1 Sample Construction & Quiet-Single Selection
- **Gaia DR4 `< 50 pc` FGK color-cut:** `40,669` sources (`5,505` true FGK main-sequence dwarfs with `2.5 <= M_G <= 8.5`).
- **Multiplicity & Blend Vetoes:** Removed `860` Gaia DR4 two-body orbits (`nss_two_body_orbit`), `240` multiple-orbit systems (`nss_multiple_orbits`), `451` stars with another `< 50 pc` FGK neighbor within `10"`, plus stars with `RUWE >= 1.2` or `ipd_frac_multi_peak > 2`.
- **Clean Quiet Single-Like Sample:** **`3,604`** isolated FGK dwarfs (**`3,565`** with Gaia DR4 radial velocities; **`3,572`** with calibrated RVS metallicity `[M/H]`; **`2,808`** matched to Hipparcos-2 over `26.25 yr`).

### 2.2 Channel G2-A1: 26.25-Year Perspective-Corrected Hipparcos-2 to Gaia DR4 PMa
- **Exact 3D Inertial Propagation:** We propagated Gaia DR4 (`J2017.5`) positions, proper motions, parallaxes, and radial velocities backward by `-26.25 yr` to `J1991.25` via `SkyCoord.apply_space_motion`, eliminating perspective acceleration (`dmu_persp = -2 * mu * v_r / d`).
- **Perspective Control Proof (Groombridge 1830, `HIP 57939`):** Under linear RA/Dec propagation, Groombridge 1830 (`mu = 7.06"/yr`, `v_r = -98 km/s`) produced a spurious **`16.5 sigma`** (`2.48 mas/yr`) false positive. Under 3D inertial propagation, its residual collapses to **`0.028 mas/yr` (`0.18 sigma`)**.
- **Exoplanet Positive Control:** Among `91` Gaia DR4 exoplanet candidates (`gaia_exoplanet_candidates`) matched to Hipparcos-2, **`11`** are recovered at `PMa > 5 sigma`, including **`eps Ind A` (`HIP 108870`)** at **`14.2 sigma`** (`dmu = 2.14 mas/yr`, `dv_perp = 37.0 m/s`, hosting the JWST-imaged super-Jupiter `eps Ind Ab`).
- **Natural-Impostor Veto of Top Detections:** Of `24` quiet stars with `PMa > 5 sigma`, `11` are Gaia DR4 exoplanet candidates and the remaining top non-exoplanet detections are known wide binaries or companion systems just outside the `10"` cut (`37 Cap / HIP 106559` at `49.1 sigma`, `eta Cas A / HIP 3821` at `41.4 sigma`, `41 Arae A / HIP 84720` at `24.3 sigma`, `HD 104731 / HIP 58803` at `17.1 sigma`, `Gliese 570 A / HIP 73184` at `14.2 sigma`).
- **Physical Sensitivity & Thruster Regime:** Median 5-sigma acceleration floor is **`4.75 x 10^-7 m s^-2`** (assuming constant transverse acceleration `a = 2 * dv / dt`; note 28 of 2,808 quiet matched stars, including 2 of 24 `PMa > 5 sigma` stars, lack Gaia DR4 RVs and default to `v_r = 0`).
  - **Passive Shkadov Class-A mirror** (`a = L_sun / (2 c M_sun) = 3.21 x 10^-13 m s^-2`): lies **1.48 million times below** current astrometric sensitivity and cannot be constrained by PMa alone.
  - **Active Caplan / star-lifting mass-ejecting thruster** (`a = Mdot * v_ej / M_sun = 9.51 x 10^-8 m s^-2` at `Mdot = 10^-6 M_sun/yr`, `v_ej = 0.01c`): **0** unexplained quiet isolated stars exceed `a >= 10^-6 m s^-2` (corresponding to `Mdot >= 10^-5 M_sun/yr` at `0.01c`), yielding a nominal 95% CL upper limit of **`< 0.11%`** among quiet Hipparcos-Gaia DR4 FGK dwarfs within 50 pc.

### 2.3 Channel G2-A2: Gaia DR4 66-Month Direct Astrometric Accelerations
- Among `95` `< 50 pc` FGK dwarfs in `gaiadr4.nss_acceleration_astro`, only **`2`** pass our full `is_quiet_single` filter (`5467640122547290880` and `279240223623130752`), and **both** are Gaia DR4 `JerkColour` solutions (explicitly modeling unresolved-binary color-induced photocenter shifts rather than isolated thruster acceleration).

### 2.4 Channel G2-A3: 3D Galactic `(U, V, W)` High-Velocity Kicks vs `[M/H]`
- Across **`3,564`** quiet `< 50 pc` FGK stars with both 3D Galactic velocities and Gaia DR4 RVS calibrated `[M/H]`, **`18`** exceed `v_LSR > 180 km/s`.
- **18 / 18 (100%)** are ancient, metal-poor, alpha-enhanced Galactic halo stars (`[M/H]` from `-2.67` to `-0.71`, `[alpha/Fe]` up to `+0.62`, including a comoving halo wide pair at `595 km/s` and `29.44 pc`).
- **0 / 2,439** metal-rich (`[M/H] > -0.2`) thin-disk stars exceed `180 km/s`, setting a nominal 95% CL upper limit of **`< 0.123%`** (`1.23 x 10^-3`) on violently kicked solar-metallicity thin-disk stars within 50 pc.

### 2.5 Channel G2-B: Gaia DR4 RVS Calibrated Refractory-Element Audit
- Among **`1,343`** kinematically cold (`v_LSR < 50 km/s`), metal-rich (`[M/H] > -0.1`) quiet thin-disk stars with `>= 2` calibrated refractory ratios (`[Mg/Fe]`, `[Si/Fe]`, `[Ca/Fe]`, `[Ti/Fe]` from `gaiadr4.ap_chem`), **`11`** exceed `|z| > 4.0` relative to the sample median (`-0.019 dex`, MAD `0.067 dex`).
- These are consistent with natural high-alpha metal-rich (`h-alpha-mr`) thick-disk interlopers or planetary-engulfment candidates and require GSP-Spec quality-flag filtering plus volatile-element (C, N, O) comparison before invoking artificial star-lifting.

---

## 3. Independent Adversarial Referee Audit (`gpt-6.3-astra`)

All scripts and raw CSVs were independently audited by `codex exec -m gpt-6.3-astra` (`model_reasoning_effort="high"`), which reproduced both JSON outputs and all six 10,000-trial Monte Carlo p-values to machine precision (`results/codex_referee_report.md`). Six concrete referee revisions were implemented directly in code before finalization:
1. Replaced Poisson-only same-host characterization with a **conditional uniform-arrival benchmark** reporting both binomial and Poisson survival p-values.
2. Renamed `spacelike_separated` to `projected_sep_exceeds_c_dt` and added explicit `peakmag <= 18.5` completeness-cut verification.
3. Labeled the `27.7 Gpc^-3 yr^-1` quiescent-host bound explicitly as an **illustrative, assumption-dependent upper limit** and computed quiescent counts dynamically.
4. Applied the exact `is_quiet_single` veto uniformly to `gaiadr4.nss_acceleration_astro` (`5 -> 2` surviving `JerkColour` binary-model sources).
5. Switched `G2-B` from uncalibrated to **calibrated** Gaia DR4 GSP-Spec abundance columns (`*_gspspec_calib`).
6. Corrected the `G2-A3` kicked-thin-disk denominator to the `2,439` metal-rich (`[M/H] > -0.2`) stars (`95% CL < 0.123%`) and logged the `28` quiet Hipparcos-Gaia stars lacking Gaia DR4 RVs.

---

## 4. Reproducibility

```bash
python3 search_g1_twin_novae.py        # Outputs results/g1_twin_novae_results.json
python3 search_g2_star_engineering.py  # Outputs results/g2_star_engineering_results.json
python3 make_chart.py                  # Renders 2400x1800 pal256 twin_novae_star_engineering_v2.png
```
