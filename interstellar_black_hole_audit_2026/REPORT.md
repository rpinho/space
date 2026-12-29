# Falling Into a Black Hole: *Interstellar*'s Gargantua vs. Real Observed Black Holes

**A Real-Data-Anchored General Relativity Audit & Kerr / Painlevé-Gullstrand Ray-Tracing Simulation**

---

## 1. Executive Summary

What actually happens if you fall into a black hole, and how close did *Interstellar*'s **Gargantua** come to real General Relativity? Using primary observational data from the **Event Horizon Telescope (EHT)** (`M87*`, `Sagittarius A*`), the **LIGO/Virgo/KAGRA GWOSC GWTC catalog** (340 unique non-marginal binary black hole remnants with $m_1, m_2 \ge 3\,M_\odot$ carrying release labels GWTC-2.1 through GWTC-6.0, including `GW150914`, `GW190521`, and `GW231123`), and Kip Thorne & Oliver James's primary technical paper (*Class. Quantum Grav.* 32, 065001, `arXiv:1502.03808`), we perform a General Relativity audit and physics-ray-traced visualization (procedural disk/starfield textures; zero AI-generated imagery).

### Key Verified Findings

1. **You Survive Crossing the Event Horizon of Every Supermassive Black Hole - and Die Thousands of km *Outside* Every LIGO Black Hole:**
   - Along an equatorial principal-null-aligned infall ($E = 1$, Carter constant $K = (L_z - aE)^2 = 0$), the radial tidal stretching acceleration across a $1.80\text{ m}$ astronaut is $a_{\text{tidal}}(r) = \frac{2GM}{r^3} L$.
   - Setting $a_{\text{tidal}}(r_+) = 10g$ ($98.0665\text{ m/s}^2$) yields an exact **critical spaghettification mass** of **$M_{\text{crit}}(10g) = 13{,}753\,M_\odot$** for Schwarzschild ($a_* = 0$, $r_+ = 2r_g$) and **$38{,}899\,M_\odot$** ($2\sqrt{2}\times$ higher, since halving $r_+$ raises tides $8\times$) for extremal Kerr ($a_* \to 1$, $r_+ \to r_g$). At $100g$ (fatal skeletal/tissue rupture), $M_{\text{crit}}(100g) = 4{,}349\,M_\odot$ ($a_* = 0$).
   - **LIGO `GW150914` (`61.5 M_sun`, paired GWTC-2.1 `a* = 0.68`; GWTC-1 `63.1 M_sun`, `a* = 0.69`):** Event horizon $r_+ = 157.4\text{ km}$, while $10g$ spaghettification strikes at $r_{\text{spagh}} = 6{,}691.5\text{ km}$ - **`6,534 km` outside the event horizon**! Tidal pull at $r_+$ is **$768{,}000\,g$**. Across all **340 unique non-marginal BBH remnants** ($m_1, m_2 \ge 3\,M_\odot$, `11.94–222.0 M_sun`, heaviest `GW231123_135430` in `GWTC-4.1`, retained release labels GWTC-2.1 through GWTC-6.0; the 492-entry snapshot also contains 7 low-secondary/NSBH/BNS events including `GW170817`, `GW200115`, and `GW250206_212530` plus 145 non-marginal entries without published `final_mass_source`, totaling $340 + 7 + 145 = 492$), **340/340 (100%)** shred an astronaut thousands of kilometers outside the horizon.
   - **EHT `Sagittarius A*` (`4.297e6 M_sun` paired with `D = 8.277 kpc`, VLTI GRAVITY 2022 / EHT Paper I Table 1, ring `51.8 +/- 2.3 uas`):** Tidal pull at $r_+$ is only **$2.77 \times 10^{-4}\,g$** - completely imperceptible. Proper time inside: **$28.2\text{ s}$** ($a_* = 0$, $r_s \to 0$), **$17.3\text{ s}$** ($a_* = 0.90$, equatorial $K = 0$, $r_+ \to r_-$), or **$9.5\text{ s}$ / $11.0\text{ s}$** ($a_* = 0.90$, $L_z = 0$, $r_+ \to r_-$ / $r_+ \to 0$).
   - **EHT `M87*` (`6.5e9 M_sun`, `D = 16.8 Mpc`, `i = 17 deg`, ring `42 +/- 3 uas`):** Tidal pull at $r_+$ is **$1.21 \times 10^{-10}\,g$**. You live for **$11.86\text{ hours}$** ($a_* = 0$, $r_s \to 0$), **$7.26\text{ hours}$** ($a_* = 0.90$, $K = 0$, $r_+ \to r_-$), or **$4.01\text{ hours}$ / $4.61\text{ hours}$** ($a_* = 0.90$, $L_z = 0$, $r_+ \to r_-$ / $r_+ \to 0$) on your own wristwatch *inside* the event horizon!

2. **Three Documented Hollywood Compromises in *Interstellar*'s Gargantua (`James et al. 2015`, pp. 26–29):**
   - **Spin slowed to $a_* = 0.60$ for visuals:** Miller's planet's 1-hour-to-7-year ($61{,}362\times$) time dilation requires near-extremal spin ($1 - a_* \approx 1.33 \times 10^{-14}$, Thorne 2014 *The Science of Interstellar* / ISCO derivation here), while `James et al. (2015)` uses $a_* = 0.999$ (ISCO dilation $\approx 13.8\times$) for its astrophysical lensing plots. Because fast spin flattens the left edge of the black hole shadow into a D-shape, Nolan and Paul Franklin slowed the visual spin to $a_* = 0.60$ (p. 26).
   - **Relativistic Doppler beaming ($I_{\text{bol}} \propto g^4$) and color shift turned OFF:** In our Kerr Boyer-Lindquist Hamiltonian ray-tracer (using exact ZAMO camera frequency $(1 - \omega_0 L_z)/\alpha_0$), even at the slowed spin $a_* = 0.60$ and camera inclination $i = 86.56^\circ$, escaping disk photons span $g \in [0.3335, 1.5535]$ (matching James et al. 2015 p. 26: "factors of order 1.5 and 0.4"), yielding a **$470.6\times$ transfer-factor ratio** $(g_{\max}/g_{\min})^4$. At $a_* = 0.999$ ($r_{\text{ISCO}} = 1.182\,r_g$), the approaching equatorial limb reaches $g = 1.7530$ while the receding limb fades into dim redshifted darkness. Nolan turned both off for symmetry.
   - **Cooper's horizon plunge was faked by hand:** Because Double Negative's DNGR code used Boyer-Lindquist coordinates (singular at $r = r_+$), James & Thorne explicitly note (pp. 28–29) that Cooper's plunge inside the horizon was hand-composited by VFX artists. Our C ray-tracer (`scripts/kerr_raytrace.c`) renders a **Schwarzschild** free-fall plunge smoothly across $r = 2M$ down to $r = 0.25M$ in **Painlevé-Gullstrand coordinates** with zero coordinate singularity.

---

## 2. Primary Observational Data Provenance (`raw_sources/`)

All observational parameters are anchored directly to primary files downloaded into `raw_sources/`:

| Source | Primary File in `raw_sources/` | Direct Verification Result |
|---|---|---|
| **EHT M87\* (2017 VLBI)** | `eht_m87_2017_095_hi_StokesI.csv` (6,458 visibilities @ `229.07 GHz`) & `eht_2019_m87_paper6.pdf` | Short-baseline flux `1.12 Jy`; 1D azimuthally-binned minimum in `[2.0, 4.4] G-lambda` sits at `3.90 G-lambda` (Bessel $J_0$ `40.5 uas`; EHT Paper VI directional first null `~3.4 G-lambda`, published ring `42 +/- 3 uas`, $M = 6.5 \times 10^9\,M_\odot$, $D = 16.8\text{ Mpc}$, $i = 17^\circ$). |
| **EHT Sgr A\* (2017 VLBI)** | `eht_sgra_2017_hi_StokesI.csv` (13,357 visibilities @ `228.19 GHz`) & `eht_2022_sgra_paper1.pdf` | Short-baseline flux `2.53 Jy`; this single-day/band CSV has `0` baselines in `[2.5, 3.0] G-lambda` (where EHT Paper I p. 6 locates the first minimum near `~3.0 G-lambda`), while extending our 1D bin search to `[2.0, 7.2] G-lambda` cleanly recovers Paper I's second deep minimum at `6.50 G-lambda` (`0.011 Jy`). Published EHT ring: `51.8 +/- 2.3 uas`; paired VLTI GRAVITY 2022 mass/distance (Paper I Table 1): $M = 4.297 \times 10^6\,M_\odot$, $D = 8.277\text{ kpc}$. |
| **LIGO/Virgo/KAGRA GWOSC** | `gwosc_gwtc.json` (492 entries across GWTC-1 through GWTC-6.0), `gw150914_gwtc1_v3.json`, `gw150914_gwtc21_v4.json` | 340 unique non-marginal BBH remnants with $m_1, m_2 \ge 3\,M_\odot$ and published `final_mass_source` (`11.94–222.0 M_sun`, retained release labels GWTC-2.1 through GWTC-6.0, heaviest `GW231123_135430` in GWTC-4.1; 7 low-secondary/NSBH/BNS events including `GW170817` and `GW250206_212530` plus 145 non-marginal entries without `final_mass_source` excluded; $340+7+145=492$). Paired GWTC-2.1 values: `GW150914` $M_f = 61.5\,M_\odot, a_* = 0.68$; `GW190521` $M_f = 147.4\,M_\odot, a_* = 0.62$. |
| ***Interstellar* DNGR Paper** | `james_thorne_2015_interstellar.pdf` (`arXiv:1502.03808`, CQG 32, 065001) | $M = 10^8\,M_\odot$, visual $a_* = 0.60$, paper $a_* = 0.999$, camera $\theta_c = 86.56^\circ$, Doppler off, plunge hand-composited (pp. 24–29). |

---

## 3. Exact General Relativity Comparison Table

Computed via exact quadrature (`scipy.integrate.quad`, `epsrel = 1e-13`) in `scripts/bh_gr_audit.py` (`results/bh_plunge_real_data_audit.json`) using IAU 2015 $GM_\odot = 1.3271244 \times 10^{20}\text{ m}^3/\text{s}^2$, $c = 299{,}792{,}458\text{ m/s}$, and astronaut height $L = 1.80\text{ m}$.

We report **three exact radial free-fall geodesics from rest at infinity ($E = 1$):**
- **Schwarzschild ($a_* = 0$):** $\dot{r}^2 = 2M/r \implies \tau(r_s \to 0) = \frac{4}{3}\frac{GM}{c^3}$.
- **Kerr equatorial $K = 0$ ($L_z = a$):** $\dot{r}^2 = \frac{2M}{r} - \frac{a^2}{r^2}$ (consistent with the exact Weyl tidal eigenvalue $2GM/r^3$; turns around at $r = a^2/(2M) < r_-$, so we report $\tau(r_+ \to r_-)$).
- **Kerr equatorial $L_z = 0$ ($K = a^2$):** $\dot{r}^2 = \frac{2M}{r}\left(1 + \frac{a^2}{r^2}\right)$ (reaches $r = 0$; we report $\tau(r_+ \to r_-)$ / $\tau(r_+ \to 0)$).

| Black Hole | Mass ($M_\odot$) | Spin $a_*$ | $r_+$ (km) | $r_{\text{spagh}} - r_+$ (km) | Tide at $r_+$ ($g$) | Survives Horizon? | $\tau$ Schw ($r_s \to 0$) | $\tau$ Kerr $K=0$ ($r_+ \to r_-$) | $\tau$ Kerr $L_z=0$ ($r_+ \to r_-$ / $0$) |
|---|---:|---:|---:|---:|---:|:---:|---:|---:|---:|
| **LIGO GW150914** | `61.5` | `0.68` | `157.4` | `6,534` out | `7.68e+05` | **NO** | `0.404 ms` | `0.365 ms` | `0.247 / 0.251 ms` |
| **LIGO GW190521** | `147.4` | `0.62` | `388.4` | `8,567` out | `1.23e+05` | **NO** | `0.968 ms` | `0.906 ms` | `0.644 / 0.651 ms` |
| **EHT Sgr A\*** | `4.297e6` | `0.90` | `9.11e6` | `0` (inside) | `2.77e-04` | **YES** | `28.2 s` | `17.3 s` | `9.54 / 11.0 s` |
| **Gargantua (Movie)** | `1.00e8` | `0.60` | `2.66e8` | `0` (inside) | `2.59e-07` | **YES** | `10.95 min` | `10.33 min` | `7.48 / 7.54 min` |
| **Gargantua (Real)** | `1.00e8` | `0.999` | `1.54e8` | `0` (inside) | `1.33e-06` | **YES** | `10.95 min` | `44.0 s` | `22.0 / 124.5 s` |
| **EHT M87\*** | `6.50e9` | `0.90` | `1.38e10` | `0` (inside) | `1.21e-10` | **YES** | **`11.86 hr`** | **`7.26 hr`** | **`4.01 / 4.61 hr`** |

---

## 4. Ray-Tracing Diagnostics & Deliverables

All ray-tracing diagnostics are written directly by `scripts/kerr_raytrace` to `results/raytrace_diagnostics.json` and read programmatically by `scripts/bh_gr_audit.py`:

- **Kerr Boyer-Lindquist Hamiltonian Ray-Tracer (`scripts/kerr_raytrace.c`):**
  - Integrates $(r, \theta, \phi, p_r, p_\theta)$ via RK4 with exact Carter-separated Hamiltonian $H = \frac{1}{2}g^{\mu\nu}p_\mu p_\nu = 0$, exact ZAMO camera frequency $(1 - \omega_0 L_z)/\alpha_0$, and capture radius $r_+ + 0.002M$ (strictly inside the prograde photon orbit $1.0521M$ even at $a_* = 0.999$).
  - **Hollywood Gargantua ($a_*=0.60, i=86.56^\circ$):** `g = [0.3335, 1.5535]`, `(g_max/g_min)^4 = 470.6x`, `max|H|_escaped (all steps) = 1.64e-5`, `max|H|_all = 1.19e-3`, `exhausted_rays = 960 / 442,368` (`0.22%`, hit step limit without background sky paint; may carry earlier disk crossings).
  - **Real Physics Gargantua ($a_*=0.999, i=86.56^\circ$):** `g = [0.0208, 1.7530]`, `max|H|_escaped (all steps) = 6.97e-5`, `max|H|_all = 11.4` (1/$\Delta$ amplification on near-horizon captured rays), `exhausted_rays = 1,322 / 442,368` (`0.30%`, no background sky paint).
- **Schwarzschild Painlevé-Gullstrand Horizon-Crossing Plunge (`scripts/kerr_raytrace.c`):**
  - Integrates $\frac{d^2 r}{d\lambda^2} = \frac{L^2 (r - 3)}{r^4}$ from the raindrop tetrad ($E_\infty = 1 + \sqrt{2/r}\,n_{\hat{r}}$, $g_{\text{sky}} = 1/E_\infty$, with `g_sky` clamped to `[0.2, 3.0]` and plunge disk `g` clamped to `[0.05, 3.5]` in `g^4` for HDR tone-mapping, and zero artificial glow).
  - **Shadow half-angle verification (numerical vs. exact analytic):**
    - $r = 2.00M$ (event horizon): **`42.104 deg`** vs. exact **`42.103 deg`** ($180^\circ - 2\arctan(3\sqrt{3}/2)$)
    - $r = 1.25M$ (Panel 3, inside horizon): **`49.818 deg`** vs. exact **`49.813 deg`**
    - $r = 0.25M$ (final plunge frame): **`70.454 deg`** vs. exact **`70.273 deg`**
- **Visual Deliverables:**
  - `figures/interstellar_vs_real_bh_card_pal256.png` - `1600x1200` (`4:3`) indexed 256-color PNG editorial card (`163 KB`, `0.37x` Q85 JPG, `@rpinho_sci` watermark, plain 5th-grade English, zero AI art).
  - `figures/kerr_plunge_preview.mp4` - 120-frame (`4.0 s`, `30 fps`, `H.264`) Schwarzschild Painlevé-Gullstrand plunge animation from $8.0\,r_s$ smoothly across $1.0\,r_s$ to $0.125\,r_s$ (`@rpinho_sci` watermark, zero AI b-roll).
