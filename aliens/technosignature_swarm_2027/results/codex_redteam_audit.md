# REVISE — independent technosignature audit

**Defensible conclusion for REPORT.md** — This search established no convincing technosignature. The Gaia alert null survives requerying both shells. The ZTF significance test is invalid, and the infrared search leaves unresolved candidates. Withdraw the beacon and Dyson-sphere occurrence limits, including the claims in `make_charts.py`.

## 1. SETI ellipsoids

**Geometry passes.** For static Euclidean positions, light-years and Julian years, let $r=d_1=3261.563777/\varpi_{\rm mas}$, $D=d_{\rm SN}$, $u=\cos\theta$, $s=d_2=\sqrt{(D-r)^2+2Dr(1-u)}$. Then
$$
\Delta=r+s-D=\frac{2Dr(1-u)}{s+D-r},\qquad
\sigma_{\Delta,\varpi}=\left|1+\frac{r-Du}{s}\right|r\,\frac{\sigma_\varpi}{\varpi}.
$$
The implementation rationalizes $s-D$ correctly. Independent half-angle evaluation agrees within $10^{-12}$ yr for all 123 distinct saved targets. Use the displayed form with $1-u=2\sin^2(\theta/2)$ near alignment. For the ADQL approximation $P=r(1-u)$, $(\Delta-P)/\Delta=(r-\Delta/2)/D$ for positive delay. This reaches about 0.4% for 1987A, exceeding the claimed 0.05%, but the padding covers the on-window.

**Truncation confirmed.** [ESA TAP](https://gea.esac.esa.int/tap-server/tap/capabilities) caps this query at 50,000. `tap_client.py` checks neither overflow nor counts. Splitting 1987A at 7 mas returned 9,962 + 43,247 distinct rows. Reapplying the script's cuts and 3″ match to [27,076 alerts](https://gsaweb.ast.cam.ac.uk/alerts/alerts.csv) gave

| SN | Shell, saved → checked | On | Controls | Gaia hits on / control |
|---|---:|---:|---:|---:|
| 1987A | 50,000 → 53,209 | 12,882 → 13,657 | 23,050 → 24,520 | 0 / 1 |
| 2023ixf | 26,834 unchanged | 9,992 | 10,207 | 0 / 0 |

1987A's northern on-count stays 1,340. The 2023ixf lower control spans −2.8805 to +0.1195 yr, clipped below +0.05 by the query. [Gaia stopped observing on 15 January 2025](https://www.esa.int/cs/missions/about-us/directorates/science/gaia). Both searches lack full 2024–27 coverage. Fixed coordinates can miss fast movers. The 10/10 injections reuse alert positions and test positional lookup only.

**Timing.** The quoted error propagates parallax alone to first order. Adding 0.017 mas tests sensitivity without changing selection. On the full shells it shifts median absolute timing by 13.20 / 2.17 days (median formal errors 64.05 / 2.08 days) and changes 409 / 45 memberships if reapplied. [DR4 §4.6.3](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu3ast/sec_cu3ast_results/sec_cu3ast_syst.html) gives a −46 μas quasar median and source-dependent bias. Use $\varpi_{\rm corr}=\varpi_{\rm obs}-Z$. The adopted Julian epochs exceed their own MJD conversions by 0.370 / 0.501 days. Specify [discovery versus first light](https://iopscience.iop.org/article/10.3847/2041-8213/ae157a) for 2023ixf.

**Reject the Monte Carlo comparison** (`prong1` lines 381–420). On-source ZTF history spans overlap $\pm\max(0.5,2\sigma_\Delta)$ yr for 8 objects on 4/100 stars and 10 on 10/150. No saved history starts inside tolerance. A span can straddle an empty window. No classifier veto runs. Controls count all 13/100 and 91/150 objects at any epoch. Gaia also compares timed hits to untimed controls. API errors can look empty. Discard $p=0.9665,1.0$ as evidence against an excess. Require unique stars, actual detections, identical time cuts at matched observing epochs, exposure and query-success logs.

## 2. Hephaistos A–G

[Table 5](https://arxiv.org/pdf/2405.02927) IDs and DR4 astrometry check out. RUWE 0.968–1.042, zero reported Gaia neighbors within 6″, and independent NSS/pair queries returned no matches. The scripts swallow table failures. These checks cannot exclude unresolved companions or obscured galaxies.

I refit 9.95–10.51 yr of IRSA W1/W2 centroid data. The A–G projections $R=\boldsymbol\mu_{\rm N}\cdot\boldsymbol\mu_{\rm G}/|\boldsymbol\mu_{\rm G}|^2$ are 0.939, 0.842, 0.977, 0.844, 0.823, 1.265, 0.955. $R=1$ permits arbitrary perpendicular motion. Fit both components with covariance, parallax and scan systematics. NEOWISE never tests the W3/W4 source. [JWST resolves D and E as background contamination](https://arxiv.org/abs/2607.09460). [Archival work flags B and C](https://arxiv.org/abs/2607.03619), including a 3.75″ interloper near C. [Ren et al.](https://arxiv.org/abs/2405.14921) give B's radio offset as 0.4″. Correct the 1.5″ entry. D's W1 constancy has nominal $p=0.0185$ before multiple testing.

**C — likely artifact, cosmic ray unproven.** IRSA frame [21023r010](https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/3r/21023r/010/21023r010-w2-int-1b.fits), MJD 59117.24500089, has W2 $11.772\pm0.050$, [poor profile fit](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html) 9.676, nearby [bit-28 outliers](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec4_2a.html), and W2 13.927 / 14.183 about 3.14 h either side. Removing only this exposure with original weights and floor changes the visit from 13.549 to 14.189 and $\chi^2_\nu$ from 16.130 to **0.791** (21 visits, 20 dof). `prong2b` lines 238–252 hard-code the note, drop a whole visit and assume 0.035 mag errors. Its scatter of 0.0332 mag and reduced χ² of 0.897 describe that separate test.

## 3. Fresh 100 pc scan

I reproduced 67,781 DR3–AllWISE rows and 55 unique candidates via `prong2b`. Cuts are $\varpi\ge10$ mas, S/N ≥20 in parallax, $|b|>20^\circ$, RUWE <1.4, W3 error <0.155 mag (approximately S/N >7), `cc_flags=0000`, `ext_flag=0`, then W1−W3 ≥1.5. This is a W3-selected sample. The alternate `prong2` entry point writes a different scan to the same JSON.

* 22 first-match exclusions leave **33**, without survivor NEOWISE follow-up in this path. NSS, crowding, CMD, saturation and variability flags screen risk, without establishing physical causes. Both “dropped” IDs have probable DR4 counterparts in `dr3_neighbourhood`.
* Lines 142–146 propagate DR3 positions (2016.0) from 2017.5, shifting predicted positions by $-1.5\,{\rm yr}\,\boldsymbol\mu$. Using DR4 coordinates consistently changes source 4752399493622045696 from 2.003″ to 0.272″. Its later ultracool cut still applies.
* The chart's W2−W3 ≥1 and $M_G<15$ yield **26**, comprising 20 VARIABLE, 5 NON_VARIABLE and 1 POSSIBLE (3016344300643637760). The hard-coded 25 drops the latter. Neither W3 faintness nor the assumed 0.8 deg⁻² background proves contamination.

**95% limits.** For zero successes in $N$ independent, equally sensitive trials, $p_{95}=1-0.05^{1/N}$. Saved Gaia denominators give 0.02325% / 0.02998% (full 1987A 0.02193%). For 67,781, the hypothetical zero-count value is **0.004420%**. These bound the probability of a recorded hit under that model. The scan has survivors and no measured completeness at $L_{\rm waste}/L_\star>0.1$. For known efficiencies solve $\prod_i(1-f_{95}\epsilon_i)=0.05$ after resolving candidates and calibrating selection, temperature, blending, cadence and veto losses.

**Static check PASS.** Recursive Python AST parse found zero `ast.Assert` nodes across all five Python files.
