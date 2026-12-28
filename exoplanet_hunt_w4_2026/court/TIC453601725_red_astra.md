# TIC 453601725 | RED TEAM VERDICT: KILL

**Confirmed double-lined eclipsing binary. Decisive rejection.**

### 1. Fatal evidence

[Gaia DR3’s published orbital solution](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=select+%2A+from+gaiadr3.nss_two_body_orbit+where+source_id%3D5871568499564025472) identifies the target itself, source 5871568499564025472, as an SB2 spectroscopic binary.

| Measurement | Value |
|---|---:|
| Gaia orbital period | 5.56674045 ± 0.00015453 d |
| TESS period | 5.5666748 d |
| Period discrepancy | 5.67 seconds |
| Primary RV semiamplitude | 77.87 km/s |
| Secondary RV semiamplitude | 76.03 km/s |
| Minimum component masses | 1.04 and 1.06 M☉ |

Both components are stars.

### 2. The dossier missed a massive secondary eclipse

Independent extraction from six cached TESS pixel sectors reveals a secondary at **phase 0.51602**, displaced 2.14 hours from phase 0.5. The pipeline’s fixed ±1.153-hour secondary window missed its center.

Using quality-zero cadences, a 1.5-pixel aperture, rim subtraction and local linear baselines, I measured median central depths of:

- **Primary:** 31,825 ppm across 28 events.
- **Secondary:** 31,128 ppm across 26 events.

Every measured event was positive. Both eclipses peak on the target pixel in every sector. The dossier’s 72.6 ppm secondary and 0.09σ odd-even result are misleading diagnostics here.

### 3. Other false-positive hypotheses

The sole viable Gaia neighbor lies 27.99″ northwest and requires a 65.1% eclipse under the dossier’s G-band dilution model. Difference-image localization, aperture ratio 1.01 and rim shift −2.14σ disfavor that explanation.

T23/T14 = 0.203 supports grazing geometry. T14 = 2.562 hours remains below the 4.307-hour circular benchmark. The repeated raw-pixel eclipses strongly disfavor instrumental artifacts.

[Villanova](https://tessebs.villanova.edu/453601725) independently lists this system as staged for inclusion in its TESS EB catalog. [ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=453601725) shows zero TOIs or CTOIs. No TCE or relevant indexed arXiv result surfaced.

### 4. Critical test

**Already satisfied by Gaia spectroscopy.** Retire the candidate. If independent replication is required, obtain high-resolution spectra at phases 0.25 and 0.75. Expect two stellar line systems separated by approximately 154 km/s that exchange velocity sides.

**Confidence: decisive. No planet follow-up warranted.**

[Saved Red Team brief](court/TIC453601725_red_astra.md)