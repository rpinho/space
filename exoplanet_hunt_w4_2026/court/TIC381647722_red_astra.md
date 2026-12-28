**KILL | TIC 381647722. The 3.2291769-day signal is an alias of a nearby eclipsing binary.**

### 1. The 42″ search missed the culprit

[Gaia DR3 5963381461354359168](https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT%20*%20FROM%20gaiadr3.vari_eclipsing_binary%20WHERE%20source_id%3D5963381461354359168) (TIC 381647770) lies **44.75″ northeast**, just outside the dossier search radius. Gaia reports primary and secondary eclipses of 0.614 and 0.566 mag.

- Gaia orbital period = 0.379903289 d
- 8.5 × orbital period = 3.229177955 d
- Candidate period = 3.229176900 d
- **Discrepancy = 0.091 seconds**

The candidate fold selects every 17th eclipse, alternating primary and secondary.

### 2. Archival evidence is decisive

**The dossier’s negative TCE flag is wrong.** The [MAST SPOC Sectors 1 to 69 validation report](https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TESS/product/tess2018206190142-s0001-s0069-0000000381647722-00810_dvr.xml) contains two TCEs at 0.3799050 and 0.3799046 d, depths 199.8 and 169.3 ppm.

Difference images place them 45.86 ± 2.53″ and 45.49 ± 2.53″ from the target, respectively **1.83″ and 1.67″ from the cataloged binary**.

The dossier PRF fit allowed only ±1.5 pixels per axis. The binary exceeds that bound in all six cutouts, invalidating the reported 2.1″ mean offset as an exclusion.

### 3. Independent pixel subtraction confirms contamination

Depth grows from 82.3 to 263.0 ppm between radii 1.5 and 3.0 pixels. Rim shift is only 0.59σ.

I fitted five Fourier harmonics at Gaia’s period separately per sector, excluding ±4.2 hours around predicted candidate events.

Across 41 events, mean 3-pixel depth collapsed from **261.3 ± 21.8 to 15.5 ± 21.0 ppm** (event SEM). Residual SAP and DET depths were 23.6 ± 17.9 and 44.7 ± 16.8 ppm. Neither establishes a separate planet.

The 0.415 duration ratio, physically permissible 1.657 h duration, 2.35σ odd-even mismatch and negative secondary depth are individually inconclusive.

### 4. Critical test

**KILL already established.** No additional telescope allocation warranted.

To challenge the verdict, obtain LCOGT 1 m Sinistro resolved photometry of both stars at BTJD 1631.45118 + 3.2291769 × N and intervening binary eclipses approximately 4.56 hours apart. Reopening requires a repeatable independent transit on TIC 381647722 after isolating the binary.