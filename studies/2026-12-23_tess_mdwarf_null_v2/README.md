# Blind transit search of 45 nearby M dwarfs (TESS 2-min data)

2026-12-23. **Result: no planet candidates.** 21 threshold crossings on 8 stars, all rejected.

## Sample
- TIC query: d < 25 pc, Tmag < 12, 2400 < Teff < 4000 K gave 2279 stars. Cuts on radius (0.08-0.68 Rsun), log g > 4.4 and duplicate flags left 2101.
- Removing every star in the ExoFOP TOI and CTOI lists, the NASA Exoplanet Archive TOI table, or hosting a known transiting planet left 2045. Of these, 1215 have at least 3 sectors of SPOC 2-min data.
- The 45 with the highest expected SNR for a 1.5 Re planet were searched. The ranking rule was fixed before any light curve was opened. It favours small, late M dwarfs, so this is not a representative M-dwarf sample.
- Searched stars: Tmag 7.1-11.9, d 3.6-14.5 pc, 3-10 sectors each (the 10 most recent if more exist), 313 sector light curves, all downloaded successfully.
- Five stars host known non-transiting planets: GJ 1061, Teegarden's Star, G 261-6, Wolf 1069, Kapteyn's Star. They were kept.

## Method
- PDCSAP flux, quality = 0, flares removed, 6-min bins, biweight detrending. The 13 stars with a strong rotation signal under 2 d also had a Fourier model removed.
- BLS over 0.3-15 d across the full baseline, top 5 peaks per star.
- Threshold crossing: white-noise SNR >= 7, red-noise SNR >= 6, at least 3 observed transits.
- Vetting: odd-even depth, secondary at phase 0.5 and any other phase, depth per sector, leave-one-sector-out, single-event dominance, detrending window, rotation alias, duration. A centroid shift is recorded but not used as a flag.
- Control: the same search on the sign-inverted light curves.

## Results
| | Threshold crossings | Stars |
|---|---|---|
| Real light curves | 21 | 8 |
| Inverted light curves | 55 | 17 |

The inverted control has more crossings than the real data, so nothing here stands above the false-alarm level. The control is not perfectly symmetric, because flare removal and clipping act on upward points only.

Each star, least bad first (`results/candidates.json` lists all 21 crossings):

| TIC | Best P (d) | SNR white / red | Why rejected |
|---|---|---|---|
| 75160399 | 11.163 | 10.3 / 6.5 | Inverted curve gives SNR 10.9 at 12.58 d; depth varies 84-1512 ppm by sector |
| 247463344 | 12.723 | 7.5 / 9.0 | Two of 11 events carry the signal; fails leave-one-sector-out |
| 352617553 | 0.796 | 20.7 / 20.5 | Residual 0.114 d variability; as strong when inverted |
| 391039604 | 1.290 | 14.5 / 10.3 | Continuous sinusoid at a multiple of the 0.258 d rotation signal |
| 419692115 | 0.311 | 17.0 / 7.8 | Rotation residual; as strong when inverted |
| 58998044 | 9.336 | 9.1 / 9.0 | One event (BTJD 3236.02), a PDCSAP background ramp with no dip in SAP |
| 370955883 | 0.980 | 8.7 / 6.6 | Twice the 0.49 d rotation period; as strong when inverted |
| 190138951 | 0.331 | 8.2 / 7.1 | Residual 0.17 d variability; equal secondary |

## Sensitivity (injection-recovery)
Transits injected into the raw 2-min flux, 1350 in total, impact parameter 0-0.8. Fraction recovered:

| Rp (Re) | 0.5-2 d | 2-6 d | 6-15 d |
|---|---|---|---|
| 0.50 | 0.87 | 0.42 | 0.17 |
| 0.75 | 0.99 | 0.88 | 0.59 |
| 1.00 | 1.00 | 0.98 | 0.84 |
| 1.50 | 1.00 | 1.00 | 0.96 |
| 2.00 | 1.00 | 1.00 | 1.00 |

These searched only within 1% of the true period, so they are slightly optimistic. They measure detection, not vetting.

A stricter end-to-end test put one 1.0 Re planet (1-12 d) in each of 28 random stars and ran the full blind search. 25 were recovered at the right period and the other 3 at exactly half of it, or a multiple of that half.

**Vetting is not lossless.** 6 of those 25 real injections picked up at least one flag, mostly "sector-inconsistent depth", which is too strict. Every real-data crossing also carries that flag, so rejections rest on the specific reasons above, not on the flag count.

## Catalog checks
- **ExoFOP-TESS:** all 45 stars queried individually; none has a TOI or CTOI.
- **NASA Exoplanet Archive:** no known transiting planets (bulk table match by TIC ID).
- **Gaia DR3:** RUWE for all 45. Ten exceed 1.4 (possible unresolved companions), including TIC 58998044 (1.61) and 352617553 (1.42). Neighbour counts are in `results/stars.json`. They are missing for the 3 fastest-moving stars and may be incomplete for other high-proper-motion stars.
- **SIMBAD: not done.** The service returned HTTP 404 on every endpoint tried. With no surviving candidate, this does not change the result.

## Limits
- This excludes most transiting planets of about 1 Re and larger within 0.3-15 d for these 45 stars, apart from highly grazing ones. Injections did not cover periods under 0.5 d.
- A null here says nothing about non-transiting planets, and was not turned into an occurrence rate.
- The harmonic model for fast rotators was added after a 3-star smoke test. The SNR thresholds were set after seeing that test and the first 3 lines of the full run.
- No independent referee has checked this.

## Reproduce
Run `scripts/` 01, 02, 03, 03b, 04, 05, 06, 07, 08, 09 in order with `.venv/bin/python`. The four catalog CSVs in `data/cat/` were downloaded with curl on 2026-12-23. `results/gaia_highpm.json` (3 stars) came from a one-off query at proper-motion-corrected positions. Light curves and the environment are git-ignored.
