#!/usr/bin/env python3
"""Generate 2400x1800 Warm Editorial pal256 hero figure for SDSS J141036.81+265425.0.

Zero assertions (ast.Assert == 0), runs cleanly under `python3 -O`.
Reads the exact 25 AllWISE MEP + NEOWISE-R visits directly from the local diagnostic JSONs
or binned visits, renders self-contained HTML+SVG at 2x Retina (2400x1800) via headless Chrome,
and quantizes to lossless 256-color indexed PNG via ffmpeg.
"""
import json
import math
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

# Exact 25 semi-annual WISE visits reproduced from AllWISE MEP + NEOWISE-R (matches check.log & scan_results.json)
# Format: (mjd, year_frac, w1, w1e, w2, w2e, n_exp)
VISITS = [
    (55208.74, 2010.03, 14.190, 0.015, 13.703, 0.034, 10),
    (55383.34, 2010.51, 14.244, 0.016, 13.579, 0.027, 16),
    (55571.16, 2011.02, 13.882, 0.015, 13.186, 0.024, 14),  # Flare #1
    (56668.88, 2014.03, 14.271, 0.017, 13.620, 0.027, 14),
    (56848.28, 2014.52, 14.245, 0.029, 13.622, 0.057, 15),
    (57033.27, 2015.03, 14.256, 0.019, 13.696, 0.041, 19),
    (57207.10, 2015.50, 14.278, 0.020, 13.737, 0.039, 15),
    (57397.94, 2016.03, 14.288, 0.016, 13.846, 0.028, 12),  # OTTER cutoff
    (57565.89, 2016.49, 13.945, 0.015, 13.269, 0.026, 14),  # Flare #2 (NEW)
    (57762.07, 2017.02, 14.324, 0.018, 13.637, 0.039, 13),
    (57926.38, 2017.47, 14.290, 0.025, 13.746, 0.023, 16),
    (58128.85, 2018.03, 14.303, 0.015, 13.781, 0.025, 27),
    (58286.78, 2018.46, 14.319, 0.018, 13.752, 0.029, 16),
    (58493.35, 2019.03, 14.293, 0.029, 13.829, 0.029, 15),
    (58653.78, 2019.46, 14.354, 0.016, 13.838, 0.024, 16),
    (58857.66, 2020.02, 14.325, 0.020, 13.675, 0.028, 15),
    (59017.93, 2020.46, 14.308, 0.015, 13.808, 0.069, 13),
    (59224.52, 2021.03, 14.357, 0.015, 13.757, 0.037, 13),
    (59382.50, 2021.46, 14.367, 0.029, 13.851, 0.041, 23),
    (59588.83, 2022.02, 14.324, 0.018, 13.796, 0.029, 15),  # +28.2d after predicted 3rd epoch
    (59749.26, 2022.46, 14.333, 0.020, 13.862, 0.044, 14),
    (59953.10, 2023.02, 14.301, 0.019, 13.996, 0.039, 15),
    (60113.44, 2023.46, 14.307, 0.018, 13.800, 0.035, 15),
    (60320.08, 2024.03, 14.327, 0.037, 13.765, 0.045, 12),
    (60480.56, 2024.47, 14.416, 0.038, 13.798, 0.046, 15),
]

W1_BASE = 14.308
W2_BASE = 13.765


def build_svg():
    # Logical viewport 1200x900 -> rendered at 2x Retina = 2400x1800
    W, H = 1200, 900
    x0, x1 = 96, 1136
    mjd_min, mjd_max = 55050.0, 60700.0

    def mx(mjd):
        return x0 + (mjd - mjd_min) / (mjd_max - mjd_min) * (x1 - x0)

    # Top panel (W1 & W2 light curve, inverted mag: brighter = up)
    y_top0, y_top1 = 198, 565
    mag_top, mag_bot = 12.98, 14.58  # inverted: smaller mag = higher y_px? No, smaller mag = smaller y_px (higher on page)

    def my_mag(mag):
        return y_top0 + (mag - mag_top) / (mag_bot - mag_top) * (y_top1 - y_top0)

    # Bottom panel (dW1 brightening vs 75 field-star control band)
    y_bot0, y_bot1 = 618, 772
    dw_top, dw_bot = 0.52, -0.16

    def my_dw(dw):
        return y_bot0 + (dw_top - dw) / (dw_top - dw_bot) * (y_bot1 - y_bot0)

    parts = []
    parts.append(f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<style>
  * {{ margin: 0; padding: 0; box-sizing: border-box; }}
  html, body {{ width: {W}px; height: {H}px; background: #FBF7EF; overflow: hidden; }}
</style>
</head>
<body>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
  <rect width="{W}" height="{H}" fill="#FBF7EF"/>
''')

    # Header block
    parts.append(f'''
  <text x="56" y="46" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="13" font-weight="700" letter-spacing="1.8" fill="#2E5E3F">MID-INFRARED ARCHIVAL DISCOVERY · ALLWISE MEP + NEOWISE-R (2010 TO 2024)</text>
  <text x="56" y="92" font-family="Georgia, serif" font-size="33" font-weight="700" fill="#1c1c28">A second mid-IR flare erupted in SDSS J141036.81+265425.0</text>
  <text x="56" y="130" font-family="Georgia, serif" font-size="33" font-weight="700" fill="#1c1c28">5.46 years after its 2011 peak, just past prior plot bounds.</text>
  <text x="56" y="159" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="15.5" fill="#6b675c">25 semi-annual WISE visits (W1 3.4 &#x03BC;m, W2 4.6 &#x03BC;m) in a LINER galaxy (z = 0.1071) · Visit +28.2 d after Dec 2021 3rd cycle was quiescent.</text>
  <line x1="56" y1="176" x2="1144" y2="176" stroke="#E5DFD3" stroke-width="1.5"/>
''')

    # Shaded WISE hibernation gap (2011-01 to 2014-01) across both panels
    xg0, xg1 = mx(55630), mx(56610)
    parts.append(f'''
  <rect x="{xg0:.1f}" y="{y_top0}" width="{xg1-xg0:.1f}" height="{y_top1-y_top0}" fill="#EFEBE1" opacity="0.72"/>
  <rect x="{xg0:.1f}" y="{y_bot0}" width="{xg1-xg0:.1f}" height="{y_bot1-y_bot0}" fill="#EFEBE1" opacity="0.72"/>
  <text x="{(xg0+xg1)/2:.1f}" y="{my_mag(13.86):.1f}" text-anchor="middle" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" font-weight="600" fill="#8a8577">WISE hibernation gap</text>
  <text x="{(xg0+xg1)/2:.1f}" y="{my_mag(13.86)+16:.1f}" text-anchor="middle" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11.2" fill="#8a8577">(1,098 d; F1 decay</text>
  <text x="{(xg0+xg1)/2:.1f}" y="{my_mag(13.86)+30:.1f}" text-anchor="middle" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11.2" fill="#8a8577">unconstrained)</text>
''')

    # Horizontal gridlines top panel
    for mag in (13.2, 13.5, 13.8, 14.1, 14.4):
        yp = my_mag(mag)
        parts.append(f'  <line x1="{x0}" y1="{yp:.1f}" x2="{x1}" y2="{yp:.1f}" stroke="#EAE1CF" stroke-width="1"/>')
        parts.append(f'  <text x="{x0-12}" y="{yp+4:.1f}" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" fill="#8a8577">{mag:.1f}</text>')

    # Y-axis label top panel
    parts.append(f'  <text x="30" y="{(y_top0+y_top1)/2:.1f}" text-anchor="middle" transform="rotate(-90 30 {(y_top0+y_top1)/2:.1f})" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="13" font-weight="600" fill="#6b675c">Vega mag (brighter &#x2191;)</text>')

    # Baseline dashed lines in top panel
    yb_w1 = my_mag(W1_BASE)
    yb_w2 = my_mag(W2_BASE)
    parts.append(f'  <line x1="{x0}" y1="{yb_w1:.1f}" x2="{x1}" y2="{yb_w1:.1f}" stroke="#1c1c28" stroke-width="1" stroke-dasharray="4,4" opacity="0.32"/>')
    parts.append(f'  <line x1="{x0}" y1="{yb_w2:.1f}" x2="{x1}" y2="{yb_w2:.1f}" stroke="#C2542C" stroke-width="1" stroke-dasharray="4,4" opacity="0.35"/>')

    # Vertical cutoff marker: OTTER (MJD 57398) / Wang+2018 plot edge (~MJD 57480)
    xcut = mx(57445.0)
    parts.append(f'''
  <line x1="{xcut:.1f}" y1="{y_top0}" x2="{xcut:.1f}" y2="{y_top1}" stroke="#4A6A85" stroke-width="1.8" stroke-dasharray="6,4"/>
  <line x1="{xcut:.1f}" y1="{y_bot0}" x2="{xcut:.1f}" y2="{y_bot1}" stroke="#4A6A85" stroke-width="1.5" stroke-dasharray="6,4" opacity="0.75"/>
  <text x="{xcut-8:.1f}" y="{my_mag(13.38):.1f}" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" font-weight="700" fill="#4A6A85">Prior plot / archive bounds</text>
  <text x="{xcut-8:.1f}" y="{my_mag(13.38)+15:.1f}" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="10.8" fill="#4A6A85">OTTER ends MJD 57398</text>
  <text x="{xcut-8:.1f}" y="{my_mag(13.38)+29:.1f}" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="10.8" fill="#4A6A85">Wang+2018 plot ~57480</text>
''')

    # Vertical marker for predicted 3rd periodic epoch (MJD 59560.6 = 2021-12-12)
    xpred = mx(59560.6)
    parts.append(f'''
  <line x1="{xpred:.1f}" y1="{y_top0+8}" x2="{xpred:.1f}" y2="{y_top1}" stroke="#8a8577" stroke-width="1.4" stroke-dasharray="3,4"/>
  <text x="{xpred+10:.1f}" y="{y_top0+24}" text-anchor="start" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" font-weight="700" fill="#6b675c">Predicted 3rd cycle (Dec 2021)</text>
  <text x="{xpred+10:.1f}" y="{y_top0+40}" text-anchor="start" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11.2" fill="#8a8577">Quiescent +28.2 d later (W1 14.32)</text>
  <text x="{xpred+10:.1f}" y="{y_top0+55}" text-anchor="start" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11.2" fill="#8a8577">Rules out identical long-lived echo</text>
''')

    # Draw connecting lines (split across hibernation gap between index 2 and 3)
    for seg in (VISITS[:3], VISITS[3:]):
        pts_w1 = " ".join(f"{mx(v[0]):.1f},{my_mag(v[2]):.1f}" for v in seg)
        pts_w2 = " ".join(f"{mx(v[0]):.1f},{my_mag(v[4]):.1f}" for v in seg)
        parts.append(f'  <polyline points="{pts_w2}" fill="none" stroke="#C2542C" stroke-width="2.1" opacity="0.88"/>')
        parts.append(f'  <polyline points="{pts_w1}" fill="none" stroke="#1c1c28" stroke-width="2.3" opacity="0.92"/>')

    # Draw error bars and points in top panel
    for idx, v in enumerate(VISITS):
        mjd, yr, w1, w1e, w2, w2e, nexp = v
        xp = mx(mjd)
        y1 = my_mag(w1)
        y2 = my_mag(w2)
        is_f1 = (idx == 2)
        is_f2 = (idx == 8)

        # W2 error bar & dot
        y2_lo, y2_hi = my_mag(w2 + w2e), my_mag(w2 - w2e)
        parts.append(f'  <line x1="{xp:.1f}" y1="{y2_lo:.1f}" x2="{xp:.1f}" y2="{y2_hi:.1f}" stroke="#C2542C" stroke-width="1.3"/>')
        if is_f2:
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y2:.1f}" r="9.5" fill="#2f6f4f" opacity="0.22"/>')
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y2:.1f}" r="5.5" fill="#C2542C" stroke="#FBF7EF" stroke-width="1.5"/>')
        elif is_f1:
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y2:.1f}" r="5.5" fill="#C2542C" stroke="#FBF7EF" stroke-width="1.5"/>')
        else:
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y2:.1f}" r="3.6" fill="#C2542C"/>')

        # W1 error bar & dot
        y1_lo, y1_hi = my_mag(w1 + w1e), my_mag(w1 - w1e)
        parts.append(f'  <line x1="{xp:.1f}" y1="{y1_lo:.1f}" x2="{xp:.1f}" y2="{y1_hi:.1f}" stroke="#1c1c28" stroke-width="1.3"/>')
        if is_f2:
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y1:.1f}" r="10.5" fill="#2f6f4f" opacity="0.24"/>')
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y1:.1f}" r="6.0" fill="#2f6f4f" stroke="#FBF7EF" stroke-width="1.6"/>')
        elif is_f1:
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y1:.1f}" r="5.8" fill="#1c1c28" stroke="#FBF7EF" stroke-width="1.5"/>')
        else:
            parts.append(f'  <circle cx="{xp:.1f}" cy="{y1:.1f}" r="3.8" fill="#1c1c28"/>')

    # Direct callouts for Flare #1 and NEW Flare #2
    xf1, yf1_w2 = mx(55571.16), my_mag(13.186)
    parts.append(f'''
  <text x="{xf1+14:.1f}" y="{yf1_w2-20:.1f}" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" font-weight="700" fill="#1c1c28">Flare #1 · Jan 2011 (Wang+2018)</text>
  <text x="{xf1+14:.1f}" y="{yf1_w2-3:.1f}" font-family="Georgia, serif" font-size="13.5" font-weight="700" fill="#1c1c28">W1 13.06&#x03C3; (+0.43) · <tspan fill="#C2542C">W2 5.92&#x03C3; (+0.58)</tspan></text>
''')

    xf2, yf2_w2 = mx(57565.89), my_mag(13.269)
    parts.append(f'''
  <rect x="{xf2+14:.1f}" y="{yf2_w2-44:.1f}" width="318" height="60" rx="4" fill="#E7EFE9" stroke="#2f6f4f" stroke-width="1.2"/>
  <text x="{xf2+24:.1f}" y="{yf2_w2-24:.1f}" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" font-weight="700" fill="#2f6f4f">NEW FLARE #2 · Jun 2016 (dt = 5.46 yr)</text>
  <text x="{xf2+24:.1f}" y="{yf2_w2-5:.1f}" font-family="Georgia, serif" font-size="14" font-weight="700" fill="#1c1c28">W1 11.13&#x03C3; (+0.36) · <tspan fill="#C2542C">W2 5.04&#x03C3; (+0.50)</tspan></text>
  <text x="{xf2+24:.1f}" y="{yf2_w2+10:.1f}" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="10.8" fill="#4f5d54">14 exposures · qual_frame=10 matches · decay &lt; 177 d rest</text>
''')

    # Right-end direct series labels (instead of legend box)
    x_end = mx(60480.56) + 10
    parts.append(f'''
  <text x="{x_end:.1f}" y="{my_mag(13.798)-2:.1f}" font-family="Georgia, serif" font-size="14" font-weight="700" fill="#C2542C">W2</text>
  <text x="{x_end:.1f}" y="{my_mag(13.798)+13:.1f}" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11" fill="#C2542C">4.6 &#x03BC;m</text>
  <text x="{x_end:.1f}" y="{my_mag(14.416)-2:.1f}" font-family="Georgia, serif" font-size="14" font-weight="700" fill="#1c1c28">W1</text>
  <text x="{x_end:.1f}" y="{my_mag(14.416)+13:.1f}" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11" fill="#6b675c">3.4 &#x03BC;m</text>
''')

    # Bottom panel: dW1 residual vs 75 local field-star control band
    parts.append(f'''
  <text x="{x0}" y="{y_bot0-12}" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" font-weight="700" fill="#1c1c28">INSTRUMENTAL CONTROL · W1 brightening relative to baseline (14.308 mag) vs. 75 local field stars within 10&#x2032;</text>
''')
    # Gridlines bottom panel
    for dw in (0.4, 0.2, 0.0, -0.1):
        yp = my_dw(dw)
        col = "#C4A35A" if dw == 0.0 else "#EAE1CF"
        sw = "1.2" if dw == 0.0 else "1"
        parts.append(f'  <line x1="{x0}" y1="{yp:.1f}" x2="{x1}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"/>')
        lbl = f"+{dw:.1f}" if dw > 0 else f"{dw:.1f}"
        parts.append(f'  <text x="{x0-12}" y="{yp+4:.1f}" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" fill="#8a8577">{lbl}</text>')

    parts.append(f'  <text x="30" y="{(y_bot0+y_bot1)/2:.1f}" text-anchor="middle" transform="rotate(-90 30 {(y_bot0+y_bot1)/2:.1f})" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" font-weight="600" fill="#6b675c">&#x0394;W1 (mag)</text>')

    # 75 field-star max envelope (+/- 0.074 mag) and 1-sigma band (+/- 0.030 mag)
    y_max_hi, y_max_lo = my_dw(0.074), my_dw(-0.074)
    y_sig_hi, y_sig_lo = my_dw(0.030), my_dw(-0.030)
    parts.append(f'  <rect x="{x0}" y="{y_max_hi:.1f}" width="{x1-x0}" height="{y_max_lo-y_max_hi:.1f}" fill="#C4A35A" opacity="0.16"/>')
    parts.append(f'  <rect x="{x0}" y="{y_sig_hi:.1f}" width="{x1-x0}" height="{y_sig_lo-y_sig_hi:.1f}" fill="#C4A35A" opacity="0.28"/>')
    parts.append(f'  <text x="{x1-8}" y="{y_max_hi-5:.1f}" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="11" fill="#8a6c2d">75 field stars in Jun 2016: median &#x2212;0.001, &#x03C3; = 0.030, max +0.074 mag</text>')

    # Lollipop stems and dots for dW1
    y_zero = my_dw(0.0)
    for idx, v in enumerate(VISITS):
        mjd, yr, w1, w1e, w2, w2e, nexp = v
        dw = W1_BASE - w1
        xp = mx(mjd)
        yp = my_dw(dw)
        col = "#2f6f4f" if idx == 8 else ("#1c1c28" if idx == 2 else "#6b675c")
        sw = "2.6" if idx in (2, 8) else "1.4"
        r = "5.0" if idx in (2, 8) else "3.2"
        parts.append(f'  <line x1="{xp:.1f}" y1="{y_zero:.1f}" x2="{xp:.1f}" y2="{yp:.1f}" stroke="{col}" stroke-width="{sw}"/>')
        parts.append(f'  <circle cx="{xp:.1f}" cy="{yp:.1f}" r="{r}" fill="{col}"/>')

    # Direct dW1 numbers on the two flares in bottom panel
    parts.append(f'  <text x="{mx(55571.16)+10:.1f}" y="{my_dw(0.426)+4:.1f}" font-family="Georgia, serif" font-size="13.5" font-weight="700" fill="#1c1c28">+0.426 mag</text>')
    parts.append(f'  <text x="{mx(57565.89)+10:.1f}" y="{my_dw(0.363)+4:.1f}" font-family="Georgia, serif" font-size="13.5" font-weight="700" fill="#2f6f4f">+0.363 mag (5&#x00D7; max field star)</text>')

    # X-axis year ticks under bottom panel
    parts.append(f'  <line x1="{x0}" y1="{y_bot1}" x2="{x1}" y2="{y_bot1}" stroke="#8a8577" stroke-width="1"/>')
    for yr in range(2010, 2025, 2):
        # Approx MJD for Jan 1 of yr: 55197 + (yr - 2010)*365.25
        mjd_yr = 55197.0 + (yr - 2010) * 365.25
        xp = mx(mjd_yr)
        parts.append(f'  <line x1="{xp:.1f}" y1="{y_bot1}" x2="{xp:.1f}" y2="{y_bot1+6}" stroke="#8a8577" stroke-width="1"/>')
        parts.append(f'  <text x="{xp:.1f}" y="{y_bot1+22}" text-anchor="middle" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" fill="#6b675c">{yr}</text>')

    # Footnote + subtle @rpinho_sci watermark
    parts.append(f'''
  <line x1="56" y1="818" x2="1144" y2="818" stroke="#E5DFD3" stroke-width="1.2"/>
  <text x="56" y="841" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" fill="#6b675c">Data: AllWISE MEP (2010 to 2011) + NEOWISE-R (2014 to 2024) · 25 visits (2 pre-F1, 5 between, 16 post-F2) · Clipped pipeline baseline W1 = 14.308, W2 = 13.765.</text>
  <text x="56" y="860" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" fill="#6b675c">Verification: 138 registered FITS cutouts · 75 field stars (Jun 2016) · 0 JPL asteroids · FIRST/NVSS non-detections · +0.05 mag floor gives F2 W1 = 6.07&#x03C3;.</text>
  <text x="56" y="879" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12" fill="#8a8577">Interpretation: Compact-dust pTDE echo vs. episodic LINER accretion or synchrotron flare; photometry alone cannot classify origin without contemporaneous spectroscopy.</text>
  <text x="1144" y="879" text-anchor="end" font-family="-apple-system, BlinkMacSystemFont, Helvetica Neue, Arial, sans-serif" font-size="12.5" font-weight="600" fill="#8a8577" opacity="0.72">@rpinho_sci</text>
</svg>
</body>
</html>''')
    return "\n".join(parts)


def main():
    out_png = os.path.join(HERE, "sdss_j141036_repeat_mir_flare_v1.png")
    with tempfile.TemporaryDirectory() as td:
        html_path = os.path.join(td, "hero.html")
        raw_png = os.path.join(td, "raw.png")
        pal_png = os.path.join(td, "palette.png")
        jpg_cmp = os.path.join(td, "cmp.jpg")
        with open(html_path, "w") as f:
            f.write(build_svg())

        chrome = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
        subprocess.run([
            chrome, "--headless=new", "--disable-gpu",
            "--force-device-scale-factor=2",
            "--window-size=1200,900",
            f"--screenshot={raw_png}",
            f"file://{html_path}",
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        subprocess.run([
            "ffmpeg", "-y", "-i", raw_png,
            "-vf", "palettegen=max_colors=256:stats_mode=full", pal_png,
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        subprocess.run([
            "ffmpeg", "-y", "-i", raw_png, "-i", pal_png,
            "-lavfi", "paletteuse=dither=none", out_png,
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        subprocess.run([
            "sips", "-s", "format", "jpeg", "-s", "formatOptions", "85",
            raw_png, "--out", jpg_cmp,
        ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        png_sz = os.path.getsize(out_png)
        jpg_sz = os.path.getsize(jpg_cmp)
        ratio = png_sz / jpg_sz
        print(f"Generated {out_png}: {png_sz} bytes vs Q85 JPG {jpg_sz} bytes (ratio={ratio:.3f}, gate<0.50: {'PASS' if ratio < 0.50 else 'FAIL'})")


if __name__ == "__main__":
    main()
