#!/usr/bin/env python3
"""
Render the 2400x1800 pal256 Warm Editorial figure for Lane H
(Gated Black Holes & Wormhole Star-Siphon Exits) using headless Chrome (2x Retina)
and ffmpeg 256-color palette quantization (dither=none).
"""

from __future__ import annotations

import json
import math
import subprocess
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
RAW_DIR = BASE_DIR / "raw_sources"
CHROME = "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"


def build_svg_h1() -> str:
    h1a = json.loads((RAW_DIR / "h1_neowise_summary.json").read_text())
    h1b = json.loads((RAW_DIR / "h1b_results.json").read_text())

    seyferts = [r for r in h1a if r.get("status") == "ok" and r.get("broad_type") != "CTRL_CLAGN"]
    controls = [r for r in h1a if r.get("status") == "ok" and r.get("broad_type") == "CTRL_CLAGN"]
    qsos = h1b["all_pure_qso_clean"]

    # Panel coordinates: x in [70, 520] -> rho in [-1.0, 1.0]; y in [390, 60] -> dW1 in [-0.6, 1.5]
    x0, x1, y0, y1 = 70.0, 525.0, 395.0, 65.0
    xmin, xmax = -1.0, 1.05
    ymin, ymax = -0.6, 1.50

    def sx(v: float) -> float:
        return x0 + (max(min(v, xmax), xmin) - xmin) / (xmax - xmin) * (x1 - x0)

    def sy(v: float) -> float:
        return y0 - (max(min(v, ymax), ymin) - ymin) / (ymax - ymin) * (y0 - y1)

    parts = []
    # Grid lines
    for xv in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        gx = sx(xv)
        parts.append(f'<line x1="{gx:.1f}" y1="{y1}" x2="{gx:.1f}" y2="{y0}" stroke="#E6DFD3" stroke-width="1"/>')
        parts.append(f'<text x="{gx:.1f}" y="{y0 + 18}" text-anchor="middle" font-size="11" fill="#5A554C">{xv:+.1f}</text>')
    for yv in [-0.5, 0.0, 0.5, 1.0, 1.5]:
        gy = sy(yv)
        parts.append(f'<line x1="{x0}" y1="{gy:.1f}" x2="{x1}" y2="{gy:.1f}" stroke="#E6DFD3" stroke-width="1"/>')
        parts.append(f'<text x="{x0 - 8}" y="{gy + 4:.1f}" text-anchor="end" font-size="11" fill="#5A554C">{yv:+.1f}</text>')

    # Shaded Gated-BH extreme shutoff zone: dW1 >= 0.80, rho >= 0.70
    zx, zy = sx(0.70), sy(1.50)
    zw, zh = sx(1.05) - zx, sy(0.80) - zy
    parts.append(f'<rect x="{zx:.1f}" y="{zy:.1f}" width="{zw:.1f}" height="{zh:.1f}" fill="#C84B31" fill-opacity="0.11" stroke="#C84B31" stroke-width="1.3" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{zx + zw - 6:.1f}" y="{zy + 46:.1f}" text-anchor="end" font-size="10" font-weight="700" fill="#A6341D">GATED-BH ZONE</text>')
    parts.append(f'<text x="{zx + zw - 6:.1f}" y="{zy + 59:.1f}" text-anchor="end" font-size="9.2" fill="#A6341D">0 non-blazars</text>')

    # Plot Seyferts (239)
    for r in seyferts:
        parts.append(f'<circle cx="{sx(r["rho_w1"]):.1f}" cy="{sy(r["d_w1_persist"]):.1f}" r="2.7" fill="#64748B" fill-opacity="0.45"/>')

    # Plot Pure QSOs (117)
    highlight = {"PKS 1222+21", "3C 279", "RXS J16083+6018", "MS 13173-1213"}
    for r in qsos:
        if r["name"] in highlight:
            continue
        parts.append(f'<circle cx="{sx(r["rho_w1"]):.1f}" cy="{sy(r["d_w1_persist"]):.1f}" r="3.4" fill="#2B5B84" fill-opacity="0.65"/>')

    # Highlighted controls & standouts
    for r in controls:
        if r["name"] == "NGC 2617":
            cx, cy = sx(r["rho_w1"]), sy(r["d_w1_persist"])
            parts.append(f'<rect x="{cx - 4.5:.1f}" y="{cy - 4.5:.1f}" width="9" height="9" fill="#0F766E" stroke="#FAF7F2" stroke-width="1.2"/>')
            parts.append(f'<text x="{cx - 8:.1f}" y="{cy + 3:.1f}" text-anchor="end" font-size="10.5" font-weight="600" fill="#0F766E">NGC 2617 (CL-AGN ctrl)</text>')

    for r in qsos:
        nm = r["name"]
        if nm not in highlight:
            continue
        cx, cy = sx(r["rho_w1"]), sy(r["d_w1_persist"])
        if nm == "PKS 1222+21":
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.5" fill="#B45309" stroke="#FAF7F2" stroke-width="1.4"/>')
            parts.append(f'<text x="{cx - 9:.1f}" y="{cy + 4:.1f}" text-anchor="end" font-size="10.5" font-weight="700" fill="#92400E">PKS 1222+21 (FSRQ jet)</text>')
        elif nm == "3C 279":
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.5" fill="#B45309" stroke="#FAF7F2" stroke-width="1.4"/>')
            parts.append(f'<text x="{cx + 9:.1f}" y="{cy + 4:.1f}" text-anchor="start" font-size="10.5" font-weight="700" fill="#92400E">3C 279 (FSRQ jet)</text>')
        elif nm == "RXS J16083+6018":
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="6.0" fill="#C84B31" stroke="#FAF7F2" stroke-width="1.5"/>')
            parts.append(f'<text x="{cx - 10:.1f}" y="{cy - 6:.1f}" text-anchor="end" font-size="10.8" font-weight="700" fill="#A6341D">RXS J16083+6018 (5BZU)</text>')
            parts.append(f'<text x="{cx - 10:.1f}" y="{cy + 7:.1f}" text-anchor="end" font-size="9.5" fill="#6E2414">+0.77 W1, +0.87 ZTF g (416x t_visc)</text>')
        elif nm == "MS 13173-1213":
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.8" fill="#1D4ED8" stroke="#FAF7F2" stroke-width="1.2"/>')
            parts.append(f'<text x="{cx - 9:.1f}" y="{cy + 14:.1f}" text-anchor="end" font-size="10" font-weight="600" fill="#1E40AF">MS 13173-1213 (+1.06 ZTF g)</text>')

    # Axes & labels
    parts.append(f'<rect x="{x0}" y="{y1}" width="{x1 - x0}" height="{y0 - y1}" fill="none" stroke="#3F3A32" stroke-width="1.2"/>')
    parts.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y0 + 38}" text-anchor="middle" font-size="12" font-weight="600" fill="#2A2621">10-Year NEOWISE-R Monotonicity (Spearman rho_W1)</text>')
    parts.append(f'<text x="20" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" font-weight="600" fill="#2A2621" transform="rotate(-90 20 {(y0 + y1) / 2:.1f})">Persistent Mid-IR Fade (Delta W1, mag)</text>')
    parts.append(f'<text x="{x0}" y="28" font-size="15.5" font-weight="700" fill="#1A1815">A. Search H1: Gated Black Holes (N = 356 AGNs/QSOs)</text>')
    parts.append(f'<text x="{x0}" y="46" font-size="11.5" fill="#5A554C">239 Seyferts + 117 pure quasars (NEOWISE-R 2014-2024 + ZTF DR23/24)</text>')

    return "\n".join(parts)


def build_svg_h2() -> str:
    h2 = json.loads((RAW_DIR / "h2_results.json").read_text())
    top60 = h2["all_top60_unassociated"]

    # Panel coordinates: x in [70, 525] -> log10(var_index) in [0.5, 2.7] (var ~ 3 to 500)
    # y in [395, 65] -> max(lp_curve_sig, plec_curve_sig) in [0, 14]
    x0, x1, y0, y1 = 70.0, 525.0, 395.0, 65.0
    xmin, xmax = 0.45, 2.70
    ymin, ymax = 0.0, 14.0

    def sx(var: float) -> float:
        lv = math.log10(max(var, 3.0))
        return x0 + (max(min(lv, xmax), xmin) - xmin) / (xmax - xmin) * (x1 - x0)

    def sy(curv: float) -> float:
        return y0 - (max(min(curv, ymax), ymin) - ymin) / (ymax - ymin) * (y0 - y1)

    parts = []
    # Grid lines
    for vv in [5, 10, 27.7, 100, 300]:
        gx = sx(vv)
        dash = ' stroke-dasharray="4,3" stroke="#9A8F80"' if abs(vv - 27.7) < 0.2 else ' stroke="#E6DFD3"'
        parts.append(f'<line x1="{gx:.1f}" y1="{y1}" x2="{gx:.1f}" y2="{y0}"{dash} stroke-width="1"/>')
        lbl = "27.7" if abs(vv - 27.7) < 0.2 else str(int(vv))
        parts.append(f'<text x="{gx:.1f}" y="{y0 + 18}" text-anchor="middle" font-size="11" fill="#5A554C">{lbl}</text>')
    for yv in [0, 3, 6, 9, 12]:
        gy = sy(yv)
        dash = ' stroke-dasharray="4,3" stroke="#9A8F80"' if yv == 3 else ' stroke="#E6DFD3"'
        parts.append(f'<line x1="{x0}" y1="{gy:.1f}" x2="{x1}" y2="{gy:.1f}"{dash} stroke-width="1"/>')
        parts.append(f'<text x="{x0 - 8}" y="{gy + 4:.1f}" text-anchor="end" font-size="11" fill="#5A554C">{yv}</text>')

    # Shaded Empty-Space Steady Portal Box: var < 27.7, curv < 3.0
    bx0, bx1 = x0, sx(27.7)
    by0, by1 = sy(3.0), y0
    parts.append(f'<rect x="{bx0:.1f}" y="{by0:.1f}" width="{bx1 - bx0:.1f}" height="{by1 - by0:.1f}" fill="#C84B31" fill-opacity="0.11" stroke="#C84B31" stroke-width="1.3" stroke-dasharray="4,3"/>')
    parts.append(f'<text x="{bx0 + 8:.1f}" y="{by0 + 16:.1f}" font-size="10.5" font-weight="700" fill="#A6341D">STEADY PORTAL BOX</text>')
    parts.append(f'<text x="{bx0 + 8:.1f}" y="{by0 + 29:.1f}" font-size="9.5" fill="#A6341D">0 / 60 hostless</text>')

    # Region labels
    parts.append(f'<text x="{x0 + 8:.1f}" y="{y1 + 18:.1f}" font-size="10.5" font-weight="600" fill="#2B5B84">Curved &amp; Steady (MSP Locus)</text>')
    parts.append(f'<text x="{x1 - 8:.1f}" y="{y1 + 18:.1f}" text-anchor="end" font-size="10.5" font-weight="600" fill="#92400E">Variable (Blazar Locus)</text>')

    # Plot 56 sources with live MW counterparts (muted)
    for r in top60:
        curv = max(r["lp_curve_sig"], r["plec_curve_sig"])
        cx, cy = sx(r["var_index"]), sy(curv)
        if r["name"] == "4FGL J2159.6-4620":
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.8" fill="#64748B" stroke="#1A1815" stroke-width="1.2"/>')
            parts.append(f'<text x="{cx - 8:.1f}" y="{cy - 10:.1f}" text-anchor="end" font-size="9.5" font-weight="600" fill="#3F3A32">J2159.6-4620</text>')
            parts.append(f'<text x="{cx - 8:.1f}" y="{cy + 1:.1f}" text-anchor="end" font-size="8.8" fill="#5A554C">(1eRASS + 2SXPS)</text>')
        elif not r["hostless_radio_xray_bz"]:
            parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="#94A3B8" fill-opacity="0.55"/>')

    # Plot the 4 survey-hostless survivors (0 Radio, 0 X-ray, 0 WISE-Blazar)
    label_offsets = {
        "4FGL J0953.6-1509": (10, 4, "start"),
        "4FGL J1816.4-6405": (-6, -10, "middle"),
        "4FGL J1106.7-1742": (10, 4, "start"),
        "4FGL J1120.1-2645": (10, -2, "start"),
    }
    for r in top60:
        if not r["hostless_radio_xray_bz"]:
            continue
        curv = max(r["lp_curve_sig"], r["plec_curve_sig"])
        cx, cy = sx(r["var_index"]), sy(curv)
        is_var = r["var_index"] >= 27.7
        col = "#B45309" if is_var else "#2B5B84"
        parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="6.0" fill="{col}" stroke="#FAF7F2" stroke-width="1.5"/>')
        dx, dy, anch = label_offsets.get(r["name"], (8, 4, "start"))
        short = r["name"].replace("4FGL ", "")
        tag = " (Var/Blazar)" if is_var else " (MSP-like)"
        parts.append(f'<text x="{cx + dx:.1f}" y="{cy + dy:.1f}" text-anchor="{anch}" font-size="10.2" font-weight="700" fill="{col}">{short}{tag}</text>')

    # Axes & labels
    parts.append(f'<rect x="{x0}" y="{y1}" width="{x1 - x0}" height="{y0 - y1}" fill="none" stroke="#3F3A32" stroke-width="1.2"/>')
    parts.append(f'<text x="{(x0 + x1) / 2:.1f}" y="{y0 + 38}" text-anchor="middle" font-size="12" font-weight="600" fill="#2A2621">4FGL-DR4 Variability Index (TS_var, log scale)</text>')
    parts.append(f'<text x="20" y="{(y0 + y1) / 2:.1f}" text-anchor="middle" font-size="12" font-weight="600" fill="#2A2621" transform="rotate(-90 20 {(y0 + y1) / 2:.1f})">Spectral Curvature Significance (sigma)</text>')
    parts.append(f'<text x="{x0}" y="28" font-size="15.5" font-weight="700" fill="#1A1815">B. Search H2: Wormhole Exit Portals (Top 60 Unassoc.)</text>')
    parts.append(f'<text x="{x0}" y="46" font-size="11.5" fill="#5A554C">4FGL-DR4 |b|&gt;20 deg vs Radio + X-ray (eRASS1/2SXPS/5XMM) + AllWISE</text>')

    return "\n".join(parts)


def main() -> None:
    svg_h1 = build_svg_h1()
    svg_h2 = build_svg_h2()

    html = f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    width: 1200px;
    height: 900px;
    background: #FAF7F2;
    color: #1A1815;
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    padding: 34px 38px 26px 38px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
  }}
  .header {{
    border-bottom: 2px solid #1A1815;
    padding-bottom: 14px;
  }}
  .kicker {{
    font-size: 12px;
    font-weight: 700;
    letter-spacing: 0.12em;
    text-transform: uppercase;
    color: #C84B31;
    margin-bottom: 6px;
  }}
  h1 {{
    font-size: 27px;
    font-weight: 800;
    letter-spacing: -0.02em;
    line-height: 1.15;
    color: #1A1815;
  }}
  .subtitle {{
    font-size: 14px;
    color: #5A554C;
    margin-top: 6px;
  }}
  .panels {{
    display: flex;
    gap: 24px;
    align-items: center;
    justify-content: space-between;
    margin-top: 10px;
  }}
  .panel {{
    width: 550px;
    background: #FFFFFF;
    border: 1px solid #E2D9CC;
    border-radius: 6px;
    padding: 12px 10px 8px 10px;
  }}
  .kpis {{
    display: grid;
    grid-template-columns: repeat(4, 1fr);
    gap: 14px;
    margin-top: 10px;
  }}
  .kpi {{
    background: #F3EDE2;
    border-left: 3.5px solid #2B5B84;
    padding: 11px 14px;
    border-radius: 3px;
  }}
  .kpi.alert {{
    border-left-color: #C84B31;
  }}
  .kpi-val {{
    font-size: 22px;
    font-weight: 800;
    color: #1A1815;
    line-height: 1.15;
  }}
  .kpi-lbl {{
    font-size: 11.5px;
    font-weight: 600;
    color: #5A554C;
    margin-top: 3px;
  }}
  .footer {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    font-size: 11px;
    color: #6B655C;
    border-top: 1px solid #DDD4C6;
    padding-top: 10px;
    margin-top: 8px;
  }}
  .wm {{
    font-weight: 700;
    color: #4A453E;
    letter-spacing: 0.02em;
  }}
</style>
</head>
<body>
  <div class="header">
    <div class="kicker">Sci-Fi Technosignature Forensics #2 | Live 2026/2027 Public Catalog Audit</div>
    <h1>No Gated Black Holes or Empty-Space Wormhole Beams in Public Sky Surveys</h1>
    <div class="subtitle">Testing Alastair Reynolds's gated SMBHs (356 Milliquas AGNs/QSOs in 10-yr NEOWISE-R + ZTF) and Iain M. Banks's star-siphon exits (7,195 Fermi 4FGL-DR4 sources across 7 surveys).</div>
  </div>

  <div class="panels">
    <div class="panel">
      <svg viewBox="0 0 545 445" width="530" height="432" xmlns="http://www.w3.org/2000/svg">
        {svg_h1}
      </svg>
    </div>
    <div class="panel">
      <svg viewBox="0 0 545 445" width="530" height="432" xmlns="http://www.w3.org/2000/svg">
        {svg_h2}
      </svg>
    </div>
  </div>

  <div class="kpis">
    <div class="kpi alert">
      <div class="kpi-val">0 / 356</div>
      <div class="kpi-lbl">Non-blazar AGNs with &ge;1.0 mag monotonic MIR shutoff</div>
    </div>
    <div class="kpi">
      <div class="kpi-val">416x t_visc</div>
      <div class="kpi-lbl">RXS J16083+6018 (5BZU): fastest simultaneous MIR+ZTF fade</div>
    </div>
    <div class="kpi alert">
      <div class="kpi-val">0 / 60</div>
      <div class="kpi-lbl">Bright high-lat 4FGL-DR4 steady power-law hostless sources</div>
    </div>
    <div class="kpi">
      <div class="kpi-val">16 / 16 (100%)</div>
      <div class="kpi-lbl">H2 positive controls recovered (8/8 blazars, 8/8 MSPs)</div>
    </div>
  </div>

  <div class="footer">
    <div>Data: HEASARC (Milliquas v8, 4FGL-DR4, NVSS, SUMSS, FIRST, eRASS1, 2SXPS, 5XMM-DR15), IRSA (NEOWISE-R, AllWISE, ZTF), MAST (PS1). 10,000-trial MC calibrated; cross-lab red-teamed.</div>
    <div class="wm">@rpinho_sci</div>
  </div>
</body>
</html>
"""
    html_path = RAW_DIR / "figure_v1.html"
    raw_png = RAW_DIR / "figure_v1_raw.png"
    out_png = BASE_DIR / "gated_bh_wormhole_siphons_v1.png"
    palette = RAW_DIR / "palette.png"
    jpg_ref = RAW_DIR / "figure_v1_ref_q85.jpg"

    html_path.write_text(html)
    subprocess.run(
        [
            CHROME,
            "--headless=new",
            "--disable-gpu",
            "--hide-scrollbars",
            "--window-size=1200,900",
            "--force-device-scale-factor=2",
            f"--screenshot={raw_png}",
            f"file://{html_path}",
        ],
        check=True,
    )
    # Quantize to lossless 256-color indexed PNG (dither=none)
    subprocess.run(
        ["ffmpeg", "-y", "-loglevel", "error", "-i", str(raw_png), "-vf", "palettegen=max_colors=256", str(palette)],
        check=True,
    )
    subprocess.run(
        [
            "ffmpeg",
            "-y",
            "-loglevel",
            "error",
            "-i",
            str(raw_png),
            "-i",
            str(palette),
            "-lavfi",
            "paletteuse=dither=none",
            str(out_png),
        ],
        check=True,
    )
    # Check size ratio against sips Q85 JPG
    subprocess.run(
        ["sips", "-s", "format", "jpeg", "-s", "formatOptions", "85", str(raw_png), "--out", str(jpg_ref)],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    png_bytes = out_png.stat().st_size
    jpg_bytes = jpg_ref.stat().st_size
    ratio = png_bytes / max(jpg_bytes, 1)
    print(f"Rendered {out_png}: {png_bytes:,} bytes (vs sips Q85 JPG {jpg_bytes:,} bytes, ratio={ratio:.3f})")


if __name__ == "__main__":
    main()
