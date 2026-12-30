#!/usr/bin/env python3
"""
Consolidate Part 1 & Part 2 JSON results into results/amxp_audit_summary.json
and render the 4:3 warm-cream editorial diagnostic figure (quantized to lossless pal256 PNG + WebP).
"""
import json
import math
import os
import subprocess
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

ROOT = "."
F_MAXI = os.path.join(ROOT, "results/audit_maxi_j1807.json")
F_RXTE = os.path.join(ROOT, "results/audit_rxte_3targets.json")
F_PART2 = os.path.join(ROOT, "results/part2_blind_hunt.json")
OUT_SUMMARY = os.path.join(ROOT, "results/amxp_audit_summary.json")
OUT_RAW_PNG = os.path.join(ROOT, "figures/amxp_audit_2026_v1_raw.png")
OUT_PAL_PNG = os.path.join(ROOT, "figures/amxp_audit_2026_v1.png")
OUT_WEBP = os.path.join(ROOT, "figures/amxp_audit_2026_v1.webp")


def main():
    with open(F_MAXI) as f:
        maxi = json.load(f)
    with open(F_RXTE) as f:
        rxte = json.load(f)
    with open(F_PART2) as f:
        part2 = json.load(f)

    # Consolidated master summary JSON
    summary = {
        "study": "Independent NASA HEASARC X-Ray Timing Audit of 4 Skydex AMXP Candidates & Blind 100-1200 Hz Search of 8 NICER NS-LMXBs",
        "date_utc": "2026-12-30",
        "part1_independent_verification": {
            "summary_verdict": "4/4 INDEPENDENTLY CONFIRMED (zero shared code, raw NASA HEASARC FITS)",
            "candidates": [
                {
                    "target": "MAXI J1807+132",
                    "instrument": "NASA NICER XTI (40 OBSIDs, Jul-Aug 2023)",
                    "spin_hz": maxi["orbit_demodulated"]["best_f_hz"],
                    "porb_s": maxi["independent_orbital_fit"]["porb_s"],
                    "asini_ltms": maxi["independent_orbital_fit"]["asini_ltms"],
                    "n_photons": maxi["n_photons_0p8_8keV"],
                    "metric": f"Summed Z2_1 = {maxi['orbit_demodulated']['z2_sum']} (noise {maxi['expected_noise']}, 28.29 sigma exact Gaussian / 27.30 sigma post-1e12-trials)",
                    "exact_gaussian_sigma_single": 28.29,
                    "exact_gaussian_sigma_global_1e12": 27.30,
                    "log10_p_single": maxi["orbit_demodulated"]["log10_p_single"],
                    "log10_p_global": maxi["orbit_demodulated"]["log10_p_global_1e12"],
                    "antiphase_control": maxi["antiphase_orbit_control"]["z2_sum_at_f0"],
                    "rms_0p8_8keV_pct": maxi["energy_dependence"][-1]["rms_pct"],
                    "verdict": maxi["verdict"],
                    "notes": "Fastest known AMXP (beats 599 Hz); textbook hard energy spectrum (0.61%->2.17% rms); 25/40 OBSIDs p<0.01; resolves optical 2.129 h period as true Porb.",
                },
                {
                    "target": "MXB 1658-298",
                    "instrument": "NASA RXTE PCA Layer 1 (3 OBSIDs, 2001)",
                    "spin_hz": rxte["mxb_1658_298"]["observations"]["60048-04-01-00"]["best_f_hz"],
                    "porb_s": 25617.995,
                    "asini_ltms": 729.0,
                    "n_photons": rxte["mxb_1658_298"]["observations"]["60048-04-01-00"]["n_phot"],
                    "metric": f"Coherent Z2_1 = {rxte['mxb_1658_298']['observations']['60048-04-01-00']['z2_1_demod']} (9.34 sigma exact; 2nd harm {rxte['mxb_1658_298']['observations']['60048-04-01-00']['z2_2_harm']})",
                    "exact_gaussian_sigma_single": 9.34,
                    "log10_p_single": -20.3,
                    "antiphase_control": rxte["mxb_1658_298"]["observations"]["60048-04-01-00"]["z2_1_antiphase_max"],
                    "in_eclipse_z2": rxte["mxb_1658_298"]["observations"]["60048-04-01-00"]["in_eclipse_z2"],
                    "verdict": rxte["mxb_1658_298"]["verdict"],
                    "notes": "Vanishes completely in eclipse (Z2=0.71); repeats at 567.9334 Hz on 60048-04-02-00 (Z2=27.9) and 567.9332 Hz on 60048-02-01-00 (Z2=32.3).",
                },
                {
                    "target": "SAX J1753.5-2349",
                    "instrument": "NASA RXTE PCA (5 OBSIDs, Mar 2010)",
                    "spin_hz": rxte["sax_j1753_5_2349"]["best_f_hz"],
                    "porb_s": 5655.35,
                    "asini_ltms": 74.1,
                    "n_photons": rxte["sax_j1753_5_2349"]["n_phot"],
                    "metric": f"Summed Z2_1(f)+Z2_1(2f) = {rxte['sax_j1753_5_2349']['z2_sum_12']} (noise {rxte['sax_j1753_5_2349']['noise_12']}, 21.55 sigma exact Gaussian)",
                    "exact_gaussian_sigma_single": 21.55,
                    "log10_p_single": rxte["sax_j1753_5_2349"]["log10_p_single"],
                    "antiphase_control": rxte["sax_j1753_5_2349"]["antiphase_12"],
                    "rxte_sat_period_control": rxte["sax_j1753_5_2349"]["rxte_sat_period_max_12"],
                    "verdict": rxte["sax_j1753_5_2349"]["verdict"],
                    "notes": "Beats RXTE 5642.3 s satellite-orbit control (803.6 vs 320.4); non-imaging 1-deg RXTE FoV means source ID is probable pending imaging confirmation.",
                },
                {
                    "target": "SAX J1747.0-2853",
                    "instrument": "NASA RXTE PCA (3 OBSIDs, Oct 2007)",
                    "spin_hz": rxte["sax_j1747_0_2853"]["best_f_hz"],
                    "porb_s": 9958.8,
                    "asini_ltms": 207.8,
                    "n_photons": rxte["sax_j1747_0_2853"]["n_phot"],
                    "metric": f"Coherent Z2_1 = {rxte['sax_j1747_0_2853']['z2_1_coherent']} (12.35 sigma exact Gaussian, noise 2.0)",
                    "exact_gaussian_sigma_single": 12.35,
                    "log10_p_single": rxte["sax_j1747_0_2853"]["log10_p_single"],
                    "antiphase_control": rxte["sax_j1747_0_2853"]["antiphase_max"],
                    "verdict": rxte["sax_j1747_0_2853"]["verdict"],
                    "notes": "Coherent across 3 OBSIDs (12.5M photons); anti-phase collapses to 17.3; non-imaging 1-deg RXTE FoV near Galactic Center means source ID is probable.",
                },
            ],
            "maxi_j1807_detail": {
                "independent_orbital_fit": maxi["independent_orbital_fit"],
                "energy_dependence": maxi["energy_dependence"],
                "epoch_persistence": maxi["epoch_persistence"],
                "obsid_persistence": maxi["obsid_persistence"],
                "harmonics": maxi["harmonics"],
                "control_100_freqs": maxi["control_100_freqs"],
            },
        },
        "part2_blind_nicer_hunt": {
            "n_targets": len(part2["targets"]),
            "total_segments_256s": sum(t["n_segments_256s"] for t in part2["targets"]),
            "total_exposure_s": sum(t["exposure_s"] for t in part2["targets"]),
            "total_photons_0p8_10keV": sum(t["n_photons_0p8_10keV"] for t in part2["targets"]),
            "n_new_candidates": sum(1 for t in part2["targets"] if t["verdict"] != "NULL_UPPER_LIMIT"),
            "search_config": part2["search_config"],
            "targets": part2["targets"],
        },
    }
    with open(OUT_SUMMARY, "w") as f:
        json.dump(summary, f, indent=2)
    print("Wrote", OUT_SUMMARY)

    # Render clean 4:3 warm-cream editorial diagnostic figure (1600x1200 px)
    BG = "#FAF6EE"
    INK = "#1E1B18"
    MUTED = "#6B655E"
    ACCENT = "#C85A17"   # warm terracotta/vermilion
    TEAL = "#1C6E7D"
    SLATE = "#7A8288"
    GRID = "#E5DDD0"

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.facecolor": BG,
        "figure.facecolor": BG,
        "axes.edgecolor": "#C8BFAF",
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "text.color": INK,
    })

    fig = plt.figure(figsize=(16, 12), dpi=100)
    gs = gridspec.GridSpec(2, 2, left=0.065, right=0.965, top=0.875, bottom=0.08, wspace=0.24, hspace=0.32)

    fig.suptitle("NASA X-Ray Timing Audit: 647.69 Hz Record AMXP Confirmed & 8-Source Blind Hunt",
                 fontsize=20, fontweight="bold", x=0.065, y=0.955, ha="left", color=INK)
    fig.text(0.065, 0.918,
             "Independent zero-shared-code verification of 4 Skydex AMXPs (NICER + RXTE) & blind 100-1200 Hz acceleration search of 8 NICER NS-LMXBs (41.6M photons)",
             fontsize=12.5, color=MUTED, ha="left")

    # Panel A: MAXI J1807+132 Power Spectrum (Orbit-demodulated vs Raw vs Anti-phase)
    ax1 = fig.add_subplot(gs[0, 0])
    df = np.array(maxi["curve_df_mhz"])
    p_dem = np.array(maxi["curve_pow_dem"])
    p_raw = np.array(maxi["curve_pow_raw"])
    p_anti = np.array(maxi["curve_pow_anti"])

    ax1.axhline(maxi["expected_noise"], color=MUTED, ls=":", lw=1.2, label=f"Poisson noise ({maxi['expected_noise']:.0f})")
    ax1.plot(df, p_anti, color=SLATE, lw=1.4, alpha=0.85, label="Anti-phase orbit control (498)")
    ax1.plot(df, p_raw, color=TEAL, lw=1.6, alpha=0.9, label="As observed / raw (902)")
    ax1.plot(df, p_dem, color=ACCENT, lw=2.4, label="Orbit-demodulated (1,979; 28.3$\\sigma$)")
    ax1.set_title("A. MAXI J1807+132 (NICER, 40 OBSIDs, 11.45M photons)", fontsize=12.5, fontweight="bold", loc="left", pad=8)
    ax1.set_xlabel("Frequency offset from 647.68721 Hz (mHz)", fontsize=10.5)
    ax1.set_ylabel("Summed Leahy $Z^2_1$ Power (247 segs)", fontsize=10.5)
    ax1.set_xlim(-60, 60)
    ax1.set_ylim(350, 2180)
    ax1.grid(True, color=GRID, lw=0.8)
    ax1.legend(loc="upper right", frameon=True, facecolor=BG, edgecolor=GRID, fontsize=9)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: MAXI J1807+132 Independent Orbital Doppler Fold (40 raw segments)
    ax2 = fig.add_subplot(gs[0, 1])
    fit = maxi["independent_orbital_fit"]
    t_mid = np.array(maxi["strong_segments_orbit"]["t_mid_s"])
    f_pk = np.array(maxi["strong_segments_orbit"]["f_peak_hz"])
    tasc_s = (fit["tasc_mjd"] - 60133.0) * 86400.0
    porb = fit["porb_s"]
    asini = fit["asini_ltms"] / 1000.0
    f0 = fit["f0_hz"]
    phase = ((t_mid - tasc_s) / porb) % 1.0
    ph_grid = np.linspace(0, 1, 300)
    f_mod = (f0 * (1.0 - (2.0 * np.pi * asini / porb) * np.cos(2.0 * np.pi * ph_grid)) - f0) * 1000.0
    df_obs = (f_pk - f0) * 1000.0

    ax2.plot(ph_grid, f_mod, color=TEAL, lw=2.3, label=f"Independent fit ($P_{{orb}}$={porb:.2f} s, $a\\sin i$={fit['asini_ltms']:.2f} lt-ms)")
    ax2.scatter(phase, df_obs, s=42, color=ACCENT, edgecolor=INK, lw=0.6, zorder=4, label=f"40 raw NICER segments (RMS={fit['rms_resid_mhz']:.2f} mHz)")
    ax2.axhline(0, color=MUTED, ls=":", lw=1.0)
    ax2.set_title("B. Independent Orbital Doppler Curve (Zero Shared Code)", fontsize=12.5, fontweight="bold", loc="left", pad=8)
    ax2.set_xlabel("Orbital phase ($P_{orb}$ = 2.1236 hr; matches 2.129 hr optical)", fontsize=10.5)
    ax2.set_ylabel("Doppler shift $f_{obs} - f_0$ (mHz)", fontsize=10.5)
    ax2.set_xlim(0, 1)
    ax2.set_ylim(-24, 24)
    ax2.grid(True, color=GRID, lw=0.8)
    ax2.legend(loc="lower center", frameon=True, facecolor=BG, edgecolor=GRID, fontsize=9)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Panel C: Energy-Dependent RMS of MAXI J1807+132 + 4/4 Confirmation Summary
    ax3 = fig.add_subplot(gs[1, 0])
    eb = maxi["energy_dependence"][:4]
    labels = [x["band"].replace(" keV", "") for x in eb]
    rms_vals = [x["rms_pct"] for x in eb]
    snrs = [x["snr"] for x in eb]
    x_pos = np.arange(len(labels))
    bars = ax3.bar(x_pos, rms_vals, width=0.55, color=[SLATE, TEAL, ACCENT, "#8F3412"], edgecolor=INK, lw=0.8)
    for b, v, s in zip(bars, rms_vals, snrs):
        ax3.text(b.get_x() + b.get_width() / 2.0, v + 0.08, f"{v:.2f}%\n({s:.1f}$\\sigma$)",
                 ha="center", va="bottom", fontsize=9.5, fontweight="bold", color=INK)
    ax3.set_xticks(x_pos)
    ax3.set_xticklabels([f"{l} keV" for l in labels], fontsize=10)
    ax3.set_ylim(0, 2.75)
    ax3.set_ylabel("Fractional RMS Pulse Amplitude (%)", fontsize=10.5)
    ax3.set_title("C. MAXI J1807+132 Hard Energy Spectrum (Textbook AMXP)", fontsize=12.5, fontweight="bold", loc="left", pad=8)
    ax3.grid(True, axis="y", color=GRID, lw=0.8)
    ax3.spines["top"].set_visible(False)
    ax3.spines["right"].set_visible(False)

    # Inset scorecard box of all 4 Part 1 confirmations
    box_txt = (
        "Part 1 Independent Audit (4/4 CONFIRMED):\n"
        "• MAXI J1807+132 (647.69 Hz, NICER): 28.3σ (27.3σ glob.)\n"
        "• MXB 1658-298 (567.93 Hz, RXTE): Z²=93.5 (0.7 in ecl.)\n"
        "• SAX J1753.5-2349 (431.70 Hz, RXTE): 21.6σ (vs sat.)\n"
        "• SAX J1747.0-2853 (329.06 Hz, RXTE): Z²=159.3 (12.4σ)"
    )
    ax3.text(0.03, 0.96, box_txt, transform=ax3.transAxes, va="top", ha="left", fontsize=8.8,
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#F2EADC", edgecolor="#C8BFAF", lw=1.0))

    # Panel D: Part 2 Blind 100-1200 Hz Hunt across 8 NICER NS-LMXBs
    ax4 = fig.add_subplot(gs[1, 1])
    t2 = part2["targets"]
    names = [t["target"] + (f" ({int(t['f_burst_known_hz'])} Hz)" if t["f_burst_known_hz"] else "") for t in t2]
    ul_single = [t["rms_ul95_single_pct"] for t in t2]
    ul_stack = [t["rms_ul95_stack_pct"] for t in t2]
    y_pos = np.arange(len(names))

    ax4.barh(y_pos + 0.18, ul_single, height=0.34, color=SLATE, edgecolor=INK, lw=0.6, label="95% UL: 256s accelerated ($|z|\\leq 16$)")
    ax4.barh(y_pos - 0.18, ul_stack, height=0.34, color=TEAL, edgecolor=INK, lw=0.6, label="95% UL: semi-coherent stack")
    ax4.axvline(1.14, color=ACCENT, ls="--", lw=1.8, label="MAXI J1807+132 detected RMS (1.14%)")
    ax4.set_yticks(y_pos)
    ax4.set_yticklabels(names, fontsize=9.5)
    ax4.invert_yaxis()
    ax4.set_xlabel("95% CL Upper Limit on Fractional RMS Amplitude (%)", fontsize=10.5)
    ax4.set_title("D. Part 2 Blind Search: 8 NICER NS-LMXBs (0 New Detections)", fontsize=12.5, fontweight="bold", loc="left", pad=8)
    ax4.set_xlim(0, 5.6)
    ax4.grid(True, axis="x", color=GRID, lw=0.8)
    ax4.legend(loc="lower right", frameon=True, facecolor=BG, edgecolor=GRID, fontsize=8.8)
    ax4.spines["top"].set_visible(False)
    ax4.spines["right"].set_visible(False)

    # Footer & subtle @rpinho_sci watermark (bottom-right)
    fig.text(0.065, 0.022,
             "Data: Public NASA HEASARC NICER XTI & RXTE PCA archives | Barycentered TDB (astropy) | Independent zero-shared-code verification",
             fontsize=9.5, color=MUTED, ha="left")
    fig.text(0.965, 0.022, "@rpinho_sci", fontsize=11, fontweight="bold", color="#8C8275", ha="right")

    fig.savefig(OUT_RAW_PNG, dpi=100)
    plt.close(fig)

    # Quantize to lossless 256-color indexed PNG (ffmpeg palettegen/paletteuse dither=none) + WebP
    pal = os.path.join(ROOT, "figures/palette.png")
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-i", OUT_RAW_PNG, "-vf", "palettegen=max_colors=256:stats_mode=single", pal], check=True)
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-i", OUT_RAW_PNG, "-i", pal, "-lavfi", "paletteuse=dither=none", OUT_PAL_PNG], check=True)
    os.remove(pal)
    os.remove(OUT_RAW_PNG)

    # WebP for Skydex
    subprocess.run(["ffmpeg", "-y", "-v", "error", "-i", OUT_PAL_PNG, "-c:v", "libwebp", "-lossless", "1", OUT_WEBP], check=True)
    print(f"Rendered {OUT_PAL_PNG} ({os.path.getsize(OUT_PAL_PNG):,} bytes) and {OUT_WEBP} ({os.path.getsize(OUT_WEBP):,} bytes)")


if __name__ == "__main__":
    main()
