#!/usr/bin/env python3
"""
Core utilities for NASA Roman WFI strong gravitational lens discovery:
- Native-res (0.055"/px) Lupton asinh RGB (B=F087, G=F146, R=F213)
- Smooth parametric elliptical deflector subtraction (robust to full Einstein rings)
- Color-difference deflector annihilation (F087 - alpha * F213)
- Automated tangential arc / Einstein ring scoring
- Multi-panel visual vetting contact sheets
"""
import numpy as np
from scipy import ndimage
from scipy.optimize import least_squares
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PIX_SCALE = 0.054975  # arcsec / pixel (Roman WFI skycell coadd)


def bg_stats(img, half, r_in=58, r_out=75):
    """Robust local sky background median and MAD sigma in outer annulus."""
    h, w = img.shape
    yy, xx = np.ogrid[:h, :w]
    rr = np.hypot(xx - half, yy - half)
    ann = img[(rr >= r_in) & (rr <= r_out)]
    ann = ann[np.isfinite(ann)]
    if len(ann) < 20:
        ann = img[np.isfinite(img)]
    if len(ann) == 0:
        return 0.0, 1.0
    med = float(np.median(ann))
    # Iterative 3-sigma clip for clean sky sigma
    for _ in range(2):
        mad = float(1.4826 * np.median(np.abs(ann - med)))
        if mad <= 0:
            break
        keep = ann[np.abs(ann - med) < 3.5 * mad]
        if len(keep) > 20:
            ann = keep
            med = float(np.median(ann))
    sig = float(1.4826 * np.median(np.abs(ann - med)))
    return med, max(sig, 1e-6)


def make_lupton_rgb(b_raw, g_raw, r_raw, half, stretch=0.45, Q=8.0, weights=(1.9, 0.72, 1.35)):
    """
    Create crisp Lupton asinh RGB from (F087, F146, F213) cutouts in physical
    surface brightness units (MJy/sr, background-subtracted).
    Using physical flux weights (F146 is ultra-wide, so down-weighted vs F087/F213)
    makes red elliptical deflectors warm gold-orange and blue lensed arcs vivid cyan-blue.
    """
    mb, sb = bg_stats(b_raw, half)
    mg, sg = bg_stats(g_raw, half)
    mr, sr = bg_stats(r_raw, half)

    # Physical flux above sky background, scaled to common visual floor
    scale = max(sb, sr, 0.015)
    B = np.nan_to_num((b_raw - mb) / scale, nan=0.0) * weights[0]
    G = np.nan_to_num((g_raw - mg) / scale, nan=0.0) * weights[1]
    R = np.nan_to_num((r_raw - mr) / scale, nan=0.0) * weights[2]

    I = (R + G + B) / 3.0
    I_pos = np.maximum(I, 1e-6)
    # Normalize stretch in sigma units (~8 sigma soft knee)
    st = stretch * 14.0
    f = np.arcsinh(Q * I_pos / st) / (Q * I_pos)
    f = np.where(I > 0, f, 0.0)

    rgb = np.stack([R * f, G * f, B * f], axis=-1)
    mx = np.max(rgb, axis=-1, keepdims=True)
    rgb = np.where(mx > 1.0, rgb / np.maximum(mx, 1e-6), rgb)
    return np.clip(rgb, 0.0, 1.0)


def fit_deflector_geometry(img_sub, half, r_fit=11.0):
    """Estimate centroid offset, axis ratio q, and PA from central moments."""
    h, w = img_sub.shape
    yy, xx = np.mgrid[:h, :w]
    # First locate local peak within 7 px of center (handles slight catalog offset)
    rr0 = np.hypot(xx - half, yy - half)
    sm = ndimage.gaussian_filter(np.nan_to_num(img_sub, nan=0.0), sigma=1.2)
    pk_mask = rr0 <= 7.0
    if pk_mask.any():
        py, px = np.unravel_index(np.argmax(np.where(pk_mask, sm, -1e9)), sm.shape)
        x0, y0 = float(px), float(py)
    else:
        x0, y0 = float(half), float(half)

    dx = xx - x0
    dy = yy - y0
    rr = np.hypot(dx, dy)
    m = (rr <= r_fit) & np.isfinite(img_sub) & (img_sub > 0)
    if m.sum() < 10:
        return x0 - half, y0 - half, 0.85, 0.0
    wt = np.power(np.maximum(img_sub[m], 0.0), 0.7)
    wsum = float(wt.sum())
    if wsum <= 0:
        return x0 - half, y0 - half, 0.85, 0.0
    cx = (x0 - half) + float(np.clip(np.sum(dx[m] * wt) / wsum, -2.5, 2.5))
    cy = (y0 - half) + float(np.clip(np.sum(dy[m] * wt) / wsum, -2.5, 2.5))

    ux = (xx[m] - (half + cx))
    uy = (yy[m] - (half + cy))
    ixx = float(np.sum(ux * ux * wt) / wsum)
    iyy = float(np.sum(uy * uy * wt) / wsum)
    ixy = float(np.sum(ux * uy * wt) / wsum)

    tr = ixx + iyy
    det = np.sqrt(max((ixx - iyy) ** 2 + 4.0 * ixy * ixy, 0.0))
    lam1 = max(0.5 * (tr + det), 1e-4)
    lam2 = max(0.5 * (tr - det), 1e-4)
    q = float(np.clip(np.sqrt(lam2 / lam1), 0.35, 1.0))
    pa = 0.5 * np.arctan2(2.0 * ixy, ixx - iyy)
    return cx, cy, q, pa


def subtract_deflector_sersic(img_raw, half, geom=None):
    """
    Fit a smooth 2D elliptical Sersic profile (robust soft_l1 loss so bright
    arcs or Einstein rings are NOT absorbed into the deflector model!).
    Returns: img_sub, model, residual, sigma_bg, geom
    """
    med, sig = bg_stats(img_raw, half)
    img_sub = np.nan_to_num(img_raw - med, nan=0.0)
    h, w = img_sub.shape
    if geom is None:
        cx, cy, q, pa = fit_deflector_geometry(img_sub, half)
    else:
        cx, cy, q, pa = geom

    yy, xx = np.mgrid[:h, :w]
    dx = xx - (half + cx)
    dy = yy - (half + cy)
    cpa, spa = np.cos(pa), np.sin(pa)
    xp = dx * cpa + dy * spa
    yp = -dx * spa + dy * cpa
    r_ell = np.hypot(xp, yp / max(q, 0.35))

    # Build radial profile using 35th percentile in elliptical annuli (resistant to arcs!)
    # Then fit a smooth 2-component Sersic-like radial curve I(r) = A1*exp(-(r/r1)^a1) + A2*exp(-(r/r2)^a2)
    r_bins = np.concatenate([np.arange(0.5, 12.0, 1.0), np.arange(12.0, 48.0, 2.0)])
    r_vals, i_vals, w_vals = [], [], []
    for i in range(len(r_bins) - 1):
        m = (r_ell >= r_bins[i]) & (r_ell < r_bins[i + 1])
        if m.sum() >= 6:
            vals = img_sub[m]
            # 35th percentile rejects positive arcs/companions while tracking smooth halo
            pct = 45.0 if r_bins[i] < 6.0 else 35.0
            v = float(np.percentile(vals, pct))
            r_vals.append(0.5 * (r_bins[i] + r_bins[i + 1]))
            i_vals.append(v)
            w_vals.append(1.0 / max(sig, abs(v) * 0.08 + sig))

    if len(r_vals) < 6:
        return img_sub, np.zeros_like(img_sub), img_sub, sig, (cx, cy, q, pa)

    r_arr = np.array(r_vals)
    i_arr = np.array(i_vals)
    w_arr = np.array(w_vals)
    peak = max(float(np.max(i_arr)), sig * 5.0)

    def model_1d(params, r):
        a1, r1, n1, a2, r2 = params
        return (
            a1 * np.exp(-np.power(np.maximum(r, 0.1) / r1, n1))
            + a2 * np.exp(-np.maximum(r, 0.1) / r2)
        )

    def resid_fn(params):
        return (model_1d(params, r_arr) - i_arr) * w_arr

    p0 = [peak * 0.8, 3.0, 0.6, peak * 0.2, 12.0]
    bounds = ([0.0, 0.5, 0.2, 0.0, 2.0], [peak * 5.0, 30.0, 2.0, peak * 2.0, 80.0])
    try:
        res = least_squares(resid_fn, p0, bounds=bounds, loss="soft_l1", f_scale=1.5, max_nfev=120)
        mod = model_1d(res.x, r_ell)
    except Exception:
        mod = np.zeros_like(img_sub)

    residual = img_sub - mod
    return img_sub, mod, residual, sig, (cx, cy, q, pa)


def score_lens_candidate(cut_b, cut_g, cut_r, half):
    """
    Run smooth elliptical deflector subtraction on F087 (B), F146 (G), F213 (R),
    plus color-difference annihilation (F087 - alpha * F213), and compute
    tangential arc / Einstein ring metrics in r = 8..55 px (0.44" - 3.0").
    """
    # Fit deflector geometry on F213 (reddest band, cleanest deflector!)
    r_sub, r_mod, r_res, sig_r, geom = subtract_deflector_sersic(cut_r, half, geom=None)
    g_sub, g_mod, g_res, sig_g, _ = subtract_deflector_sersic(cut_g, half, geom=geom)
    b_sub, b_mod, b_res, sig_b, _ = subtract_deflector_sersic(cut_b, half, geom=geom)

    cx, cy, q, pa = geom
    h, w = cut_r.shape
    yy, xx = np.mgrid[:h, :w]
    dx = xx - (half + cx)
    dy = yy - (half + cy)
    rr = np.hypot(dx, dy)
    phi = np.degrees(np.arctan2(dy, dx)) % 360.0

    # Color-difference residual: scale F213 to match F087 in deflector core (r < 6 px)
    core = (rr <= 6.0) & (r_sub > 3.0 * sig_r)
    if core.sum() >= 5:
        alpha_br = float(np.clip(np.median(b_sub[core] / np.maximum(r_sub[core], 1e-6)), 0.02, 5.0))
        alpha_gr = float(np.clip(np.median(g_sub[core] / np.maximum(r_sub[core], 1e-6)), 0.05, 5.0))
    else:
        alpha_br, alpha_gr = 0.3, 0.7

    col_res = b_sub - alpha_br * r_sub
    sig_col = float(np.hypot(sig_b, alpha_br * sig_r))

    # Reject saturated stars / diffraction spikes / off-center giant neighbors
    core_peak_r = float(np.nanmax(r_sub[rr <= 8.0])) if (rr <= 8.0).any() else 0.0
    outer_peak_r = float(np.nanmax(r_sub[(rr >= 18.0) & (rr <= 65.0)])) if ((rr >= 18.0) & (rr <= 65.0)).any() else 0.0
    is_contaminated = (core_peak_r <= 5.0 * sig_r) or (outer_peak_r > 2.2 * core_peak_r)

    # Combined detection SNR map: prioritize blue color-difference (annihilates red deflector!)
    snr_col = ndimage.gaussian_filter(col_res / sig_col, sigma=1.1)
    snr_b = ndimage.gaussian_filter(b_res / sig_b, sigma=1.1)
    snr_g = ndimage.gaussian_filter(g_res / sig_g, sigma=1.1)
    # Require positive signal in color-diff OR strong clean Sersic residual
    snr_map = np.maximum(snr_col, 0.70 * snr_b + 0.30 * snr_g)

    # Search annulus: r = 12..52 px (0.66" .. 2.86") to avoid inner bar/PSF quadrupole
    ann_mask = (rr >= 12.0) & (rr <= 52.0)
    det_mask = ann_mask & (snr_map > 3.5)

    # Label contiguous residual blobs
    labeled, n_blobs = ndimage.label(det_mask)
    best_arc_score = 0.0
    best_theta_px = 0.0
    best_span_deg = 0.0
    best_tang_ratio = 0.0
    best_peak_snr = 0.0
    best_col_contrast = 0.0
    blob_infos = []

    if not is_contaminated and alpha_br < 0.62:
        for bid in range(1, n_blobs + 1):
            bm = labeled == bid
            npix = int(bm.sum())
            if npix < 14:
                continue
            vals = snr_map[bm]
            peak_snr = float(np.max(vals))
            if peak_snr > 180.0:  # star/cosmic/trail artifact
                continue
            integ_snr = float(np.sum(vals) / np.sqrt(npix))

            # Radial and azimuthal distribution of this blob
            r_b = rr[bm]
            p_b = phi[bm]
            wt = np.maximum(vals, 0.1)
            r_mean = float(np.sum(r_b * wt) / np.sum(wt))
            r_std = float(np.sqrt(np.sum(((r_b - r_mean) ** 2) * wt) / np.sum(wt)))

            # Check for quadrupole subtraction artifact: deep negative trough at same radius!
            ring_band = (rr >= max(r_mean - 3.5, 8.0)) & (rr <= r_mean + 3.5)
            min_neg_snr = float(np.min(snr_map[ring_band])) if ring_band.any() else 0.0
            if min_neg_snr < -0.55 * peak_snr and min_neg_snr < -4.0:
                continue

            # Circular azimuthal span
            p_rad = np.radians(p_b)
            mean_ang = np.arctan2(np.sum(np.sin(p_rad) * wt), np.sum(np.cos(p_rad) * wt))
            dphi = np.degrees(np.arctan2(np.sin(p_rad - mean_ang), np.cos(p_rad - mean_ang)))
            span_deg = float(np.percentile(dphi, 95) - np.percentile(dphi, 5))
            arc_len_px = r_mean * np.radians(span_deg)
            rad_width_px = max(2.5 * r_std, 2.0)
            tang_ratio = arc_len_px / rad_width_px

            # Local color contrast & color-diff peak SNR
            peak_col_snr = float(np.max(snr_col[bm]))
            b_flx = float(np.sum(b_res[bm]))
            r_flx = float(np.sum(r_res[bm]))
            if r_flx > sig_r * np.sqrt(npix):
                blob_br = b_flx / r_flx
                col_contrast = float(np.clip(blob_br / max(alpha_br, 0.05), 0.2, 10.0))
            else:
                col_contrast = 3.0 if b_flx > 3.0 * sig_b * np.sqrt(npix) else 1.0

            if r_std > 0.30 * r_mean and span_deg < 110.0:
                continue

            # Tangential arc score (strongly rewards curved tangential arcs + blue contrast!)
            b_score = (
                min(peak_snr, 30.0) * 0.35
                + min(max(peak_col_snr, 0.0), 30.0) * 0.55
                + min(integ_snr, 40.0) * 0.25
                + min(tang_ratio, 6.0) * 3.0
                + min(span_deg / 30.0, 5.0) * 3.5
                + min(col_contrast, 4.0) * 2.0
            )
            if tang_ratio < 1.8 and span_deg < 28.0:
                b_score *= 0.25

            blob_infos.append({
                "r_mean": r_mean,
                "r_std": r_std,
                "mean_ang_deg": float(np.degrees(mean_ang) % 360.0),
                "span_deg": span_deg,
                "tang_ratio": tang_ratio,
                "peak_snr": peak_snr,
                "peak_col_snr": peak_col_snr,
                "col_contrast": col_contrast,
                "score": b_score,
                "npix": npix,
            })

    # Check for counter-arc / multi-image ring coherence across blobs at similar radius
    has_counter = False
    ring_span_total = 0.0
    if blob_infos:
        blob_infos.sort(key=lambda x: x["score"], reverse=True)
        top = blob_infos[0]
        best_arc_score = top["score"]
        best_theta_px = top["r_mean"]
        best_span_deg = top["span_deg"]
        best_tang_ratio = top["tang_ratio"]
        best_peak_snr = top["peak_snr"]
        best_col_contrast = top["col_contrast"]
        ring_span_total = top["span_deg"]

        for other in blob_infos[1:]:
            if abs(other["r_mean"] - top["r_mean"]) / max(top["r_mean"], 1.0) < 0.35:
                ring_span_total += other["span_deg"]
                ang_diff = abs(((other["mean_ang_deg"] - top["mean_ang_deg"] + 180.0) % 360.0) - 180.0)
                if ang_diff > 100.0:
                    has_counter = True
                    best_arc_score += 8.0 + min(other["peak_snr"], 15.0) * 0.4
                    break

    return {
        "arc_score": round(float(best_arc_score), 2),
        "theta_e_arcsec": round(float(best_theta_px * PIX_SCALE), 3),
        "theta_e_px": round(float(best_theta_px), 1),
        "arc_span_deg": round(float(best_span_deg), 1),
        "ring_span_deg": round(float(min(ring_span_total, 360.0)), 1),
        "tang_ratio": round(float(best_tang_ratio), 2),
        "peak_snr": round(float(best_peak_snr), 1),
        "col_contrast": round(float(best_col_contrast), 2),
        "has_counter": bool(has_counter),
        "deflector_q": round(float(q), 2),
        "alpha_br": round(float(alpha_br), 3),
        "b_res": b_res,
        "g_res": g_res,
        "r_res": r_res,
        "col_res": col_res,
        "snr_map": snr_map,
        "sig_b": sig_b,
        "sig_g": sig_g,
        "sig_r": sig_r,
        "sig_col": sig_col,
    }


def render_contact_sheet(items, out_path, title="Strong Lens Candidates", half=80, ncols=2):
    """
    Render a multi-panel visual inspection contact sheet.
    Each candidate gets 3 side-by-side panels:
      (1) Native RGB (F087/F146/F213)
      (2) Deflector-Subtracted Residual RGB
      (3) Inverted Color-Diff / Arc SNR Map with theta_E circle
    """
    n = len(items)
    if n == 0:
        return
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols * 3, figsize=(ncols * 7.8, nrows * 2.8), dpi=140)
    if nrows == 1:
        axes = np.atleast_2d(axes)
    fig.patch.set_facecolor("#111318")

    # Crop central 121x121 px (6.65" x 6.65") for crisp detail
    c0, c1 = half - 60, half + 61
    ch = 60

    for idx in range(nrows * ncols):
        r_idx = idx // ncols
        c_base = (idx % ncols) * 3
        if idx >= n:
            for k in range(3):
                axes[r_idx, c_base + k].axis("off")
            continue
        it = items[idx]
        rgb_nat = make_lupton_rgb(it["cut_b"], it["cut_g"], it["cut_r"], half, stretch=0.45, Q=8.0)
        # Residual RGB
        rgb_res = make_lupton_rgb(
            it["metrics"]["b_res"], it["metrics"]["g_res"], it["metrics"]["r_res"],
            half, stretch=0.22, Q=6.0
        )
        snr_m = it["metrics"]["snr_map"]

        ax0, ax1, ax2 = axes[r_idx, c_base], axes[r_idx, c_base + 1], axes[r_idx, c_base + 2]
        ax0.imshow(rgb_nat[c0:c1, c0:c1], origin="lower")
        ax1.imshow(rgb_res[c0:c1, c0:c1], origin="lower")
        ax2.imshow(snr_m[c0:c1, c0:c1], origin="lower", cmap="gray_r", vmin=-1.0, vmax=10.0)

        # Draw theta_E circle on panel 3
        th_px = it["metrics"]["theta_e_px"]
        if th_px > 5:
            circ = plt.Circle((ch, ch), th_px, fill=False, edgecolor="#00e5ff", lw=0.9, ls="--", alpha=0.8)
            ax2.add_patch(circ)

        lbl = it.get("label", f"C{idx+1:02d}")
        ra, dec = it["ra"], it["dec"]
        sc_val = it["metrics"]["arc_score"]
        th_as = it["metrics"]["theta_e_arcsec"]
        sp = it["metrics"]["ring_span_deg"]
        cnt = "+CTR" if it["metrics"]["has_counter"] else ""

        ax0.set_title(f"{lbl} ({ra:.4f}, {dec:.4f})", color="white", fontsize=8, pad=3)
        ax1.set_title(f"Sub | S={sc_val:.1f} {cnt}", color="#ffd54f", fontsize=8, pad=3)
        ax2.set_title(f"rE={th_as:.2f}\" span={sp:.0f}d", color="#80deea", fontsize=8, pad=3)

        for ax in (ax0, ax1, ax2):
            ax.set_xticks([])
            ax.set_yticks([])
            for spn in ax.spines.values():
                spn.set_edgecolor("#333845")

    fig.suptitle(title, color="white", fontsize=12, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.975], h_pad=0.6, w_pad=0.3)
    plt.savefig(out_path, dpi=140, facecolor=fig.get_facecolor())
    plt.close(fig)
