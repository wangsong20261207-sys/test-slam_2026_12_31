#!/usr/bin/env python3
"""Generate publication-quality figures (PNG 300 dpi + PDF) for exp05b."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_ORANGE = "#E69F00"
C_VERM = "#D55E00"
C_TEAL = "#009E73"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GRAY = "#6C757D"
C_DARK = "#222222"


def setup_rc():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "legend.fontsize": 7.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.6,
        "lines.linewidth": 1.4,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.08,
        "pdf.fonttype": 42,
    })


def save_both(fig, out_dir: Path, stem: str):
    fig.savefig(out_dir / f"{stem}.png", dpi=300)
    fig.savefig(out_dir / f"{stem}.pdf")
    plt.close(fig)
    print(f"SAVED {stem}.png and {stem}.pdf")


def load_csv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fig01_geometry_fd_audit(frames, summary, out_dir: Path):
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2))
    fig.subplots_adjust(hspace=0.35, wspace=0.28)
    idx = np.arange(len(frames))
    seqs = np.array([int(r["seq"]) for r in frames])
    # Approximate time axis: 240 frames spaced at 1s from [65, 305)
    t_sec = 65.0 + idx

    # (a) Double-SVD vs logged float32-QR plane residual
    ax = axes[0, 0]
    max_h = np.array([float(r["max_h_mm"]) for r in frames])
    p99_h = np.array([float(r["p99_h_mm"]) for r in frames])
    ax.plot(t_sec, max_h, color=C_VERM, lw=1.1, label="max |Δh| per frame")
    ax.plot(t_sec, p99_h, color=C_BLUE, lw=1.1, label="p99 |Δh| per frame")
    ax.axhline(np.median(max_h), color=C_VERM, ls="--", lw=0.8, alpha=0.7,
               label=f"median max |Δh| = {np.median(max_h):.4f} mm")
    wi = int(np.argmax(max_h))
    ax.scatter([t_sec[wi]], [max_h[wi]], color=C_VERM, s=28, zorder=5)
    ax.annotate(f"seq={seqs[wi]}\n{max_h[wi]:.4f} mm",
                xy=(t_sec[wi], max_h[wi]), xytext=(t_sec[wi] - 78, max_h[wi] - 0.004),
                fontsize=7.0, color=C_DARK,
                arrowprops=dict(arrowstyle="->", color=C_GRAY, lw=0.8))
    ax.text(0.03, 0.93, "normal sign flips: 0 / 300,753 rows\n(exp05a float32 QR = 0.000 mm)",
            transform=ax.transAxes, va="top", fontsize=7.0,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_GRAY, alpha=0.85, lw=0.6))
    ax.set_xlabel("Window time (s, 240 frames in [65, 305) s)")
    ax.set_ylabel("|h_double_SVD − h_float32_QR| (mm)")
    ax.set_title("(a) Double-SVD vs. Logged Float32-QR Plane Diff")
    ax.set_ylim(0, max_h.max() * 1.18)
    ax.legend(loc="lower left", frameon=True, framealpha=0.90, fontsize=6.5)

    # (b) min_sv_ratio vs max_g_norm
    ax = axes[0, 1]
    min_sv = np.array([float(r["min_sv_ratio"]) for r in frames])
    max_g = np.array([float(r["max_g_norm"]) for r in frames])
    has_lt = np.array([int(r["n_ratio_lt_1e4"]) > 0 for r in frames])
    ax.scatter(min_sv[~has_lt], max_g[~has_lt], s=14, alpha=0.65, color=C_BLUE, edgecolors="none",
               label="all rows σ_min/σ_max ≥ 1e-4")
    ax.scatter(min_sv[has_lt], max_g[has_lt], s=22, alpha=0.85, color=C_ORANGE, marker="^",
               edgecolors=C_DARK, linewidths=0.35, label="≥1 row < 1e-4 (16 rows total)")
    ax.axvline(1e-4, color=C_VERM, ls="--", lw=0.9, label="sv_ratio = 1e-4")
    for s_id, x_txt, y_txt, txt in [
        (1721, 5.2e-5, 38.0, "seq=1721\nmax ||g||=38.7"),
        (1621, 5.2e-4, 0.90, "seq=1621\n1 mm flip=1"),
        (1351, 3.6e-5, 1.15, "seq=1351\nmin sv=3.1e-5"),
    ]:
        pos = np.where(seqs == s_id)[0][0]
        ax.scatter([min_sv[pos]], [max_g[pos]], s=42, facecolors="none", edgecolors=C_DARK, lw=1.1, zorder=6)
        ax.annotate(txt, xy=(min_sv[pos], max_g[pos]),
                    xytext=(x_txt, y_txt),
                    fontsize=6.6, color=C_DARK,
                    bbox=dict(boxstyle="round,pad=0.16", fc="white", ec="none", alpha=0.78),
                    arrowprops=dict(arrowstyle="->", color=C_DARK, lw=0.75))
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Frame minimum σ_min / σ_max (double SVD)")
    ax.set_ylabel("Frame max per-point ||g_ik|| (m/m)")
    ax.set_title("(b) Conditioning vs. Peak Plane-Distance Gradient")
    ax.set_ylim(0.62, 160)
    ax.legend(loc="upper right", frameon=True, framealpha=0.90, fontsize=6.4)

    # (c) Finite-difference relative RMS convergence
    ax = axes[1, 0]
    eps_labels = ["10 μm", "100 μm", "1 mm"]
    eps_keys = ["10um", "100um", "1mm"]
    x_pos = np.arange(3)
    fd_data = [
        [100.0 * float(r[f"{k}_rms"]) / float(r[f"{k}_scale"]) for r in frames]
        for k in eps_keys
    ]
    fd_info = summary["finite_difference_gradients"]
    bp = ax.boxplot(fd_data, positions=x_pos, widths=0.45, patch_artist=True,
                    showfliers=True, flierprops=dict(marker="o", markersize=2.5, alpha=0.4, color=C_GRAY),
                    medianprops=dict(color=C_DARK, lw=1.4))
    for patch in bp["boxes"]:
        patch.set_facecolor(C_SKY)
        patch.set_alpha(0.45)
        patch.set_edgecolor(C_BLUE)
    w_rels = [fd_info[k]["rel_rms_pct"] for k in eps_keys]
    e_rels = [fd_info[k]["excl_seq_1721"]["rel_rms_pct"] for k in eps_keys]
    meds = [fd_info[k]["per_frame_rel_rms_pct"]["p50"] for k in eps_keys]
    ax.plot(x_pos, w_rels, color=C_VERM, marker="D", ms=5.5, lw=1.3, label="weighted RMS (all 240 frames)")
    ax.plot(x_pos, e_rels, color=C_TEAL, marker="^", ms=5.5, lw=1.2, ls="--", label="weighted RMS (239, excl. seq=1721)")
    # O(eps^2) reference anchored at 10 um median
    ref_o2 = [meds[0] * (100.0 ** i) for i in range(3)]
    ax.plot(x_pos, ref_o2, color=C_DARK, ls=":", lw=1.0, label="O(ε²) slope anchored at 10 μm p50")
    ax.axhline(1.0, color=C_ORANGE, ls="--", lw=0.9, label="1% pass threshold (at 10 μm)")
    p50_offsets = [(0.0, 0.14), (0.0, 0.12), (0.0, 0.12)]
    for xi, (wr, er, md, (dx, fy)) in enumerate(zip(w_rels, e_rels, meds, p50_offsets)):
        ax.annotate(f"{wr:.3g}%", xy=(xi, wr), xytext=(xi + 0.13, wr * 1.55),
                    fontsize=6.6, color=C_VERM, fontweight="bold")
        ax.annotate(f"p50={md:.2g}%", xy=(xi, md), xytext=(xi + dx, md * fy),
                    ha="center", fontsize=6.2, color=C_DARK,
                    bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.8))
    ax.set_xticks(x_pos)
    ax.set_xticklabels(eps_labels)
    ax.set_yscale("log")
    ax.set_ylim(1e-7, 1e3)
    ax.set_ylabel("Relative RMS error (% of pred RMS)")
    ax.set_xlabel("Central finite-difference step ε (random per-scan shifts)")
    ax.set_title("(c) Analytical Gradient vs. Central Finite Difference")
    ax.legend(loc="lower right", frameon=True, framealpha=0.88, fontsize=6.5)

    # (d) Exact denominators & pair-level sens0 sign/magnitude counts
    ax = axes[1, 1]
    den = summary["denominators"]
    pa = summary["double_svd_vs_float32_plane"]
    tot_p = den["total_pairs"]
    labels = [
        "sv_ratio ≥ 1e-4\n(both rows)",
        "|sens0| < 1e-10\n(near-zero)*",
        "shared source\n(binary=1)",
        "sens0 < 0\n(negative)*",
    ]
    counts = [
        den["sv_ge_1e4_pairs"],
        pa["total_near_zero_g_pairs"],
        den["shared_pairs"],
        pa["total_negative_g_pairs"],
    ]
    colors = [C_TEAL, C_SKY, C_BLUE, C_VERM]
    y_pos = np.arange(len(labels))[::-1]
    bars = ax.barh(y_pos, [100.0 * c / tot_p for c in counts], color=colors, height=0.58, alpha=0.88)
    for bar, c in zip(bars, counts):
        pct = 100.0 * c / tot_p
        tx = min(bar.get_width() + 1.5, 102.0)
        ha = "left" if bar.get_width() < 78 else "right"
        xloc = bar.get_width() + 1.5 if bar.get_width() < 78 else bar.get_width() - 1.5
        tcol = C_DARK if bar.get_width() < 78 else "white"
        ax.text(xloc, bar.get_y() + bar.get_height() / 2,
                f"{c:,} ({pct:.3f}%)" if pct > 99 else f"{c:,} ({pct:.2f}%)",
                va="center", ha=ha, fontsize=7.0, color=tcol, fontweight="bold")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels)
    ax.set_xlim(0, 114)
    ax.set_xlabel(f"Share of total eligible pairs (denominator = {tot_p:,})")
    ax.set_title("(d) Pair Retention & sens0 Structure (*may overlap near 0)")
    ax.text(0.98, 0.06,
            f"240 frames | {den['total_rows_n']:,} rows total\n"
            f"used: {den['eligible_rows_used']:,} ({100*den['eligible_rate']:.2f}%) | excl: {den['excluded_rows_in_original_gain_only']:,}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.8,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_GRAY, alpha=0.88, lw=0.6))

    fig.suptitle("exp05b Geometry Verification, Analytical Gradient Audit & Pair Denominators",
                 fontsize=11.5, fontweight="bold", y=0.98)
    save_both(fig, out_dir, "fig01_geometry_fd_audit")


def fig02_frozen_gain_power(power_rows, summary, out_dir: Path):
    b24 = power_rows[:24]
    blk = np.arange(24)
    t_mid = 65.0 + 10.0 * blk + 5.0

    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.5))
    fig.subplots_adjust(wspace=0.28)

    # (a) 24 ten-second block source/point ratios
    ax = axes[0]
    r25 = np.array([float(r["25_source_over_point"]) for r in b24])
    r50 = np.array([float(r["50_source_over_point"]) for r in b24])
    ax.plot(t_mid, r25, marker="o", ms=4.5, color=C_BLUE, label="25% nested subset (24/24 > 1)")
    ax.plot(t_mid, r50, marker="s", ms=4.2, color=C_VERM, label="50% nested subset (24/24 > 1)")
    ax.axhline(1.0, color=C_DARK, ls="--", lw=1.0, label="source = point (ratio 1.0)")
    ax.axvline(185.0, color=C_GRAY, ls=":", lw=1.1)
    ax.text(125.0, 5.55, "early [65, 185) s", ha="center", fontsize=7.2, color=C_GRAY)
    ax.text(245.0, 5.55, "late [185, 305) s", ha="center", fontsize=7.2, color=C_GRAY)
    ps25 = summary["frozen_gain_power"]["25"]
    ps50 = summary["frozen_gain_power"]["50"]
    txt = (
        f"25%: e={ps25['early']['25_source_over_point']:.3f}, "
        f"l={ps25['late']['25_source_over_point']:.3f}, all={ps25['all']['25_source_over_point']:.3f}\n"
        f"50%: e={ps50['early']['50_source_over_point']:.3f}, "
        f"l={ps50['late']['50_source_over_point']:.3f}, all={ps50['all']['50_source_over_point']:.3f}\n"
        f"frm 50%: {ps50['frame_count_gt_1']}/240>1 (min {ps50['frame_ratio_min']:.3f})"
    )
    ax.text(0.985, 0.86, txt, transform=ax.transAxes, ha="right", va="top", fontsize=6.0,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_GRAY, alpha=0.92, lw=0.6))
    ax.set_xlabel("10 s block midpoint time (s)")
    ax.set_ylabel("Predicted squared update diff ratio (source / point)")
    ax.set_title("(a) Source-Grouped vs. Unique-Point Power Ratio")
    ax.set_ylim(0.7, 5.95)
    ax.legend(loc="upper right", bbox_to_anchor=(0.985, 0.67), frameon=True, framealpha=0.92, fontsize=6.3)

    # (b) Log-scale magnitude comparison
    ax = axes[1]
    for p, ls, lbl_suf in (("25", "-", "25%"), ("50", "--", "50%")):
        obs = np.array([float(r[f"{p}_sum_obs_mm2"]) for r in b24])
        nom = np.array([float(r[f"{p}_sum_nom_mm2"]) for r in b24])
        src = np.array([float(r[f"{p}_sum_source_mm2"]) for r in b24])
        pt = np.array([float(r[f"{p}_sum_point_mm2"]) for r in b24])
        ax.plot(t_mid, obs, color=C_VERM, ls=ls, lw=1.2, label=f"obs diff² ({lbl_suf})")
        ax.plot(t_mid, nom, color=C_DARK, ls=ls, lw=1.2, label=f"nominal Δtr(P) ({lbl_suf})")
        ax.plot(t_mid, src, color=C_BLUE, ls=ls, lw=1.2, label=f"source-grouped 1 mm ({lbl_suf})")
        ax.plot(t_mid, pt, color=C_TEAL, ls=ls, lw=1.1, label=f"point-grouped 1 mm ({lbl_suf})")
    ax.axvline(185.0, color=C_GRAY, ls=":", lw=1.0)
    ax.set_yscale("log")
    ax.set_ylim(2e-3, 8e2)
    ax.set_xlabel("10 s block midpoint time (s)")
    ax.set_ylabel("10 s block sum (mm²)")
    ax.set_title("(b) Magnitude Check (Artificial 1 mm Shift ≠ Map Error)")
    note = (
        f"all 240: 25% s/nom={ps25['all']['25_source_over_nom']:.2e}, obs/nom={ps25['all']['25_obs_over_nom']:.2f}  |  "
        f"50% s/nom={ps50['all']['50_source_over_nom']:.2e}, obs/nom={ps50['all']['50_obs_over_nom']:.2f}"
    )
    ax.text(0.50, 0.56, note, transform=ax.transAxes, ha="center", va="center", fontsize=5.8,
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=C_GRAY, alpha=0.92, lw=0.6))
    ax.legend(loc="center", bbox_to_anchor=(0.50, 0.39), ncol=2, frameon=True,
              framealpha=0.92, fontsize=5.9, columnspacing=1.0)

    fig.suptitle("exp05b Frozen-Gain Position-Correction Response (Unit 1 mm/axis Artificial Test)",
                 fontsize=11.0, fontweight="bold", y=1.02)
    save_both(fig, out_dir, "fig02_frozen_gain_power")


def fig03_model_comparison(fits_raw, summary, out_dir: Path):
    fd = summary["fits_digest"]
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 8.6))
    fig.subplots_adjust(hspace=0.38, wspace=0.30)

    # (a) Out-of-window % MSE improvement across all 8 configs
    ax = axes[0, 0]
    cfg_order = [
        ("all|y_pre|rev=0", "all\npre\nr=0"),
        ("all|y_pre|rev=1", "all\npre\nr=1"),
        ("all|y_post|rev=0", "all\npost\nr=0"),
        ("all|y_post|rev=1", "all\npost\nr=1"),
        ("sv_ratio_ge_1e-4|y_pre|rev=0", "sv≥1e-4\npre\nr=0"),
        ("sv_ratio_ge_1e-4|y_pre|rev=1", "sv≥1e-4\npre\nr=1"),
        ("sv_ratio_ge_1e-4|y_post|rev=0", "sv≥1e-4\npost\nr=0"),
        ("sv_ratio_ge_1e-4|y_post|rev=1", "sv≥1e-4\npost\nr=1"),
    ]
    x = np.arange(len(cfg_order))
    w = 0.26
    v_be = [fd[k]["pct_imp_binary_exact_vs_binary"] for k, _ in cfg_order]
    v_bt = [fd[k]["pct_imp_binary_time_vs_binary"] for k, _ in cfg_order]
    v_bo = [fd[k]["primary_pct_imp_both_vs_binary_time"] for k, _ in cfg_order]
    ax.bar(x - w, v_be, width=w, color=C_ORANGE, label="binary_exact vs binary")
    ax.bar(x, v_bt, width=w, color=C_BLUE, label="binary_time vs binary")
    ax.bar(x + w, v_bo, width=w, color=C_VERM, label="PRIMARY: both vs binary_time")
    # Mark negative sens0 in all 8 'both' fits
    for xi, vv in zip(x, v_bo):
        ax.text(xi + w, vv + 0.0025, "−", ha="center", va="bottom", color=C_VERM, fontsize=8.5, fontweight="bold")
    ax.axhline(0.0, color=C_DARK, lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in cfg_order], fontsize=6.6)
    ax.set_ylabel("Out-of-window MSE reduction (%)")
    ax.set_ylim(-0.018, 0.095)
    ax.set_title("(a) Relative MSE Reduction (All 8 Splits; '−' = sens0 < 0 in both)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=6.6)

    # (b) Per-block relative MSE gain on all|y_pre (rev=0 eval b12..b23, rev=1 eval b0..b11)
    ax = axes[0, 1]
    def blk_series(rev, ma, mb):
        d_a = {int(r["block"]): float(r["mse"]) for r in fits_raw
               if r["study"] == "all" and r["y"] == "y_pre" and int(r["reverse"]) == rev
               and r["model"] == ma and int(r["evaluation"]) == 1 and int(r["block"]) >= 0}
        d_b = {int(r["block"]): float(r["mse"]) for r in fits_raw
               if r["study"] == "all" and r["y"] == "y_pre" and int(r["reverse"]) == rev
               and r["model"] == mb and int(r["evaluation"]) == 1 and int(r["block"]) >= 0}
        blks = sorted(d_a)
        return np.array(blks), np.array([100.0 * (1.0 - d_a[b] / d_b[b]) for b in blks])

    b_r1, bt_r1 = blk_series(1, "binary_time", "binary")
    _, bo_r1 = blk_series(1, "both", "binary_time")
    b_r0, bt_r0 = blk_series(0, "binary_time", "binary")
    _, bo_r0 = blk_series(0, "both", "binary_time")
    all_b = np.concatenate([b_r1, b_r0])
    all_bt = np.concatenate([bt_r1, bt_r0])
    all_bo = np.concatenate([bo_r1, bo_r0])
    ax.bar(all_b - 0.19, all_bt, width=0.38, color=C_BLUE, alpha=0.85, label="binary_time vs binary (9/12 each)")
    ax.bar(all_b + 0.19, all_bo, width=0.38, color=C_VERM, alpha=0.85, label="both vs binary_time (7/12 r=1, 8/12 r=0)")
    ax.axvline(11.5, color=C_GRAY, ls=":", lw=1.1)
    ax.axhline(0.0, color=C_DARK, lw=0.8)
    ax.set_ylim(-0.34, 0.44)
    ax.text(5.5, 0.405, "rev=1 eval (b0–b11)", ha="center", va="top", fontsize=7.0, color=C_GRAY)
    ax.text(17.5, 0.405, "rev=0 eval (b12–b23)", ha="center", va="top", fontsize=7.0, color=C_GRAY)
    ax.set_xticks(np.arange(0, 24, 2))
    ax.set_xlabel("10 s evaluation block index")
    ax.set_ylabel("Per-block MSE reduction (%)")
    ax.set_title("(b) Per-Block Eval Gain (all | y_pre)")
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.4)

    # (c) Key fitted coefficients (shared, sens10, sens0) on all|y_pre
    ax = axes[1, 0]
    m_order = ["binary", "binary_exact", "binary_time", "both"]
    x_m = np.arange(len(m_order))
    bw = 0.13
    series_cfg = [
        ("shared", 0, C_SKY, "shared (r=0)", -2.5),
        ("shared", 1, C_BLUE, "shared (r=1)", -1.5),
        ("sens10", 0, C_TEAL, "sens10 (r=0)", -0.5),
        ("sens10", 1, "#005E45", "sens10 (r=1)", 0.5),
        ("sens0", 0, C_ORANGE, "sens0 (r=0)", 1.5),
        ("sens0", 1, C_VERM, "sens0 (r=1)", 2.5),
    ]
    for cname, rev, col, lbl, shift in series_cfg:
        vals = [fd[f"all|y_pre|rev={rev}"]["models"][m]["coefs"][cname] for m in m_order]
        ax.bar(x_m + shift * bw, vals, width=bw, color=col, label=lbl, edgecolor="white", linewidth=0.3)
    ax.axhline(0.0, color=C_DARK, lw=0.9)
    ax.set_xticks(x_m)
    ax.set_xticklabels(m_order)
    ax.set_ylabel("Fitted coefficient (raw feature scale, mm²/unit)")
    ax.set_title("(c) Key Coefficients Flip Sign Under Collinearity (all | y_pre)")
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.9, fontsize=6.3)

    # (d) Standardized correlation heatmap (early lower triangle, late upper triangle)
    ax = axes[1, 1]
    c_early = np.array(summary["feature_correlations"]["all|early"]["corr_features_7x7"])
    c_late = np.array(summary["feature_correlations"]["all|late"]["corr_features_7x7"])
    fnames = summary["feature_correlations"]["all|early"]["feature_names_7"]
    comb = np.tril(c_early, k=-1) + np.triu(c_late, k=1) + np.eye(7)
    im = ax.imshow(comb, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
    for i in range(7):
        for j in range(7):
            val = comb[i, j]
            tc = "white" if abs(val) > 0.6 else C_DARK
            ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.2, color=tc)
    # Draw diagonal divider note
    ax.plot([-0.5, 6.5], [-0.5, 6.5], color=C_DARK, lw=0.9, ls="--", alpha=0.6)
    ax.set_xticks(np.arange(7))
    ax.set_xticklabels(fnames, rotation=32, ha="right", fontsize=7.0)
    ax.set_yticks(np.arange(7))
    ax.set_yticklabels(fnames, fontsize=7.0)
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.ax.tick_params(labelsize=6.8)
    ce_both = fd["all|y_pre|rev=0"]["models"]["both"]
    cl_both = fd["all|y_pre|rev=1"]["models"]["both"]
    ax.set_title("(d) Feature Corr (lower=early, upper=late)")
    ax.set_xlabel(
        f"both: raw cond={ce_both['cond_gram']:.1e} / {cl_both['cond_gram']:.1e} | "
        f"corr cond={ce_both['corr_cond']:.1f} / {cl_both['corr_cond']:.1f} (full rank 7)",
        fontsize=6.6, labelpad=6,
    )

    fig.suptitle("exp05b Out-of-Window Linear Model Comparison & Collinearity Diagnostics",
                 fontsize=11.5, fontweight="bold", y=0.98)
    save_both(fig, out_dir, "fig03_model_comparison_out_of_window")


def fig04_weighted_permutations(wc_raw, sup_rows, summary, out_dir: Path):
    fig, axes = plt.subplots(2, 2, figsize=(11.4, 8.2))
    fig.subplots_adjust(hspace=0.35, wspace=0.28)
    blk = np.arange(24)
    t_mid = 65.0 + 10.0 * blk + 5.0

    # (a) & (b): y_pre main and fine10
    for ax, strata, title_tag in [
        (axes[0, 0], "main", "(a) y_pre | main strata (2 m cell + coarse age)"),
        (axes[0, 1], "fine10", "(b) y_pre | fine10 strata (+ 10-scan age bin)"),
    ]:
        rows24 = [r for r in wc_raw if r["y"] == "y_pre" and r["strata"] == strata and r["block"].isdigit()]
        rows24.sort(key=lambda r: int(r["block"]))
        obs = np.array([float(r["observed"]) for r in rows24])
        nul = np.array([float(r["null"]) for r in rows24])
        q05 = np.array([float(r["q05"]) for r in rows24])
        q95 = np.array([float(r["q95"]) for r in rows24])
        exc = obs - nul
        neg_m = exc < 0

        ax.fill_between(t_mid, q05, q95, color=C_SKY, alpha=0.32, label="null [q05, q95] (64 draws)")
        ax.plot(t_mid, nul, color=C_GRAY, ls="--", lw=1.1, label="null mean")
        ax.plot(t_mid, obs, color=C_BLUE, marker="o", ms=3.8, lw=1.3, label="observed")
        if np.any(neg_m):
            ax.scatter(t_mid[neg_m], obs[neg_m], marker="x", s=48, color=C_VERM, linewidths=1.8, zorder=6,
                       label=f"obs < null ({int(neg_m.sum())}/24 blocks)")
        ax.axhline(0.0, color=C_DARK, lw=0.7, alpha=0.6)
        ax.axvline(185.0, color=C_GRAY, ls=":", lw=1.0)
        dig = summary["weighted_contrasts_digest"][f"y_pre|{strata}"]
        ag = dig["aggregates"]["all"]
        ax.text(0.03, 0.05,
                f"pos blocks: {dig['pos_blocks']}/24"
                + (f" (neg: {dig['neg_block_ids']})" if dig["neg_block_ids"] else "")
                + f"\nall excess = {ag['excess']:+.3f} (null≥obs: {ag['null_ge_obs_of_64']}/64)",
                transform=ax.transAxes, va="bottom", ha="left", fontsize=6.6,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=C_GRAY, alpha=0.88, lw=0.6))
        ax.set_xlabel("10 s block midpoint time (s)")
        ax.set_ylabel("Weighted cov(sens0, y_pre) (mm²)")
        ax.set_title(title_tag)
        yl_lo, yl_hi = ax.get_ylim()
        ax.set_ylim(yl_lo - 0.10 * (yl_hi - yl_lo), yl_hi + 0.18 * (yl_hi - yl_lo))
        ax.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=6.4)

    # (c) early / late / all excess summary
    ax = axes[1, 0]
    groups = ["early\n[65,185)", "late\n[185,305)", "all\n[65,305)"]
    tags = ["early", "late", "all"]
    x = np.arange(3)
    w = 0.19
    configs = [
        ("y_pre|main", C_BLUE, "y_pre main", -1.5),
        ("y_pre|fine10", C_SKY, "y_pre fine10", -0.5),
        ("y_post|main", C_VERM, "y_post main", 0.5),
        ("y_post|fine10", C_ORANGE, "y_post fine10", 1.5),
    ]
    wcd = summary["weighted_contrasts_digest"]
    for key, col, lbl, sh in configs:
        vals = [wcd[key]["aggregates"][t]["excess"] for t in tags]
        cnts = [wcd[key]["aggregates"][t]["null_ge_obs_of_64"] for t in tags]
        bars = ax.bar(x + sh * w, vals, width=w, color=col, label=lbl, edgecolor="white", lw=0.4)
        for bar, v, c in zip(bars, vals, cnts):
            ax.text(bar.get_x() + bar.get_width() / 2, v + 0.006,
                    f"{v:.2f}\n({c})", ha="center", va="bottom", fontsize=5.8, color=C_DARK)
    ax.set_xticks(x)
    ax.set_xticklabels(groups)
    ax.set_ylim(0, 0.41)
    ax.set_ylabel("Excess = observed − null mean")
    ax.set_title("(c) Aggregate Excess & (null≥obs of 64) Count*")
    ax.legend(loc="upper right", ncol=2, frameon=True, framealpha=0.92, fontsize=6.1)
    ax.text(0.02, 0.96, "*Not an independent\n significance p-value",
            transform=ax.transAxes, va="top", fontsize=6.2, color=C_GRAY, style="italic")

    # (d) Support contraction across 240 frames
    ax = axes[1, 1]
    t_f = 65.0 + np.arange(len(sup_rows))
    m_moved = 100.0 * np.array([float(r["main_moved"]) for r in sup_rows])
    f_moved = 100.0 * np.array([float(r["fine10_moved"]) for r in sup_rows])
    m_sw = 100.0 * np.array([float(r["main_switch"]) for r in sup_rows])
    f_sw = 100.0 * np.array([float(r["fine10_switch"]) for r in sup_rows])
    ax.plot(t_f, m_moved, color=C_BLUE, lw=1.2, label=f"main moved (mean {m_moved.mean():.2f}%)")
    ax.plot(t_f, f_moved, color=C_SKY, lw=1.2, ls="--", label=f"fine10 moved (mean {f_moved.mean():.2f}%)")
    ax.plot(t_f, m_sw, color=C_VERM, lw=1.2, label=f"main switch (mean {m_sw.mean():.2f}%)")
    ax.plot(t_f, f_sw, color=C_ORANGE, lw=1.2, ls="--", label=f"fine10 switch (mean {f_sw.mean():.2f}%)")
    ax.axvline(185.0, color=C_GRAY, ls=":", lw=1.0)
    ax.set_xlabel("Window time (s, 240 frames)")
    ax.set_ylabel("Mean fraction across 64 shuffles (%)")
    ax.set_ylim(0, 95)
    ax.set_title("(d) Permutation Exchangeable Support (main vs. fine10)")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.9, fontsize=6.5)

    fig.suptitle("exp05b Weighted sens0 Label-Permutation Controls & Support Contraction",
                 fontsize=11.5, fontweight="bold", y=0.98)
    save_both(fig, out_dir, "fig04_weighted_permutations_support")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", type=Path, required=True)
    ap.add_argument("--eval-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    setup_rc()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    frames = load_csv(args.results_dir / "frames.csv")
    fits_raw = load_csv(args.results_dir / "fits.csv")
    wc_raw = load_csv(args.results_dir / "weighted_contrasts.csv")
    power_rows = load_csv(args.eval_dir / "power_blocks_10s.csv")
    sup_rows = load_csv(args.eval_dir / "weighted_contrasts_support.csv")
    summary = json.loads((args.eval_dir / "exp05b_summary.json").read_text(encoding="utf-8"))

    fig01_geometry_fd_audit(frames, summary, args.out_dir)
    fig02_frozen_gain_power(power_rows, summary, args.out_dir)
    fig03_model_comparison(fits_raw, summary, args.out_dir)
    fig04_weighted_permutations(wc_raw, sup_rows, summary, args.out_dir)


if __name__ == "__main__":
    main()
