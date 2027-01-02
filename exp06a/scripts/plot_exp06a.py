#!/usr/bin/env python3
"""Generate publication-quality figures (PNG 300 dpi + PDF) for exp06a."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
import numpy as np


C_BLUE = "#0072B2"    # rev=0: early -> late
C_VERM = "#D55E00"    # rev=1: late -> early
C_TEAL = "#009E73"    # cover50
C_PURPLE = "#CC79A7"  # cover95
C_GRAY = "#6C757D"
C_DARK = "#222222"


def setup_rc():
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.2,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 7.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.6,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.09,
        "pdf.fonttype": 42,
    })


def load_csv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def save_both(fig, out_dir: Path, stem: str):
    fig.savefig(out_dir / f"{stem}.png", dpi=300)
    fig.savefig(out_dir / f"{stem}.pdf")
    plt.close(fig)
    print(f"SAVED {stem}.png and {stem}.pdf")


def fig01_calibrated_logs_and_coverage(summ_rows, out_dir: Path):
    summ_idx = {(r["density"], int(r["reverse"]), r["model"], r["set"]): r for r in summ_rows}
    densities = [("v100", "v100 (1.00 m)"), ("v050", "v050 (0.50 m, default)"), ("v025", "v025 (0.25 m)")]
    cmp_models = ["fixed", "shape", "scale", "count", "travel", "both"]
    cov_models = ["scalar", "fixed", "shape", "scale", "count", "travel", "both"]

    fig = plt.figure(figsize=(13.0, 8.6))
    gs = GridSpec(3, 3, height_ratios=[1.12, 1.0, 0.34], hspace=0.40, wspace=0.20, figure=fig)

    # Row 1: Out-of-window ΔLogS = LogS(scalar) - LogS(model)
    for col, (d, dtitle) in enumerate(densities):
        ax = fig.add_subplot(gs[0, col])
        x = np.arange(len(cmp_models))
        w = 0.37
        g0 = [float(summ_idx[(d, 0, "scalar", "test")]["mean_LogS"]) - float(summ_idx[(d, 0, m, "test")]["mean_LogS"]) for m in cmp_models]
        g1 = [float(summ_idx[(d, 1, "scalar", "test")]["mean_LogS"]) - float(summ_idx[(d, 1, m, "test")]["mean_LogS"]) for m in cmp_models]
        b0 = ax.bar(x - w / 2, g0, width=w, color=C_BLUE, alpha=0.90, label="rev=0 (early→late)")
        b1 = ax.bar(x + w / 2, g1, width=w, color=C_VERM, alpha=0.90, label="rev=1 (late→early)")
        ax.axhline(0.0, color=C_DARK, lw=0.9)
        ax.set_ylim(-2.16, 0.80)
        for bars in (b0, b1):
            for bar in bars:
                v = bar.get_height()
                va = "bottom" if v >= 0 else "top"
                off = 0.03 if v >= 0 else -0.03
                ax.text(bar.get_x() + bar.get_width() / 2, v + off, f"{v:+.2f}",
                        ha="center", va=va, fontsize=5.1, rotation=90, color=C_DARK)
        ax.set_xticks(x)
        ax.set_xticklabels(cmp_models, fontsize=7.6)
        ax.set_title(dtitle)
        if col == 0:
            ax.set_ylabel("ΔLogS vs. scalar (nats/frame)\n[positive = better than scalar]")
            ax.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=6.6)
        else:
            ax.tick_params(labelleft=False)
        ax.text(0.02, 0.96,
                f"RMSE (mm): r0={float(summ_idx[(d,0,'scalar','test')]['rmse_mm']):.2f}, "
                f"r1={float(summ_idx[(d,1,'scalar','test')]['rmse_mm']):.2f}",
                transform=ax.transAxes, va="top", ha="left", fontsize=6.3, color=C_GRAY,
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.82))

    # Row 2: Evaluation coverages (50%, 90%, 95%)
    for col, (d, _) in enumerate(densities):
        ax = fig.add_subplot(gs[1, col])
        x = np.arange(len(cov_models))
        for q, col_q, mk in (("cover50", C_TEAL, "o"), ("cover90", C_BLUE, "s"), ("cover95", C_PURPLE, "^")):
            nom = float(q[-2:]) / 100.0
            ax.axhline(nom, color=col_q, ls="--", lw=0.8, alpha=0.65)
            y0 = [float(summ_idx[(d, 0, m, "test")][q]) for m in cov_models]
            y1 = [float(summ_idx[(d, 1, m, "test")][q]) for m in cov_models]
            ax.scatter(x - 0.14, y0, s=26, color=col_q, marker=mk, zorder=5, edgecolors=C_DARK, linewidths=0.35)
            ax.scatter(x + 0.14, y1, s=28, facecolors="white", edgecolors=col_q, marker=mk, linewidths=1.15, zorder=5)
        ax.set_xticks(x)
        ax.set_xticklabels(cov_models, fontsize=7.2, rotation=20, ha="right")
        ax.set_ylim(-0.04, 1.07)
        ax.set_yticks([0.0, 0.25, 0.50, 0.75, 0.90, 0.95, 1.00])
        if col == 0:
            ax.set_ylabel("Ellipsoid coverage fraction\n(filled: r=0, hollow: r=1)")
            handles = [
                Line2D([0], [0], marker="o", color=C_TEAL, ls="--", ms=4.8, lw=0.8, label="50% (nominal 0.50)"),
                Line2D([0], [0], marker="s", color=C_BLUE, ls="--", ms=4.8, lw=0.8, label="90% (nominal 0.90)"),
                Line2D([0], [0], marker="^", color=C_PURPLE, ls="--", ms=4.8, lw=0.8, label="95% (nominal 0.95)"),
                Line2D([0], [0], marker="s", color=C_DARK, ls="", ms=4.8, label="filled: rev=0 (early→late)"),
                Line2D([0], [0], marker="s", mfc="white", color=C_DARK, ls="", ms=4.8, lw=1.1, label="hollow: rev=1 (late→early)"),
            ]
            ax.legend(handles=handles, loc="lower left", frameon=True, framealpha=0.92, fontsize=5.9, ncol=1)
        else:
            ax.tick_params(labelleft=False)
        ax.set_title(f"{d}: Test Coverage (rev=0 & rev=1)", fontsize=8.8)

    # Row 3: Separate raw-extreme table strip (uncalibrated, excluded from calibrated y-axis)
    ax_raw = fig.add_subplot(gs[2, :])
    ax_raw.axis("off")
    lines = ["RAW (uncalibrated P, s=1) — shown separately from calibrated axes above:"]
    lines.append("Density | Split (eval window)   |  mean LogS (nats) | mean NEES | pred RMS / RMSE (mm) | cov50 / cov90 / cov95")
    lines.append("-" * 108)
    for d, _ in densities:
        for rev, tag in ((0, "rev=0 (late  [185,305) s)"), (1, "rev=1 (early [65,185)  s)")):
            sr = summ_idx[(d, rev, "raw", "test")]
            lines.append(
                f" {d:4s}   | {tag} |  {float(sr['mean_LogS']):+10.2f}       | {float(sr['mean_NEES']):8.2f}  |"
                f" {float(sr['pred_mm']):6.2f} / {float(sr['rmse_mm']):6.2f}      |"
                f" {float(sr['cover50']):.3f} / {float(sr['cover90']):.3f} / {float(sr['cover95']):.3f}"
            )
    ax_raw.text(
        0.5, 0.50, "\n".join(lines),
        ha="center", va="center", family="DejaVu Sans Mono", fontsize=7.0, color=C_DARK,
        bbox=dict(boxstyle="round,pad=0.45", fc="#F7F8FA", ec=C_GRAY, lw=0.8),
        transform=ax_raw.transAxes,
    )

    fig.suptitle("exp06a Calibrated Out-of-Window LogS (vs. scalar), Coverage & Uncalibrated Raw Extremes",
                 fontsize=11.6, fontweight="bold", y=0.96)
    save_both(fig, out_dir, "fig01_calibrated_logs_and_coverage")


def fig02_both_vs_travel_blocks(blk_rows, cons_rows, pars_rows, summ_rows, out_dir: Path):
    blk_idx = {(r["density"], int(r["reverse"]), r["model"], int(r["block"])): r for r in blk_rows}
    con_idx = {(r["density"], int(r["reverse"]), r["baseline"], r["candidate"]): r for r in cons_rows}
    par_idx = {(r["density"], int(r["reverse"]), r["model"]): r for r in pars_rows}
    sum_idx = {(r["density"], int(r["reverse"]), r["model"], r["set"]): r for r in summ_rows}

    densities = [("v100", "v100 (1.00 m)"), ("v050", "v050 (0.50 m, default)"), ("v025", "v025 (0.25 m)")]
    fig, axes = plt.subplots(3, 1, figsize=(11.8, 8.8), sharex=True)
    fig.subplots_adjust(hspace=0.28)

    for ax, (d, dtitle) in zip(axes, densities):
        b_r1 = np.arange(0, 12)
        b_r0 = np.arange(12, 24)
        g_r1 = [float(blk_idx[(d, 1, "travel", b)]["mean_LogS"]) - float(blk_idx[(d, 1, "both", b)]["mean_LogS"]) for b in b_r1]
        g_r0 = [float(blk_idx[(d, 0, "travel", b)]["mean_LogS"]) - float(blk_idx[(d, 0, "both", b)]["mean_LogS"]) for b in b_r0]
        tail_r1 = float(sum_idx[(d, 1, "travel", "tail")]["mean_LogS"]) - float(sum_idx[(d, 1, "both", "tail")]["mean_LogS"])
        tail_r0 = float(sum_idx[(d, 0, "travel", "tail")]["mean_LogS"]) - float(sum_idx[(d, 0, "both", "tail")]["mean_LogS"])

        ax.bar(b_r1, g_r1, width=0.72, color=C_VERM, alpha=0.88,
               label="rev=1 eval (b0–b11, trained on late)")
        ax.bar(b_r0, g_r0, width=0.72, color=C_BLUE, alpha=0.88,
               label="rev=0 eval (b12–b23, trained on early)")
        ax.bar([24.55], [tail_r1], width=0.38, color=C_VERM, alpha=0.55, hatch="///", edgecolor=C_VERM, lw=0.7)
        ax.bar([24.98], [tail_r0], width=0.38, color=C_BLUE, alpha=0.55, hatch="///", edgecolor=C_BLUE, lw=0.7)

        ax.axhline(0.0, color=C_DARK, lw=0.9)
        ax.axvline(11.5, color=C_GRAY, ls=":", lw=1.1)
        ax.axvline(23.75, color=C_GRAY, ls="--", lw=1.0)

        all_vals = g_r1 + g_r0 + [tail_r1, tail_r0, 0.0]
        lo, hi = min(all_vals), max(all_vals)
        span = max(hi - lo, 0.02)
        ax.set_ylim(lo - 0.18 * span, hi + 0.30 * span)

        c1 = con_idx[(d, 1, "travel", "both")]
        c0 = con_idx[(d, 0, "travel", "both")]
        bN1 = float(par_idx[(d, 1, "both")]["beta_N"])
        bN0 = float(par_idx[(d, 0, "both")]["beta_N"])

        txt1 = (
            f"rev=1: gain={float(c1['gain_nats']):+.4f} ({c1['wins']}/12) "
            f"omit=[{float(c1['worst_omit']):+.4f},{float(c1['best_omit']):+.4f}] "
            f"tail={tail_r1:+.4f} | β_N={bN1:+.3f}"
        )
        txt0 = (
            f"rev=0: gain={float(c0['gain_nats']):+.4f} ({c0['wins']}/12) "
            f"omit=[{float(c0['worst_omit']):+.4f},{float(c0['best_omit']):+.4f}] "
            f"tail={tail_r0:+.4f} | β_N={bN0:+.3f}"
        )
        ax.text(0.01, 0.96, txt1, transform=ax.transAxes, va="top", ha="left", fontsize=6.6, color=C_VERM,
                bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=C_VERM, alpha=0.90, lw=0.5))
        ax.text(0.99, 0.96, txt0, transform=ax.transAxes, va="top", ha="right", fontsize=6.6, color=C_BLUE,
                bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=C_BLUE, alpha=0.90, lw=0.5))

        ax.set_title(f"{dtitle}: LogS(travel) − LogS(both) per 10 s Evaluation Block & Tail (b24)", loc="left", fontsize=9.4)
        ax.set_ylabel("ΔLogS (nats/frame)\n[+ favors both]")

    axes[0].legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=6.8)
    xticks = list(range(24)) + [24.76]
    xlabels = [str(i) for i in range(24)] + ["tail\n(b24)"]
    axes[-1].set_xticks(xticks)
    axes[-1].set_xticklabels(xlabels, fontsize=7.2)
    axes[-1].set_xlabel("10 s block index (hatched b24 = [305, end], 71 frames; left bar = rev=1 model, right bar = rev=0 model)")

    fig.suptitle("exp06a Incremental Value of Match Count Beyond Travel (both vs. travel across 24 Eval Blocks + Tail)",
                 fontsize=11.3, fontweight="bold", y=0.97)
    save_both(fig, out_dir, "fig02_both_vs_travel_blocks_and_tail")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    setup_rc()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    summ_rows = load_csv(args.results_dir / "summary.csv")
    blk_rows = load_csv(args.results_dir / "blocks.csv")
    cons_rows = load_csv(args.results_dir / "contrasts.csv")
    pars_rows = load_csv(args.results_dir / "parameters.csv")

    fig01_calibrated_logs_and_coverage(summ_rows, args.out_dir)
    fig02_both_vs_travel_blocks(blk_rows, cons_rows, pars_rows, summ_rows, args.out_dir)


if __name__ == "__main__":
    main()
