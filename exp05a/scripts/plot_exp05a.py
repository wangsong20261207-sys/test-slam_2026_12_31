#!/usr/bin/env python3
"""Generate 4 publication-quality PNG (300 dpi) + PDF figures for exp05a."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.2,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.8,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.4,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.facecolor": "white",
})

C_BLUE = "#1f77b4"
C_ORANGE = "#d95f02"
C_GREEN = "#2ca02c"
C_RED = "#c0392b"
C_GRAY = "#555555"
C_LIGHT = "#aec7e8"


def save_fig(fig, fig_dir: Path, stem: str):
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.12)
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)


def plot_fig01(run_dir: Path, eval_dir: Path, task_dir: Path, fig_dir: Path):
    with (run_dir / "traced/history_frames.csv").open(encoding="utf-8") as f:
        hrows = list(csv.DictReader(f))
    venn = json.loads((eval_dir / "lineage_exclusion_venn.json").read_text(encoding="utf-8"))
    with gzip.open(task_dir / "inputs/per_frame_summary.csv.gz", "rt", encoding="utf-8") as f:
        times = {int(r["scan_seq"]): float(r["time_s"]) for r in csv.DictReader(f)}

    seqs = np.array([int(r["seq"]) for r in hrows])
    tot = np.array([int(r["n"]) for r in hrows])
    elig = np.array([int(r["eligible_rows"]) for r in hrows])
    excl_b = tot - elig  # A=0, C=0 verified in lineage_exclusion_venn.json
    off2 = np.array([int(r["offered_2"]) for r in hrows])
    off3 = np.array([int(r["offered_3"]) for r in hrows])

    # Exact boundary scan_seqs for 65, 185, 305 s
    seq_65 = min(s for s, t in times.items() if t >= 65.0)
    seq_185 = min(s for s, t in times.items() if t >= 185.0)
    seq_305 = min(s for s, t in times.items() if t >= 305.0)

    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.9))
    fig.suptitle(
        "exp05a: Exact Byte-Level History Traceability & Distinct Source Counts (3,120 Scans / 4,335,449 Rows)\n"
        "(Zero unknown, zero ambiguous, zero collisions, zero duplicate-point rows; all exclusions are initial build seq=2)",
        fontsize=11.0, fontweight="bold", y=1.01,
    )

    # Panel A
    ax = axes[0]
    ax.plot(seqs, tot, color=C_GRAY, lw=1.0, alpha=0.85, label="Total rows")
    ax.plot(seqs, elig, color=C_BLUE, lw=1.0, alpha=0.90, label="Eligible rows (non-init)")
    ax.fill_between(seqs, 0, excl_b, color=C_RED, alpha=0.55, label="Excluded: initial build (B only)")
    for sx, lbl in [(seq_65, "65s"), (seq_185, "185s"), (seq_305, "305s")]:
        ax.axvline(sx, color="#333333", ls=":", lw=1.0)
        xoff = -230 if lbl == "305s" else 28
        ax.text(sx + xoff, 2720, lbl, fontsize=7.0, color="#222222", va="top")
    ax.set_xlabel("Scan sequence (seq)")
    ax.set_ylabel("Rows per scan")
    ax.set_title("A. Per-Frame Rows & Initial-Build Exclusions")
    ax.set_ylim(0, 3420)
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=6.9)

    # Panel B
    ax = axes[1]
    ks = np.arange(1, 6)
    w = 0.36
    p_all = [100.0 * venn["all_3120_frames"]["sources_dist_eligible"][str(k)] for k in ks]
    p_a65 = [100.0 * venn["after65_2473_frames"]["sources_dist_eligible"][str(k)] for k in ks]
    b1 = ax.bar(ks - w / 2, p_all, w, color=C_GRAY, alpha=0.85, label="All 3,120f (mean=4.919)")
    b2 = ax.bar(ks + w / 2, p_a65, w, color=C_BLUE, alpha=0.92, label=">65s 2,473f (mean=4.942)")
    for bars in (b1, b2):
        for rect in bars:
            v = rect.get_height()
            txt = f"{v:.1f}%" if v >= 1.0 else f"{v:.2f}%"
            ax.text(rect.get_x() + rect.get_width() / 2, v + 1.4, txt, ha="center", va="bottom", fontsize=6.5, rotation=90 if v < 2.0 else 0)
    ax.set_xticks(ks)
    ax.set_xticklabels([f"{k} src" for k in ks])
    ax.set_ylabel("Share of eligible rows (%)")
    ax.set_title("B. Distinct Historical Scans per 5-NN Plane")
    ax.set_ylim(0, 112)
    ax.legend(loc="upper left", frameon=True, framealpha=0.92)

    # Panel C
    ax = axes[2]
    ax.plot(seqs, off2, color=C_ORANGE, lw=0.9, alpha=0.85, label=f"offered_2: PointToAdd (sum={venn['all_3120_frames']['offered_2']:,})")
    ax.plot(seqs, off3, color=C_GREEN, lw=0.9, alpha=0.85, label=f"offered_3: NoNeedDS (sum={venn['all_3120_frames']['offered_3']:,})")
    for sx in (seq_65, seq_185, seq_305):
        ax.axvline(sx, color="#333333", ls=":", lw=1.0)
    ax.set_xlabel("Scan sequence (seq)")
    ax.set_ylabel("Candidate points per scan")
    ax.set_title("C. Candidates Offered to ikd-Tree\n(NOT accepted insertion counts)")
    ax.set_ylim(0, max(off2.max(), off3.max()) * 1.18)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=6.9)

    fig.tight_layout(rect=[0, 0, 1, 0.92])
    save_fig(fig, fig_dir, "fig01_lineage_traceability_and_sources")


def plot_fig02(run_dir: Path, fig_dir: Path):
    with (run_dir / "probe/probe_blocks.csv").open(encoding="utf-8") as f:
        brows = list(csv.DictReader(f))
    by_b = {(r["block"], r["residual"]): r for r in brows}
    bx = np.arange(24)

    fig, axes = plt.subplots(2, 1, figsize=(13.6, 7.6), sharex=True)
    fig.suptitle(
        "exp05a: Preset 10 s Block Residual-Sharing Contrast Y = sign(n_i·n_j) h_i h_j (mm²)\n"
        "(Stratified by 2 m world cell & scan-age bin; 64 unique-point permutations/frame; descriptive [P5, P95] bands)",
        fontsize=11.3, fontweight="bold", y=0.985,
    )

    specs = [
        ("pre", "A. Primary: Pre-Update Innovation h  (21/24 blocks positive excess; opposite-sign: b0, b6, b10)"),
        ("post", "B. Sensitivity: Post-Update h − Hδx  (22/24 blocks positive excess; opposite-sign: b6, b10; full-row fit couples residuals)"),
    ]
    for idx, (res, title) in enumerate(specs):
        ax = axes[idx]
        obs = np.array([float(by_b[(str(b), res)]["observed"]) for b in bx])
        nul = np.array([float(by_b[(str(b), res)]["null"]) for b in bx])
        p05 = np.array([float(by_b[(str(b), res)]["null_p05"]) for b in bx])
        p95 = np.array([float(by_b[(str(b), res)]["null_p95"]) for b in bx])
        exc = obs - nul

        ax.fill_between(bx, p05, p95, color=C_LIGHT, alpha=0.45, label="Null descriptive [P5, P95]")
        ax.plot(bx, nul, "--o", color=C_GRAY, ms=3.5, lw=1.3, label="Null mean (64 draws)")
        ax.plot(bx, obs, "-", color=C_BLUE, lw=1.6, alpha=0.85, label="Observed mean[S(Y−Ȳ)]")
        pos_m = exc > 0
        neg_m = exc < 0
        ax.scatter(bx[pos_m], obs[pos_m], color=C_GREEN, s=46, marker="^", zorder=5, edgecolor="black", linewidth=0.4, label="Positive excess (obs > null)")
        ax.scatter(bx[neg_m], obs[neg_m], color=C_RED, s=50, marker="v", zorder=6, edgecolor="black", linewidth=0.4, label="Opposite-sign (obs < null)")

        # Annotate exact negative-excess blocks clearly
        for b in np.where(neg_m)[0]:
            yoff = -1.75 if b != 0 else 1.55
            ax.annotate(
                f"b{b}: {exc[b]:+.2f}",
                xy=(b, obs[b]),
                xytext=(b, obs[b] + yoff),
                ha="center", va="center",
                fontsize=6.8, color=C_RED, fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.7),
            )

        ax.axhline(0.0, color="black", lw=0.8)
        ax.axvline(11.5, color="#444444", ls=":", lw=1.3)
        ax.text(5.5, 13.8, "Early: b0–b11 [65, 185) s  (120f)", ha="center", fontsize=8.0, color="#333333")
        ax.text(17.5, 13.8, "Late: b12–b23 [185, 305) s  (120f)", ha="center", fontsize=8.0, color="#333333")
        ax.set_ylabel("Empirical cov(S, Y) (mm²)")
        ax.set_title(title)
        ax.set_ylim(-9.1, 15.2)
        if idx == 0:
            ax.legend(loc="lower left", ncol=3, frameon=True, framealpha=0.94)

    axes[1].set_xticks(bx)
    axes[1].set_xticklabels([f"b{b}\n{65+10*b}s" for b in bx], fontsize=7.0)
    axes[1].set_xlabel("10 s continuous time block (10 frames/block, 1 frame/s)")

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, fig_dir, "fig02_probe_24blocks_pre_post")


def plot_fig03(run_dir: Path, fig_dir: Path):
    z = np.load(run_dir / "probe/contrasts.npz")
    blk = z["block"]
    cov = z["cov"]  # (240, 65, 2)

    fig, axes = plt.subplots(2, 3, figsize=(14.0, 7.1))
    fig.suptitle(
        "exp05a: Observed vs. 64 Stratified Unique-Point Permutation Draws (Early / Late / All)\n"
        "(Descriptive permutation distributions only — NOT an independence significance proof or causal p-value)",
        fontsize=11.1, fontweight="bold", y=0.99,
    )

    cols = [("Early (b0–b11, 120f)", blk < 12), ("Late (b12–b23, 120f)", blk >= 12), ("All (b0–b23, 240f)", blk >= 0)]
    rows = [("pre (h, primary)", 0), ("post (h − Hδx, sensitivity)", 1)]

    for ri, (rname, j) in enumerate(rows):
        for ci, (cname, mask) in enumerate(cols):
            ax = axes[ri, ci]
            c = cov[mask, :, j].mean(axis=0)
            obs = float(c[0])
            nulls = c[1:]
            n_mean = float(nulls.mean())
            p05, p95 = float(np.quantile(nulls, 0.05)), float(np.quantile(nulls, 0.95))
            n_ge = int(np.sum(nulls >= obs))
            exc = obs - n_mean

            ax.axvspan(p05, p95, color=C_LIGHT, alpha=0.45, label="Null [P5, P95]")
            ax.hist(nulls, bins=14, color=C_BLUE, alpha=0.68, edgecolor="white", linewidth=0.5, label="64 null draws")
            ax.axvline(n_mean, color=C_GRAY, ls="--", lw=1.4, label=f"Null mean={n_mean:+.2f}")
            ax.axvline(obs, color=C_RED, ls="-", lw=2.2, label=f"Observed={obs:+.2f}")
            ax.set_title(f"{cname}\n{rname}", fontsize=9.3)
            ax.set_xlabel("Mean cov(S, Y) (mm²)")
            if ci == 0:
                ax.set_ylabel("Draw count (/64)")
            box_x = 0.86 if ci == 0 else 0.82
            ax.text(
                box_x, 0.95,
                f"excess = {exc:+.2f} mm²\nnull ≥ obs: {n_ge}/64",
                transform=ax.transAxes, ha="right", va="top",
                fontsize=7.2, bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#cccccc", alpha=0.95),
            )
            xmin = min(nulls.min(), obs) - 0.55
            xmax = max(nulls.max(), obs) + 0.65
            ax.set_xlim(xmin, xmax)
            ax.set_ylim(0, ax.get_ylim()[1] * 1.44)
            ax.legend(loc="upper left", fontsize=6.4, frameon=True, framealpha=0.94)

    fig.tight_layout(rect=[0, 0, 1, 0.93])
    save_fig(fig, fig_dir, "fig03_early_late_all_permutation_dist")


def plot_fig04(run_dir: Path, eval_dir: Path, fig_dir: Path):
    with (run_dir / "probe/probe_frames.csv").open(encoding="utf-8") as f:
        prows = list(csv.DictReader(f))
    pa = json.loads((eval_dir / "probe_audit_summary.json").read_text(encoding="utf-8"))

    x = np.arange(len(prows))
    t_s = 65.0 + x
    pairs = np.array([int(r["pairs"]) for r in prows])
    shared = np.array([100.0 * float(r["shared"]) for r in prows])
    null_f = np.array([100.0 * float(r["null_fraction"]) for r in prows])
    moved = np.array([100.0 * float(r["moved"]) for r in prows])
    switch = np.array([100.0 * float(r["switch"]) for r in prows])

    fig, axes = plt.subplots(2, 2, figsize=(13.0, 7.6), sharex=True)
    fig.suptitle(
        "exp05a: Stratified Permutation Support Diagnostics Across All 240 Probe Frames ([65, 305) s)\n"
        "(Zero missing frames, zero no-comparison frames, zero frames with switch=0; 1 frame/s)",
        fontsize=11.1, fontweight="bold", y=0.985,
    )

    # A: pairs
    ax = axes[0, 0]
    ax.plot(t_s, pairs, color=C_BLUE, lw=1.1, alpha=0.9)
    ax.axhline(pa["distributions_with_pairs"]["pairs"]["p50"], color=C_GRAY, ls="--", lw=1.0,
               label=f"median = {pa['distributions_with_pairs']['pairs']['p50']:.0f}")
    ax.axvline(185.0, color="#444444", ls=":", lw=1.2)
    ax.set_ylabel("Eligible row pairs / frame")
    ax.set_title("A. Eligible Row Pairs (0.5–2 m, ≤10°, disjoint 5-NN)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # B: shared vs null_fraction
    ax = axes[0, 1]
    ax.plot(t_s, shared, color=C_ORANGE, lw=1.1, label=f"Observed shared (mean={pa['distributions_with_pairs']['shared']['mean']*100:.2f}%)")
    ax.plot(t_s, null_f, color=C_GRAY, lw=1.0, alpha=0.85, ls="--", label=f"Null shared (mean={pa['distributions_with_pairs']['null_fraction']['mean']*100:.2f}%)")
    ax.axvline(185.0, color="#444444", ls=":", lw=1.2)
    ax.set_ylabel("Shared-source pair fraction (%)")
    ax.set_title("B. Observed vs. Null Shared-Source Fraction (S=1)")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    # C: moved
    ax = axes[1, 0]
    ax.plot(t_s, moved, color=C_GREEN, lw=1.1)
    ax.axhline(pa["distributions_with_pairs"]["moved"]["mean"] * 100.0, color=C_GRAY, ls="--", lw=1.0,
               label=f"mean = {pa['distributions_with_pairs']['moved']['mean']*100:.2f}%")
    ax.axvline(185.0, color="#444444", ls=":", lw=1.2)
    ax.set_xlabel("Time since first scan (s)")
    ax.set_ylabel("Moved unique-point labels (%)")
    ax.set_title("C. Fraction of Unique Points Relabeled per Draw")
    ax.set_ylim(65, 89)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    # D: switch
    ax = axes[1, 1]
    ax.plot(t_s, switch, color=C_RED, lw=1.1)
    ax.axhline(pa["distributions_with_pairs"]["switch"]["mean"] * 100.0, color=C_GRAY, ls="--", lw=1.0,
               label=f"mean = {pa['distributions_with_pairs']['switch']['mean']*100:.2f}% (min={pa['distributions_with_pairs']['switch']['min']*100:.2f}%)")
    ax.axvline(185.0, color="#444444", ls=":", lw=1.2)
    ax.set_xlabel("Time since first scan (s)")
    ax.set_ylabel("Pair S-state switch rate (%)")
    ax.set_title("D. Fraction of Pairs Switching S=0↔1 Under Permutation")
    ax.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, fig_dir, "fig04_shuffle_support_and_diagnostics")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--eval-dir", type=Path, required=True)
    ap.add_argument("--task-dir", type=Path, required=True)
    ap.add_argument("--fig-dir", type=Path, required=True)
    args = ap.parse_args()
    args.fig_dir.mkdir(parents=True, exist_ok=True)
    plot_fig01(args.run_dir, args.eval_dir, args.task_dir, args.fig_dir)
    plot_fig02(args.run_dir, args.fig_dir)
    plot_fig03(args.run_dir, args.fig_dir)
    plot_fig04(args.run_dir, args.eval_dir, args.fig_dir)
    print(f"Generated 4 PNG+PDF figures in {args.fig_dir}")


if __name__ == "__main__":
    main()
