#!/usr/bin/env python3
"""Generate 4 publication-quality PNG (300 dpi) and PDF figures for exp04a (no pandas)."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({
    "font.size": 9.3,
    "axes.titlesize": 10.2,
    "axes.labelsize": 9.3,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def load_csv(p: Path):
    with p.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument("--eval-dir", type=Path, required=True)
    parser.add_argument("--fig-dir", type=Path, required=True)
    args = parser.parse_args()
    ev = args.eval_dir
    fg = args.fig_dir
    fg.mkdir(parents=True, exist_ok=True)

    A_sum = json.loads((ev / "analysis_A_summary.json").read_text())
    B_sum = json.loads((ev / "analysis_B_summary.json").read_text())
    recon = json.loads((ev / "reconstruction_audit.json").read_text())
    syn = json.loads((ev / "synthetic_real_H_validation.json").read_text())
    A_blk = load_csv(ev / "analysis_A_blocks_10s.csv")
    B_blk = load_csv(ev / "analysis_B_blocks_10s.csv")
    pf = load_csv(ev / "per_frame_summary.csv")
    rpf = load_csv(ev / "reconstruction_per_frame.csv")

    # Fig 01: Reconstruction accuracy & first-lin 100% vs final /Belief distinction
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.2))
    dx_t = np.maximum([float(r["dx_tol_ratio"]) for r in rpf], 1e-12)
    p_t = np.maximum([float(r["P_tol_ratio"]) for r in rpf], 1e-12)
    axes[0].semilogy([float(r["time_s"]) for r in rpf], dx_t, color="#1f77b4", lw=0.65, label=r"$\delta x_6$ max tol ratio")
    axes[0].semilogy([float(r["time_s"]) for r in rpf], p_t, color="#ff7f0e", lw=0.65, alpha=0.85, label=r"$P_6$ max tol ratio")
    axes[0].axhline(1.0, color="#d62728", ls="--", lw=1.0, label="Gate threshold (1.0)")
    axes[0].set_ylim(1e-10, 10.0)
    axes[0].set_xlabel("Time since first LiDAR scan [s]")
    axes[0].set_ylabel("max |err| / (atol + rtol |ref|)")
    axes[0].set_title("Gate 2: 100% First-Lin Reconstruction")
    axes[0].legend(loc="center right", fontsize=7.6)

    dpos = np.array([float(r["fl100_vs_final_pos_mm"]) for r in rpf])
    axes[1].hist(dpos, bins=45, color="#2ca02c", alpha=0.82, edgecolor="white", lw=0.4)
    med_dp = float(np.median(dpos))
    axes[1].axvline(med_dp, color="black", ls="--", lw=1.0, label=f"Median: {med_dp:.2f} mm")
    axes[1].set_xlabel("||p_first_lin_100 - p_final_belief|| [mm]")
    axes[1].set_ylabel("Frame count")
    axes[1].set_title("First-Lin 100% vs Final /Belief Shift")
    axes[1].legend(loc="upper right")

    t_r = np.array([float(r["time_s"]) for r in rpf])
    axes[2].plot(t_r, [float(r["fl100_pred_mm"]) for r in rpf], color="#1f77b4", lw=0.75, label="First-lin 100% pred")
    axes[2].plot(t_r, [float(r["final_pred_mm"]) for r in rpf], color="#d62728", lw=0.75, alpha=0.85, label="Final /Belief pred")
    axes[2].set_xlabel("Time since first LiDAR scan [s]")
    axes[2].set_ylabel(r"Pred $\sqrt{\mathrm{tr}(P_{pp})}$ [mm]")
    axes[2].set_title("First-Lin vs Final Pred Scale")
    axes[2].legend(loc="upper right")

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig01_reconstruction_and_object_diff.{ext}", dpi=300)
    plt.close(fig)

    # Fig 02: Analysis A — Prior / 25% / 50% / 100% (plus main-chain final ref dashed)
    rows_A = A_sum["conditions"]
    by_c = {}
    for r in rows_A:
        by_c.setdefault(r["condition"], []).append(r)

    x_labels = ["Prior\n(0%)", "First-lin\n25%", "First-lin\n50%", "First-lin\n100%"]
    x_pos = np.array([0, 1, 2, 3], dtype=float)
    conds = ["prior_0pct", "first_lin_25pct", "first_lin_50pct", "first_lin_100pct"]
    fin_ref = by_c["main_chain_final_ref"][0]

    fig, axes = plt.subplots(2, 2, figsize=(11.6, 7.6))
    for ax, key, title, yl, fin_val in [
        (axes[0, 0], "rmse_mm", "Reference RMSE vs Predicted RMS (bracket60)", "[mm]", fin_ref["rmse_mm"]),
        (axes[0, 1], "R", r"Overconfidence Ratio $R = \mathrm{RMSE}/\mathrm{pred}$", "Ratio R", fin_ref["R"]),
        (axes[1, 0], "mean_LogS_nats", "Mean Position LogS (Single-Step)", "[nats]", fin_ref["mean_LogS_nats"]),
        (axes[1, 1], "cov90_pct", "90% Coverage Rate (Ideal = 90%)", "[%]", fin_ref["cov90_pct"]),
    ]:
        means = [float(np.mean([r[key] for r in by_c[c]])) for c in conds]
        mins = [float(np.min([r[key] for r in by_c[c]])) for c in conds]
        maxs = [float(np.max([r[key] for r in by_c[c]])) for c in conds]
        ax.plot(x_pos, means, "o-", color="#1f77b4", lw=1.7, ms=6, label="Single-step mean (5 seeds for 25/50%)")
        for i, c in enumerate(conds):
            if len(by_c[c]) > 1:
                ys = [r[key] for r in by_c[c]]
                ax.scatter(np.full(len(ys), x_pos[i]), ys, s=20, color="#1f77b4", alpha=0.55, zorder=4)
        ax.fill_between(x_pos, mins, maxs, color="#1f77b4", alpha=0.14)
        if key == "rmse_mm":
            pm = [float(np.mean([r["pred_rms_mm"] for r in by_c[c]])) for c in conds]
            ax.plot(x_pos, pm, "D-", color="#d62728", lw=1.6, ms=5.5, label="Predicted RMS")
            ax.axhline(fin_ref["pred_rms_mm"], color="#d62728", ls=":", lw=1.0, label=f"Final /Belief pred ({fin_ref['pred_rms_mm']:.2f})")
            ax.axhspan(10, 20, color="#7f7f7f", alpha=0.10, label="GT nominal 10-20 mm")
        ax.axhline(fin_val, color="#2ca02c", ls="--", lw=1.0, label=f"Final /Belief ref ({fin_val:.2f})")
        ax.set_xticks(x_pos)
        ax.set_xticklabels(x_labels)
        ax.set_ylabel(yl)
        ax.set_title(title)
        ax.legend(loc="best", fontsize=7.4)

    axes[1, 1].set_ylim(-2.0, max(15.0, float(max(r["cov90_pct"] for r in rows_A)) * 1.3))
    fig.suptitle("exp04a Analysis A: Frozen First-Linearization Single-Step Update (base, n_eval = 2461)", y=1.01, fontsize=11.3)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig02_analysis_A_single_step.{ext}", dpi=300)
    plt.close(fig)

    # Fig 03: Analysis A 10 s blocks (seed 4101) — pred & R for prior, 25%, 50%, 100%
    b_ids = sorted({int(r["block_idx"]) for r in A_blk})
    bc = np.array([0.5 * (float([r for r in A_blk if int(r["block_idx"]) == b][0]["t_start_s"]) + float([r for r in A_blk if int(r["block_idx"]) == b][0]["t_end_s"])) for b in b_ids])
    fig, axes = plt.subplots(3, 1, figsize=(11.6, 8.4), sharex=True)
    for b in b_ids:
        rep = [r for r in A_blk if int(r["block_idx"]) == b][0]
        if rep["is_low_coverage"] == "True":
            for ax in axes:
                ax.axvspan(float(rep["t_start_s"]), float(rep["t_end_s"]), color="#ffbb78", alpha=0.25)
        elif rep["is_full_10s"] != "True":
            for ax in axes:
                ax.axvspan(float(rep["t_start_s"]), float(rep["t_end_s"]), color="#c5b0d5", alpha=0.35)

    series = [
        ("prior_0pct", "fixed", "#7f7f7f", "Prior (0%)"),
        ("first_lin_25pct", "4101", "#2ca02c", "25% (seed 4101)"),
        ("first_lin_50pct", "4101", "#ff7f0e", "50% (seed 4101)"),
        ("first_lin_100pct", "fixed", "#1f77b4", "100% (first-lin)"),
    ]
    for cond, sd, col, lbl in series:
        sub = {int(r["block_idx"]): r for r in A_blk if r["condition"] == cond and r["seed"] == sd}
        axes[0].plot(bc, [float(sub[b]["pred_rms_mm"]) for b in b_ids], "o-", ms=3.2, lw=1.15, color=col, label=lbl)
        axes[1].plot(bc, [float(sub[b]["rmse_mm"]) for b in b_ids], "o-", ms=3.2, lw=1.15, color=col, label=lbl)
        axes[2].plot(bc, [float(sub[b]["R"]) for b in b_ids], "o-", ms=3.2, lw=1.15, color=col, label=lbl)

    axes[0].set_ylabel("Block pred [mm]")
    axes[0].set_ylim(0, max(float(r["pred_rms_mm"]) for r in A_blk if r["condition"] == "prior_0pct") * 1.28)
    axes[0].set_title("exp04a 10 s Blocks (t > 65 s) | Amber: low-coverage / GT gap >60 ms | Violet: final 7.0 s partial block")
    axes[0].legend(loc="upper right", ncol=4, fontsize=7.8)
    axes[1].set_ylabel("Block RMSE [mm]")
    axes[1].set_ylim(0, max(float(r["rmse_mm"]) for r in A_blk) * 1.22)
    axes[1].legend(loc="upper right", ncol=4, fontsize=7.8)
    axes[2].set_ylabel("Block R = RMSE/pred")
    axes[2].set_ylim(0, max(float(r["R"]) for r in A_blk) * 1.24)
    axes[2].set_xlabel("Time since first LiDAR scan [s]")
    axes[2].legend(loc="upper right", ncol=4, fontsize=7.8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig03_analysis_A_10s_blocks.{ext}", dpi=300)
    plt.close(fig)

    # Fig 04: Analysis B — Reference-free Q across 10 s blocks & synthetic real-H validation
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.7), gridspec_kw={"width_ratios": [1.55, 1.0]})
    ax = axes[0]
    for b in b_ids:
        rep = [r for r in B_blk if int(r["block_idx"]) == b][0]
        if rep["is_full_10s"] != "True":
            ax.axvspan(float(rep["t_start_s"]), float(rep["t_end_s"]), color="#c5b0d5", alpha=0.35)
    for pct, col, lbl in [("25", "#d62728", "25% vs 100% (5-seed range)"), ("50", "#1f77b4", "50% vs 100% (5-seed range)")]:
        sub_s0 = {int(r["block_idx"]): r for r in B_blk if r["subset"] == f"{pct}pct_vs_100pct" and r["seed"] == "4101"}
        q_mean, q_min, q_max = [], [], []
        for b in b_ids:
            vals = [float(r["Q"]) for r in B_blk if int(r["block_idx"]) == b and r["subset"] == f"{pct}pct_vs_100pct"]
            q_mean.append(np.mean(vals))
            q_min.append(np.min(vals))
            q_max.append(np.max(vals))
        ax.plot(bc, q_mean, "o-", ms=3.8, lw=1.3, color=col, label=lbl)
        ax.fill_between(bc, q_min, q_max, color=col, alpha=0.18)
    ax.axhline(1.0, color="black", ls="--", lw=1.0, label="Ideal linear-Gaussian (Q = 1)")
    ymax0 = max(float(r["Q"]) for r in B_blk) * 1.25
    ax.set_ylim(0, max(2.2, ymax0))
    ax.set_xlabel("Time since first LiDAR scan [s]")
    ax.set_ylabel("Block Q = sqrt(sum d2 / sum tr(V))")
    ax.set_title("Analysis B: Reference-Free Nested Update Ratio Q (n = 2473)")
    ax.legend(loc="upper right", fontsize=7.8)

    ax = axes[1]
    s_frames = syn["frames"]
    xs = np.arange(len(s_frames))
    q25_s = [f["Q_syn_25pct"] for f in s_frames]
    q50_s = [f["Q_syn_50pct"] for f in s_frames]
    ax.plot(xs, q25_s, "o-", color="#d62728", ms=5, lw=1.2, label=f"25% syn (pool={syn['pooled_Q_syn_25pct']:.3f})")
    ax.plot(xs, q50_s, "s--", color="#1f77b4", ms=5, lw=1.2, label=f"50% syn (pool={syn['pooled_Q_syn_50pct']:.3f})")
    ax.axhline(1.0, color="black", ls="-", lw=0.9)
    ax.axhspan(0.93, 1.07, color="#7f7f7f", alpha=0.14, label="Check band [0.93, 1.07]")
    ax.set_ylim(0.86, 1.15)
    ax.set_xticks(xs)
    ax.set_xticklabels([str(f["scan_seq"]) for f in s_frames], rotation=40, fontsize=7.5)
    ax.set_xlabel("Real frame scan_seq")
    ax.set_ylabel("Synthetic Q (2000 MC draws)")
    ax.set_title("Synthetic Ideal-Noise Check on Real H")
    ax.legend(loc="lower right", fontsize=7.5)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig04_analysis_B_Q_and_synthetic.{ext}", dpi=300)
    plt.close(fig)
    print("Generated 4 PNG+PDF figures in", fg)


if __name__ == "__main__":
    main()
