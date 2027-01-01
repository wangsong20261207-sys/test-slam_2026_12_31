#!/usr/bin/env python3
"""Generate publication-quality PNG (300 dpi) and PDF figures for exp02b1 (no pandas)."""
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2

WORK = Path(__file__).resolve().parent
EVAL = WORK / "eval_out"
CFG = WORK / "config"
FIG = WORK / "figures"

plt.rcParams.update({
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def load_csv_dict(path: Path):
    with path.open("r", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if not rows:
        return {}
    out = {}
    for k in rows[0].keys():
        vals = []
        numeric = True
        for r in rows:
            s = r[k].strip()
            if s == "":
                vals.append(np.nan)
                continue
            try:
                vals.append(float(s))
            except ValueError:
                numeric = False
                break
        out[k] = np.array(vals, dtype=float) if numeric else [r[k] for r in rows]
    return out


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    FIG.mkdir(parents=True, exist_ok=True)
    prereg = json.loads((CFG / "pre_registration.json").read_text(encoding="utf-8"))
    gt = np.loadtxt(WORK / "inputs" / "gt-tum.txt")
    t_lidar0 = float(prereg["input_selection"]["t_lidar_first_header_s"])
    gt_t_rel = gt[:, 0] - t_lidar0

    traj = load_csv_dict(EVAL / "aligned_traj_base_60ms.csv")
    pf1 = load_csv_dict(EVAL / "run1_scored_base_eval.csv")
    pf2 = load_csv_dict(EVAL / "run2_scored_base_eval.csv")
    rd = load_csv_dict(EVAL / "restart_diff_timeseries.csv")
    summary = json.loads((EVAL / "summary.json").read_text(encoding="utf-8"))
    sum_rows = summary["summary_rows"]

    # Fig 01: Trajectory and pre-registered windows
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.2), gridspec_kw={"width_ratios": [1.35, 1.0]})
    ax = axes[0]
    m_w = gt_t_rel <= 5.0
    m_a = (gt_t_rel > 5.0) & (gt_t_rel <= 65.0)
    m_e = gt_t_rel > 65.0
    ax.plot(gt[m_w, 1], gt[m_w, 2], color="#7f7f7f", lw=2.2, label="GT Warmup [0, 5] s")
    ax.plot(gt[m_a, 1], gt[m_a, 2], color="#1f77b4", lw=2.6, label="GT Frozen Align [5, 65] s")
    ax.plot(gt[m_e, 1], gt[m_e, 2], color="#2ca02c", lw=1.6, alpha=0.8, label="GT Eval (> 65 s)")
    ax.plot(traj["r1_x"], traj["r1_y"], color="#d62728", lw=0.9, ls="--", alpha=0.85, label="FAST-LIO2 Run 1 (aligned)")
    ax.plot(traj["r2_x"], traj["r2_y"], color="#9467bd", lw=0.7, ls=":", alpha=0.85, label="FAST-LIO2 Run 2 (aligned)")
    g_idx = int(np.argmax(np.diff(gt[:, 0])))
    ax.scatter([gt[g_idx, 1]], [gt[g_idx, 2]], s=70, marker="x", color="black", zorder=6,
               label=f"Max GT gap ({np.diff(gt[:,0])[g_idx]*1e3:.1f} ms)")
    ax.scatter([gt[0, 1]], [gt[0, 2]], s=45, marker="o", color="#7f7f7f", edgecolor="k", zorder=5)
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("X [m]")
    ax.set_ylabel("Y [m]")
    ax.set_title("Oxford Spires christ-church-03: Top-Down Trajectory (base)")
    ax.legend(loc="best", framealpha=0.92)

    ax = axes[1]
    ax.plot(gt_t_rel, gt[:, 3], color="#1f77b4", lw=1.4, label="GT Z [m]")
    ax.plot(traj["t_rel_s"], traj["r1_z"], color="#d62728", lw=0.9, ls="--", label="Run 1 Z [m]")
    ax.axvspan(0, 5, color="#7f7f7f", alpha=0.18, label="Warmup")
    ax.axvspan(5, 65, color="#1f77b4", alpha=0.12, label="Frozen Align")
    ax.axvline(gt_t_rel[g_idx], color="black", ls=":", lw=1.0, label="Max GT gap")
    ax.set_xlabel("Time since first LiDAR scan [s]")
    ax.set_ylabel("Z [m]")
    ax.set_title("Elevation Profile & Pre-registered Windows")
    ax.legend(loc="best", framealpha=0.92)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig01_trajectory_and_windows.{ext}", dpi=300)
    plt.close(fig)

    # Fig 02: Position error vs predicted sigma, NEES, LogS
    fig, axes = plt.subplots(3, 1, figsize=(11.2, 8.2), sharex=True)
    ax = axes[0]
    ax.plot(pf1["t_rel_s"], pf1["pos_err_mm"], color="#1f77b4", lw=0.9, alpha=0.9, label="Run 1 3D pos error [mm]")
    ax.plot(pf2["t_rel_s"], pf2["pos_err_mm"], color="#ff7f0e", lw=0.7, ls="--", alpha=0.8, label="Run 2 3D pos error [mm]")
    ax.plot(pf1["t_rel_s"], pf1["pred_sigma_mm"], color="#d62728", lw=1.2, label=r"Run 1 $\sqrt{\mathrm{tr}(\Sigma_{\mathrm{pos}})}$ [mm]")
    ax.axhline(10.0, color="#7f7f7f", ls=":", lw=0.9, label="Official GT nominal ~10-20 mm band")
    ax.axhline(20.0, color="#7f7f7f", ls=":", lw=0.9)
    ax.set_ylabel("Error / Scale [mm]")
    ax.set_ylim(0, max(58.0, float(pf1["pos_err_mm"].max()) * 1.18))
    ax.set_title(r"Primary Evaluation (base frame, Frozen [5, 65] s, Reliable Bracket $\leq$ 60 ms)")
    ax.legend(loc="upper right", ncol=2, framealpha=0.92)

    ax = axes[1]
    ax.semilogy(pf1["t_rel_s"], np.maximum(pf1["nees"], 1e-3), color="#1f77b4", lw=0.8, alpha=0.9, label="Run 1 NEES")
    ax.semilogy(pf2["t_rel_s"], np.maximum(pf2["nees"], 1e-3), color="#ff7f0e", lw=0.6, ls="--", alpha=0.75, label="Run 2 NEES")
    ax.axhline(chi2.ppf(0.50, 3), color="#2ca02c", ls="-", lw=1.1, label=r"$\chi_3^2$ median (2.37)")
    ax.axhline(chi2.ppf(0.90, 3), color="#d62728", ls="--", lw=1.1, label=r"$\chi_3^2$ 90% (6.25)")
    ax.set_ylabel("NEES (log scale)")
    ax.legend(loc="upper right", ncol=2, framealpha=0.92)

    ax = axes[2]
    ax.plot(pf1["t_rel_s"], pf1["logs_nats"], color="#1f77b4", lw=0.8, alpha=0.9, label="Run 1 LogS [nats]")
    ax.plot(pf2["t_rel_s"], pf2["logs_nats"], color="#ff7f0e", lw=0.6, ls="--", alpha=0.75, label="Run 2 LogS [nats]")
    ax.set_ylabel("Gaussian LogS [nats]")
    ax.set_xlabel("Time since first LiDAR scan [s]")
    ax.legend(loc="upper right", ncol=2, framealpha=0.92)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig02_position_error_and_uncertainty.{ext}", dpi=300)
    plt.close(fig)

    # Fig 03: Restart diff and telemetry
    fig, axes = plt.subplots(4, 1, figsize=(11.2, 9.2), sharex=True)
    ax = axes[0]
    ax.plot(rd["t_rel_s"], rd["raw_pos_diff_mm"], color="#1f77b4", lw=0.8, label="Raw |p1 - p2| [mm]")
    ax.plot(rd["t_rel_s"], rd["sqrt_tr_diff_mm"], color="#d62728", lw=0.8, alpha=0.85, label=r"$|\sqrt{\mathrm{tr}(P_1)} - \sqrt{\mathrm{tr}(P_2)}|$ [mm]")
    ax.set_ylabel("Diff [mm]")
    ax.set_title("Independent Clean-Restart Consistency (Run 1 vs Run 2) & Per-Scan Telemetry")
    ax.legend(loc="upper right", ncol=2)

    ax = axes[1]
    ax.plot(rd["t_rel_s"], rd["eff_pts_run1"], color="#2ca02c", lw=0.8, label="Run 1 final_eff_pts")
    ax.plot(rd["t_rel_s"], rd["eff_pts_run2"], color="#9467bd", lw=0.6, ls="--", alpha=0.8, label="Run 2 final_eff_pts")
    ax.set_ylabel("Matched pts")
    ax.legend(loc="upper right", ncol=2)

    ax = axes[2]
    ax.plot(rd["t_rel_s"], rd["iter_run1"], color="#1f77b4", lw=0.8, label="Run 1 IESKF iters")
    ax.plot(rd["t_rel_s"], rd["iter_run2"], color="#ff7f0e", lw=0.6, ls="--", alpha=0.8, label="Run 2 IESKF iters")
    ax.set_ylabel("Iters")
    ax.set_ylim(0, 5.2)
    ax.legend(loc="upper right", ncol=2)

    ax = axes[3]
    ax.plot(rd["t_rel_s"], rd["node_ms_run1"], color="#1f77b4", lw=0.8, alpha=0.85, label="Run 1 node proc [ms]")
    ax.plot(rd["t_rel_s"], rd["node_ms_run2"], color="#ff7f0e", lw=0.6, ls="--", alpha=0.75, label="Run 2 node proc [ms]")
    ax.axhline(100.0, color="#d62728", ls=":", lw=1.0, label="100 ms (10 Hz scan period)")
    ax.set_ylabel("Latency [ms]")
    ax.set_xlabel("Time since first LiDAR scan [s]")
    ax.legend(loc="upper right", ncol=3)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig03_restart_diff_and_telemetry.{ext}", dpi=300)
    plt.close(fig)

    # Fig 04: Summary across time protocols, alignment, and origin/residual
    specs = [
        ("nn_10ms", "base", "frozen_5_65s", "NN10ms\nbase\nfrozen"),
        ("interp_same_10ms", "base", "frozen_5_65s", "LinSame10\nbase\nfrozen"),
        ("interp_reliable_60ms", "base", "frozen_5_65s", "Lin<=60\nbase\nfrozen"),
        ("interp_reliable_60ms", "base", "full_fit_eval_same_65_end", "Lin<=60\nbase\nfullFit(>65)"),
        ("interp_reliable_60ms", "lidar_consistent", "frozen_5_65s", "Lin<=60\nlidar\nfrozen"),
        ("interp_reliable_60ms", "legacy_se3_log_base", "frozen_5_65s", "Lin<=60\nlegacyLog\nfrozen"),
    ]
    sp = []
    labels = []
    for p_n, o_n, a_n, lbl in specs:
        match = [r for r in sum_rows if r["run_id"] == "run1" and r["protocol"] == p_n and r["origin_residual"] == o_n and r["alignment"] == a_n]
        assert len(match) == 1, (p_n, o_n, a_n)
        sp.append(match[0])
        labels.append(lbl)

    x = np.arange(len(sp))
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 7.8))
    panels = [
        ("rmse_mm", "Position RMSE / Residual RMS [mm]", None),
        ("pred_rms_mm", r"Predicted $\sqrt{\mathrm{tr}(\Sigma)}$ RMS [mm]", None),
        ("k", r"Covariance Inflation Factor $k$", 1.0),
        ("mean_LogS_nats", "Mean Gaussian LogS [nats]", None),
    ]
    colors = ["#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b", "#d62728"]
    for ax, (col, title, ref_line) in zip(axes.ravel(), panels):
        vals = [r[col] for r in sp]
        bars = ax.bar(x, vals, color=colors[:len(sp)], alpha=0.88, edgecolor="k", lw=0.6)
        if ref_line is not None:
            ax.axhline(ref_line, color="black", ls="--", lw=1.0)
        ax.set_ylim(0, max(vals) * 1.15)
        for b, val in zip(bars, vals):
            ax.text(b.get_x() + b.get_width() / 2, val, f"{val:.2f}", ha="center", va="bottom", fontsize=8)
        ax.set_xticks(x)
        ax.set_xticklabels(labels, fontsize=7.8)
        ax.set_title(title)
    fig.suptitle("Run 1 Sensitivity: Time Protocol, Alignment Window, Origin & Residual Definition", y=1.01, fontsize=12)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig04_protocols_and_origin_summary.{ext}", dpi=300)
    plt.close(fig)
    print("Generated 4 PNG+PDF figures in", FIG)


if __name__ == "__main__":
    main()
