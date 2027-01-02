#!/usr/bin/env python3
"""Generate 4 publication-quality PNG (300 dpi) and PDF figures for exp04b (no pandas)."""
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
    "legend.fontsize": 7.8,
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
    ev, fg = args.eval_dir, args.fig_dir
    fg.mkdir(parents=True, exist_ok=True)

    dec = json.loads((ev / "decomposition_summary.json").read_text())
    b_rows = [r for r in load_csv(ev / "decomposition_blocks_10s.csv") if r["seed"] == "pooled_5seeds"]
    e128 = load_csv(ev / "eight_frame_128seeds.csv")
    e128_s = json.loads((ev / "eight_frame_128seeds_summary.json").read_text())
    vm = json.loads((ev / "variance_models_fit_and_eval.json").read_text())
    vm_blk = load_csv(ev / "variance_models_blocks_eval.csv")
    syn = json.loads((ev / "synthetic_controls_real_H.json").read_text())

    # --- Fig 01: Full pooled signed decomposition + 24+1 10 s blocks ---
    fig, axes = plt.subplots(3, 1, figsize=(11.8, 9.0), gridspec_kw={"height_ratios": [1.05, 1.0, 1.0]})
    ax = axes[0]
    cats = ["Full 25%", "check8 25%", "Full 50%", "check8 50%"]
    ds_keys = [("full", "25"), ("check8", "25"), ("full", "50"), ("check8", "50")]
    xs = np.arange(len(cats))
    w = 0.25
    q2m1 = [dec[d][p]["pooled"]["Q2_minus_1"] for d, p in ds_keys]
    dexc = [dec[d][p]["pooled"]["diagonal_excess"] for d, p in ds_keys]
    cexc = [dec[d][p]["pooled"]["cross_excess"] for d, p in ds_keys]
    b1 = ax.bar(xs - w, q2m1, w, color="#1f77b4", edgecolor="k", lw=0.4, label=r"$Q^2 - 1$ (total excess)")
    b2 = ax.bar(xs, dexc, w, color="#2ca02c", edgecolor="k", lw=0.4, label=r"Diagonal excess $(\Sigma O_d - \Sigma M_d)/\Sigma M$")
    b3 = ax.bar(xs + w, cexc, w, color="#d62728", edgecolor="k", lw=0.4, label=r"Cross excess $(\Sigma O_c - \Sigma M_c)/\Sigma M$")
    ax.axhline(0.0, color="black", lw=0.9)
    all_v = q2m1 + dexc + cexc
    ax.set_ylim(min(-0.3, min(all_v) * 1.25), max(all_v) * 1.32)
    for bars in (b1, b2, b3):
        for bar in bars:
            v = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, v + (0.04 if v >= 0 else -0.05),
                    f"{v:+.2f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=7.6)
    ax.set_xticks(xs)
    ax.set_xticklabels(cats)
    ax.set_ylabel("Ratio to nominal M")
    ax.set_title("exp04b Signed Excess Decomposition (Full 2473 Frames x 5 Seeds vs 8-Frame Sample)")
    ax.legend(loc="upper right", ncol=3)

    for ax_i, pct in [(axes[1], 25), (axes[2], 50)]:
        sub = sorted([r for r in b_rows if int(r["pct"]) == pct], key=lambda r: int(r["block_idx"]))
        bc = np.array([0.5 * (float(r["t_start_s"]) + float(r["t_end_s"])) for r in sub])
        for r in sub:
            if r["is_full_10s"] != "True":
                ax_i.axvspan(float(r["t_start_s"]), float(r["t_end_s"]), color="#c5b0d5", alpha=0.38)
        ax_i.axvline(185.0, color="black", ls=":", lw=1.0, label="Train/Holdout split (185 s)")
        q_v = [float(r["Q2_minus_1"]) for r in sub]
        d_v = [float(r["diagonal_excess"]) for r in sub]
        c_v = [float(r["cross_excess"]) for r in sub]
        ax_i.plot(bc, q_v, "o-", color="#1f77b4", ms=3.5, lw=1.3, label=r"$Q^2 - 1$")
        ax_i.plot(bc, d_v, "s--", color="#2ca02c", ms=3.3, lw=1.2, label="Diagonal excess")
        ax_i.plot(bc, c_v, "^:", color="#d62728", ms=3.5, lw=1.25, label="Cross excess")
        ax_i.axhline(0.0, color="black", lw=0.8)
        vals = q_v + d_v + c_v
        ax_i.set_ylim(min(-0.3, min(vals) - 0.35), max(vals) * 1.28)
        ax_i.set_ylabel(f"{pct}% excess / M")
        ax_i.legend(loc="upper left", ncol=4, fontsize=7.6)
    axes[2].set_xlabel("Time since first LiDAR scan [s] (Violet: final 7.0 s partial block)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig01_decomposition_and_10s_blocks.{ext}", dpi=300)
    plt.close(fig)

    # --- Fig 02: 8-frame 128-seed sampling fluctuation ---
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.8))
    for row_i, pct in enumerate(("25", "50")):
        sub = [r for r in e128 if r["pct"] == pct]
        orig5 = e128_s["by_pct"][pct]["check8_orig5_pooled"]
        full_t = e128_s["by_pct"][pct]["full_orig5_pooled"]
        for col_i, (key, title) in enumerate([
            ("Q", f"{pct}%: 8-frame Q (128 seeds)"),
            ("diagonal_excess", f"{pct}%: Diagonal excess / M"),
            ("cross_excess", f"{pct}%: Cross excess / M"),
        ]):
            ax = axes[row_i, col_i]
            vals = np.array([float(r[key]) for r in sub])
            ax.hist(vals, bins=20, color="#1f77b4" if pct == "25" else "#2ca02c", alpha=0.72, edgecolor="white", lw=0.4)
            ax.axvline(orig5[key], color="#ff7f0e", ls="--", lw=1.6, label=f"8-fr orig 5 ({orig5[key]:.3f})")
            ax.axvline(full_t[key], color="#d62728", ls="-", lw=1.6, label=f"Full 2473 ({full_t[key]:.3f})")
            if key == "Q":
                ax.axvline(1.0, color="black", ls=":", lw=1.1, label="Ideal 1.0")
            else:
                ax.axvline(0.0, color="black", ls=":", lw=1.1, label="Zero")
            ylim = ax.get_ylim()[1]
            ax.set_ylim(0, ylim * 1.28)
            ax.set_title(title)
            ax.set_ylabel("Seed count" if col_i == 0 else "")
            ax.legend(loc="upper right", fontsize=7.0)
    fig.suptitle("8 Sample Frames Only: 128 Extra Seeds (8101-8228) vs Original 5 Seeds & Full Trajectory", y=1.01, fontsize=11.0)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig02_eight_frame_128seeds.{ext}", dpi=300)
    plt.close(fig)

    # --- Fig 03: Five fixed-gain scaling models (MAE on train/holdout/tail + holdout residuals) ---
    m_keys = ["nominal_1_1", "common_c_c", "noise_only_1_b", "prior_only_a_1", "separate_a_b"]
    m_lbls = [
        f"Nom\n(1,1)",
        f"Common\n({vm['models']['common_c_c']['a']:.2f},{vm['models']['common_c_c']['b']:.2f})",
        f"Noise\n(1,{vm['models']['noise_only_1_b']['b']:.2f})",
        f"Prior\n({vm['models']['prior_only_a_1']['a']:.2f},1)",
        f"Sep\n({vm['models']['separate_a_b']['a']:.2f},{vm['models']['separate_a_b']['b']:.2f})",
    ]
    fig, axes = plt.subplots(2, 2, figsize=(12.4, 7.8))
    xm = np.arange(len(m_keys))
    wm = 0.26
    for ax, split, title in [
        (axes[0, 0], "train", "Train [65, 185) s: Normalized MAE"),
        (axes[0, 1], "holdout", "Frozen Holdout [185, 305) s: Normalized MAE"),
    ]:
        t_mae = [vm["models"][k]["metrics"][split]["both"]["mae_tot"] for k in m_keys]
        d_mae = [vm["models"][k]["metrics"][split]["both"]["mae_diag"] for k in m_keys]
        c_mae = [vm["models"][k]["metrics"][split]["both"]["mae_cross"] for k in m_keys]
        b1 = ax.bar(xm - wm, t_mae, wm, color="#1f77b4", edgecolor="k", lw=0.4, label="|r_tot|")
        b2 = ax.bar(xm, d_mae, wm, color="#2ca02c", edgecolor="k", lw=0.4, label="|r_diag|")
        b3 = ax.bar(xm + wm, c_mae, wm, color="#d62728", edgecolor="k", lw=0.4, label="|r_cross|")
        ymax = max(t_mae + d_mae + c_mae)
        ax.set_ylim(0, ymax * 1.28)
        for bars in (b1, b2, b3):
            for bar in bars:
                v = bar.get_height()
                ax.text(bar.get_x() + bar.get_width() / 2, v + ymax * 0.015, f"{v:.2f}", ha="center", va="bottom", fontsize=6.6, rotation=90)
        ax.set_xticks(xm)
        ax.set_xticklabels(m_lbls, fontsize=8.0)
        ax.set_ylabel("MAE (|pred - obs| / M_nom)")
        ax.set_title(title)
        ax.legend(loc="upper right", ncol=3, fontsize=7.6)

    # Bottom row: Holdout + tail signed cross residual & total residual for 25% & 50%
    ho_ids = list(range(12, 25))
    for ax, col, title in [
        (axes[1, 0], "r_tot", "Holdout & Tail Total Residual (pred - obs) / M_nom"),
        (axes[1, 1], "r_cross", "Holdout & Tail Cross Residual (pred - obs) / M_nom"),
    ]:
        for mk, sty, colr, lbl in [
            ("nominal_1_1", "o--", "#7f7f7f", "Nominal (1,1)"),
            ("common_c_c", "s-", "#ff7f0e", "Common (c,c)"),
            ("noise_only_1_b", "^-", "#2ca02c", "Noise-only (1,b)"),
            ("prior_only_a_1", "v:", "#9467bd", "Prior-only (a,1)"),
            ("separate_a_b", "D-", "#1f77b4", "Separate (a,b)"),
        ]:
            ys = []
            xs_b = []
            for bi in ho_ids:
                rs = [float(r[col]) for r in vm_blk if r["model"] == mk and int(r["block_idx"]) == bi]
                ys.append(np.mean(rs))
                rep = [r for r in vm_blk if r["model"] == mk and int(r["block_idx"]) == bi][0]
                xs_b.append(0.5 * (float(rep["t_start_s"]) + float(rep["t_end_s"])))
            ax.plot(xs_b, ys, sty, color=colr, ms=3.5, lw=1.15, label=lbl)
        ax.axvspan(305.0, 312.008, color="#c5b0d5", alpha=0.35)
        ax.axhline(0.0, color="black", lw=0.9)
        yl = ax.get_ylim()
        span = yl[1] - yl[0]
        ax.set_ylim(yl[0] - 0.08 * span, yl[1] + 0.25 * span)
        ax.set_xlabel("Time since first LiDAR scan [s] (avg of 25% & 50%)")
        ax.set_ylabel("Signed residual / M_nom")
        ax.set_title(title)
        ax.legend(loc="upper center", ncol=3, fontsize=7.0)

    fig.suptitle("exp04b Fixed-Gain Variance Scaling Models (Fitted on [65, 185) s Only)", y=1.01, fontsize=11.2)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig03_five_models_eval.{ext}", dpi=300)
    plt.close(fig)

    # --- Fig 04: Synthetic ideal + two positive controls on 8 real H matrices ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.7))
    regs = [("ideal_1_1", "Ideal\n(1,1)"), ("noise_amp_1_3", "Noise amp\n(1,3)"), ("prior_amp_4_1", "Prior amp\n(4,1)")]
    xr = np.arange(len(regs))
    for ax, pct in [(axes[0], "25"), (axes[1], "50")]:
        obs_rat = [syn["regimes"][rk]["by_pct"][pct]["pooled_emp_obs"] / syn["regimes"][rk]["by_pct"][pct]["pooled_ana_obs"] for rk, _ in regs]
        diag_rat = [syn["regimes"][rk]["by_pct"][pct]["pooled_emp_diag"] / syn["regimes"][rk]["by_pct"][pct]["pooled_ana_diag"] for rk, _ in regs]
        cr_err = [syn["regimes"][rk]["by_pct"][pct]["pooled_cross_err_over_M"] for rk, _ in regs]
        w4 = 0.26
        b1 = ax.bar(xr - w4, [v - 1.0 for v in obs_rat], w4, color="#1f77b4", edgecolor="k", lw=0.4, label="Total (emp-ana)/ana")
        b2 = ax.bar(xr, [v - 1.0 for v in diag_rat], w4, color="#2ca02c", edgecolor="k", lw=0.4, label="Diag (emp-ana)/ana")
        b3 = ax.bar(xr + w4, cr_err, w4, color="#d62728", edgecolor="k", lw=0.4, label="Cross (emp-ana)/ana_M")
        ax.axhline(0.0, color="black", lw=0.9)
        ax.axhspan(-0.03, 0.03, color="#7f7f7f", alpha=0.14, label="±3% check band")
        ax.set_ylim(-0.055, 0.062)
        for bars in (b1, b2, b3):
            for bar in bars:
                v = bar.get_height()
                ax.text(bar.get_x() + bar.get_width() / 2, v + (0.002 if v >= 0 else -0.002),
                        f"{v:+.3f}", ha="center", va="bottom" if v >= 0 else "top", fontsize=7.0)
        ax.set_xticks(xr)
        ax.set_xticklabels([lbl for _, lbl in regs])
        ax.set_ylabel("Relative error vs analytical expectation")
        ax.set_title(f"{pct}% Subset: Synthetic Controls (8 Real H x 4000 MC)")
        ax.legend(loc="upper left", fontsize=7.3, ncol=2)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(fg / f"fig04_synthetic_positive_controls.{ext}", dpi=300)
    plt.close(fig)
    print("Generated 4 PNG+PDF figures in", fg)


if __name__ == "__main__":
    main()
