#!/usr/bin/env python3
"""Generate 4 publication-quality PNG (300 dpi) + PDF figures for exp04c."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 7.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "figure.facecolor": "white",
})

MODEL_ORDER = [
    "nominal_1_1_1",
    "common_c_c_c",
    "noise_only_1_1_b",
    "prior_only_a_a_1",
    "separate_a_a_b",
    "fwd_alpha_1_beta",
    "fwd_1_gamma_beta",
    "fwd_alpha_gamma_beta",
    "rev_alpha_1_beta",
    "rev_1_gamma_beta",
    "rev_alpha_gamma_beta",
]

SHORT_LABELS = {
    "nominal_1_1_1": "Nominal (1,1,1)",
    "common_c_c_c": "Common (c,c,c)",
    "noise_only_1_1_b": "Noise-only (1,1,b)",
    "prior_only_a_a_1": "Prior-only (a,a,1)",
    "separate_a_a_b": "Separate (a,a,b)",
    "fwd_alpha_1_beta": "Fwd (α,1,β)",
    "fwd_1_gamma_beta": "Fwd (1,γ,β)",
    "fwd_alpha_gamma_beta": "Fwd (α,γ,β)",
    "rev_alpha_1_beta": "Rev (α,1,β)",
    "rev_1_gamma_beta": "Rev (1,γ,β)",
    "rev_alpha_gamma_beta": "Rev (α,γ,β)",
}

C_BLUE = "#1f77b4"
C_ORANGE = "#d95f02"
C_GREEN = "#2ca02c"
C_RED = "#c0392b"
C_PURPLE = "#6a3d9a"
C_GRAY = "#555555"
C_TEAL = "#17becf"


def save_fig(fig, fig_dir: Path, stem: str):
    fig.savefig(fig_dir / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.12)
    fig.savefig(fig_dir / f"{stem}.pdf", bbox_inches="tight", pad_inches=0.12)
    plt.close(fig)


def plot_fig01(eval_dir: Path, fig_dir: Path):
    ps = json.loads((eval_dir / "prior_split_summary.json").read_text())
    with (eval_dir / "prior_split_blocks_10s.csv").open(encoding="utf-8") as f:
        brows = list(csv.DictReader(f))

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.8))
    fig.suptitle(
        "exp04c: Conditional Translation (T) vs. Rotation-Explained (R_θ) Cross-Term Split\n"
        "(Forward decomposition shown; reverse matches within ≤0.002 across all splits & 24/24 blocks)",
        fontsize=12, fontweight="bold", y=0.99,
    )

    splits = [("full", "Full\n(2473f)"), ("train_65_185", "Train\n[65,185)s"), ("holdout_185_305", "Holdout\n[185,305)s"), ("tail_305_312", "Tail\n[305,312]s"), ("check8_orig5", "check8\n(8f only)")]
    x = np.arange(len(splits))
    w = 0.19
    for col, pct in enumerate(("25", "50")):
        ax = axes[0, col]
        tc = [ps[k][pct]["T_cross_norm"] for k, _ in splits]
        rc = [ps[k][pct]["R_cross_norm"] for k, _ in splits]
        nc = [ps[k][pct]["nominal_cross_norm"] for k, _ in splits]
        oc = [ps[k][pct]["obs_cross_norm"] for k, _ in splits]
        b1 = ax.bar(x - 1.5 * w, tc, w, color=C_GREEN, label="T_cross / M (>0)")
        b2 = ax.bar(x - 0.5 * w, rc, w, color=C_RED, label="R_cross / M (<0)")
        b3 = ax.bar(x + 0.5 * w, nc, w, color=C_GRAY, label="Nominal cross / M")
        b4 = ax.bar(x + 1.5 * w, oc, w, color=C_BLUE, label="Observed cross / M")
        ax.axhline(0.0, color="black", linewidth=0.9)
        for bars in (b1, b2, b3, b4):
            for rect in bars:
                v = rect.get_height()
                va = "bottom" if v >= 0 else "top"
                dy = 0.03 if v >= 0 else -0.03
                ax.text(rect.get_x() + rect.get_width() / 2, v + dy, f"{v:+.2f}", ha="center", va=va, fontsize=5.8, rotation=90)
        ax.set_xticks(x)
        ax.set_xticklabels([lbl for _, lbl in splits])
        ax.set_ylabel("Normalized cross term (÷ M_nom)")
        ax.set_title(f"Pooled Cross Terms — {pct}% vs 100% Subset")
        ymin = min(min(rc), min(nc)) - 0.48
        ymax = max(max(oc), max(tc)) + (0.98 if col == 0 else 0.55)
        ax.set_ylim(ymin, ymax)
        if col == 0:
            ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95)

    # Bottom-left: 25% 10s blocks 0..23 + separated tail 24
    ax = axes[1, 0]
    sub25 = [r for r in brows if r["pct"] == "25"]
    bx = np.array([int(r["block_idx"]) for r in sub25], dtype=float)
    bx[-1] = 24.8  # visual gap for partial tail block
    ax.plot(bx[:24], [float(r["T_cross_norm"]) for r in sub25[:24]], "-o", color=C_GREEN, ms=3.5, lw=1.4, label="T_cross / M (24/24 > 0)")
    ax.plot(bx[:24], [float(r["R_cross_norm"]) for r in sub25[:24]], "-s", color=C_RED, ms=3.5, lw=1.4, label="R_cross / M (24/24 < 0)")
    ax.plot(bx[:24], [float(r["obs_cross_norm"]) for r in sub25[:24]], "-^", color=C_BLUE, ms=3.8, lw=1.6, label="Observed cross / M (24/24 > 0)")
    ax.plot(bx[:24], [float(r["nominal_cross_norm"]) for r in sub25[:24]], "--", color=C_GRAY, lw=1.1, label="Nominal cross / M")
    # Tail markers detached
    for val, col, mk in [
        (float(sub25[24]["T_cross_norm"]), C_GREEN, "o"),
        (float(sub25[24]["R_cross_norm"]), C_RED, "s"),
        (float(sub25[24]["obs_cross_norm"]), C_BLUE, "^"),
    ]:
        ax.scatter([bx[24]], [val], color=col, marker=mk, s=36, zorder=5, edgecolor="black", linewidth=0.5)
    ax.axhline(0.0, color="black", lw=0.8)
    ax.axvline(11.5, color="#888888", ls=":", lw=1.2)
    ax.axvline(24.0, color="#aaaaaa", ls=":", lw=1.0)
    ax.text(5.5, 3.55, "Train [65,185)s", ha="center", fontsize=7.5, color="#444444")
    ax.text(17.5, 3.55, "Holdout [185,305)s", ha="center", fontsize=7.5, color="#444444")
    ax.text(24.8, 3.55, "Tail", ha="center", fontsize=7.0, color="#444444")
    ax.set_xticks([0, 4, 8, 12, 16, 20, 23, 24.8])
    ax.set_xticklabels(["b0\n65s", "b4\n105s", "b8\n145s", "b12\n185s", "b16\n225s", "b20\n265s", "b23\n295s", "b24\n305-312s"])
    ax.set_ylabel("Normalized cross term (÷ M_nom)")
    ax.set_title("Per-Block Cross Terms Across 10 s Windows (25% vs 100%)")
    ax.set_ylim(-1.8, 3.9)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.90), ncol=2, frameon=True, framealpha=0.9)

    # Bottom-right: Sign-flip threshold -R_cross / T_cross
    ax = axes[1, 1]
    sub50 = [r for r in brows if r["pct"] == "50"]
    thr25 = [float(r["threshold_T_over_R"]) for r in sub25]
    thr50 = [float(r["threshold_T_over_R"]) for r in sub50]
    ax.plot(bx[:24], thr25[:24], "-o", color=C_BLUE, ms=3.8, lw=1.5, label="25% block threshold (-R_c / T_c)")
    ax.plot(bx[:24], thr50[:24], "-s", color=C_ORANGE, ms=3.6, lw=1.5, label="50% block threshold (-R_c / T_c)")
    ax.scatter([bx[24]], [thr25[24]], color=C_BLUE, marker="o", s=38, edgecolor="black", linewidth=0.5, zorder=5)
    ax.scatter([bx[24]], [thr50[24]], color=C_ORANGE, marker="s", s=36, edgecolor="black", linewidth=0.5, zorder=5)
    ax.axhline(ps["full"]["25"]["threshold_T_over_R"], color=C_BLUE, ls="--", lw=1.1, label=f"Full 25% pooled thr = {ps['full']['25']['threshold_T_over_R']:.2f}")
    ax.axhline(ps["full"]["50"]["threshold_T_over_R"], color=C_ORANGE, ls="--", lw=1.1, label=f"Full 50% pooled thr = {ps['full']['50']['threshold_T_over_R']:.2f}")
    ax.axvline(11.5, color="#888888", ls=":", lw=1.2)
    ax.axvline(24.0, color="#aaaaaa", ls=":", lw=1.0)
    ax.set_xticks([0, 4, 8, 12, 16, 20, 23, 24.8])
    ax.set_xticklabels(["b0\n65s", "b4\n105s", "b8\n145s", "b12\n185s", "b16\n225s", "b20\n265s", "b23\n295s", "b24\n305-312s"])
    ax.set_ylabel("Sign-flip ratio threshold α / γ")
    ax.set_title("Required α/γ Ratio for Positive Predicted Cross Term")
    ax.set_ylim(0, 12.6)
    ax.legend(loc="upper right", frameon=True, framealpha=0.9)

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, fig_dir, "fig01_prior_split_cross_blocks")


def plot_fig02(eval_dir: Path, fig_dir: Path):
    mf = json.loads((eval_dir / "models_fit_and_eval.json").read_text())
    st = json.loads((eval_dir / "stability_swap_and_loto.json").read_text())

    labels = [SHORT_LABELS[k] for k in MODEL_ORDER][::-1]
    keys = MODEL_ORDER[::-1]
    y = np.arange(len(keys))

    fig, axes = plt.subplots(1, 3, figsize=(15.6, 6.6), sharey=True)
    fig.suptitle(
        "exp04c: All 11 Fixed-Gain Variance Scaling Models — Holdout [185, 305) s & Swapped Eval [65, 185) s\n"
        "(Residual sign convention: res = (pred − obs) / M_nom; positive = over-predict, negative = under-predict)",
        fontsize=11.8, fontweight="bold", y=0.99,
    )

    # Panel A: Primary combined RMSE (holdout bars + swapped markers)
    ax = axes[0]
    ho_comb = [mf["models"][k]["metrics"]["holdout"]["both"]["combined_rmse_tot_diag"] for k in keys]
    sw_comb = [st["swapped_split"]["models"][k]["eval_65_185"]["combined_rmse_tot_diag"] for k in keys]
    bar_colors = []
    for k in keys:
        if k.startswith("fwd_"):
            bar_colors.append(C_BLUE)
        elif k.startswith("rev_"):
            bar_colors.append(C_TEAL)
        elif k == "separate_a_a_b":
            bar_colors.append(C_ORANGE)
        else:
            bar_colors.append("#8c96a0")
    bars = ax.barh(y, ho_comb, height=0.62, color=bar_colors, alpha=0.88, label="Holdout [185,305)s")
    ax.scatter(sw_comb, y, marker="D", s=42, color="black", zorder=5, label="Swapped eval [65,185)s")
    ax.axvline(0.80329, color=C_ORANGE, ls="--", lw=1.2, label="exp04b (a,a,b) = 0.803")
    ax.axvline(1.32258, color="#555555", ls=":", lw=1.1, label="Nominal = 1.323")
    for yi, v in zip(y, ho_comb):
        ax.text(v + 0.025, yi, f"{v:.3f}", va="center", ha="left", fontsize=7.0)
    ax.set_yticks(y)
    ax.set_yticklabels(labels)
    ax.set_xlabel("Combined RMSE (tot & diag)")
    ax.set_title("A. Primary Metric: Combined RMSE")
    ax.set_xlim(0.0, 1.62)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.0)

    # Panel B: Holdout MAE (tot, diag, cross)
    ax = axes[1]
    h = 0.24
    mae_t = [mf["models"][k]["metrics"]["holdout"]["both"]["mae_tot"] for k in keys]
    mae_d = [mf["models"][k]["metrics"]["holdout"]["both"]["mae_diag"] for k in keys]
    mae_c = [mf["models"][k]["metrics"]["holdout"]["both"]["mae_cross"] for k in keys]
    ax.barh(y + h, mae_t, height=h, color=C_BLUE, label="Total MAE")
    ax.barh(y, mae_d, height=h, color=C_GREEN, label="Diag MAE")
    ax.barh(y - h, mae_c, height=h, color=C_RED, label="Cross MAE")
    ax.axvline(0.143, color=C_GREEN, ls=":", lw=1.0, alpha=0.85)
    ax.set_xlabel("Holdout Mean |res| (÷ M_nom)")
    ax.set_title("B. Holdout MAE (tot / diag / cross)")
    ax.set_xlim(0.0, 1.92)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel C: Holdout signed bias (tot, diag, cross)
    ax = axes[2]
    b_t = [mf["models"][k]["metrics"]["holdout"]["both"]["bias_tot"] for k in keys]
    b_d = [mf["models"][k]["metrics"]["holdout"]["both"]["bias_diag"] for k in keys]
    b_c = [mf["models"][k]["metrics"]["holdout"]["both"]["bias_cross"] for k in keys]
    ax.barh(y + h, b_t, height=h, color=C_BLUE, label="Total bias")
    ax.barh(y, b_d, height=h, color=C_GREEN, label="Diag bias")
    ax.barh(y - h, b_c, height=h, color=C_RED, label="Cross bias")
    ax.axvline(0.0, color="black", lw=0.9)
    ax.set_xlabel("Holdout Mean Signed res (÷ M_nom)")
    ax.set_title("C. Holdout Bias (tot / diag / cross)")
    ax.set_xlim(-1.95, 0.80)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92)

    fig.tight_layout(rect=[0, 0, 1, 0.92])
    save_fig(fig, fig_dir, "fig02_models_comparison_holdout")


def plot_fig03(eval_dir: Path, fig_dir: Path):
    mf = json.loads((eval_dir / "models_fit_and_eval.json").read_text())
    st = json.loads((eval_dir / "stability_swap_and_loto.json").read_text())
    with (eval_dir / "models_holdout_timeblocks_12.csv").open(encoding="utf-8") as f:
        t12 = list(csv.DictReader(f))
    with (eval_dir / "models_blocks_eval.csv").open(encoding="utf-8") as f:
        beval = list(csv.DictReader(f))

    focus_models = ["separate_a_a_b", "fwd_alpha_1_beta", "fwd_1_gamma_beta", "fwd_alpha_gamma_beta"]
    f_labels = ["Separate\n(a,a,b)\ncond=3.2", "Fwd\n(α,1,β)\ncond=6.1", "Fwd\n(1,γ,β)\ncond=2.5", "Fwd\n(α,γ,β)\ncond=18.8"]

    fig = plt.figure(figsize=(14.0, 8.8))
    gs = gridspec.GridSpec(2, 6, height_ratios=[1.0, 1.15], hspace=0.42, wspace=0.48)
    fig.suptitle(
        "exp04c: Parameter Stability (Train → Holdout vs. Swapped vs. 12-Fold LOO) & Holdout 10 s Block Errors\n"
        "(Reverse split overlaps forward within ≤0.005; tail block b24 [305–312 s] shown detached)",
        fontsize=11.6, fontweight="bold", y=0.99,
    )

    # Top row: 3 separate parameter axes (alpha, gamma, beta)
    param_specs = [
        (0, "alpha", "Parameter α (Cond. Trans. T)", ( -0.45, 7.8)),
        (1, "gamma", "Parameter γ (Rot.-Expl. R_θ)", (-0.12, 1.18)),
        (2, "beta", "Parameter β (Indep. Noise N)", (0.7, 3.2)),
    ]
    x = np.arange(len(focus_models))
    for pi, pname, ptitle, ylim in param_specs:
        ax = fig.add_subplot(gs[0, pi * 2:(pi + 1) * 2])
        tr_vals = [mf["models"][k]["params_nnls"][pname] for k in focus_models]
        sw_vals = [st["swapped_split"]["models"][k]["params_nnls"][pname] for k in focus_models]
        lo_min = [st["leave_one_training_block_out"]["summary"][k][pname]["min"] for k in focus_models]
        lo_max = [st["leave_one_training_block_out"]["summary"][k][pname]["max"] for k in focus_models]
        lo_med = [st["leave_one_training_block_out"]["summary"][k][pname]["p50"] for k in focus_models]
        yerr = np.vstack([np.array(lo_med) - np.array(lo_min), np.array(lo_max) - np.array(lo_med)])
        ax.errorbar(x, lo_med, yerr=yerr, fmt="none", ecolor="#555555", elinewidth=2.0, capsize=5, label="LOO [min, max] (12 folds)", zorder=2)
        ax.scatter(x - 0.14, tr_vals, s=55, color=C_BLUE, marker="o", zorder=4, label="Train [65,185)s")
        ax.scatter(x + 0.14, sw_vals, s=60, color=C_RED, marker="^", zorder=4, label="Swapped [185,305)s")
        ax.axhline(1.0, color="#888888", ls=":", lw=1.0)
        for xi, k, tv, sv in zip(x, focus_models, tr_vals, sw_vals):
            b_cnt = st["leave_one_training_block_out"]["summary"][k]["boundary_hit_counts"][pname]
            if b_cnt > 0:
                ax.text(xi, 0.03 * (ylim[1] - ylim[0]) + (0.04 if pname == "gamma" else 0.0), f"=0\n({b_cnt}/12)", ha="center", va="bottom", fontsize=6.6, color=C_RED, fontweight="bold")
            else:
                ax.text(xi, max(tv, sv, lo_max[xi]) + 0.035 * (ylim[1] - ylim[0]), f"{tv:.2f}/{sv:.2f}", ha="center", va="bottom", fontsize=6.3, color="#222222")
        ax.set_xticks(x)
        ax.set_xticklabels(f_labels, fontsize=7.2)
        ax.set_title(ptitle)
        ax.set_ylim(ylim)
        if pi == 0:
            ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.48), fontsize=6.6, frameon=True, framealpha=0.94)

    # Helper to extract tail block 24 per-block combined metrics
    def tail_metrics(mkey):
        sub = [r for r in beval if r["model"] == mkey and int(r["block_idx"]) == 24]
        cb = float(np.sqrt(0.25 * sum(float(r["r_tot"]) ** 2 + float(r["r_diag"]) ** 2 for r in sub)))
        md = float(0.5 * sum(abs(float(r["r_diag"])) for r in sub))
        mc = float(0.5 * sum(abs(float(r["r_cross"])) for r in sub))
        return cb, md, mc

    bx = np.array([int(r["block_idx"]) for r in t12] + [24.8], dtype=float)
    x_ticks = list(range(12, 24)) + [24.8]
    x_lbls = [f"b{b}" for b in range(12, 24)] + ["b24\ntail"]
    show_models = [
        ("nominal_1_1_1", "Nominal (1,1,1)", C_GRAY, "--", "x"),
        ("separate_a_a_b", "Separate (a,a,b)", C_ORANGE, "-", "s"),
        ("fwd_alpha_1_beta", "Fwd (α,1,β)", C_BLUE, "-", "o"),
        ("fwd_alpha_gamma_beta", "Fwd (α,γ,β)", C_GREEN, "-", "^"),
    ]

    # Bottom-left: Holdout per-block combined RMSE
    ax = fig.add_subplot(gs[1, 0:3])
    for mk, lbl, col, ls, mk_sym in show_models:
        vals = [float(r[f"{mk}_comb_rmse"]) for r in t12]
        tv, _, _ = tail_metrics(mk)
        ax.plot(bx[:12], vals, linestyle=ls, marker=mk_sym, color=col, ms=4.5, lw=1.6, label=lbl)
        if mk_sym == "x":
            ax.scatter([bx[12]], [tv], color=col, marker=mk_sym, s=42, linewidth=1.2, zorder=5)
        else:
            ax.scatter([bx[12]], [tv], color=col, marker=mk_sym, s=42, edgecolor="black", linewidth=0.4, zorder=5)
    ax.axvline(23.85, color="#aaaaaa", ls=":", lw=1.1)
    ax.annotate("worst b21\n[275–285s]", xy=(21, float(t12[9]["nominal_1_1_1_comb_rmse"])), xytext=(18.2, 2.25),
                arrowprops=dict(arrowstyle="->", color="#444444", lw=0.8), fontsize=7.0, color="#333333")
    ax.set_xticks(x_ticks)
    ax.set_xticklabels(x_lbls, fontsize=7.5)
    ax.set_ylabel("Block Combined RMSE (tot & diag)")
    ax.set_title("Holdout Continuous 10 s Blocks: Combined RMSE (25% & 50% pooled)")
    ax.set_ylim(0.0, 2.65)
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.92)

    # Bottom-right: Holdout per-block MAE_diag (solid) vs MAE_cross (dashed) trade-off
    ax = fig.add_subplot(gs[1, 3:6])
    for mk, lbl, col, _, mk_sym in show_models:
        if mk == "nominal_1_1_1":
            continue
        md_vals = [float(r[f"{mk}_mae_diag"]) for r in t12]
        mc_vals = [float(r[f"{mk}_mae_cross"]) for r in t12]
        _, t_md, t_mc = tail_metrics(mk)
        ax.plot(bx[:12], mc_vals, linestyle="-", marker=mk_sym, color=col, ms=4.2, lw=1.5, label=f"{lbl} Cross MAE")
        ax.plot(bx[:12], md_vals, linestyle=":", marker=mk_sym, color=col, ms=3.5, lw=1.3, alpha=0.85, label=f"{lbl} Diag MAE")
        ax.scatter([bx[12]], [t_mc], color=col, marker=mk_sym, s=36, edgecolor="black", linewidth=0.4, zorder=5)
        ax.scatter([bx[12]], [t_md], color=col, marker=mk_sym, s=28, facecolor="white", edgecolor=col, linewidth=1.0, zorder=5)
    nom_md = [float(r["nominal_1_1_1_mae_diag"]) for r in t12]
    ax.plot(bx[:12], nom_md, color=C_GRAY, linestyle="--", lw=1.1, label="Nominal Diag MAE")
    ax.axvline(23.85, color="#aaaaaa", ls=":", lw=1.1)
    ax.text(18.0, 0.96, "b18 diag trade-off", ha="center", fontsize=6.6, color="#444444")
    ax.set_xticks(x_ticks)
    ax.set_xticklabels(x_lbls, fontsize=7.5)
    ax.set_ylabel("Block Mean |res| (÷ M_nom)")
    ax.set_title("Trade-Off: Cross MAE (solid) vs. Diag MAE (dotted)")
    ax.set_ylim(0.0, 2.85)
    ax.legend(loc="upper left", ncol=2, fontsize=6.4, frameon=True, framealpha=0.92)

    fig.subplots_adjust(top=0.89, bottom=0.07, left=0.055, right=0.98)
    save_fig(fig, fig_dir, "fig03_parameter_stability_and_blocks")


def plot_fig04(eval_dir: Path, fig_dir: Path):
    sy = json.loads((eval_dir / "synthetic_controls_real_H.json").read_text())
    regimes = [("ideal_1_1_1", "(1,1,1)\nIdeal"), ("trans_amp_8_1_1", "(8,1,1)\nTrans ×8"), ("rot_amp_1_3_1", "(1,3,1)\nRot ×3"), ("noise_amp_1_1_3", "(1,1,3)\nNoise ×3")]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 5.2))
    fig.suptitle(
        "exp04c: Rank-3 Synthetic Positive Controls on 8 Real H Matrices (8,000 MC Draws/Frame, Fixed Original Gain D)\n"
        "(Position-rotation cross block preserved in R_θ; shared overlapping row noise ε ~ N(0, βvI))",
        fontsize=11.3, fontweight="bold", y=1.01,
    )

    x = np.arange(len(regimes))
    w = 0.25
    for idx, pct in enumerate(("25", "50")):
        ax = axes[idx]
        eo_n, ao_n, ed_n, ad_n, ec_n, ac_n = [], [], [], [], [], []
        for rk, _ in regimes:
            pv = sy["regimes"][rk]["by_pct"][pct]
            # Normalize by nominal M = ana_obs when ideal or infer M_nom from emp_cross / emp_cross_over_Mnom
            m_nom = pv["pooled_emp_cross"] / pv["pooled_emp_cross_over_Mnom"]
            eo_n.append(pv["pooled_emp_obs"] / m_nom)
            ao_n.append(pv["pooled_ana_obs"] / m_nom)
            ed_n.append(pv["pooled_emp_diag"] / m_nom)
            ad_n.append(pv["pooled_ana_diag"] / m_nom)
            ec_n.append(pv["pooled_emp_cross_over_Mnom"])
            ac_n.append(pv["pooled_ana_cross_over_Mnom"])

        ax.bar(x - w, ao_n, w, color=C_BLUE, alpha=0.45, edgecolor=C_BLUE, label="Total (ana)")
        ax.scatter(x - w, eo_n, color=C_BLUE, s=34, zorder=5, label="Total (MC)")
        ax.bar(x, ad_n, w, color=C_GREEN, alpha=0.45, edgecolor=C_GREEN, label="Diag (ana)")
        ax.scatter(x, ed_n, color=C_GREEN, s=34, zorder=5, label="Diag (MC)")
        ax.bar(x + w, ac_n, w, color=C_RED, alpha=0.45, edgecolor=C_RED, label="Cross (ana)")
        ax.scatter(x + w, ec_n, color=C_RED, s=34, zorder=5, label="Cross (MC)")
        ax.axhline(0.0, color="black", lw=0.8)
        if pct == "25":
            ax.annotate("Sign flips > 0\nunder (8,1,1)", xy=(1 + w, ac_n[1]), xytext=(1.35, 2.35),
                        arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.8), fontsize=7.0, color=C_RED)
        ax.set_xticks(x)
        ax.set_xticklabels([lbl for _, lbl in regimes])
        ax.set_ylabel("Normalized moment (÷ M_nom)")
        ax.set_title(f"Analytical vs. MC Moments ({pct}%)")
        if idx == 0:
            ax.legend(loc="upper right", ncol=2, fontsize=6.5, frameon=True, framealpha=0.92)
        ax.set_ylim(-3.8, 5.2)

    # Panel 3: NNLS recovered vs true parameters
    ax = axes[2]
    w2 = 0.24
    cond32 = sy["regimes"]["ideal_1_1_1"]["identifiability_32rows"]["condition_number"]
    cond4 = sy["regimes"]["ideal_1_1_1"]["identifiability_4rows_pooled"]["condition_number"]
    for j, (pn, plbl, col) in enumerate([("alpha", "α (T)", C_GREEN), ("gamma", "γ (R_θ)", C_RED), ("beta", "β (N)", C_BLUE)]):
        t_v = [sy["regimes"][rk]["true_params"][pn] for rk, _ in regimes]
        r_v = [sy["regimes"][rk]["identifiability_32rows"]["nnls_recovered"][pn] for rk, _ in regimes]
        pos = x + (j - 1) * w2
        ax.bar(pos, t_v, w2, color=col, alpha=0.40, edgecolor=col, label=f"{plbl} true")
        ax.scatter(pos, r_v, color=col, s=38, zorder=5, edgecolor="black", linewidth=0.4, label=f"{plbl} NNLS")
        for xp, rv in zip(pos, r_v):
            ax.text(xp, rv + 0.16, f"{rv:.2f}", ha="center", va="bottom", fontsize=6.0, rotation=90)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in regimes])
    ax.set_ylabel("Scale parameter value")
    ax.set_title(f"3-Param Recovery (cond32={cond32:.2f}, cond4={cond4:.2f})")
    ax.set_ylim(0, 9.6)
    ax.legend(loc="upper right", ncol=2, fontsize=6.5, frameon=True, framealpha=0.92)

    fig.tight_layout(rect=[0, 0, 1, 0.94])
    save_fig(fig, fig_dir, "fig04_synthetic_controls_4regimes")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--eval-dir", type=Path, required=True)
    ap.add_argument("--fig-dir", type=Path, required=True)
    args = ap.parse_args()
    args.fig_dir.mkdir(parents=True, exist_ok=True)
    plot_fig01(args.eval_dir, args.fig_dir)
    plot_fig02(args.eval_dir, args.fig_dir)
    plot_fig03(args.eval_dir, args.fig_dir)
    plot_fig04(args.eval_dir, args.fig_dir)
    print(f"Generated 4 PNG+PDF figures in {args.fig_dir}")


if __name__ == "__main__":
    main()
