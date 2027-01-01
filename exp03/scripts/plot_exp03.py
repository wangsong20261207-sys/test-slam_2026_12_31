#!/usr/bin/env python3
"""Generate 4 publication-quality PNG (300 dpi) and PDF figures for exp03 (no pandas)."""
import csv
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent
CMP = ROOT / "comparison"
EV = ROOT / "work_eval"
RUNS = ROOT / "runs"
FIG = ROOT / "figures"

COLORS = {"v025": "#d62728", "v050": "#1f77b4", "v100": "#2ca02c"}
LABELS = {"v025": "v025 (0.25 m, dense)", "v050": "v050 (0.50 m, baseline)", "v100": "v100 (1.00 m, sparse)"}

plt.rcParams.update({
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.labelsize": 9.5,
    "legend.fontsize": 8.2,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
})


def load_csv(path: Path):
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    FIG.mkdir(parents=True, exist_ok=True)
    paired = load_csv(CMP / "paired.csv")
    comp = load_csv(CMP / "comparison.csv")
    blocks = load_csv(EV / "block_10s_analysis.csv")
    lat_json = json.loads((EV / "latency_and_reconciliation.json").read_text(encoding="utf-8"))
    v050_ref = json.loads((EV / "v050_vs_reference.json").read_text(encoding="utf-8"))

    t = np.array([float(r["time_s"]) for r in paired])

    # Fig 01: Common timeline across 3 tiers (bracket60, eval >65 s)
    fig, axes = plt.subplots(4, 1, figsize=(11.5, 9.6), sharex=True)
    for lbl in ("v025", "v050", "v100"):
        c = COLORS[lbl]
        eff = np.array([float(r[f"{lbl}_eff_pts"]) for r in paired])
        err = np.array([float(r[f"{lbl}_err_mm"]) for r in paired])
        pred = np.array([float(r[f"{lbl}_pred_mm"]) for r in paired])
        nees = np.array([float(r[f"{lbl}_nees"]) for r in paired])
        axes[0].plot(t, eff, color=c, lw=0.8, alpha=0.9, label=LABELS[lbl])
        axes[1].plot(t, err, color=c, lw=0.75, alpha=0.85, label=LABELS[lbl])
        axes[2].plot(t, pred, color=c, lw=0.95, alpha=0.9, label=LABELS[lbl])
        axes[3].semilogy(t, np.maximum(nees, 1e-3), color=c, lw=0.75, alpha=0.85, label=LABELS[lbl])

    axes[0].set_ylabel("final_eff_pts")
    axes[0].set_ylim(0, 3950)
    axes[0].set_title(r"exp03 Common-Frame Timeline (base, Frozen (5, 65] s, Eval > 65 s, Bracket $\leq$ 60 ms)")
    axes[0].legend(loc="upper right", ncol=3)

    axes[1].axhspan(10, 20, color="#7f7f7f", alpha=0.14, label="GT nominal 10-20 mm")
    axes[1].set_ylabel("3D Error [mm]")
    axes[1].set_ylim(0, 74)
    axes[1].legend(loc="upper right", ncol=4)

    axes[2].set_ylabel(r"Pred $\sqrt{\mathrm{tr}(P_{pp})}$ [mm]")
    axes[2].set_ylim(1.1, 6.4)
    axes[2].legend(loc="upper right", ncol=3)

    axes[3].axhline(chi2.ppf(0.50, 3), color="black", ls="-", lw=1.0, label=r"$\chi_3^2$ median (2.37)")
    axes[3].axhline(chi2.ppf(0.90, 3), color="black", ls="--", lw=1.0, label=r"$\chi_3^2$ 90% (6.25)")
    axes[3].set_ylabel("NEES (log scale)")
    axes[3].set_ylim(0.15, 2.0e4)
    axes[3].set_xlabel("Time since first LiDAR scan [s]")
    axes[3].legend(loc="upper center", ncol=5, fontsize=7.6)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig01_common_timeline_three_tiers.{ext}", dpi=300)
    plt.close(fig)

    # Fig 02: Ordered by actual effective matched point count (v100 -> v050 -> v025)
    fig, axes = plt.subplots(2, 2, figsize=(11.8, 7.6))
    proto_style = {
        "bracket60": ("o-", "#1f77b4", r"bracket $\leq$ 60 ms (primary)"),
        "nearest10": ("s--", "#ff7f0e", "nearest 10 ms"),
        "linear_same10": ("^:", "#2ca02c", "linear same 10 ms"),
    }
    order = ["v100", "v050", "v025"]
    for proto, (fmt, col, plbl) in proto_style.items():
        rows = {r["label"]: r for r in comp if r["protocol"] == proto}
        xs = [float(rows[l]["effective_median"]) for l in order]
        rmse = [float(rows[l]["rmse_mm"]) for l in order]
        pred = [float(rows[l]["pred_mm"]) for l in order]
        rat = [float(rows[l]["ratio"]) for l in order]
        ks = [float(rows[l]["k"]) for l in order]
        ls = [float(rows[l]["mean_LogS_nats"]) for l in order]

        axes[0, 0].plot(xs, rmse, fmt, color=col, lw=1.6, ms=6, label=f"RMSE: {plbl}")
        if proto == "bracket60":
            axes[0, 0].plot(xs, pred, "D-", color="#d62728", lw=1.6, ms=5.5, label=r"Pred RMS ($\leq$60 ms)")
        axes[0, 1].plot(xs, rat, fmt, color=col, lw=1.6, ms=6, label=plbl)
        axes[1, 0].plot(xs, ks, fmt, color=col, lw=1.6, ms=6, label=plbl)
        axes[1, 1].plot(xs, ls, fmt, color=col, lw=1.6, ms=6, label=plbl)

    b60_rows = {r["label"]: r for r in comp if r["protocol"] == "bracket60"}
    xs_b = [float(b60_rows[l]["effective_median"]) for l in order]
    tick_lbls = [f"{l}\n({int(round(x))} pts)" for l, x in zip(order, xs_b)]
    for ax, title, yl in [
        (axes[0, 0], "RMSE & Predicted Position Scale", "[mm]"),
        (axes[0, 1], r"Overconfidence Ratio $R = \mathrm{RMSE} / \mathrm{pred}$", "Ratio R"),
        (axes[1, 0], r"Covariance Inflation Factor $k$", "k (median NEES / 2.37)"),
        (axes[1, 1], "Mean Gaussian LogS", "[nats]"),
    ]:
        ax.set_xticks(xs_b)
        ax.set_xticklabels(tick_lbls, fontsize=8.5)
        ax.set_xlabel("Median final_eff_pts (eval > 65 s)")
        ax.set_ylabel(yl)
        ax.set_title(title)
        ax.legend(loc="best", fontsize=7.8)
    axes[0, 0].axhspan(10, 20, color="#7f7f7f", alpha=0.10)
    axes[1, 0].axhline(1.0, color="black", ls="--", lw=0.9)
    fig.suptitle("exp03 Metrics Ordered by Real Effective Matched Point Count (v100 -> v050 -> v025)", y=1.01, fontsize=11.5)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig02_sorted_by_effective_pts.{ext}", dpi=300)
    plt.close(fig)

    # Fig 03: Contiguous 10 s blocks from t_rel = 65 s
    bc = np.array([0.5 * (float(b["t_start_s"]) + float(b["t_end_s"])) for b in blocks])
    is_low = np.array([b["is_low_coverage"] == "True" for b in blocks])
    is_part = np.array([b["is_full_10s"] != "True" for b in blocks])
    fig, axes = plt.subplots(3, 1, figsize=(11.5, 8.2), sharex=True)
    for ax in axes:
        for i in np.flatnonzero(is_low):
            ax.axvspan(float(blocks[i]["t_start_s"]), float(blocks[i]["t_end_s"]), color="#ffbb78", alpha=0.28)
        for i in np.flatnonzero(is_part):
            ax.axvspan(float(blocks[i]["t_start_s"]), float(blocks[i]["t_end_s"]), color="#c5b0d5", alpha=0.35)

    for lbl in ("v025", "v050", "v100"):
        axes[0].plot(bc, [float(b[f"{lbl}_pred_mm"]) for b in blocks], "o-", ms=3.5, lw=1.2, color=COLORS[lbl], label=LABELS[lbl])
        axes[1].plot(bc, [float(b[f"{lbl}_R"]) for b in blocks], "o-", ms=3.5, lw=1.2, color=COLORS[lbl], label=LABELS[lbl])

    dR_25_50 = np.array([float(b["dR_v025_minus_v050"]) for b in blocks])
    dR_50_100 = np.array([float(b["dR_v050_minus_v100"]) for b in blocks])
    w = 3.2
    axes[2].bar(bc - w / 2, dR_25_50, width=w, color="#d62728", alpha=0.8, label=r"$\Delta R$ (v025 - v050)")
    axes[2].bar(bc + w / 2, dR_50_100, width=w, color="#1f77b4", alpha=0.8, label=r"$\Delta R$ (v050 - v100)")
    axes[2].axhline(0.0, color="black", lw=0.9)

    axes[0].set_ylabel("Block pred [mm]")
    axes[0].set_ylim(1.3, 5.75)
    axes[0].set_title("Contiguous 10 s Blocks (t > 65 s) | Amber: low-coverage / GT gap >60 ms | Violet: final <10 s partial block")
    axes[0].legend(loc="upper right", ncol=3)
    axes[1].set_ylabel("Block R = RMSE/pred")
    axes[1].set_ylim(1.2, 23.0)
    axes[1].legend(loc="upper right", ncol=3)
    axes[2].set_ylabel(r"Paired $\Delta R$")
    axes[2].set_ylim(-1.3, 12.0)
    axes[2].set_xlabel("Time since first LiDAR scan [s]")
    axes[2].legend(loc="upper right", ncol=2)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig03_10s_block_pairing.{ext}", dpi=300)
    plt.close(fig)

    # Fig 04: Per-frame latency (preprocess + node) and P50/P95 summary + v050 note
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), gridspec_kw={"width_ratios": [1.55, 1.0]})
    ax = axes[0]
    for lbl in ("v025", "v050", "v100"):
        with (RUNS / lbl / "telemetry.csv").open("r", newline="", encoding="utf-8") as f:
            rows = [r for r in csv.DictReader(f) if int(r["published"]) == 1]
        ts = np.array([float(r["lidar_end_time_s"]) for r in rows]) - float(json.loads((ROOT / "inputs/pre_registration.json").read_text())["input_selection"]["t_lidar_first_header_s"])
        tot = np.array([float(r["t_preprocess_ms"]) + float(r["t_total_node_ms"]) for r in rows])
        n_over = int(np.sum(tot > 100.0))
        ax.plot(ts, tot, color=COLORS[lbl], lw=0.65, alpha=0.82, label=f"{lbl} (>100 ms: {n_over}/{len(tot)})")
    ax.axhline(100.0, color="black", ls="--", lw=1.1, label="100 ms (10 Hz period)")
    ax.set_xlabel("Time since first LiDAR scan [s]")
    ax.set_ylabel("preprocess + node main loop [ms]")
    ax.set_title("Per-Frame Processing Latency (Offline Replay, Not RT Guarantee)")
    ax.legend(loc="upper right", fontsize=8.0)

    ax = axes[1]
    tiers = ["v100", "v050", "v025"]
    x = np.arange(len(tiers))
    p50 = [lat_json["tiers"][l]["pre_plus_node_ms"]["p50"] for l in tiers]
    p95 = [lat_json["tiers"][l]["pre_plus_node_ms"]["p95"] for l in tiers]
    b1 = ax.bar(x - 0.18, p50, width=0.35, color="#1f77b4", edgecolor="k", lw=0.5, label="P50")
    b2 = ax.bar(x + 0.18, p95, width=0.35, color="#ff7f0e", edgecolor="k", lw=0.5, label="P95")
    ax.axhline(100.0, color="black", ls="--", lw=1.0, label="100 ms")
    ymax = max(112.0, max(p95) * 1.18)
    ax.set_ylim(0, ymax)
    for bars in (b1, b2):
        for bar in bars:
            v = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, v, f"{v:.1f}", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(x)
    eq_txt = "v050==ref" if v050_ref["square_sha256_equal"] else "v050!=ref"
    ax.set_xticklabels([f"v100\n(1.0 m)", f"v050\n(0.5 m)\n[{eq_txt}]", f"v025\n(0.25 m)"], fontsize=8.3)
    ax.set_ylabel("preprocess + node [ms]")
    ax.set_title("Latency Quantiles (P50 / P95)")
    ax.legend(loc="upper left", fontsize=8.0)

    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG / f"fig04_latency_and_v050_check.{ext}", dpi=300)
    plt.close(fig)
    print("Generated 4 PNG+PDF figures in", FIG)


if __name__ == "__main__":
    main()
