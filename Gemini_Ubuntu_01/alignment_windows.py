"""Stage 1 alignment-window sensitivity analysis on saved FAST-LIO2 outputs.

Run from the archive root with assertions enabled:
    .venv/bin/python -B alignment_windows.py

Scope:
    Offline sensitivity evaluation of pre-saved FAST-LIO2 estimates (SQUARE/0.4)
    against the Oxford Spires TUM reference excerpt (`2024-03-18-christ-church-03`).
    This script does NOT re-run FAST-LIO2, modify any filter, or read raw sensor data.
"""
import csv
import hashlib
import json
import platform
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "03_baselines" / "real_fast_lio2"
OUT = ROOT / "07_results"
FIG_DIR = OUT / "figures"

WINDOWS = (50, 100, 150)
EVAL_START = 150  # 0-based index -> valid frames 151..N (1-based)
MAX_GAP_S = 0.010

# Colorblind-safe Okabe-Ito palette
COLORS = {
    50: "#0072B2",   # blue
    100: "#D55E00",  # vermilion
    150: "#009E73",  # bluish green
    "scale": "#222222",
    "ref": "#555555",
    "cov4": "#CC79A7",
}


def verify_sha256():
    sums_path = ROOT / "SHA256SUMS"
    verified = {}
    for line in sums_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        want, rel = line.split("  ", 1)
        got = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
        if got != want:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: got {got}, expected {want}")
        verified[rel] = got
    return verified


def analyze_window_geometry(x_win, y_win, s_win, fit_count):
    """Compute motion-range and SVD/Hessian rotation-identifiability diagnostics."""
    xc = x_win - x_win.mean(axis=0)
    yc = y_win - y_win.mean(axis=0)
    _, sv, vt = np.linalg.svd(xc, full_matrices=False)
    s1, s2, s3 = [float(v) for v in sv]
    assert s1 >= s2 >= s3 >= 0.0

    # Gauss-Newton rotational Hessian H_rot = sum_i [x_ci]_x^T [x_ci]_x
    # = tr(Xc^T Xc) I_3 - Xc^T Xc; verify eigenvalues equal (s2^2+s3^2, s1^2+s3^2, s1^2+s2^2).
    h_rot = np.trace(xc.T @ xc) * np.eye(3) - (xc.T @ xc)
    h_eig_principal = np.diag(vt @ h_rot @ vt.T)
    h_expected = np.array([s2**2 + s3**2, s1**2 + s3**2, s1**2 + s2**2])
    np.testing.assert_allclose(h_eig_principal, h_expected, rtol=1e-11, atol=1e-11)
    h_eig_full = np.linalg.eigvalsh(h_rot)
    np.testing.assert_allclose(np.sort(h_eig_full), np.sort(h_expected), rtol=1e-11, atol=1e-11)

    _, sv_ref, _ = np.linalg.svd(yc, full_matrices=False)
    step_dists = np.linalg.norm(np.diff(x_win, axis=0), axis=1)
    path_len = float(np.sum(step_dists))
    net_disp = float(np.linalg.norm(x_win[-1] - x_win[0]))
    est_span = (x_win.max(axis=0) - x_win.min(axis=0)).astype(float)
    ref_span = (y_win.max(axis=0) - y_win.min(axis=0)).astype(float)

    rot_hess_v1, rot_hess_v2, rot_hess_v3 = [float(v) for v in h_expected]
    return {
        "fit_count": int(fit_count),
        "frame_range_1based": [1, int(fit_count)],
        "start_timestamp_s": float(s_win[0]),
        "end_timestamp_s": float(s_win[-1]),
        "time_span_s": float(s_win[-1] - s_win[0]),
        "path_length_m": path_len,
        "net_displacement_m": net_disp,
        "straightness_ratio": float(net_disp / path_len) if path_len > 0 else 0.0,
        "est_lidar_span_xyz_m": est_span.tolist(),
        "est_bbox_diag_m": float(np.linalg.norm(est_span)),
        "ref_span_xyz_m": ref_span.tolist(),
        "ref_bbox_diag_m": float(np.linalg.norm(ref_span)),
        "singular_values_est_m": [s1, s2, s3],
        "singular_values_ref_m": [float(v) for v in sv_ref],
        "rms_spread_principal_m": [float(v / np.sqrt(fit_count)) for v in sv],
        "s2_over_s1": float(s2 / s1),
        "s3_over_s1": float(s3 / s1),
        "s3_over_s2": float(s3 / s2) if s2 > 0 else None,
        "rot_hessian_eigs_m2": {
            "v1_primary_axis": rot_hess_v1,
            "v2_lateral_axis": rot_hess_v2,
            "v3_normal_axis": rot_hess_v3,
        },
        "rot_hessian_cond_eigs": float(rot_hess_v3 / rot_hess_v1),
        "rot_cond_number_sqrt": float(np.sqrt(rot_hess_v3 / rot_hess_v1)),
        "principal_axes_rows_est": vt.tolist(),
    }


def evaluate_frozen_window(sc, x_val, y_val, rot_val, p_val, s_val, gap_val, r, g,
                           fit_count, eval_start, cov_factor=1.0):
    """Fit proper rigid transform (no scale) on first fit_count valid frames,
    freeze it, and evaluate pure 3D LiDAR-origin position on valid frames [eval_start:]."""
    assert fit_count <= eval_start < len(s_val)
    q, b = sc.kabsch(x_val[:fit_count], y_val[:fit_count])
    assert np.isclose(np.linalg.det(q), 1.0, atol=1e-10), "Alignment rotation must be proper SO(3)"
    assert np.allclose(q @ q.T, np.eye(3), atol=1e-10), "Alignment rotation must be orthogonal"

    fit_err = np.linalg.norm(y_val[:fit_count] - (x_val[:fit_count] @ q.T + b), axis=1)

    sel = slice(eval_start, None)
    delta = (y_val - (x_val @ q.T + b))[sel]            # world-frame pure position error
    # Match score_fixture.py: re-orthonormalize rot_val @ r onto SO(3) because
    # imu_to_lidar.json stores R rounded to 10 decimals (~1e-10 non-orthogonality).
    w = (q @ Rotation.from_matrix(rot_val @ r).as_matrix())[sel]
    e_body = np.einsum("nji,nj->ni", w, delta)           # LiDAR body-frame pure position error
    cov_body = (g @ p_val[sel] @ g.T) * cov_factor
    cov_world = w @ cov_body @ w.transpose(0, 2, 1)

    # Verify positive definiteness of transported covariance
    np.linalg.cholesky(cov_body)
    np.linalg.cholesky(cov_world)

    summary_body, err_body, d_body, nll_body = sc.metrics(e_body, cov_body)
    summary_world, err_world, d_world, nll_world = sc.metrics(delta, cov_world)

    # Exact frame invariance check (world vs LiDAR body frame)
    np.testing.assert_allclose(err_body, err_world, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(d_body, d_world, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(nll_body, nll_world, rtol=1e-10, atol=1e-10)
    np.testing.assert_allclose(
        np.trace(cov_body, axis1=1, axis2=2),
        np.trace(cov_world, axis1=1, axis2=2),
        rtol=1e-10,
        atol=1e-10,
    )

    tr_p = np.trace(cov_body, axis1=1, axis2=2)
    sqrt_tr_p = np.sqrt(tr_p)
    predicted_rms_m = float(np.sqrt(np.mean(tr_p)))
    hits = (d_body <= chi2.ppf(0.90, 3))
    eval_gaps_ms = gap_val[sel] * 1000.0
    ts_eval = s_val[sel]

    summary = {
        "n_fit": int(fit_count),
        "n_eval": int(len(ts_eval)),
        "eval_start_frame_1based": int(eval_start + 1),
        "eval_end_frame_1based": int(len(s_val)),
        "eval_start_timestamp_s": float(ts_eval[0]),
        "eval_end_timestamp_s": float(ts_eval[-1]),
        "cov_factor": float(cov_factor),
        "rmse_m": float(np.sqrt(np.mean(err_world**2))),
        "median_error_m": float(np.median(err_world)),
        "mean_error_m": float(np.mean(err_world)),
        "p95_error_m": float(np.percentile(err_world, 95)),
        "max_error_m": float(np.max(err_world)),
        "predicted_rms_m": predicted_rms_m,
        "predicted_scale_median_m": float(np.median(sqrt_tr_p)),
        "nees_mean": float(np.mean(d_body)),
        "nees_median": float(np.median(d_body)),
        "nees_p95": float(np.percentile(d_body, 95)),
        "k": float(np.median(d_body) / chi2.ppf(0.5, 3)),
        "hits90": int(hits.sum()),
        "coverage90": float(hits.mean()),
        "mean_LogS_nats": float(np.mean(nll_body)),
        "median_LogS_nats": float(np.median(nll_body)),
        "fit_in_sample_rmse_m": float(np.sqrt(np.mean(fit_err**2))),
        "fit_in_sample_median_error_m": float(np.median(fit_err)),
        "gap_median_ms": float(np.median(eval_gaps_ms)),
        "gap_p95_ms": float(np.percentile(eval_gaps_ms, 95)),
        "gap_max_ms": float(np.max(eval_gaps_ms)),
        "R": q.tolist(),
        "t_m": b.tolist(),
    }
    # Sanity check against sc.metrics return values
    np.testing.assert_allclose(summary["rmse_m"], summary_body["rmse_m"], rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(summary["k"], summary_body["k"], rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(summary["mean_LogS_nats"], summary_body["nll_mean_nats"], rtol=1e-12, atol=1e-12)

    per_frame = {
        "timestamp_s": ts_eval,
        "gap_ms": eval_gaps_ms,
        "sqrt_trace_P_m": sqrt_tr_p,
        "err_m": err_world,
        "err_xyz_m": delta,
        "nees": d_body,
        "logS_nats": nll_body,
        "hit90": hits.astype(int),
    }
    return summary, per_frame, q, b


def compare_transforms(transforms, geometries, x_eval):
    """Compare fitted (Q, b) across pairs of windows in the estimator principal frame."""
    x_eval_mean = x_eval.mean(axis=0)
    pairs = []
    for i in range(len(WINDOWS)):
        for j in range(i + 1, len(WINDOWS)):
            wa, wb = WINDOWS[i], WINDOWS[j]
            qa, ba = transforms[wa]
            qb, bb = transforms[wb]
            # R_rel expressed in estimator frame: Qb = Qa @ R_rel
            r_rel = qa.T @ qb
            phi_rel = Rotation.from_matrix(r_rel).as_rotvec()
            total_rad = float(np.linalg.norm(phi_rel))
            vt_a = np.array(geometries[f"w{wa}"]["principal_axes_rows_est"])
            comp_rad = vt_a @ phi_rel
            v1_frac = float((comp_rad[0] ** 2) / (total_rad ** 2)) if total_rad > 0 else 0.0
            disp_eval = (x_eval @ qb.T + bb) - (x_eval @ qa.T + ba)
            disp_norms = np.linalg.norm(disp_eval, axis=1)
            disp_centroid = (qb - qa) @ x_eval_mean + (bb - ba)
            pairs.append({
                "pair": f"w{wa}_vs_w{wb}",
                "total_rot_diff_deg": float(np.degrees(total_rad)),
                "axis_components_in_wa_frame_deg": {
                    "v1_primary": float(np.degrees(comp_rad[0])),
                    "v2_lateral": float(np.degrees(comp_rad[1])),
                    "v3_normal": float(np.degrees(comp_rad[2])),
                },
                "v1_rot_energy_fraction": v1_frac,
                "translation_diff_norm_m": float(np.linalg.norm(bb - ba)),
                "eval_centroid_disp_diff_m": float(np.linalg.norm(disp_centroid)),
                "eval_mean_point_disp_diff_m": float(np.mean(disp_norms)),
                "eval_max_point_disp_diff_m": float(np.max(disp_norms)),
            })
    return pairs


def configure_matplotlib():
    plt.rcParams.update({
        "font.sans-serif": ["Noto Sans CJK SC", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans",
        "axes.unicode_minus": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "grid.linewidth": 0.6,
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "savefig.dpi": 300,
    })


def save_fig(fig, stem):
    for ext in ("png", "pdf"):
        out_path = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out_path, bbox_inches="tight", dpi=300 if ext == "png" else None)
    plt.close(fig)


def make_figures(y_val, x_val, geometries, base_summaries, cov4_summaries, base_frames, paired_json):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    configure_matplotlib()

    # ------------------------------------------------------------------
    # Figure 1: Trajectory segments + SVD singular values + Rot Hessian
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.4), gridspec_kw={"width_ratios": [1.22, 1.0, 1.05]})
    fig.subplots_adjust(wspace=0.30, top=0.80, bottom=0.16)

    # Panel (a): Reference-frame XY trajectory segments
    ax = axes[0]
    y_rel = y_val - y_val[0]
    ax.plot(y_rel[:50, 0], y_rel[:50, 1], color=COLORS[50], lw=2.6, label="1–50 帧（W50 拟合段）")
    ax.plot(y_rel[49:100, 0], y_rel[49:100, 1], color=COLORS[100], lw=2.6, label="51–100 帧（W100 新增）")
    ax.plot(y_rel[99:150, 0], y_rel[99:150, 1], color=COLORS[150], lw=2.6, label="101–150 帧（W150 新增）")
    ax.plot(y_rel[149:, 0], y_rel[149:, 1], color="#333333", lw=2.0, ls="--", label="151–309 帧（统一评价段）")
    ax.scatter([y_rel[0, 0]], [y_rel[0, 1]], color="#111111", marker="o", s=42, zorder=5, label="起点（第 1 帧）")
    ax.scatter([y_rel[-1, 0]], [y_rel[-1, 1]], color="#CC3333", marker="s", s=42, zorder=5, label="终点（第 309 帧）")

    # Overlay W50 primary direction v1 mapped into reference frame
    q50 = np.array(base_summaries["w50"]["R"])
    v1_est = np.array(geometries["w50"]["principal_axes_rows_est"][0])
    v1_ref = q50 @ v1_est
    # Orient arrow toward frame 50 from frame 1
    if np.dot(v1_ref[:2], y_rel[49, :2] - y_rel[0, :2]) < 0:
        v1_ref = -v1_ref
    center50 = y_rel[:50, :2].mean(axis=0)
    ax.annotate(
        "",
        xy=center50 + 2.8 * v1_ref[:2],
        xytext=center50 - 2.8 * v1_ref[:2],
        arrowprops=dict(arrowstyle="->", color=COLORS[50], lw=1.4, ls="-"),
        zorder=4,
    )
    ax.text(
        center50[0] + 3.1 * v1_ref[0] + 0.6,
        center50[1] + 3.1 * v1_ref[1] + 0.3,
        r"$v_1$ (W50)",
        fontsize=8.5,
        color=COLORS[50],
        fontweight="bold",
        ha="left",
        va="center",
    )
    ax.set_aspect("equal", adjustable="datalim")
    ax.set_xlabel("相对东向/X 位移 (m)")
    ax.set_ylabel("相对北向/Y 位移 (m)")
    ax.set_title("(a) 参考系 XY 轨迹分段与主运动方向")
    ax.legend(loc="best", fontsize=7.6, frameon=True, framealpha=0.92)

    # Panel (b): Singular values across W50, W100, W150
    ax = axes[1]
    x_pos = np.arange(len(WINDOWS))
    width = 0.25
    sv_mat = np.array([geometries[f"w{w}"]["singular_values_est_m"] for w in WINDOWS])
    sv_colors = ["#1f4e79", "#4f81bd", "#9dc3e6"]
    sv_labels = [r"$\sigma_1$（主方向）", r"$\sigma_2$（侧向）", r"$\sigma_3$（法向）"]
    for idx in range(3):
        bars = ax.bar(x_pos + (idx - 1) * width, sv_mat[:, idx], width, color=sv_colors[idx], edgecolor="#333333", linewidth=0.5, label=sv_labels[idx])
        for rect, val in zip(bars, sv_mat[:, idx]):
            ax.text(rect.get_x() + rect.get_width() / 2, val + 0.55, f"{val:.1f}", ha="center", va="bottom", fontsize=7.2)
    ymax_b = sv_mat.max() * 1.24
    for i, w in enumerate(WINDOWS):
        ratio = geometries[f"w{w}"]["s2_over_s1"]
        ax.text(x_pos[i], sv_mat[i, 0] + 3.4, rf"$\sigma_2/\sigma_1={ratio:.3f}$", ha="center", va="bottom", fontsize=7.8, color="#222222",
                bbox=dict(boxstyle="round,pad=0.18", fc="#f4f6f9", ec="#cccccc", lw=0.6))
    ax.set_ylim(0, ymax_b)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"W{w}\n(1–{w} 帧)" for w in WINDOWS])
    ax.set_ylabel("去中心位置奇异值 (m)")
    ax.set_title("(b) 拟合段位置矩阵奇异值分布")
    ax.legend(loc="upper left", fontsize=7.8, frameon=True, framealpha=0.92)

    # Panel (c): Rotational Gauss-Newton Hessian eigenvalues (log scale)
    ax = axes[2]
    h_mat = np.array([
        [
            geometries[f"w{w}"]["rot_hessian_eigs_m2"]["v1_primary_axis"],
            geometries[f"w{w}"]["rot_hessian_eigs_m2"]["v2_lateral_axis"],
            geometries[f"w{w}"]["rot_hessian_eigs_m2"]["v3_normal_axis"],
        ]
        for w in WINDOWS
    ])
    h_colors = ["#c0392b", "#e67e22", "#2e86ab"]
    h_labels = [
        r"绕 $v_1$: $\sigma_2^2+\sigma_3^2$",
        r"绕 $v_2$: $\sigma_1^2+\sigma_3^2$",
        r"绕 $v_3$: $\sigma_1^2+\sigma_2^2$",
    ]
    for idx in range(3):
        bars = ax.bar(x_pos + (idx - 1) * width, h_mat[:, idx], width, color=h_colors[idx], edgecolor="#333333", linewidth=0.5, label=h_labels[idx])
        for rect, val in zip(bars, h_mat[:, idx]):
            ax.text(rect.get_x() + rect.get_width() / 2, val * 1.15, f"{val:.1f}" if val < 100 else f"{val:.0f}",
                    ha="center", va="bottom", fontsize=6.9)
    ax.set_yscale("log")
    ax.set_ylim(max(0.2, h_mat.min() * 0.45), h_mat.max() * 11.0)
    for i, w in enumerate(WINDOWS):
        kappa_rot = geometries[f"w{w}"]["rot_cond_number_sqrt"]
        ax.text(x_pos[i], h_mat[i, 2] * 2.05, rf"$\kappa_{{\mathrm{{rot}}}}={kappa_rot:.1f}$", ha="center", va="bottom", fontsize=7.8,
                color="#7b241c", bbox=dict(boxstyle="round,pad=0.18", fc="#fdf2f2", ec="#e6b0aa", lw=0.6))
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"W{w}\n(1–{w} 帧)" for w in WINDOWS])
    ax.set_ylabel(r"旋转 Hessian 特征值 ($\mathrm{m}^2$，对数轴)")
    ax.set_title("(c) 绕主轴旋转可辨识性与条件数")
    ax.legend(loc="upper left", fontsize=7.5, frameon=True, framealpha=0.92)

    fig.suptitle("图 1　对齐拟合窗口的轨迹几何分布与旋转可辨识性诊断（Oxford Spires 片段，仅离线评价）", fontsize=12.5, fontweight="bold", y=0.95)
    save_fig(fig, "fig01_trajectory_and_geometry")

    # ------------------------------------------------------------------
    # Figure 2: Per-frame error, NEES, LogS on frames 151..309 (n=159)
    # ------------------------------------------------------------------
    ts0 = base_frames[50]["timestamp_s"]
    rel_t = ts0 - ts0[0]
    sqrt_tr = base_frames[50]["sqrt_trace_P_m"]

    fig, axes = plt.subplots(3, 1, figsize=(11.2, 8.6), sharex=True)
    fig.subplots_adjust(hspace=0.22, top=0.90, bottom=0.08, left=0.09, right=0.97)

    # (a) Euclidean error vs predicted scale sqrt(tr(P))
    ax = axes[0]
    for w in WINDOWS:
        ax.plot(rel_t, base_frames[w]["err_m"] * 100.0, color=COLORS[w], lw=1.7, label=f"W{w} 位置误差 (1–{w} 帧冻结对齐)")
    ax.plot(rel_t, sqrt_tr * 100.0, color=COLORS["scale"], lw=1.9, ls="--", label="预测尺度 √tr(P)（非 90% 半径）")
    ax.set_ylabel("位置尺度 / 误差 (cm)")
    ax.set_title("(a) 逐帧三维位置误差与预测误差尺度 √tr(P)（第 151–309 有效帧，n=159）")
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.92)
    ax.set_ylim(bottom=0)

    # (b) Per-frame NEES (log scale)
    ax = axes[1]
    for w in WINDOWS:
        ax.plot(rel_t, base_frames[w]["nees"], color=COLORS[w], lw=1.6, label=f"W{w} NEES")
    chi2_50 = float(chi2.ppf(0.50, 3))
    chi2_90 = float(chi2.ppf(0.90, 3))
    ax.axhline(chi2_50, color="#444444", ls=":", lw=1.3, label=rf"理想 $\chi_3^2$ 中位数 ({chi2_50:.3f})")
    ax.axhline(chi2_90, color="#B22222", ls="--", lw=1.3, label=rf"90% 阈值 $\chi_3^2(0.90)$ ({chi2_90:.3f})")
    ax.set_yscale("log")
    ax.set_ylim(1.4, 3.8e4)
    ax.set_ylabel("NEES（无量纲，对数轴）")
    ax.set_title("(b) 逐帧归一化估计误差平方（NEES）")
    ax.legend(loc="upper left", ncol=3, frameon=True, framealpha=0.94, fontsize=8.0)

    # (c) Per-frame Gaussian LogS (nats)
    ax = axes[2]
    for w in WINDOWS:
        ax.plot(rel_t, base_frames[w]["logS_nats"], color=COLORS[w], lw=1.6, label=f"W{w} LogS")
    ax.axhline(0.0, color="#666666", ls=":", lw=1.0)
    ax.set_ylabel("Gaussian LogS (nats)")
    ax.set_xlabel(f"相对评价起始时间 (s)（起始 Unix 时间戳 {ts0[0]:.3f} s，对应第 151 有效帧）")
    ax.set_title("(c) 逐帧高斯负对数评分 LogS（越低越好；含协方差行列式惩罚）")
    ax.legend(loc="upper left", ncol=3, frameon=True, framealpha=0.92)

    fig.suptitle("图 2　不同冻结对齐窗口在相同评价时间戳（第 151–309 帧）下的逐帧表现", fontsize=12.5, fontweight="bold", y=0.96)
    save_fig(fig, "fig02_per_frame_error_nees_logs")

    # ------------------------------------------------------------------
    # Figure 3: 2x2 Summary metrics, cov x4 check, and paired.json ref
    # ------------------------------------------------------------------
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 8.6))
    fig.subplots_adjust(wspace=0.28, hspace=0.38, top=0.89, bottom=0.09)
    x_pos = np.arange(len(WINDOWS))
    bw = 0.36

    # (a) RMSE vs predicted RMS scale
    ax = axes[0, 0]
    rmse_cm = [base_summaries[f"w{w}"]["rmse_m"] * 100.0 for w in WINDOWS]
    pred_cm = [base_summaries[f"w{w}"]["predicted_rms_m"] * 100.0 for w in WINDOWS]
    b1 = ax.bar(x_pos - bw / 2, rmse_cm, bw, color="#0072B2", edgecolor="#222222", lw=0.6, label="实际位置 RMSE")
    b2 = ax.bar(x_pos + bw / 2, pred_cm, bw, color="#E69F00", edgecolor="#222222", lw=0.6, label="预测 RMS 尺度 √mean[tr(P)]")
    for rect, val in zip(b1, rmse_cm):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.08, f"{val:.3f}", ha="center", va="bottom", fontsize=8.0)
    for rect, val in zip(b2, pred_cm):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 0.08, f"{val:.3f}", ha="center", va="bottom", fontsize=8.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"W{w}\n(n=159)" for w in WINDOWS])
    ax.set_ylabel("尺度 / 误差 (cm)")
    ax.set_ylim(0, max(rmse_cm) * 1.28)
    ax.set_title("(a) 实际位置 RMSE 与预测误差尺度（第 151–309 帧）")
    ax.legend(loc="upper right", fontsize=8.2, frameon=True)

    # (b) Median NEES and k: Cov x1 vs Cov x4 (log scale)
    ax = axes[0, 1]
    nees1 = [base_summaries[f"w{w}"]["nees_median"] for w in WINDOWS]
    nees4 = [cov4_summaries[f"w{w}"]["nees_median"] for w in WINDOWS]
    k1 = [base_summaries[f"w{w}"]["k"] for w in WINDOWS]
    k4 = [cov4_summaries[f"w{w}"]["k"] for w in WINDOWS]
    w4 = 0.19
    bars_n1 = ax.bar(x_pos - 1.5 * w4, nees1, w4, color="#0072B2", edgecolor="#222222", lw=0.5, label="NEES 中位数 (Cov×1)")
    bars_n4 = ax.bar(x_pos - 0.5 * w4, nees4, w4, color="#56B4E9", edgecolor="#222222", lw=0.5, label="NEES 中位数 (Cov×4)")
    bars_k1 = ax.bar(x_pos + 0.5 * w4, k1, w4, color="#D55E00", edgecolor="#222222", lw=0.5, label="膨胀因子 k (Cov×1)")
    bars_k4 = ax.bar(x_pos + 1.5 * w4, k4, w4, color="#F0E442", edgecolor="#222222", lw=0.5, label="膨胀因子 k (Cov×4)")
    for grp in (bars_n1, bars_n4, bars_k1, bars_k4):
        for rect in grp:
            val = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2, val * 1.15, f"{val:.1f}", ha="center", va="bottom", fontsize=6.9, rotation=0)
    ax.axhline(chi2_50, color="#444444", ls=":", lw=1.2, label=f"理想 NEES 中位数 ({chi2_50:.3f})")
    ax.axhline(1.0, color="#009E73", ls="--", lw=1.1, label="理想 k = 1.0")
    ax.set_yscale("log")
    ax.set_ylim(0.5, max(nees1) * 28.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"W{w}\n(n=159)" for w in WINDOWS])
    ax.set_ylabel("指标值（对数轴）")
    ax.set_title("(b) NEES 中位数与膨胀因子 k（Cov×4 核查为 1/4）")
    ax.legend(loc="upper center", ncol=2, fontsize=7.2, frameon=True, framealpha=0.94)

    # (c) Mean LogS and 90% coverage: Cov x1 vs Cov x4
    ax = axes[1, 0]
    bw_c = 0.40
    logs1 = [base_summaries[f"w{w}"]["mean_LogS_nats"] for w in WINDOWS]
    logs4 = [cov4_summaries[f"w{w}"]["mean_LogS_nats"] for w in WINDOWS]
    cov1 = [base_summaries[f"w{w}"]["coverage90"] * 100.0 for w in WINDOWS]
    cov4 = [cov4_summaries[f"w{w}"]["coverage90"] * 100.0 for w in WINDOWS]
    bl1 = ax.bar(x_pos - bw_c / 2, logs1, bw_c, color="#009E73", edgecolor="#222222", lw=0.6, label="平均 LogS (Cov×1)")
    bl4 = ax.bar(x_pos + bw_c / 2, logs4, bw_c, color="#CC79A7", edgecolor="#222222", lw=0.6, label="平均 LogS (Cov×4)")
    for rect, val, cv in zip(bl1, logs1, cov1):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 10, f"{val:.1f}\n(覆盖 {cv:.1f}%)", ha="center", va="bottom", fontsize=7.0)
    for rect, val, cv in zip(bl4, logs4, cov4):
        ax.text(rect.get_x() + rect.get_width() / 2, val + 10, f"{val:.1f}\n(覆盖 {cv:.1f}%)", ha="center", va="bottom", fontsize=7.0)
    ax.set_xticks(x_pos)
    ax.set_xticklabels([f"W{w}\n(n=159)" for w in WINDOWS])
    ax.set_ylabel("平均 Gaussian LogS (nats，越低越好)")
    ax.set_ylim(0, max(logs1) * 1.30)
    ax.set_title("(c) 平均 LogS 与 90% 覆盖率（标称目标 90.0%）")
    ax.legend(loc="upper right", fontsize=8.0, frameon=True)

    # (d) Paired reference from run01.py (paired.json, frames 101..309, n=209)
    ax = axes[1, 1]
    res_p = paired_json["results"]
    keys = ["position_all", "position_prefix100", "pose_log_all", "pose_log_prefix100"]
    labels = ["纯位置\n全段对齐", "纯位置\n前100帧冻结", "位姿对数\n全段对齐", "位姿对数\n前100帧冻结"]
    xp = np.arange(len(keys))
    p_k = [res_p[k]["k"] for k in keys]
    p_logs = [res_p[k]["mean_LogS_nats"] for k in keys]
    bp = ax.bar(xp, p_logs, 0.56, color=["#56B4E9", "#0072B2", "#E69F00", "#D55E00"], edgecolor="#222222", lw=0.6)
    for rect, lv, kv, k_name in zip(bp, p_logs, p_k, keys):
        cv = res_p[k_name]["cov90"] * 100.0
        ax.text(rect.get_x() + rect.get_width() / 2, lv + 5, f"LogS={lv:.1f}\nk={kv:.1f}, 覆盖 {cv:.1f}%",
                ha="center", va="bottom", fontsize=7.2)
    ax.set_xticks(xp)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_ylabel("平均 Gaussian LogS (nats)")
    ax.set_ylim(0, max(p_logs) * 1.32)
    ax.set_title("(d) 基线 paired.json 对照（第 101–309 帧，n=209，勿与左图混同）")

    fig.suptitle("图 3　汇总指标对比、离线协方差 ×4 缩放核查与基线对齐口径对照", fontsize=12.5, fontweight="bold", y=0.96)
    save_fig(fig, "fig03_summary_metrics_and_sensitivity")


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions. Remove -O and unset PYTHONOPTIMIZE.")

    OUT.mkdir(exist_ok=True)
    FIG_DIR.mkdir(exist_ok=True)
    sha256_verified = verify_sha256()

    sys.path.insert(0, str(ROOT / "06_experiments"))
    import score_fixture as sc

    est, ref, p, t, r = sc.read_inputs()
    s, u = est[:, 0], ref[:, 0]
    j = np.searchsorted(u, s)
    assert np.all((j > 0) & (j < len(u)))
    k_idx = np.where(s - u[j - 1] <= u[j] - s, j - 1, j)
    gap = np.abs(u[k_idx] - s)
    use = gap <= MAX_GAP_S

    dropped = [
        {"row_1based": int(i + 1), "timestamp_s": float(s[i]), "gap_ms": float(gap[i] * 1000.0)}
        for i in np.flatnonzero(~use)
    ]

    s_val = s[use]
    gap_val = gap[use]
    y_val = ref[k_idx[use], 1:4]
    rot_val = Rotation.from_quat(est[use, 4:8]).as_matrix()
    # p_WL = p_WI + R_WI t_IL (right perturbation of IMU pose)
    x_val = est[use, 1:4] + rot_val @ t
    p_val = p[use]
    # Translational rows of Ad(T_IL^-1), preserving lever arm & pos-att cross terms
    g = np.hstack([r.T, sc.skew(-r.T @ t) @ r.T])

    assert len(s_val) > EVAL_START, "Insufficient valid frames for evaluation"

    # 1. Geometry & degeneracy diagnostics for each fitting window
    geometries = {}
    for w in WINDOWS:
        geometries[f"w{w}"] = analyze_window_geometry(x_val[:w], y_val[:w], s_val[:w], w)

    # 2. Main unified evaluation on valid frames 151..N (cov_factor = 1.0)
    base_summaries = {}
    base_frames = {}
    transforms = {}
    for w in WINDOWS:
        summary, pf, q, b = evaluate_frozen_window(
            sc, x_val, y_val, rot_val, p_val, s_val, gap_val, r, g,
            fit_count=w, eval_start=EVAL_START, cov_factor=1.0
        )
        base_summaries[f"w{w}"] = summary
        base_frames[w] = pf
        transforms[w] = (q, b)

    # Assert exact identical evaluation timestamps and predicted error scales across all 3 windows
    ts_ref = base_frames[WINDOWS[0]]["timestamp_s"]
    scale_ref = base_frames[WINDOWS[0]]["sqrt_trace_P_m"]
    for w in WINDOWS[1:]:
        np.testing.assert_array_equal(ts_ref, base_frames[w]["timestamp_s"])
        np.testing.assert_array_equal(scale_ref, base_frames[w]["sqrt_trace_P_m"])

    pairwise_transform_diffs = compare_transforms(transforms, geometries, x_val[EVAL_START:])

    # 3. Extra check (a): Offline covariance x4 invariance & scaling check
    cov4_summaries = {}
    cov4_frames = {}
    cov4_checks = {}
    for w in WINDOWS:
        s1 = base_summaries[f"w{w}"]
        f1 = base_frames[w]
        s4, f4, q4, b4 = evaluate_frozen_window(
            sc, x_val, y_val, rot_val, p_val, s_val, gap_val, r, g,
            fit_count=w, eval_start=EVAL_START, cov_factor=4.0
        )
        np.testing.assert_allclose(q4, transforms[w][0], rtol=0, atol=1e-15)
        np.testing.assert_allclose(b4, transforms[w][1], rtol=0, atol=1e-15)
        np.testing.assert_allclose(s4["rmse_m"], s1["rmse_m"], rtol=0, atol=1e-15)
        np.testing.assert_allclose(s4["predicted_rms_m"], 2.0 * s1["predicted_rms_m"], rtol=1e-12, atol=0)
        np.testing.assert_allclose(f4["sqrt_trace_P_m"], 2.0 * f1["sqrt_trace_P_m"], rtol=1e-12, atol=0)
        np.testing.assert_allclose(f4["nees"], f1["nees"] / 4.0, rtol=1e-12, atol=0)
        np.testing.assert_allclose(s4["nees_median"], s1["nees_median"] / 4.0, rtol=1e-12, atol=0)
        np.testing.assert_allclose(s4["nees_mean"], s1["nees_mean"] / 4.0, rtol=1e-12, atol=0)
        np.testing.assert_allclose(s4["k"], s1["k"] / 4.0, rtol=1e-12, atol=0)
        expected_delta_logs = 0.5 * (-0.75 * f1["nees"] + 3.0 * np.log(4.0))
        np.testing.assert_allclose(f4["logS_nats"] - f1["logS_nats"], expected_delta_logs, rtol=1e-11, atol=1e-11)

        cov4_summaries[f"w{w}"] = s4
        cov4_frames[w] = f4
        cov4_checks[f"w{w}"] = {
            "rmse_abs_diff_m": float(abs(s4["rmse_m"] - s1["rmse_m"])),
            "predicted_rms_ratio": float(s4["predicted_rms_m"] / s1["predicted_rms_m"]),
            "nees_max_abs_diff_vs_quarter": float(np.max(np.abs(f4["nees"] - f1["nees"] / 4.0))),
            "nees_median_ratio": float(s4["nees_median"] / s1["nees_median"]),
            "k_ratio": float(s4["k"] / s1["k"]),
            "logS_identity_max_abs_diff_nats": float(
                np.max(np.abs((f4["logS_nats"] - f1["logS_nats"]) - expected_delta_logs))
            ),
        }

    # 4. Extra check (b): Cross-validate fit=100, eval_start=100 against paired.json & paired.csv
    paired_json = json.loads((OUT / "paired.json").read_text(encoding="utf-8"))
    ref_p100 = paired_json["results"]["position_prefix100"]
    cv_sum, cv_pf, cv_q, cv_b = evaluate_frozen_window(
        sc, x_val, y_val, rot_val, p_val, s_val, gap_val, r, g,
        fit_count=100, eval_start=100, cov_factor=1.0
    )
    assert cv_sum["n_eval"] == ref_p100["n"]
    assert cv_sum["hits90"] == ref_p100["hits90"]
    cv_scalar_diffs = {
        "rmse_m": float(abs(cv_sum["rmse_m"] - ref_p100["rmse_m"])),
        "predicted_rms_m": float(abs(cv_sum["predicted_rms_m"] - paired_json["predicted_rms_m"])),
        "nees_median": float(abs(cv_sum["nees_median"] - ref_p100["median_nees"])),
        "k": float(abs(cv_sum["k"] - ref_p100["k"])),
        "coverage90": float(abs(cv_sum["coverage90"] - ref_p100["cov90"])),
        "mean_LogS_nats": float(abs(cv_sum["mean_LogS_nats"] - ref_p100["mean_LogS_nats"])),
        "R_max_abs": float(np.max(np.abs(cv_q - np.array(ref_p100["R"])))),
        "t_m_max_abs": float(np.max(np.abs(cv_b - np.array(ref_p100["t_m"])))),
    }
    for key, val in cv_scalar_diffs.items():
        assert val <= 1e-11, f"Cross-validation scalar mismatch on {key}: {val}"

    with (OUT / "paired.csv").open("r", encoding="utf-8", newline="") as f:
        rows_csv = list(csv.DictReader(f))
    csv_stamp = np.array([float(row["stamp_s"]) for row in rows_csv])
    csv_sigma = np.array([float(row["sqrt_trace_P_m"]) for row in rows_csv])
    csv_err = np.array([float(row["position_prefix100_err_m"]) for row in rows_csv])
    csv_nees = np.array([float(row["position_prefix100_nees"]) for row in rows_csv])
    csv_logs = np.array([float(row["position_prefix100_logS_nats"]) for row in rows_csv])

    np.testing.assert_allclose(cv_pf["timestamp_s"], csv_stamp, rtol=0, atol=1e-11)
    np.testing.assert_allclose(cv_pf["sqrt_trace_P_m"], csv_sigma, rtol=1e-11, atol=1e-11)
    np.testing.assert_allclose(cv_pf["err_m"], csv_err, rtol=1e-11, atol=1e-11)
    np.testing.assert_allclose(cv_pf["nees"], csv_nees, rtol=1e-11, atol=1e-11)
    np.testing.assert_allclose(cv_pf["logS_nats"], csv_logs, rtol=1e-11, atol=1e-11)
    cv_array_diffs = {
        "stamp_s_max_abs": float(np.max(np.abs(cv_pf["timestamp_s"] - csv_stamp))),
        "sqrt_trace_P_m_max_abs": float(np.max(np.abs(cv_pf["sqrt_trace_P_m"] - csv_sigma))),
        "err_m_max_abs": float(np.max(np.abs(cv_pf["err_m"] - csv_err))),
        "nees_max_abs": float(np.max(np.abs(cv_pf["nees"] - csv_nees))),
        "logS_nats_max_abs": float(np.max(np.abs(cv_pf["logS_nats"] - csv_logs))),
    }

    # 5. Write JSON summary
    result = {
        "scope": (
            "Offline alignment-window sensitivity analysis on saved FAST-LIO2 outputs "
            "(Oxford Spires 2024-03-18-christ-church-03 excerpt). Not a sensor replay or filter modification."
        ),
        "selection_policy": (
            "Pre-specified windows W50, W100, W150 evaluated on identical valid frames 151..N. "
            "No window is selected based on evaluation score."
        ),
        "runtime": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "matplotlib": matplotlib.__version__,
        },
        "data_integrity": {
            "sha256sum_files_verified": len(sha256_verified),
            "total_estimate_rows": int(len(est)),
            "total_reference_rows": int(len(ref)),
            "max_gap_ms": MAX_GAP_S * 1000.0,
            "n_valid_matched": int(use.sum()),
            "dropped_over_10ms": dropped,
            "unified_eval_frame_range_1based": [EVAL_START + 1, int(use.sum())],
            "unified_eval_count": int(len(ts_ref)),
            "unified_eval_timestamps_identical": True,
            "chi2_3_median_ref": float(chi2.ppf(0.50, 3)),
            "chi2_3_90pct_ref": float(chi2.ppf(0.90, 3)),
        },
        "window_geometry": geometries,
        "pairwise_transform_differences": pairwise_transform_diffs,
        "evaluation_cov_x1": base_summaries,
        "evaluation_cov_x4": cov4_summaries,
        "extra_checks": {
            "cov_x4_verification": cov4_checks,
            "paired_json_prefix100_cross_validation": {
                "passed": True,
                "eval_frame_range_1based": [101, int(use.sum())],
                "n_eval": int(cv_sum["n_eval"]),
                "scalar_max_abs_diffs": cv_scalar_diffs,
                "csv_array_max_abs_diffs": cv_array_diffs,
                "summary": cv_sum,
            },
        },
        "input_sha256": sha256_verified,
    }
    (OUT / "alignment_windows_summary.json").write_text(
        json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )

    # 6. Write tidy summary CSV
    summary_fields = [
        "window", "cov_factor", "fit_count", "n_eval",
        "eval_start_frame_1based", "eval_end_frame_1based",
        "time_span_s", "path_length_m", "net_displacement_m", "straightness_ratio",
        "est_span_x_m", "est_span_y_m", "est_span_z_m",
        "sigma1_m", "sigma2_m", "sigma3_m", "s2_over_s1", "s3_over_s1",
        "rot_hess_v1_m2", "rot_hess_v2_m2", "rot_hess_v3_m2", "rot_cond_number_sqrt",
        "rmse_m", "median_error_m", "mean_error_m", "p95_error_m", "max_error_m",
        "predicted_rms_m", "predicted_scale_median_m",
        "nees_mean", "nees_median", "nees_p95", "k",
        "hits90", "coverage90", "mean_LogS_nats", "median_LogS_nats",
        "fit_in_sample_rmse_m", "fit_in_sample_median_error_m", "gap_p95_ms",
    ]
    with (OUT / "alignment_windows_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=summary_fields)
        wr.writeheader()
        for src_name, src_dict in (("cov_x1", base_summaries), ("cov_x4", cov4_summaries)):
            for w in WINDOWS:
                wk = f"w{w}"
                sm = src_dict[wk]
                gm = geometries[wk]
                wr.writerow({
                    "window": f"W{w}",
                    "cov_factor": sm["cov_factor"],
                    "fit_count": w,
                    "n_eval": sm["n_eval"],
                    "eval_start_frame_1based": sm["eval_start_frame_1based"],
                    "eval_end_frame_1based": sm["eval_end_frame_1based"],
                    "time_span_s": gm["time_span_s"],
                    "path_length_m": gm["path_length_m"],
                    "net_displacement_m": gm["net_displacement_m"],
                    "straightness_ratio": gm["straightness_ratio"],
                    "est_span_x_m": gm["est_lidar_span_xyz_m"][0],
                    "est_span_y_m": gm["est_lidar_span_xyz_m"][1],
                    "est_span_z_m": gm["est_lidar_span_xyz_m"][2],
                    "sigma1_m": gm["singular_values_est_m"][0],
                    "sigma2_m": gm["singular_values_est_m"][1],
                    "sigma3_m": gm["singular_values_est_m"][2],
                    "s2_over_s1": gm["s2_over_s1"],
                    "s3_over_s1": gm["s3_over_s1"],
                    "rot_hess_v1_m2": gm["rot_hessian_eigs_m2"]["v1_primary_axis"],
                    "rot_hess_v2_m2": gm["rot_hessian_eigs_m2"]["v2_lateral_axis"],
                    "rot_hess_v3_m2": gm["rot_hessian_eigs_m2"]["v3_normal_axis"],
                    "rot_cond_number_sqrt": gm["rot_cond_number_sqrt"],
                    "rmse_m": sm["rmse_m"],
                    "median_error_m": sm["median_error_m"],
                    "mean_error_m": sm["mean_error_m"],
                    "p95_error_m": sm["p95_error_m"],
                    "max_error_m": sm["max_error_m"],
                    "predicted_rms_m": sm["predicted_rms_m"],
                    "predicted_scale_median_m": sm["predicted_scale_median_m"],
                    "nees_mean": sm["nees_mean"],
                    "nees_median": sm["nees_median"],
                    "nees_p95": sm["nees_p95"],
                    "k": sm["k"],
                    "hits90": sm["hits90"],
                    "coverage90": sm["coverage90"],
                    "mean_LogS_nats": sm["mean_LogS_nats"],
                    "median_LogS_nats": sm["median_LogS_nats"],
                    "fit_in_sample_rmse_m": sm["fit_in_sample_rmse_m"],
                    "fit_in_sample_median_error_m": sm["fit_in_sample_median_error_m"],
                    "gap_p95_ms": sm["gap_p95_ms"],
                })

    # 7. Write per-frame CSV (valid frames 151..N)
    cols = {
        "valid_frame_1based": np.arange(EVAL_START + 1, int(use.sum()) + 1),
        "timestamp_s": ts_ref,
        "rel_time_s": ts_ref - ts_ref[0],
        "gap_ms": base_frames[WINDOWS[0]]["gap_ms"],
        "sqrt_trace_P_m": scale_ref,
        "cov4_sqrt_trace_P_m": cov4_frames[WINDOWS[0]]["sqrt_trace_P_m"],
    }
    for w in WINDOWS:
        pfx = f"w{w}"
        f1 = base_frames[w]
        f4 = cov4_frames[w]
        cols[f"{pfx}_err_m"] = f1["err_m"]
        cols[f"{pfx}_err_x_m"] = f1["err_xyz_m"][:, 0]
        cols[f"{pfx}_err_y_m"] = f1["err_xyz_m"][:, 1]
        cols[f"{pfx}_err_z_m"] = f1["err_xyz_m"][:, 2]
        cols[f"{pfx}_nees"] = f1["nees"]
        cols[f"{pfx}_logS_nats"] = f1["logS_nats"]
        cols[f"{pfx}_hit90"] = f1["hit90"]
        cols[f"{pfx}_cov4_nees"] = f4["nees"]
        cols[f"{pfx}_cov4_logS_nats"] = f4["logS_nats"]
        cols[f"{pfx}_cov4_hit90"] = f4["hit90"]

    with (OUT / "alignment_windows_per_frame.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.writer(f)
        wr.writerow(list(cols.keys()))
        wr.writerows(zip(*cols.values()))

    # 8. Generate figures
    make_figures(y_val, x_val, geometries, base_summaries, cov4_summaries, base_frames, paired_json)

    print("=== ALIGNMENT_WINDOWS_OK ===")
    print(f"Matched valid frames: {int(use.sum())} / {len(est)} (dropped: {dropped})")
    print(f"Unified evaluation segment: valid frames {EVAL_START + 1}..{int(use.sum())} (n={len(ts_ref)})")
    print("\n--- Window Geometry ---")
    for w in WINDOWS:
        gm = geometries[f"w{w}"]
        sv = gm["singular_values_est_m"]
        print(
            f"W{w:3d}: dt={gm['time_span_s']:.3f}s, path={gm['path_length_m']:.3f}m, "
            f"net={gm['net_displacement_m']:.3f}m, straight={gm['straightness_ratio']:.4f}, "
            f"sv=[{sv[0]:.3f}, {sv[1]:.3f}, {sv[2]:.3f}], s2/s1={gm['s2_over_s1']:.4f}, "
            f"s3/s1={gm['s3_over_s1']:.4f}, rot_cond={gm['rot_cond_number_sqrt']:.2f}"
        )
    print("\n--- Evaluation (Frames 151..309, Pure 3D LiDAR-origin position) ---")
    for label, d in (("Cov x1", base_summaries), ("Cov x4", cov4_summaries)):
        print(f"[{label}]")
        for w in WINDOWS:
            sm = d[f"w{w}"]
            print(
                f"  W{w:3d}: n={sm['n_eval']}, RMSE={sm['rmse_m']*100:.3f}cm, "
                f"pred_RMS={sm['predicted_rms_m']*100:.3f}cm, med_NEES={sm['nees_median']:.3f}, "
                f"k={sm['k']:.3f}, hits90={sm['hits90']}/{sm['n_eval']} ({sm['coverage90']*100:.2f}%), "
                f"mean_LogS={sm['mean_LogS_nats']:.3f} nats"
            )
    print("\n--- Extra Verification ---")
    print("Cov x4 checks:", json.dumps(cov4_checks, indent=2))
    print("paired.json prefix100 cross-val scalars:", json.dumps(cv_scalar_diffs, indent=2))
    print("paired.csv prefix100 cross-val arrays:", json.dumps(cv_array_diffs, indent=2))
    print("Pairwise transform diffs:", json.dumps(pairwise_transform_diffs, indent=2))


if __name__ == "__main__":
    main()
