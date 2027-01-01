#!/usr/bin/env python3
"""Comprehensive audit, reconciliation, evaluation, and restart comparison for exp02b1.

Uses Python stdlib (csv, json, hashlib, pathlib) + NumPy + SciPy only (no pandas).
Run with assertions enabled (NO -O):
    <venv>/bin/python -B evaluate_exp02b1.py
"""
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation, Slerp
from scipy.stats import chi2

WORK = Path(__file__).resolve().parent
INPUTS = WORK / "inputs"
CFG_DIR = WORK / "config"
RUNS_DIR = WORK / "runs"
OUT_DIR = WORK / "eval_out"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def skew(v):
    x, y, z = v
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]], dtype=float)


def adjoint_inv(T_IX):
    """Ad(inv(T_IX)) in tangent order [translation, rotation] for right perturbations."""
    R = T_IX[:3, :3]
    t = T_IX[:3, 3]
    Rt = R.T
    Ad = np.zeros((6, 6), dtype=float)
    Ad[:3, :3] = Rt
    Ad[:3, 3:] = skew(-Rt @ t) @ Rt
    Ad[3:, 3:] = Rt
    return Ad


def kabsch(x, y):
    """Proper rigid alignment (det=+1, no scale): y ≈ x @ Q.T + b."""
    assert len(x) >= 3 and x.shape == y.shape
    xc, yc = x.mean(axis=0), y.mean(axis=0)
    U, _, Vt = np.linalg.svd((y - yc).T @ (x - xc))
    Q = U @ np.diag([1.0, 1.0, np.sign(np.linalg.det(U @ Vt))]) @ Vt
    assert np.isclose(np.linalg.det(Q), 1.0, atol=1e-12)
    return Q, yc - Q @ xc


def log_translation(body_error, relrot):
    """Inverse SO(3) left Jacobian applied to body-frame translation residual (smfeval convention)."""
    phi = Rotation.from_matrix(relrot).as_rotvec()
    theta = np.linalg.norm(phi, axis=1)
    coeff = 1.0 / 12.0 + theta ** 2 / 720.0
    mask = theta > 1.0e-4
    h = theta[mask] / 2.0
    coeff[mask] = (1.0 - h / np.tan(h)) / (4.0 * h * h)
    w = np.cross(phi, body_error)
    return body_error - 0.5 * w + coeff[:, None] * np.cross(phi, w)


def compute_metrics(e, cov):
    L = np.linalg.cholesky(cov)
    z = np.linalg.solve(L, e[..., None])[..., 0]
    d = np.sum(z * z, axis=1)
    logdet = 2.0 * np.sum(np.log(np.diagonal(L, axis1=1, axis2=2)), axis=1)
    logs = 0.5 * (d + logdet + 3.0 * np.log(2.0 * np.pi))
    err = np.linalg.norm(e, axis=1)
    pred_rms_m = float(np.sqrt(np.mean(np.trace(cov, axis1=1, axis2=2))))
    thr90 = float(chi2.ppf(0.90, 3))
    hits90 = int(np.sum(d <= thr90))
    return dict(
        rmse_mm=float(1000.0 * np.sqrt(np.mean(err * err))),
        median_err_mm=float(1000.0 * np.median(err)),
        pred_rms_mm=float(1000.0 * pred_rms_m),
        nees_median=float(np.median(d)),
        nees_mean=float(np.mean(d)),
        k=float(np.median(d) / chi2.ppf(0.50, 3)),
        hits90=hits90,
        denom90=int(len(d)),
        coverage90=float(hits90 / len(d)),
        mean_LogS_nats=float(np.mean(logs)),
    ), err, d, logs


def quantiles_dict(arr):
    arr = np.asarray(arr, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) == 0:
        return {}
    return dict(
        n=int(len(arr)),
        min=float(arr.min()),
        p5=float(np.percentile(arr, 5)),
        p50=float(np.percentile(arr, 50)),
        p95=float(np.percentile(arr, 95)),
        p99=float(np.percentile(arr, 99)),
        max=float(arr.max()),
    )


def read_csv_rows(path: Path):
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv_rows(path: Path, fieldnames, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=fieldnames)
        wr.writeheader()
        wr.writerows(rows)


def col_float(rows, key):
    out = np.empty(len(rows), dtype=float)
    for i, r in enumerate(rows):
        s = r[key].strip()
        out[i] = float(s) if s != "" else np.nan
    return out


def col_int(rows, key):
    return np.array([int(r[key]) for r in rows], dtype=np.int64)


def load_square(path: Path):
    header_lines = []
    data_lines = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("#"):
            header_lines.append(ln)
        elif ln.strip():
            data_lines.append(ln)
    required = {
        "#%FORMAT SQUARE/0.4",
        "#%REPRESENTATION gaussian",
        "#%POSE_FRAME world",
        "#%BODY_FRAME imu",
        "#%GAUGE_FREEDOM position_orientation",
        "#%TIMESTAMP_UNIT seconds",
        "#%ALGORITHM fast_lio2",
        "#%TANGENT_CONVENTION right_perturbation",
        "#%TANGENT_ORDER translation_rotation",
    }
    assert required.issubset(set(header_lines)), set(header_lines)
    arr = np.loadtxt(data_lines)
    assert arr.shape[1] == 29 and np.all(np.isfinite(arr))
    assert np.all(np.diff(arr[:, 0]) > 0)
    P = np.zeros((len(arr), 6, 6), dtype=float)
    i, j = np.tril_indices(6)
    P[:, i, j] = P[:, j, i] = arr[:, 8:]
    return header_lines, arr, P


def load_run(run_id: str):
    rdir = RUNS_DIR / run_id
    meta = json.loads((rdir / "replay_meta.json").read_text(encoding="utf-8"))
    telem_rows = read_csv_rows(rdir / "telemetry.csv")
    bo_rows = read_csv_rows(rdir / "belief_odom.csv")
    sq_hdr, sq_arr, P_sq = load_square(rdir / "traj.SQUARE")
    assert len(bo_rows) == len(sq_arr), (len(bo_rows), len(sq_arr))

    b_cols = [f"belief_c{i}{j}" for i in range(6) for j in range(6)]
    o_cols = [f"odom_c{i}{j}" for i in range(6) for j in range(6)]
    P_b = np.column_stack([col_float(bo_rows, c) for c in b_cols]).reshape(-1, 6, 6)
    P_o = np.column_stack([col_float(bo_rows, c) for c in o_cols]).reshape(-1, 6, 6)
    stamp_ns = col_int(bo_rows, "stamp_ns")
    stamp_s = col_float(bo_rows, "stamp_s")
    pos = np.column_stack([col_float(bo_rows, c) for c in ("tx", "ty", "tz")])
    quat = np.column_stack([col_float(bo_rows, c) for c in ("qx", "qy", "qz", "qw")])
    odom_pose_diff = col_float(bo_rows, "odom_pose_max_abs_diff")
    return dict(
        run_id=run_id, meta=meta, telem_rows=telem_rows, bo_rows=bo_rows,
        sq_hdr=sq_hdr, sq_arr=sq_arr, P_sq=P_sq,
        P_b=P_b, P_o=P_o, stamp_ns=stamp_ns, stamp_s=stamp_s,
        pos=pos, quat=quat,
        odom_pose_max_abs_diff=float(odom_pose_diff.max()),
    )


def audit_covariance(run, T_IB, T_IL):
    P_b = run["P_b"]
    P_o = run["P_o"]
    P_sq = run["P_sq"]
    quat = run["quat"]
    pos = run["pos"]
    sq_arr = run["sq_arr"]
    N = len(P_sq)

    # 1. belief_odom vs SQUARE alignment
    max_ts_diff = float(np.max(np.abs(run["stamp_s"] - sq_arr[:, 0])))
    max_pos_diff = float(np.max(np.abs(pos - sq_arr[:, 1:4])))
    max_quat_diff = float(np.max(np.abs(quat - sq_arr[:, 4:8])))
    # At Unix epoch ~1.71e9 s, 1 ULP of IEEE-754 float64 is 2^-22 ≈ 2.384e-7 s.
    # bag_to_square.py uses msg.header.stamp.to_sec() (secs + nsecs*1e-9) vs ns*1e-9 here.
    assert max_ts_diff <= 5e-7 and max_pos_diff <= 1e-12 and max_quat_diff <= 1e-12, (
        max_ts_diff, max_pos_diff, max_quat_diff
    )

    # 2. /Odometry exact pose/timestamp equality and 1-frame lag + [pos,rot]<->[rot,pos] swap
    assert run["odom_pose_max_abs_diff"] == 0.0
    perm = [3, 4, 5, 0, 1, 2]
    mapped = P_b[:, perm][:, :, perm]
    odom_first_max_abs = float(np.max(np.abs(P_o[0])))
    assert odom_first_max_abs == 0.0
    odom_lag_diff = float(np.max(np.abs(P_o[1:] - mapped[:-1])))
    assert odom_lag_diff == 0.0
    odom_curr_diffs = np.max(np.abs(P_o[1:] - mapped[1:]), axis=(1, 2))
    assert np.all(odom_curr_diffs > 0.0)

    # 3. Finiteness, symmetry, positive definiteness
    assert np.isfinite(P_b).all() and np.isfinite(P_sq).all()
    sym_b = float(np.max(np.abs(P_b - P_b.transpose(0, 2, 1))))
    sym_sq = float(np.max(np.abs(P_sq - P_sq.transpose(0, 2, 1))))
    eigs_b6 = np.linalg.eigvalsh(0.5 * (P_b + P_b.transpose(0, 2, 1)))
    eigs_b3 = np.linalg.eigvalsh(0.5 * (P_b[:, :3, :3] + P_b[:, :3, :3].transpose(0, 2, 1)))
    eigs_sq6 = np.linalg.eigvalsh(0.5 * (P_sq + P_sq.transpose(0, 2, 1)))
    eigs_sq3 = np.linalg.eigvalsh(0.5 * (P_sq[:, :3, :3] + P_sq[:, :3, :3].transpose(0, 2, 1)))
    assert eigs_b6.min() > 0.0 and eigs_sq6.min() > 0.0
    np.linalg.cholesky(P_b)
    np.linalg.cholesky(P_sq)

    # 4. Single application of J = diag(R_WI^T, I_3)
    R_WI = Rotation.from_quat(quat).as_matrix()
    J = np.zeros((N, 6, 6), dtype=float)
    J[:, :3, :3] = R_WI.transpose(0, 2, 1)
    J[:, 3:, 3:] = np.eye(3)
    P_sq_re = J @ P_b @ J.transpose(0, 2, 1)
    max_abs_J_check = float(np.max(np.abs(P_sq_re - P_sq)))
    assert max_abs_J_check < 1e-12, max_abs_J_check
    max_abs_skip_J = float(np.max(np.abs(P_b - P_sq)))
    max_abs_double_J = float(np.max(np.abs(J @ P_sq @ J.transpose(0, 2, 1) - P_sq)))
    assert max_abs_skip_J > 1e-9 and max_abs_double_J > 1e-9

    # 5. Independent world-frame Jacobian vs Ad(inv(T_IX)) full 6x6 propagation
    jac_checks = {}
    for name, T_IX in [("base_T_IB", T_IB), ("lidar_T_IL", T_IL)]:
        Ad = adjoint_inv(T_IX)
        t_IX = T_IX[:3, 3]
        R_IX = T_IX[:3, :3]
        P_X = Ad @ P_sq @ Ad.T
        R_WX = R_WI @ R_IX
        C_adj = R_WX @ P_X[:, :3, :3] @ R_WX.transpose(0, 2, 1)
        A_world = np.concatenate((R_WI, -R_WI @ skew(t_IX)), axis=2)
        C_jac_sq = A_world @ P_sq @ A_world.transpose(0, 2, 1)
        I_batch = np.broadcast_to(np.eye(3), (N, 3, 3))
        A_native = np.concatenate((I_batch, -R_WI @ skew(t_IX)), axis=2)
        C_jac_bel = A_native @ P_b @ A_native.transpose(0, 2, 1)
        d_ab = float(np.max(np.abs(C_adj - C_jac_sq)))
        d_ac = float(np.max(np.abs(C_adj - C_jac_bel)))
        assert d_ab < 1e-12 and d_ac < 1e-12, (name, d_ab, d_ac)
        eigs_X = np.linalg.eigvalsh(0.5 * (P_X + P_X.transpose(0, 2, 1)))
        assert eigs_X.min() > 0.0
        cross_norm = float(np.median(np.linalg.norm(P_sq[:, :3, 3:], axis=(1, 2))))
        jac_checks[name] = dict(
            max_abs_adjoint_vs_world_jac_sq=d_ab,
            max_abs_adjoint_vs_native_jac_belief=d_ac,
            min_eig_6x6=float(eigs_X.min()),
            median_pos_rot_cross_fro=cross_norm,
        )

    # 6. Spot check first, middle, last frames
    spot = {}
    for label, idx in [("first", 0), ("mid", N // 2), ("last", N - 1)]:
        spot[label] = dict(
            frame_idx=int(idx),
            stamp_s=float(run["stamp_s"][idx]),
            belief_pos_min_eig=float(eigs_b3[idx].min()),
            belief_6x6_min_eig=float(eigs_b6[idx].min()),
            square_6x6_min_eig=float(eigs_sq6[idx].min()),
            belief_pos_sqrt_tr_mm=float(1000.0 * np.sqrt(np.trace(P_b[idx, :3, :3]))),
            square_pos_sqrt_tr_mm=float(1000.0 * np.sqrt(np.trace(P_sq[idx, :3, :3]))),
            odom_matches_prev_permuted=bool(idx > 0 and np.array_equal(P_o[idx], mapped[idx - 1])),
            odom_is_zero=(bool(np.max(np.abs(P_o[idx])) == 0.0) if idx == 0 else False),
            odom_differs_from_curr_permuted=bool(np.max(np.abs(P_o[idx] - mapped[idx])) > 0.0),
            max_abs_J_diff=float(np.max(np.abs(P_sq_re[idx] - P_sq[idx]))),
        )

    return dict(
        run_id=run["run_id"],
        n_frames=int(N),
        belief_odom_pose_max_abs_diff=run["odom_pose_max_abs_diff"],
        belief_vs_square_max_ts_diff_s=max_ts_diff,
        belief_vs_square_max_pos_diff_m=max_pos_diff,
        belief_vs_square_max_quat_diff=max_quat_diff,
        odom_first_frame_max_abs=odom_first_max_abs,
        odom_lag1_permuted_max_abs_diff=odom_lag_diff,
        odom_curr_permuted_min_max_abs_diff=float(odom_curr_diffs.min()),
        sym_max_abs_belief=sym_b,
        sym_max_abs_square=sym_sq,
        min_eig_belief_6x6=float(eigs_b6.min()),
        min_eig_belief_pos_3x3=float(eigs_b3.min()),
        min_eig_square_6x6=float(eigs_sq6.min()),
        min_eig_square_pos_3x3=float(eigs_sq3.min()),
        single_J_recompute_max_abs_diff=max_abs_J_check,
        skip_J_max_abs_diff=max_abs_skip_J,
        double_J_max_abs_diff=max_abs_double_J,
        jacobian_checks=jac_checks,
        spot_checks=spot,
    )


def match_gt_protocols(t_est, gt_t, gt_p, gt_R):
    """Compute exact matching & bracket diagnostics for all 4 time protocols (no extrapolation)."""
    in_gt = (t_est >= gt_t[0]) & (t_est <= gt_t[-1])
    n = len(t_est)
    nn_gap_ms = np.full(n, np.nan)
    bracket_gap_ms = np.full(n, np.nan)
    nn_idx = np.full(n, -1, dtype=int)
    p_nn = np.full((n, 3), np.nan)
    R_nn = np.full((n, 3, 3), np.nan)
    p_lin = np.full((n, 3), np.nan)
    R_lin = np.full((n, 3, 3), np.nan)

    idx_in = np.where(in_gt)[0]
    t_in = t_est[idx_in]
    right = np.searchsorted(gt_t, t_in, side="left")
    right = np.clip(right, 1, len(gt_t) - 1)
    left = right - 1
    assert np.all((gt_t[left] <= t_in) & (t_in <= gt_t[right]))

    bgap = (gt_t[right] - gt_t[left]) * 1000.0
    d_l = t_in - gt_t[left]
    d_r = gt_t[right] - t_in
    pick = np.where(d_l <= d_r, left, right)
    ngap = np.minimum(d_l, d_r) * 1000.0

    bracket_gap_ms[idx_in] = bgap
    nn_gap_ms[idx_in] = ngap
    nn_idx[idx_in] = pick
    p_nn[idx_in] = gt_p[pick]
    R_nn[idx_in] = gt_R[pick]

    for c in range(3):
        p_lin[idx_in, c] = np.interp(t_in, gt_t, gt_p[:, c])
    slerp = Slerp(gt_t, Rotation.from_matrix(gt_R))
    R_lin[idx_in] = slerp(t_in).as_matrix()

    return dict(
        in_gt=in_gt,
        nn_gap_ms=nn_gap_ms,
        bracket_gap_ms=bracket_gap_ms,
        nn_idx=nn_idx,
        p_nn=p_nn,
        R_nn=R_nn,
        p_lin=p_lin,
        R_lin=R_lin,
        mask_nn_10ms=in_gt & (nn_gap_ms <= 10.0),
        mask_interp_same_10ms=in_gt & (nn_gap_ms <= 10.0),
        mask_interp_reliable_60ms=in_gt & (bracket_gap_ms <= 60.0),
        mask_interp_reliable_105ms=in_gt & (bracket_gap_ms <= 105.0),
    )


def score_slice(est_pos, est_R, P_sq, T_IX, gt_p, gt_R, gt_right_T, align_mask, eval_mask,
                mode_residual="pure_3d_pos"):
    """Align on align_mask (proper rigid Kabsch, no scale) and evaluate on eval_mask."""
    t_IX = T_IX[:3, 3]
    R_IX = T_IX[:3, :3]
    Ad = adjoint_inv(T_IX)
    P_X = Ad @ P_sq @ Ad.T
    x_pos = est_pos + np.einsum("nij,j->ni", est_R, t_IX)
    x_R = est_R @ R_IX
    if gt_right_T is not None:
        y_pos = gt_p + np.einsum("nij,j->ni", gt_R, gt_right_T[:3, 3])
        y_R = gt_R @ gt_right_T[:3, :3]
    else:
        y_pos = gt_p
        y_R = gt_R

    Q, b = kabsch(x_pos[align_mask], y_pos[align_mask])
    delta_w = y_pos[eval_mask] - (x_pos[eval_mask] @ Q.T + b)
    R_WX_al = np.einsum("ij,njk->nik", Q, x_R[eval_mask])
    cov_body = P_X[eval_mask, :3, :3]
    cov_world = R_WX_al @ cov_body @ R_WX_al.transpose(0, 2, 1)

    if mode_residual == "pure_3d_pos":
        e_eval = delta_w
        cov_eval = cov_world
        e_body = np.einsum("nji,nj->ni", R_WX_al, delta_w)
        _, _, d_w, _ = compute_metrics(e_eval, cov_eval)
        _, _, d_b, _ = compute_metrics(e_body, cov_body)
        np.testing.assert_allclose(d_w, d_b, rtol=1e-10, atol=1e-10)
    elif mode_residual == "legacy_se3_log":
        e_body = np.einsum("nji,nj->ni", R_WX_al, delta_w)
        relrot = R_WX_al.transpose(0, 2, 1) @ y_R[eval_mask]
        e_eval = log_translation(e_body, relrot)
        cov_eval = cov_body
    else:
        raise ValueError(mode_residual)

    met, err, d, logs = compute_metrics(e_eval, cov_eval)
    if mode_residual == "legacy_se3_log":
        met["pure_pos_rmse_mm"] = float(1000.0 * np.sqrt(np.mean(np.sum(delta_w * delta_w, axis=1))))
    att_rel = y_R[eval_mask].transpose(0, 2, 1) @ R_WX_al
    att_deg = np.degrees(Rotation.from_matrix(att_rel).magnitude())
    met.update(
        n_align=int(align_mask.sum()),
        n_scored=int(eval_mask.sum()),
        median_att_diff_deg=float(np.median(att_deg)),
        p95_att_diff_deg=float(np.percentile(att_deg, 95)),
        align_Q=Q.tolist(),
        align_b_m=b.tolist(),
    )
    return met, dict(
        err_m=err,
        pure_pos_err_m=np.linalg.norm(delta_w, axis=1),
        pred_sigma_m=np.sqrt(np.trace(cov_eval, axis1=1, axis2=2)),
        nees=d,
        logs=logs,
        att_deg=att_deg,
    )


def build_reconciliation(run, prereg, gt_t, gt_p, gt_R):
    trows = run["telem_rows"]
    meta = run["meta"]
    w_end = prereg["windows"]["warmup_init"]["abs_s"][1]
    a_end = prereg["windows"]["frozen_alignment"]["abs_s"][1]

    status_counts = {str(k): int(v) for k, v in sorted(Counter(r["status"] for r in trows).items())}
    assert int(sum(status_counts.values())) == len(trows) == meta["scans_sent"] == 3123

    pub_rows = [r for r in trows if int(r["published"]) == 1]
    assert len(pub_rows) == len(run["stamp_s"]) == meta["belief_count"] == meta["odom_count"]
    ts_align_diff = float(np.max(np.abs(col_float(pub_rows, "lidar_end_time_s") - run["stamp_s"])))
    assert ts_align_diff < 1e-6, ts_align_diff

    sync_mode_counts = {str(k): int(v) for k, v in sorted(Counter(r["sync_end_mode"] for r in trows).items())}
    ok_rows = [r for r in trows if int(r["updated_ok"]) == 1]
    fail_rows = [r for r in trows if r["status"] == "UPDATE_FAILED_NO_WRITEBACK"]
    not_upd = [r for r in trows if int(r["updated_ok"]) == 0]
    assert all(r["final_eff_pts"].strip() == "" for r in not_upd), "final_eff_pts must be empty when updated_ok==0"
    assert all(r["post_tr_Ppos_m2"].strip() == "" for r in not_upd), "post_tr_Ppos_m2 must be empty when updated_ok==0"

    raw_end_minus_pre_last_ms = (col_float(trows, "raw_scan_end_s") - col_float(trows, "pre_last_pt_t_s")) * 1000.0
    pre_last_minus_lidar_end_ms = (col_float(trows, "pre_last_pt_t_s") - col_float(trows, "lidar_end_time_s")) * 1000.0
    raw_end_minus_raw_tail_ms = (col_float(trows, "raw_scan_end_s") - col_float(trows, "raw_last_pt_t_s")) * 1000.0

    neg_dt_pts = col_int(trows, "neg_dt_clamped_pts")
    ring_oob_pts = col_int(trows, "ring_oob_pts")
    min_raw_dt_us = col_float(trows, "min_raw_dt_us")
    iter_counts = {str(k): int(v) for k, v in sorted(Counter(int(r["iter_count"]) for r in ok_rows).items())}

    t_est = run["stamp_s"]
    m_gt = match_gt_protocols(t_est, gt_t, gt_p, gt_R)
    win_warm = t_est <= w_end
    win_align = (t_est > w_end) & (t_est <= a_end)
    win_eval = t_est > a_end
    assert int(win_warm.sum() + win_align.sum() + win_eval.sum()) == len(t_est)

    def win_stats(wm, label):
        in_gt = wm & m_gt["in_gt"]
        out_gt = wm & (~m_gt["in_gt"])
        nn10 = wm & m_gt["mask_nn_10ms"]
        r60 = wm & m_gt["mask_interp_reliable_60ms"]
        r105 = wm & m_gt["mask_interp_reliable_105ms"]
        return dict(
            window=label,
            published=int(wm.sum()),
            outside_gt=int(out_gt.sum()),
            in_gt=int(in_gt.sum()),
            nn_10ms_matched=int(nn10.sum()),
            nn_10ms_unmatched=int((in_gt & (~nn10)).sum()),
            nn_10ms_in_bracket_gt_60ms=int((nn10 & (m_gt["bracket_gap_ms"] > 60.0)).sum()),
            reliable_60ms_matched=int(r60.sum()),
            reliable_60ms_unmatched_gap_gt_60ms=int((in_gt & (~r60)).sum()),
            reliable_105ms_matched=int(r105.sum()),
            reliable_105ms_unmatched_gap_gt_105ms=int((in_gt & (~r105)).sum()),
        )

    return dict(
        run_id=run["run_id"],
        raw_bag_scans=int(meta["scans_sent"]),
        imu_sent=int(meta["imu_sent"]),
        ack_count=int(meta["ack_count"]),
        telemetry_rows=int(len(trows)),
        status_counts=status_counts,
        published_total=int(len(pub_rows)),
        updated_ok_total=int(len(ok_rows)),
        update_failed_total=int(len(fail_rows)),
        update_failure_rate=float(len(fail_rows) / max(1, len(ok_rows) + len(fail_rows))),
        sync_end_mode_counts=sync_mode_counts,
        neg_dt_clamped_scans=int(np.sum(neg_dt_pts > 0)),
        neg_dt_clamped_pts_total=int(np.sum(neg_dt_pts)),
        min_raw_dt_us_global=float(np.nanmin(min_raw_dt_us)),
        ring_oob_pts_total=int(np.sum(ring_oob_pts)),
        lidar_loopback_cnt_final=int(trows[-1]["lidar_loopback_cnt"]),
        imu_loopback_cnt_final=int(trows[-1]["imu_loopback_cnt"]),
        telem_vs_belief_max_ts_diff_s=ts_align_diff,
        wall_replay_s=float(meta["wall_replay_s"]),
        fastlio_exit_code=int(meta["fastlio_exit_code"]),
        node_latency_ms=quantiles_dict(col_float(ok_rows, "t_total_node_ms")),
        preprocess_ms=quantiles_dict(col_float(trows, "t_preprocess_ms")),
        icp_update_ms=quantiles_dict(col_float(ok_rows, "t_icp_update_ms")),
        solve_H_ms=quantiles_dict(col_float(ok_rows, "t_solve_H_ms")),
        map_inc_ms=quantiles_dict(col_float(ok_rows, "t_map_inc_ms")),
        raw_pts=quantiles_dict(col_float(trows, "raw_pts")),
        pre_surf_pts=quantiles_dict(col_float(trows, "pre_surf_pts")),
        downsampled_pts=quantiles_dict(col_float(ok_rows, "downsampled_pts")),
        final_eff_pts=quantiles_dict(col_float(ok_rows, "final_eff_pts")),
        iter_count_counts=iter_counts,
        converged_rate=float(np.mean(col_int(ok_rows, "converged"))),
        raw_end_minus_pre_last_ms=quantiles_dict(raw_end_minus_pre_last_ms),
        pre_last_minus_lidar_end_ms=quantiles_dict(pre_last_minus_lidar_end_ms),
        raw_end_minus_raw_tail_ms=quantiles_dict(raw_end_minus_raw_tail_ms),
        windows=[
            win_stats(win_warm, "warmup"),
            win_stats(win_align, "align_window"),
            win_stats(win_eval, "eval_window"),
            win_stats(np.ones(len(t_est), dtype=bool), "all_published"),
        ],
    )


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    prereg = json.loads((CFG_DIR / "pre_registration.json").read_text(encoding="utf-8"))
    frames = json.loads((INPUTS / "frames.json").read_text(encoding="utf-8"))
    T_IL = np.array(frames["T_IL"], dtype=float)
    T_IB = np.array(frames["T_IB"], dtype=float)
    T_BL = np.array(frames["T_BL"], dtype=float)
    np.testing.assert_allclose(T_IB @ T_BL, T_IL, atol=1e-14, rtol=0.0)

    gt = np.loadtxt(INPUTS / "gt-tum.txt")
    assert gt.shape == (7969, 8) and np.all(np.diff(gt[:, 0]) > 0)
    gt_t = gt[:, 0]
    gt_p = gt[:, 1:4]
    gt_R = Rotation.from_quat(gt[:, 4:8]).as_matrix()

    run1 = load_run("run1")
    run2 = load_run("run2")

    # 1. Covariance & exporter audits
    cov_audit = dict(
        run1=audit_covariance(run1, T_IB, T_IL),
        run2=audit_covariance(run2, T_IB, T_IL),
    )
    (OUT_DIR / "covariance_audit.json").write_text(json.dumps(cov_audit, indent=2, allow_nan=False) + "\n")

    # 2. Full scan reconciliations
    recon = dict(
        run1=build_reconciliation(run1, prereg, gt_t, gt_p, gt_R),
        run2=build_reconciliation(run2, prereg, gt_t, gt_p, gt_R),
    )
    (OUT_DIR / "reconciliation.json").write_text(json.dumps(recon, indent=2, allow_nan=False) + "\n")

    recon_rows = []
    for rid in ("run1", "run2"):
        r = recon[rid]
        for w in r["windows"]:
            recon_rows.append(dict(
                run_id=rid,
                raw_bag_scans=r["raw_bag_scans"],
                skip_first_scan=r["status_counts"].get("SKIP_FIRST_SCAN", 0),
                skip_imu_init=r["status_counts"].get("SKIP_IMU_INIT", 0),
                skip_map_init=r["status_counts"].get("SKIP_MAP_INIT", 0),
                skip_empty=r["status_counts"].get("SKIP_EMPTY_UNDISTORT", 0),
                skip_few_down=r["status_counts"].get("SKIP_FEW_DOWNSAMPLED", 0),
                update_failed=r["update_failed_total"],
                updated_ok=r["updated_ok_total"],
                **w,
            ))
    write_csv_rows(OUT_DIR / "reconciliation.csv", list(recon_rows[0].keys()), recon_rows)

    # 3. Common timestamps across independent restarts
    common_ns, idx1, idx2 = np.intersect1d(run1["stamp_ns"], run2["stamp_ns"], return_indices=True)
    assert len(common_ns) > 0
    t_common = run1["stamp_s"][idx1]
    t_lidar0 = float(prereg["input_selection"]["t_lidar_first_header_s"])
    w_end = float(prereg["windows"]["warmup_init"]["abs_s"][1])
    a_end = float(prereg["windows"]["frozen_alignment"]["abs_s"][1])

    raw_pos_diff_mm = 1000.0 * np.linalg.norm(run1["pos"][idx1] - run2["pos"][idx2], axis=1)
    R1 = Rotation.from_quat(run1["quat"][idx1]).as_matrix()
    R2 = Rotation.from_quat(run2["quat"][idx2]).as_matrix()
    raw_att_diff_deg = np.degrees(Rotation.from_matrix(R1.transpose(0, 2, 1) @ R2).magnitude())
    tr1 = np.sqrt(np.trace(run1["P_sq"][idx1, :3, :3], axis1=1, axis2=2)) * 1000.0
    tr2 = np.sqrt(np.trace(run2["P_sq"][idx2, :3, :3], axis1=1, axis2=2)) * 1000.0
    sqrt_tr_diff_mm = np.abs(tr1 - tr2)
    sqrt_tr_rel_pct = 100.0 * sqrt_tr_diff_mm / np.maximum(tr1, 1e-12)
    cov_fro_diff = np.linalg.norm(run1["P_sq"][idx1] - run2["P_sq"][idx2], axis=(1, 2))

    tel1_pub = [r for r in run1["telem_rows"] if int(r["published"]) == 1]
    tel2_pub = [r for r in run2["telem_rows"] if int(r["published"]) == 1]
    tel1_c = [tel1_pub[int(i)] for i in idx1]
    tel2_c = [tel2_pub[int(i)] for i in idx2]
    eff1 = col_float(tel1_c, "final_eff_pts")
    eff2 = col_float(tel2_c, "final_eff_pts")
    iter1 = col_float(tel1_c, "iter_count")
    iter2 = col_float(tel2_c, "iter_count")
    nms1 = col_float(tel1_c, "t_total_node_ms")
    nms2 = col_float(tel2_c, "t_total_node_ms")
    eff_diff = eff1 - eff2

    # 4. Time protocols & scoring on COMMON timestamps
    m_gt = match_gt_protocols(t_common, gt_t, gt_p, gt_R)
    gap_audit = dict(
        common_published_n=int(len(common_ns)),
        run1_only_n=int(len(run1["stamp_ns"]) - len(common_ns)),
        run2_only_n=int(len(run2["stamp_ns"]) - len(common_ns)),
        in_gt_n=int(m_gt["in_gt"].sum()),
        outside_gt_n=int((~m_gt["in_gt"]).sum()),
        nn_gap_ms_all_in_gt=quantiles_dict(m_gt["nn_gap_ms"][m_gt["in_gt"]]),
        bracket_gap_ms_all_in_gt=quantiles_dict(m_gt["bracket_gap_ms"][m_gt["in_gt"]]),
        nn_10ms_in_bracket_gt_60ms=int(np.sum(m_gt["mask_nn_10ms"] & (m_gt["bracket_gap_ms"] > 60.0))),
        bracket_gap_60_to_100ms_n=int(np.sum(m_gt["in_gt"] & (m_gt["bracket_gap_ms"] > 60.0) & (m_gt["bracket_gap_ms"] <= 100.0))),
        bracket_gap_gt_100ms_n=int(np.sum(m_gt["in_gt"] & (m_gt["bracket_gap_ms"] > 100.0))),
        bracket_gap_gt_105ms_n=int(np.sum(m_gt["in_gt"] & (m_gt["bracket_gap_ms"] > 105.0))),
        protocols={},
    )

    protocols = [
        ("nn_10ms", m_gt["mask_nn_10ms"], m_gt["p_nn"], m_gt["R_nn"]),
        ("interp_same_10ms", m_gt["mask_interp_same_10ms"], m_gt["p_lin"], m_gt["R_lin"]),
        ("interp_reliable_60ms", m_gt["mask_interp_reliable_60ms"], m_gt["p_lin"], m_gt["R_lin"]),
        ("interp_reliable_105ms_sens", m_gt["mask_interp_reliable_105ms"], m_gt["p_lin"], m_gt["R_lin"]),
    ]

    variants = [
        ("base", "pure_3d_pos", T_IB, None),
        ("lidar_consistent", "pure_3d_pos", T_IL, T_BL),
        ("legacy_se3_log_base", "legacy_se3_log", T_IB, None),
    ]

    summary_rows = []
    primary_meta = {}
    for p_name, p_mask, gt_p_use, gt_R_use in protocols:
        am_froz = p_mask & (t_common > w_end) & (t_common <= a_end)
        em_froz = p_mask & (t_common > a_end)
        am_full = p_mask & (t_common > w_end)
        em_full_all = p_mask & (t_common > w_end)

        t_eval_p = t_common[em_froz]
        gap_audit["protocols"][p_name] = dict(
            n_align_frozen=int(am_froz.sum()),
            n_eval_frozen=int(em_froz.sum()),
            n_full_post_warmup=int(am_full.sum()),
            nn_10ms_eval_in_bracket_gt_60ms=(int(np.sum(em_froz & (m_gt["bracket_gap_ms"] > 60.0))) if p_name in ("nn_10ms", "interp_same_10ms") else 0),
            eval_covered_span_s=float(t_eval_p[-1] - t_eval_p[0]) if len(t_eval_p) > 1 else 0.0,
            eval_nn_gap_ms=quantiles_dict(m_gt["nn_gap_ms"][em_froz]),
            eval_bracket_gap_ms=quantiles_dict(m_gt["bracket_gap_ms"][em_froz]),
        )

        al_modes = [
            ("frozen_5_65s", am_froz, em_froz),
            ("full_fit_eval_same_65_end", am_full, em_froz),
            ("full_fit_eval_full_5_end", am_full, em_full_all),
        ]
        for v_name, v_res, T_IX, gt_right_T in variants:
            for al_name, am, em in al_modes:
                if v_name == "legacy_se3_log_base" and p_name == "interp_reliable_105ms_sens":
                    continue
                for rid, run, idx_r, R_r, eff_r, iter_r, nms_r in [
                    ("run1", run1, idx1, R1, eff1, iter1, nms1),
                    ("run2", run2, idx2, R2, eff2, iter2, nms2),
                ]:
                    met, pf = score_slice(
                        run["pos"][idx_r], R_r, run["P_sq"][idx_r], T_IX,
                        gt_p_use, gt_R_use, gt_right_T, am, em, mode_residual=v_res,
                    )
                    row = dict(
                        protocol=p_name,
                        origin_residual=v_name,
                        alignment=al_name,
                        run_id=rid,
                        node_latency_p50_ms=recon[rid]["node_latency_ms"]["p50"],
                        node_latency_p95_ms=recon[rid]["node_latency_ms"]["p95"],
                        wall_replay_s=recon[rid]["wall_replay_s"],
                        update_failure_rate=recon[rid]["update_failure_rate"],
                        **{k: v for k, v in met.items() if k not in ("align_Q", "align_b_m")},
                    )
                    summary_rows.append(row)

                    if v_name == "base" and al_name == "frozen_5_65s" and p_name == "interp_reliable_60ms":
                        pf_rows = []
                        sel_idx = np.where(em)[0]
                        for k_i, g_i in enumerate(sel_idx):
                            pf_rows.append(dict(
                                stamp_ns=int(common_ns[g_i]),
                                stamp_s=f"{t_common[g_i]:.9f}",
                                t_rel_s=f"{t_common[g_i] - t_lidar0:.6f}",
                                pos_err_mm=f"{pf['err_m'][k_i] * 1000.0:.9f}",
                                pred_sigma_mm=f"{pf['pred_sigma_m'][k_i] * 1000.0:.9f}",
                                nees=f"{pf['nees'][k_i]:.9f}",
                                logs_nats=f"{pf['logs'][k_i]:.9f}",
                                att_diff_deg=f"{pf['att_deg'][k_i]:.9f}",
                                bracket_gap_ms=f"{m_gt['bracket_gap_ms'][g_i]:.6f}",
                                nn_gap_ms=f"{m_gt['nn_gap_ms'][g_i]:.6f}",
                                final_eff_pts=("" if np.isnan(eff_r[g_i]) else int(eff_r[g_i])),
                                iter_count=int(iter_r[g_i]),
                                t_total_node_ms=f"{nms_r[g_i]:.6f}",
                            ))
                        write_csv_rows(OUT_DIR / f"{rid}_scored_base_eval.csv", list(pf_rows[0].keys()), pf_rows)
                        primary_meta[rid] = met

    # Collect union of fieldnames preserving order
    sum_fields = []
    for r in summary_rows:
        for k in r.keys():
            if k not in sum_fields:
                sum_fields.append(k)
    write_csv_rows(OUT_DIR / "summary_tables.csv", sum_fields, summary_rows)

    # 5. Restart comparison
    prim_r1 = {r["protocol"]: r for r in summary_rows if r["origin_residual"] == "base" and r["alignment"] == "frozen_5_65s" and r["run_id"] == "run1"}
    prim_r2 = {r["protocol"]: r for r in summary_rows if r["origin_residual"] == "base" and r["alignment"] == "frozen_5_65s" and r["run_id"] == "run2"}
    metric_deltas = {}
    for p_name in prim_r1:
        metric_deltas[p_name] = {
            col: float(prim_r2[p_name][col] - prim_r1[p_name][col])
            for col in ("rmse_mm", "median_err_mm", "pred_rms_mm", "nees_median", "k", "coverage90", "mean_LogS_nats", "median_att_diff_deg")
        }

    restart_cmp = dict(
        common_published_n=int(len(common_ns)),
        run1_only_n=int(len(run1["stamp_ns"]) - len(common_ns)),
        run2_only_n=int(len(run2["stamp_ns"]) - len(common_ns)),
        raw_pos_diff_mm=quantiles_dict(raw_pos_diff_mm),
        raw_att_diff_deg=quantiles_dict(raw_att_diff_deg),
        sqrt_tr_Ppos_diff_mm=quantiles_dict(sqrt_tr_diff_mm),
        sqrt_tr_Ppos_rel_pct=quantiles_dict(sqrt_tr_rel_pct),
        cov_6x6_fro_diff=quantiles_dict(cov_fro_diff),
        final_eff_pts_abs_diff=quantiles_dict(np.abs(eff_diff)),
        exact_bitwise_equal_pose=bool(raw_pos_diff_mm.max() == 0.0 and raw_att_diff_deg.max() == 0.0),
        exact_bitwise_equal_cov=bool(cov_fro_diff.max() == 0.0),
        primary_base_frozen_metric_deltas_r2_minus_r1=metric_deltas,
        wall_replay_s=dict(run1=recon["run1"]["wall_replay_s"], run2=recon["run2"]["wall_replay_s"]),
        node_latency_p50_ms=dict(run1=recon["run1"]["node_latency_ms"]["p50"], run2=recon["run2"]["node_latency_ms"]["p50"]),
        node_latency_p95_ms=dict(run1=recon["run1"]["node_latency_ms"]["p95"], run2=recon["run2"]["node_latency_ms"]["p95"]),
    )
    (OUT_DIR / "restart_comparison.json").write_text(json.dumps(restart_cmp, indent=2, allow_nan=False) + "\n")

    rd_rows = []
    for i in range(len(common_ns)):
        rd_rows.append(dict(
            t_rel_s=f"{t_common[i] - t_lidar0:.6f}",
            raw_pos_diff_mm=f"{raw_pos_diff_mm[i]:.9f}",
            raw_att_diff_deg=f"{raw_att_diff_deg[i]:.9f}",
            sqrt_tr_diff_mm=f"{sqrt_tr_diff_mm[i]:.9f}",
            eff_pts_run1=("" if np.isnan(eff1[i]) else int(eff1[i])),
            eff_pts_run2=("" if np.isnan(eff2[i]) else int(eff2[i])),
            iter_run1=int(iter1[i]),
            iter_run2=int(iter2[i]),
            node_ms_run1=f"{nms1[i]:.6f}",
            node_ms_run2=f"{nms2[i]:.6f}",
        ))
    write_csv_rows(OUT_DIR / "restart_diff_timeseries.csv", list(rd_rows[0].keys()), rd_rows)

    p_m_60 = m_gt["mask_interp_reliable_60ms"]
    x1_b = run1["pos"][idx1] + np.einsum("nij,j->ni", R1, T_IB[:3, 3])
    x2_b = run2["pos"][idx2] + np.einsum("nij,j->ni", R2, T_IB[:3, 3])
    Q1 = np.array(primary_meta["run1"]["align_Q"])
    b1 = np.array(primary_meta["run1"]["align_b_m"])
    Q2 = np.array(primary_meta["run2"]["align_Q"])
    b2 = np.array(primary_meta["run2"]["align_b_m"])
    x1_al = x1_b @ Q1.T + b1
    x2_al = x2_b @ Q2.T + b2
    traj_rows = []
    for i in np.where(p_m_60)[0]:
        traj_rows.append(dict(
            t_rel_s=f"{t_common[i] - t_lidar0:.6f}",
            gt_x=f"{m_gt['p_lin'][i, 0]:.9f}", gt_y=f"{m_gt['p_lin'][i, 1]:.9f}", gt_z=f"{m_gt['p_lin'][i, 2]:.9f}",
            r1_x=f"{x1_al[i, 0]:.9f}", r1_y=f"{x1_al[i, 1]:.9f}", r1_z=f"{x1_al[i, 2]:.9f}",
            r2_x=f"{x2_al[i, 0]:.9f}", r2_y=f"{x2_al[i, 1]:.9f}", r2_z=f"{x2_al[i, 2]:.9f}",
        ))
    write_csv_rows(OUT_DIR / "aligned_traj_base_60ms.csv", list(traj_rows[0].keys()), traj_rows)

    summary = dict(
        sequence="2024-03-18-christ-church-03",
        pre_registration_sha256=sha256_file(CFG_DIR / "pre_registration.json"),
        official_gt_accuracy_caveat=(
            "Oxford Spires official ground-truth nominal accuracy is ~1-2 cm; "
            "it cannot be treated as independent per-axis noise variance and is NOT used to tune k."
        ),
        primary_spec=prereg["primary_evaluation_spec"],
        windows=prereg["windows"],
        gap_audit=gap_audit,
        summary_rows=summary_rows,
        covariance_audit_summary=dict(
            run1_single_J_max_abs=cov_audit["run1"]["single_J_recompute_max_abs_diff"],
            run2_single_J_max_abs=cov_audit["run2"]["single_J_recompute_max_abs_diff"],
            run1_odom_lag1_max_abs=cov_audit["run1"]["odom_lag1_permuted_max_abs_diff"],
            run2_odom_lag1_max_abs=cov_audit["run2"]["odom_lag1_permuted_max_abs_diff"],
            run1_base_jac_max_abs=cov_audit["run1"]["jacobian_checks"]["base_T_IB"]["max_abs_adjoint_vs_world_jac_sq"],
            run2_base_jac_max_abs=cov_audit["run2"]["jacobian_checks"]["base_T_IB"]["max_abs_adjoint_vs_world_jac_sq"],
            run1_lidar_jac_max_abs=cov_audit["run1"]["jacobian_checks"]["lidar_T_IL"]["max_abs_adjoint_vs_world_jac_sq"],
            run2_lidar_jac_max_abs=cov_audit["run2"]["jacobian_checks"]["lidar_T_IL"]["max_abs_adjoint_vs_world_jac_sq"],
        ),
    )
    (OUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")

    print("=== EVAL COMPLETE ===")
    for r in summary_rows:
        if r["origin_residual"] == "base" and r["alignment"] == "frozen_5_65s":
            print(f"{r['protocol']:26s} {r['run_id']} al={r['n_align']:4d} sc={r['n_scored']:4d} "
                  f"rmse={r['rmse_mm']:6.2f}mm pred={r['pred_rms_mm']:5.2f}mm "
                  f"nees50={r['nees_median']:7.2f} k={r['k']:6.2f} "
                  f"cov90={r['hits90']:4d}/{r['denom90']:4d} ({r['coverage90']:.3f}) "
                  f"LogS={r['mean_LogS_nats']:7.2f}")
    print("\nRestart raw pos diff (mm):", restart_cmp["raw_pos_diff_mm"])
    print("Restart exact bitwise pose/cov:", restart_cmp["exact_bitwise_equal_pose"], restart_cmp["exact_bitwise_equal_cov"])
    print("nn_10ms frames in bracket >60ms:", gap_audit["nn_10ms_in_bracket_gt_60ms"])


if __name__ == "__main__":
    main()
