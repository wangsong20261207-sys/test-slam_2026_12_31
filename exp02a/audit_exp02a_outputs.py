"""Independent post-hoc audit of exp02a Docker smoke & covariance export outputs.

Usage:
    <python_with_numpy> -B audit_exp02a_outputs.py <smoke_run_dir> <out_json>

Scope:
    Reads exported artifacts from a completed `run02a.sh smoke` directory
    (s301_stride4_common0.{csv,json,log}, basis_check.json, image.txt, status.txt,
    replay_ldd.txt, container.log) and independently verifies:
      1. Timestamp monotonicity, continuity, and initial skipped frames.
      2. Full 6x6 /Belief and 3x3 position-block finiteness, symmetry, PD & eigenvalues.
      3. Exact 1-frame lag and [pos, rot] <-> [rot, pos] swap of legacy /Odometry vs /Belief.
      4. Stationary position RMSE vs predicted RMS sqrt(mean[tr(Ppos)]).
      5. Basis conversion math (`bag_to_square.py::native_to_right_perturbation`) on both
         check_basis.py's synthetic matrix (including cross-covariance changes) and actual
         first/last /Belief covariances from the smoke run.
"""
import ast
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

WORK = Path(__file__).resolve().parent
CONVERTER = WORK / "upstream/smfeval/exporters/fast_lio2/bag_to_square.py"
EXPECTED_CONVERTER_SHA256 = "35243146607920feefc96e76aeded7021d043089c2b3f43e013c5d0fb39d078e"


def load_native_converter():
    digest = hashlib.sha256(CONVERTER.read_bytes()).hexdigest()
    assert digest == EXPECTED_CONVERTER_SHA256, f"Unexpected converter hash: {digest}"
    tree = ast.parse(CONVERTER.read_text(encoding="utf-8"))
    funcs = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "native_to_right_perturbation"]
    assert len(funcs) == 1
    env = {"np": np}
    exec(compile(ast.Module(body=funcs, type_ignores=[]), str(CONVERTER), "exec"), env)
    return env["native_to_right_perturbation"], digest


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    if len(sys.argv) != 3:
        raise SystemExit("Usage: audit_exp02a_outputs.py <smoke_run_dir> <out_json>")

    smoke_dir = Path(sys.argv[1]).resolve()
    out_json = Path(sys.argv[2]).resolve()

    static_dir = smoke_dir / "static"
    csv_path = static_dir / "s301_stride4_common0.csv"
    js_path = static_dir / "s301_stride4_common0.json"
    log_path = static_dir / "s301_stride4_common0.log"
    basis_path = smoke_dir / "basis_check.json"
    image_txt = (smoke_dir / "image.txt").read_text(encoding="utf-8").strip()
    status_txt = (smoke_dir / "status.txt").read_text(encoding="utf-8").strip()
    ldd_txt = (smoke_dir / "replay_ldd.txt").read_text(encoding="utf-8")
    container_log = (smoke_dir / "container.log").read_text(encoding="utf-8")

    smoke_js = json.loads(js_path.read_text(encoding="utf-8"))
    basis_js = json.loads(basis_path.read_text(encoding="utf-8"))
    node_log = log_path.read_text(encoding="utf-8", errors="replace")

    # Load per-frame CSV
    with csv_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    n = len(rows)
    assert n == smoke_js["frames_paired"]

    stamps = np.array([int(r["stamp_ns"]) for r in rows], dtype=np.int64)
    pos = np.array([[float(r["x_m"]), float(r["y_m"]), float(r["z_m"])] for r in rows], dtype=np.float64)
    sigma_csv = np.array([float(r["sqrt_trace_Ppos_m"]) for r in rows], dtype=np.float64)
    b = np.array([[float(r[f"belief_{i}{j}"]) for i in range(6) for j in range(6)] for r in rows], dtype=np.float64).reshape(n, 6, 6)
    o = np.array([[float(r[f"odom_{i}{j}"]) for i in range(6) for j in range(6)] for r in rows], dtype=np.float64).reshape(n, 6, 6)

    # 1. Timestamp continuity (expect 100 ms = 100,000,000 ns)
    dts = np.diff(stamps)
    expected_dt_ns = 100_000_000
    assert np.all(dts > 0), "Timestamps must be strictly increasing"
    max_dt_err_ns = int(np.max(np.abs(dts - expected_dt_ns)))
    assert max_dt_err_ns < 100
    first_sent_end_ns = 1_000_000_000_000 + 95_000_000
    last_sent_end_ns = 1_000_000_000_000 + (smoke_js["frames_sent"] - 1) * expected_dt_ns + 95_000_000
    initial_frames_skipped = int(round((stamps[0] - first_sent_end_ns) / expected_dt_ns))
    trailing_frames_missing = int(round((last_sent_end_ns - stamps[-1]) / expected_dt_ns))
    assert initial_frames_skipped + n + trailing_frames_missing == smoke_js["frames_sent"]

    # 2. Finiteness, symmetry, positive definiteness (full 6x6 and 3x3 position block)
    assert np.isfinite(pos).all() and np.isfinite(b).all() and np.isfinite(o).all()
    b_asym_6 = np.abs(b - b.transpose(0, 2, 1))
    b_sym_6 = 0.5 * (b + b.transpose(0, 2, 1))
    eigs_6 = np.linalg.eigvalsh(b_sym_6)
    np.linalg.cholesky(b_sym_6)  # asserts PD for every frame (6x6 symmetrized)
    raw_6x6_chol_ok = True
    try:
        np.linalg.cholesky(b)
    except np.linalg.LinAlgError:
        raw_6x6_chol_ok = False

    b_pos = b[:, :3, :3]
    b_rot = b[:, 3:, 3:]
    b_asym_3 = np.abs(b_pos - b_pos.transpose(0, 2, 1))
    b_sym_3 = 0.5 * (b_pos + b_pos.transpose(0, 2, 1))
    eigs_3 = np.linalg.eigvalsh(b_sym_3)
    np.linalg.cholesky(b_sym_3)
    raw_3x3_chol_ok = True
    try:
        np.linalg.cholesky(b_pos)
    except np.linalg.LinAlgError:
        raw_3x3_chol_ok = False

    sqrt_tr_pos = np.sqrt(np.trace(b_pos, axis1=1, axis2=2))
    np.testing.assert_allclose(sqrt_tr_pos, sigma_csv, rtol=1e-12, atol=1e-15)

    # 3. Stationary position error vs predicted RMS
    err_norm = np.linalg.norm(pos, axis=1)
    all_rmse_m = float(np.sqrt(np.mean(err_norm**2)))
    all_pred_rms_m = float(np.sqrt(np.mean(np.trace(b_pos, axis1=1, axis2=2))))
    sel = slice(-30, None)
    last30_rmse_m = float(np.sqrt(np.mean(err_norm[sel]**2)))
    last30_pred_rms_m = float(np.sqrt(np.mean(np.trace(b_pos[sel], axis1=1, axis2=2))))
    np.testing.assert_allclose(last30_rmse_m, smoke_js["last_30_rmse_m"], rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(last30_pred_rms_m, smoke_js["last_30_rms_sigma_m"], rtol=1e-12, atol=1e-15)

    # 4. Exact 1-frame lag and [pos, rot] <-> [rot, pos] permutation audit
    perm = [3, 4, 5, 0, 1, 2]
    b_perm = b[:, perm][:, :, perm]
    odom0_max_abs = float(np.max(np.abs(o[0])))
    assert odom0_max_abs == 0.0
    max_vs_prev_perm = float(np.max(np.abs(o[1:] - b_perm[:-1])))
    assert max_vs_prev_perm == 0.0
    per_frame_vs_curr_perm = np.max(np.abs(o[1:] - b_perm[1:]), axis=(1, 2))
    assert np.all(per_frame_vs_curr_perm > 0.0)
    # Verify block ordering: odom[:3,:3] == prev belief[3:,3:], odom[3:,3:] == prev belief[:3,:3]
    np.testing.assert_array_equal(o[1:, :3, :3], b[:-1, 3:, 3:])
    np.testing.assert_array_equal(o[1:, 3:, 3:], b[:-1, :3, :3])
    np.testing.assert_array_equal(o[1:, :3, 3:], b[:-1, 3:, :3])
    np.testing.assert_array_equal(o[1:, 3:, :3], b[:-1, :3, 3:])

    # 5. Basis conversion audit using exact bag_to_square.py function
    convert, conv_sha = load_native_converter()
    L = np.diag([0.01, 0.03, 0.07, 0.04, 0.05, 0.08])
    L[1, 0] = 0.012
    L[3, 1] = 0.015
    L[4, 0] = -0.006
    P_syn = L @ L.T
    q = np.sqrt(0.5)
    P_syn_conv = convert([0.0, 0.0, q, q], P_syn.ravel())
    # Explicit J = diag(R_WI^T, I_3) for yaw +90 deg:
    R_WI = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    J = np.eye(6)
    J[:3, :3] = R_WI.T
    P_syn_explicit = J @ P_syn @ J.T
    np.testing.assert_allclose(P_syn_conv, P_syn_explicit, rtol=1e-12, atol=1e-15)
    P_syn_inv = convert([0.0, 0.0, -q, q], P_syn_conv)
    np.testing.assert_allclose(P_syn_inv, P_syn, rtol=0, atol=1e-15)

    # Also verify on actual smoke /Belief first and last frames
    smoke_conv_checks = {}
    for label, idx in (("first_paired_frame", 0), ("last_paired_frame", n - 1)):
        pf = b_sym_6[idx]
        p_id = convert([0.0, 0.0, 0.0, 1.0], pf)
        p_90 = convert([0.0, 0.0, q, q], pf)
        np.testing.assert_allclose(p_id, pf, rtol=0, atol=1e-15)
        np.linalg.cholesky(p_90)
        np.testing.assert_allclose(np.trace(p_90[:3, :3]), np.trace(pf[:3, :3]), rtol=1e-12, atol=1e-18)
        np.testing.assert_allclose(p_90[3:, 3:], pf[3:, 3:], rtol=0, atol=1e-18)
        p_back = convert([0.0, 0.0, -q, q], p_90)
        np.testing.assert_allclose(p_back, pf, rtol=0, atol=1e-15)
        smoke_conv_checks[label] = {
            "stamp_ns": int(stamps[idx]),
            "trace_pos_m2": float(np.trace(pf[:3, :3])),
            "trace_pos_after_yaw90_m2": float(np.trace(p_90[:3, :3])),
            "max_abs_pos_block_change_yaw90": float(np.max(np.abs(p_90[:3, :3] - pf[:3, :3]))),
            "max_abs_cross_block_change_yaw90": float(np.max(np.abs(p_90[:3, 3:] - pf[:3, 3:]))),
            "max_abs_rot_block_change_yaw90": float(np.max(np.abs(p_90[3:, 3:] - pf[3:, 3:]))),
            "max_abs_inverse_err": float(np.max(np.abs(p_back - pf))),
            "cholesky_pd_after_yaw90": True,
        }

    # Check markers in logs
    markers = {
        "ROS_PROBE_OK": "ROS_PROBE_OK" in container_log,
        "BASIS_CHECK_OK": "BASIS_CHECK_OK" in container_log,
        "REPLAY_BUILD_OK": "REPLAY_BUILD_OK" in container_log,
        "02_SYNTHETIC_SMOKE_OK": "02_SYNTHETIC_SMOKE_OK" in container_log,
        "ldd_has_not_found": "not found" in ldd_txt,
        "node_log_imu_initial_done": "IMU Initial Done" in node_log,
        "node_log_no_effective_points_count": node_log.count("No Effective Points"),
        "node_log_skip_scan_count": node_log.count("skip this scan"),
    }

    summary = {
        "scope": "Docker FAST-LIO2 build + 48-frame synthetic 3-plane static smoke + covariance export audit. NO real rosbag replay.",
        "docker": {
            "image_info": image_txt,
            "container_status": status_txt,
            "binary_sha256": smoke_js["binary_sha256"],
            "fastlio_mapping_exit_code": smoke_js["exit_code"],
            "exit_note": "ros_static.py sends SIGINT (exit code -2 on POSIX) after waiting for final scan timestamp; check exit_code verbatim.",
        },
        "markers": markers,
        "basis_check_docker": basis_js,
        "timing_and_continuity": {
            "frames_sent": int(smoke_js["frames_sent"]),
            "frames_paired": int(n),
            "initial_frames_skipped": initial_frames_skipped,
            "trailing_frames_missing": trailing_frames_missing,
            "first_sent_end_ns": int(first_sent_end_ns),
            "last_sent_end_ns": int(last_sent_end_ns),
            "first_paired_stamp_ns": int(stamps[0]),
            "last_paired_stamp_ns": int(stamps[-1]),
            "dt_min_ns": int(dts.min()),
            "dt_max_ns": int(dts.max()),
            "dt_mean_ns": float(dts.mean()),
            "max_abs_dt_err_vs_100ms_ns": max_dt_err_ns,
            "strictly_increasing": True,
            "midstream_drops": 0,
        },
        "covariance_quality_belief": {
            "all_finite": True,
            "raw_6x6_cholesky_pd": raw_6x6_chol_ok,
            "symmetrized_6x6_cholesky_pd": True,
            "max_asymmetry_6x6": float(np.max(b_asym_6)),
            "min_eig_6x6": float(np.min(eigs_6)),
            "max_eig_6x6": float(np.max(eigs_6)),
            "raw_3x3_pos_cholesky_pd": raw_3x3_chol_ok,
            "symmetrized_3x3_pos_cholesky_pd": True,
            "max_asymmetry_3x3_pos": float(np.max(b_asym_3)),
            "min_eig_3x3_pos": float(np.min(eigs_3)),
            "max_eig_3x3_pos": float(np.max(eigs_3)),
            "sqrt_trace_Ppos_first_mm": float(sqrt_tr_pos[0] * 1000.0),
            "sqrt_trace_Ppos_last_mm": float(sqrt_tr_pos[-1] * 1000.0),
            "sqrt_trace_Ppos_min_mm": float(np.min(sqrt_tr_pos) * 1000.0),
            "sqrt_trace_Ppos_max_mm": float(np.max(sqrt_tr_pos) * 1000.0),
            "first_frame_pos_diag_m2": np.diag(b_pos[0]).tolist(),
            "first_frame_rot_diag_rad2": np.diag(b_rot[0]).tolist(),
            "last_frame_pos_diag_m2": np.diag(b_pos[-1]).tolist(),
            "last_frame_rot_diag_rad2": np.diag(b_rot[-1]).tolist(),
        },
        "stationary_position_stats": {
            "all_frames_n": int(n),
            "all_frames_rmse_mm": float(all_rmse_m * 1000.0),
            "all_frames_max_err_mm": float(np.max(err_norm) * 1000.0),
            "all_frames_pred_rms_mm": float(all_pred_rms_m * 1000.0),
            "last_30_rmse_mm": float(last30_rmse_m * 1000.0),
            "last_30_pred_rms_mm": float(last30_pred_rms_m * 1000.0),
            "last_30_rmse_over_pred_rms": float(last30_rmse_m / last30_pred_rms_m),
        },
        "odometry_lag_and_swap_audit": {
            "frame0_odom_max_abs": odom0_max_abs,
            "frame0_belief_trace_pos_m2": float(np.trace(b_pos[0])),
            "frames_checked_for_prev_perm": int(n - 1),
            "max_abs_odom_vs_prev_permuted_belief": max_vs_prev_perm,
            "frames_matching_prev_permuted_exact": int(n - 1),
            "frames_differing_from_curr_permuted": int(np.sum(per_frame_vs_curr_perm > 0.0)),
            "curr_permuted_diff_min": float(np.min(per_frame_vs_curr_perm)),
            "curr_permuted_diff_median": float(np.median(per_frame_vs_curr_perm)),
            "curr_permuted_diff_max": float(np.max(per_frame_vs_curr_perm)),
            "permutation_applied": "odom[i,j] == prev_belief[perm[i], perm[j]], perm=[3,4,5,0,1,2]",
        },
        "basis_conversion_audit": {
            "converter_sha256": conv_sha,
            "synthetic_matrix_yaw90": {
                "P_pp_before": P_syn[:3, :3].tolist(),
                "P_pp_after": P_syn_conv[:3, :3].tolist(),
                "P_pr_before": P_syn[:3, 3:].tolist(),
                "P_pr_after": P_syn_conv[:3, 3:].tolist(),
                "P_rr_before": P_syn[3:, 3:].tolist(),
                "P_rr_after": P_syn_conv[3:, 3:].tolist(),
                "max_abs_pos_block_change": float(np.max(np.abs(P_syn_conv[:3, :3] - P_syn[:3, :3]))),
                "max_abs_cross_block_change": float(np.max(np.abs(P_syn_conv[:3, 3:] - P_syn[:3, 3:]))),
                "max_abs_rot_block_change": float(np.max(np.abs(P_syn_conv[3:, 3:] - P_syn[3:, 3:]))),
                "max_abs_vs_explicit_J_P_JT": float(np.max(np.abs(P_syn_conv - P_syn_explicit))),
                "max_abs_inverse_err": float(np.max(np.abs(P_syn_inv - P_syn))),
            },
            "smoke_belief_yaw90_checks": smoke_conv_checks,
        },
    }

    out_json.write_text(json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "markers": markers,
        "timing_and_continuity": summary["timing_and_continuity"],
        "covariance_quality_belief": {k: v for k, v in summary["covariance_quality_belief"].items() if "diag" not in k},
        "stationary_position_stats": summary["stationary_position_stats"],
        "odometry_lag_and_swap_audit": summary["odometry_lag_and_swap_audit"],
        "fastlio_mapping_exit_code": smoke_js["exit_code"],
    }, indent=2, ensure_ascii=False))
    print("AUDIT_EXP02A_OK")


if __name__ == "__main__":
    main()
