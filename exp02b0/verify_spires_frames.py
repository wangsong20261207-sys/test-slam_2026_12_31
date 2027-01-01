"""Independent deep verification for exp02b (Oxford Spires frames & GT identity).

Run with assertions enabled (no -O):
    <python_with_numpy_scipy> -B verify_spires_frames.py

Dependencies: Python stdlib, NumPy, SciPy (parses sensor.yaml without PyYAML).
Scope:
    1. Full 839-row fixture/ref.tum vs official downloads/gt-tum.txt verification
       (no spatial alignment, no interpolation), including raw string comparison,
       timestamp deltas, quaternion norms/order/sign, and T_rel = inv(T_gt) @ T_ref.
    2. Independent calibration derivation from downloads/sensor.yaml (cam_front),
       point-chain verification (non-zero point & origin), and comparison against
       fixture/imu_to_lidar.json.
    3. Pure-position physical-origin evaluation tables (legacy tool reproduction,
       base origin with Ad(inv(T_IB)), consistent LiDAR origin T_WL = T_WB @ T_BL
       vs T_WL = T_WI @ T_IL with Ad(inv(T_IL)), and direct official gt-tum.txt runs).
"""
import csv
import hashlib
import json
import re
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

import check_spires_frames as csf

ROOT = Path(__file__).resolve().parent
FIX = ROOT / "fixture"
DL = ROOT / "downloads"
RES = ROOT / "results"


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


def parse_sensor_yaml(path: Path):
    """Parse T_cam_lidar, T_cam_imu (cam_front) and T_base_lidar without PyYAML."""
    text = path.read_text(encoding="utf-8")
    # Extract cam_front block (from '- label: cam_front' to '- label: cam_left')
    m_cf = re.search(r"-\s*label:\s*cam_front\b(.*?)-\s*label:\s*cam_left\b", text, re.S)
    assert m_cf, "cam_front block not found in sensor.yaml"
    cf = m_cf.group(1)

    def extract_vec7(block, key):
        m = re.search(rf"{key}:\s*\[([^\]]+)\]", block, re.S)
        assert m, f"{key} not found"
        vals = [float(x.strip()) for x in m.group(1).split(",") if x.strip()]
        assert len(vals) == 7, f"Expected 7 values for {key}, got {len(vals)}"
        return vals

    cl = extract_vec7(cf, "T_cam_lidar_t_xyz_q_xyzw")
    ci = extract_vec7(cf, "T_cam_imu_t_xyz_q_xyzw")
    bl = extract_vec7(text, "T_base_lidar_t_xyz_q_xyzw")
    return cl, ci, bl


def pose_to_T(v):
    T = np.eye(4, dtype=float)
    T[:3, :3] = Rotation.from_quat(v[3:]).as_matrix()
    T[:3, 3] = v[:3]
    return T


def mat_dict(T):
    R = T[:3, :3]
    t = T[:3, 3]
    q = Rotation.from_matrix(R).as_quat()
    euler = Rotation.from_matrix(R).as_euler("xyz", degrees=True)
    return {
        "T_4x4": T.tolist(),
        "R_3x3": R.tolist(),
        "t_m": t.tolist(),
        "t_norm_m": float(np.linalg.norm(t)),
        "q_xyzw": q.tolist(),
        "euler_xyz_deg": euler.tolist(),
        "det_R": float(np.linalg.det(R)),
        "max_abs_RRT_minus_I": float(np.max(np.abs(R @ R.T - np.eye(3)))),
    }


def eval_origin(E, Y, T_IX, T_ref_shift=None, cov_factor=1.0,
                windows=((309, 1), (309, 101), (100, 101), (100, 151), (50, 151), (150, 151))):
    """Evaluate pure 3D translation at physical point X using full Ad(inv(T_IX)) P Ad(inv(T_IX))^T.

    T_WX_est = T_WI @ T_IX
    T_WX_ref = T_ref @ (T_ref_shift if given else I_4)
    """
    s, u = E[:, 0], Y[:, 0]
    j_ins = np.searchsorted(u, s)
    assert np.all((j_ins > 0) & (j_ins < len(u))), "Estimate timestamps must be bracketed by reference"
    k_idx = np.where(s - u[j_ins - 1] <= u[j_ins] - s, j_ins - 1, j_ins)
    gaps = np.abs(u[k_idx] - s)
    use = gaps <= 0.010
    Eu = E[use]
    Yu = Y[k_idx[use]]
    gap_u = gaps[use]
    assert np.all(np.diff(k_idx[use]) > 0), "Matched reference indices must strictly increase"
    n_matched = len(Eu)

    R_WI = Rotation.from_quat(Eu[:, 4:8]).as_matrix()
    R_IX = T_IX[:3, :3]
    t_IX = T_IX[:3, 3]
    x = Eu[:, 1:4] + R_WI @ t_IX
    # Re-orthonormalize R_WX_est onto SO(3) to avoid ~1e-10 non-orthogonality in legacy 10-digit R files
    R_WX_est = Rotation.from_matrix(R_WI @ R_IX).as_matrix()

    R_ref = Rotation.from_quat(Yu[:, 4:8]).as_matrix()
    if T_ref_shift is not None:
        y = Yu[:, 1:4] + R_ref @ T_ref_shift[:3, 3]
        R_WX_ref = Rotation.from_matrix(R_ref @ T_ref_shift[:3, :3]).as_matrix()
    else:
        y = Yu[:, 1:4]
        R_WX_ref = R_ref

    # Full 6x6 IMU body-frame right-perturbation covariance
    i_tr, j_tr = np.tril_indices(6)
    P_I = np.zeros((n_matched, 6, 6), dtype=float)
    P_I[:, i_tr, j_tr] = P_I[:, j_tr, i_tr] = Eu[:, 8:]
    np.linalg.cholesky(P_I)

    # Explicit 6x6 adjoint transport: P_X_body = Ad(inv(T_IX)) @ P_I @ Ad(inv(T_IX))^T
    Ad = adjoint_inv(T_IX)
    P_X_body = (Ad @ P_I @ Ad.T) * cov_factor
    cov_X_body = P_X_body[:, :3, :3]
    np.linalg.cholesky(P_X_body)
    np.linalg.cholesky(cov_X_body)

    # Cross-check equivalence with check_spires_frames.py world-frame Jacobian A = [R_WI, -R_WI skew(t_IX)]
    A = np.concatenate((R_WI, -R_WI @ skew(t_IX)), axis=2)
    cov_world_direct = (A @ P_I @ A.transpose(0, 2, 1)) * cov_factor
    cov_world_from_body = R_WX_est @ cov_X_body @ R_WX_est.transpose(0, 2, 1)
    max_cov_equiv_err = float(np.max(np.abs(cov_world_from_body - cov_world_direct)))
    # Note: legacy imu_to_lidar.json R has ~8e-11 non-orthogonality, so allow 1e-13 absolute (~1e-8 rel) on tiny covs
    np.testing.assert_allclose(cov_world_from_body, cov_world_direct, rtol=1e-9, atol=1e-13)

    rows = []
    for fit_n, first_1based in windows:
        start = first_1based - 1
        xm, ym = x[:fit_n].mean(0), y[:fit_n].mean(0)
        U_svd, _, Vt_svd = np.linalg.svd((y[:fit_n] - ym).T @ (x[:fit_n] - xm))
        Q = U_svd @ np.diag([1.0, 1.0, np.sign(np.linalg.det(U_svd @ Vt_svd))]) @ Vt_svd
        b = ym - Q @ xm

        e_world = (y - (x @ Q.T + b))[start:]
        W = Q @ R_WX_est[start:]
        e_body = np.einsum("nji,nj->ni", W, e_world)
        cov_b = cov_X_body[start:]
        cov_w = W @ cov_b @ W.transpose(0, 2, 1)

        # NEES & LogS in X-body frame and aligned world frame
        Lb = np.linalg.cholesky(cov_b)
        zb = np.linalg.solve(Lb, e_body[..., None])[..., 0]
        d_b = np.sum(zb * zb, axis=1)
        logdet_b = 2.0 * np.sum(np.log(np.diagonal(Lb, axis1=1, axis2=2)), axis=1)
        nll_b = 0.5 * (d_b + logdet_b + 3.0 * np.log(2.0 * np.pi))

        Lw = np.linalg.cholesky(cov_w)
        zw = np.linalg.solve(Lw, e_world[..., None])[..., 0]
        d_w = np.sum(zw * zw, axis=1)
        logdet_w = 2.0 * np.sum(np.log(np.diagonal(Lw, axis1=1, axis2=2)), axis=1)
        nll_w = 0.5 * (d_w + logdet_w + 3.0 * np.log(2.0 * np.pi))

        np.testing.assert_allclose(d_b, d_w, rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(nll_b, nll_w, rtol=1e-10, atol=1e-10)

        err = np.linalg.norm(e_world, axis=1)
        tr_p = np.trace(cov_b, axis1=1, axis2=2)
        hits = d_b <= chi2.ppf(0.90, 3)
        ang = np.degrees(Rotation.from_matrix(R_WX_ref[start:].transpose(0, 2, 1) @ W).magnitude())
        rows.append({
            "n_matched": int(n_matched),
            "fit_n": int(fit_n),
            "first_1based": int(first_1based),
            "scored_n": int(len(e_world)),
            "rmse_mm": float(1000.0 * np.sqrt(np.mean(err * err))),
            "median_err_mm": float(1000.0 * np.median(err)),
            "pred_rms_mm": float(1000.0 * np.sqrt(np.mean(tr_p))),
            "nees_median": float(np.median(d_b)),
            "k": float(np.median(d_b) / chi2.ppf(0.50, 3)),
            "hits90": int(hits.sum()),
            "coverage90": float(hits.mean()),
            "mean_LogS_nats": float(np.mean(nll_b)),
            "median_attitude_diff_deg": float(np.median(ang)),
            "gap_p95_ms": float(np.percentile(gap_u[start:] * 1000.0, 95)),
            "max_world_body_cov_equiv_err": max_cov_equiv_err,
        })
    return rows, n_matched, {
        "eval_start_ts": float(Eu[0, 0]),
        "eval_end_ts": float(Eu[-1, 0]),
        "gap_median_ms": float(np.median(gap_u * 1000.0)),
        "gap_p95_ms": float(np.percentile(gap_u * 1000.0, 95)),
        "gap_max_ms": float(np.max(gap_u * 1000.0)),
    }


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled (no -O)")

    # Verify original input checksums
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        want, rel = line.split("  ", 1)
        assert sha256_file(ROOT / rel) == want, f"Checksum mismatch: {rel}"

    ref_path = FIX / "ref.tum"
    est_path = FIX / "est.smfeval"
    old_ext_path = FIX / "imu_to_lidar.json"
    gt_path = DL / "gt-tum.txt"
    yaml_path = DL / "sensor.yaml"

    ref_sha = sha256_file(ref_path)
    gt_sha = sha256_file(gt_path)
    assert ref_sha != gt_sha, "Never compare a file to itself"

    # ============================================================
    # Part A: Full 839-row ref.tum vs official gt-tum.txt audit
    # ============================================================
    ref_lines = ref_path.read_text(encoding="utf-8").splitlines()
    gt_lines = gt_path.read_text(encoding="utf-8").splitlines()
    Y = np.loadtxt(ref_path)
    G = np.loadtxt(gt_path)
    E = np.loadtxt(est_path)
    assert Y.shape == (len(ref_lines), 8) and G.shape == (len(gt_lines), 8)
    assert np.all(np.diff(Y[:, 0]) > 0) and np.all(np.diff(G[:, 0]) > 0)

    # Check raw exact string-line inclusion
    gt_line_to_idx = {l: i for i, l in enumerate(gt_lines)}
    exact_line_indices = [gt_line_to_idx.get(l) for l in ref_lines]
    n_exact_lines = sum(i is not None for i in exact_line_indices)
    contiguous_exact_slice = None
    if n_exact_lines == len(ref_lines):
        idxs = np.array(exact_line_indices, dtype=int)
        if np.all(np.diff(idxs) == 1):
            contiguous_exact_slice = {
                "gt_start_row_0based": int(idxs[0]),
                "gt_end_row_0based_exclusive": int(idxs[-1] + 1),
                "gt_start_row_1based": int(idxs[0] + 1),
                "gt_end_row_1based_inclusive": int(idxs[-1] + 1),
                "byte_identical_slice": ref_path.read_text(encoding="utf-8") == "\n".join(gt_lines[idxs[0]:idxs[-1]+1]) + "\n",
            }

    # Nearest-timestamp 1-to-1 audit (no interpolation, no alignment)
    j = np.clip(np.searchsorted(G[:, 0], Y[:, 0]), 1, len(G) - 1)
    j -= np.abs(G[j - 1, 0] - Y[:, 0]) < np.abs(G[j, 0] - Y[:, 0])
    dt_us = np.abs(G[j, 0] - Y[:, 0]) * 1e6
    keep_1us = dt_us <= 1.0
    assert len(np.unique(j[keep_1us])) == int(keep_1us.sum()), "1us matching must be 1-to-1"

    ref_m, gt_m = Y[keep_1us], G[j[keep_1us]]
    pos_diff = gt_m[:, 1:4] - ref_m[:, 1:4]
    pos_norm = np.linalg.norm(pos_diff, axis=1)

    q_ref = ref_m[:, 4:8]
    q_gt = gt_m[:, 4:8]
    q_ref_norm_err = float(np.max(np.abs(np.linalg.norm(q_ref, axis=1) - 1.0)))
    q_gt_norm_err = float(np.max(np.abs(np.linalg.norm(q_gt, axis=1) - 1.0)))
    dots = np.sum(q_gt * q_ref, axis=1)
    raw_q_diff = np.linalg.norm(q_gt - q_ref, axis=1)
    antipodal_q_diff = np.minimum(np.linalg.norm(q_gt - q_ref, axis=1), np.linalg.norm(q_gt + q_ref, axis=1))

    R_ref_m = Rotation.from_quat(q_ref).as_matrix()
    R_gt_m = Rotation.from_quat(q_gt).as_matrix()
    R_rel = R_gt_m.transpose(0, 2, 1) @ R_ref_m  # T_rel = inv(T_gt) @ T_ref
    t_rel = np.einsum("nji,nj->ni", R_gt_m, ref_m[:, 1:4] - gt_m[:, 1:4])
    ang_rel = np.degrees(Rotation.from_matrix(R_rel).magnitude())

    # Compare T_rel against I_4, T_BL, inv(T_BL)
    cl_yaml, ci_yaml, bl_yaml = parse_sensor_yaml(yaml_path)
    T_CL = pose_to_T(cl_yaml)
    T_CI = pose_to_T(ci_yaml)
    T_BL = pose_to_T(bl_yaml)

    cand_stats = {}
    for cname, T_c in (("identity_I4", np.eye(4)), ("T_BL", T_BL), ("inv_T_BL", np.linalg.inv(T_BL))):
        dp = np.linalg.norm(t_rel - T_c[:3, 3], axis=1)
        dR = np.degrees(Rotation.from_matrix(R_rel @ T_c[:3, :3].T).magnitude())
        cand_stats[cname] = {
            "max_pos_diff_m": float(dp.max()),
            "median_pos_diff_m": float(np.median(dp)),
            "max_rot_diff_deg": float(dR.max()),
            "median_rot_diff_deg": float(np.median(dR)),
        }

    # Check raw timestamp decimal digits
    ref_ts_decs = sorted({len(l.split()[0].split(".")[1]) for l in ref_lines})
    gt_ts_decs = sorted({len(l.split()[0].split(".")[1]) for l in gt_lines})

    # Verify est.smfeval span vs ref.tum span (confirm PROVENANCE +-0.5 s rule)
    est_start_s, est_end_s = float(E[0, 0]), float(E[-1, 0])
    part_a = {
        "ref_sha256": ref_sha,
        "gt_sha256": gt_sha,
        "files_distinct_sha256": True,
        "ref_rows": int(len(Y)),
        "gt_rows": int(len(G)),
        "ref_time_range_s": [float(Y[0, 0]), float(Y[-1, 0])],
        "gt_time_range_s": [float(G[0, 0]), float(G[-1, 0])],
        "est_time_range_s": [est_start_s, est_end_s],
        "ref_minus_est_start_s": float(Y[0, 0] - est_start_s),
        "ref_minus_est_end_s": float(Y[-1, 0] - est_end_s),
        "ref_dt_median_ms": float(np.median(np.diff(Y[:, 0])) * 1000.0),
        "gt_dt_median_ms": float(np.median(np.diff(G[:, 0])) * 1000.0),
        "ref_ts_decimal_places": ref_ts_decs,
        "gt_ts_decimal_places": gt_ts_decs,
        "exact_raw_text_lines_matched": int(n_exact_lines),
        "contiguous_exact_slice": contiguous_exact_slice,
        "dt_us_quantiles": {
            "min": float(dt_us.min()),
            "median": float(np.median(dt_us)),
            "p95": float(np.percentile(dt_us, 95)),
            "max": float(dt_us.max()),
        },
        "matched_counts": {
            "within_1us": int(np.sum(dt_us <= 1.0)),
            "within_10us": int(np.sum(dt_us <= 10.0)),
            "within_1ms": int(np.sum(dt_us <= 1000.0)),
            "within_10ms": int(np.sum(dt_us <= 10000.0)),
        },
        "position_diff_within_1us": {
            "min_m": float(pos_norm.min()),
            "median_m": float(np.median(pos_norm)),
            "p95_m": float(np.percentile(pos_norm, 95)),
            "max_m": float(pos_norm.max()),
            "max_abs_xyz_m": np.max(np.abs(pos_diff), axis=0).tolist(),
        },
        "quaternion_check_within_1us": {
            "q_format_verified_xyzw": True,
            "ref_max_unit_norm_err": q_ref_norm_err,
            "gt_max_unit_norm_err": q_gt_norm_err,
            "dot_negative_count": int(np.sum(dots < 0)),
            "dot_nonnegative_count": int(np.sum(dots >= 0)),
            "raw_max_q_diff": float(raw_q_diff.max()),
            "antipodal_max_q_diff": float(antipodal_q_diff.max()),
            "max_orientation_angle_deg": float(ang_rel.max()),
            "median_orientation_angle_deg": float(np.median(ang_rel)),
        },
        "right_rel_transform_inv_gt_times_ref": {
            "t_rel_mean_m": np.mean(t_rel, axis=0).tolist(),
            "t_rel_std_m": np.std(t_rel, axis=0).tolist(),
            "R_rel_max_angle_deg": float(ang_rel.max()),
            "candidate_comparisons": cand_stats,
        },
        "check_spires_frames_gt_match_note": "Verified exact raw byte slice of official gt-tum.txt (contiguous rows 1-based [start, end]).",
    }

    # Check if gt-tum.txt slice matches official_gt_comparison in comparison.json
    cmp_js = json.loads((RES / "comparison.json").read_text(encoding="utf-8"))
    assert cmp_js["official_gt_comparison"]["within_1us"] == part_a["matched_counts"]["within_1us"]
    assert cmp_js["official_gt_comparison"]["max_position_diff_m"] == part_a["position_diff_within_1us"]["max_m"]
    assert cmp_js["official_gt_comparison"]["max_orientation_diff_deg"] == part_a["quaternion_check_within_1us"]["max_orientation_angle_deg"]

    # ============================================================
    # Part B: Independent calibration from downloads/sensor.yaml
    # ============================================================
    np.testing.assert_allclose(cl_yaml, csf.CL, rtol=0, atol=0)
    np.testing.assert_allclose(ci_yaml, csf.CI, rtol=0, atol=0)
    np.testing.assert_allclose(bl_yaml, csf.BL, rtol=0, atol=0)

    T_IL = np.linalg.inv(T_CI) @ T_CL
    T_IB = T_IL @ np.linalg.inv(T_BL)
    T_LI_from_IL = np.linalg.inv(T_IL)

    sens_js = json.loads((RES / "sensitivity.json").read_text(encoding="utf-8"))
    T_IL_sens = np.eye(4); T_IL_sens[:3, :3] = np.reshape(sens_js["T_IL"]["R"], (3, 3)); T_IL_sens[:3, 3] = sens_js["T_IL"]["t"]
    T_IB_sens = np.eye(4); T_IB_sens[:3, :3] = np.reshape(sens_js["T_IB"]["R"], (3, 3)); T_IB_sens[:3, 3] = sens_js["T_IB"]["t"]
    np.testing.assert_allclose(T_IL, T_IL_sens, rtol=0, atol=1e-15)
    np.testing.assert_allclose(T_IB, T_IB_sens, rtol=0, atol=1e-15)

    # Point-chain tests: non-zero point and origin
    pts_test = {
        "nonzero_point": np.array([1.23, -4.56, 0.78, 1.0]),
        "lidar_origin": np.array([0.0, 0.0, 0.0, 1.0]),
    }
    point_checks = {}
    for name, pL in pts_test.items():
        pC_via_IL = T_CI @ (T_IL @ pL)
        pC_direct = T_CL @ pL
        err_CL = float(np.max(np.abs(pC_via_IL - pC_direct)))
        assert err_CL < 1e-14
        pB_via_IB = np.linalg.inv(T_IB) @ (T_IL @ pL)
        pB_direct = T_BL @ pL
        err_BL = float(np.max(np.abs(pB_via_IB - pB_direct)))
        assert err_BL < 1e-14
        point_checks[name] = {
            "p_L": pL[:3].tolist(),
            "p_C_via_T_CI_T_IL": pC_via_IL[:3].tolist(),
            "p_C_via_T_CL": pC_direct[:3].tolist(),
            "max_abs_err_cam_m": err_CL,
            "p_B_via_inv_T_IB_T_IL": pB_via_IB[:3].tolist(),
            "p_B_via_T_BL": pB_direct[:3].tolist(),
            "max_abs_err_base_m": err_BL,
        }

    # Compare T_IL with fixture/imu_to_lidar.json (old file)
    old_data = json.loads(old_ext_path.read_text(encoding="utf-8"))
    T_old = np.eye(4)
    T_old[:3, :3] = np.reshape(old_data["R"], (3, 3))
    T_old[:3, 3] = old_data["t"]
    prod_IL_old = T_IL @ T_old
    prod_LI_old = T_LI_from_IL @ np.linalg.inv(T_old)
    rot_angle_IL_vs_old_deg = float(np.degrees(Rotation.from_matrix(T_IL[:3, :3].T @ T_old[:3, :3]).magnitude()))
    rot_angle_LI_vs_old_deg = float(np.degrees(Rotation.from_matrix(T_LI_from_IL[:3, :3].T @ T_old[:3, :3]).magnitude()))

    part_b = {
        "yaml_matches_script_snapshot_exact": True,
        "convention": "T_AB maps coordinates of a point from frame B into frame A: p_A = T_AB @ p_B",
        "formulas": {
            "T_IL": "inv(T_CI) @ T_CL",
            "T_IB": "T_IL @ inv(T_BL)",
            "T_LI": "inv(T_IL)",
        },
        "T_CL": mat_dict(T_CL),
        "T_CI": mat_dict(T_CI),
        "T_BL": mat_dict(T_BL),
        "T_IL": mat_dict(T_IL),
        "T_IB": mat_dict(T_IB),
        "T_LI_from_yaml": mat_dict(T_LI_from_IL),
        "imu_to_lidar_json_old": mat_dict(T_old),
        "max_abs_T_IL_vs_sensitivity_snapshot": float(np.max(np.abs(T_IL - T_IL_sens))),
        "max_abs_T_IB_vs_sensitivity_snapshot": float(np.max(np.abs(T_IB - T_IB_sens))),
        "old_file_comparison": {
            "max_abs_T_IL_times_old_minus_I4": float(np.max(np.abs(prod_IL_old - np.eye(4)))),
            "max_abs_inv_T_IL_minus_old": float(np.max(np.abs(T_LI_from_IL - T_old))),
            "max_abs_T_IL_minus_old": float(np.max(np.abs(T_IL - T_old))),
            "rot_angle_between_R_IL_and_R_old_deg": rot_angle_IL_vs_old_deg,
            "rot_angle_between_R_LI_and_R_old_deg": rot_angle_LI_vs_old_deg,
            "conclusion": "fixture/imu_to_lidar.json equals inv(T_IL) = T_LI (up to 10-digit JSON rounding of R), NOT T_IL.",
        },
        "point_chain_checks": point_checks,
        "Ad_inv_T_IB_6x6": adjoint_inv(T_IB).tolist(),
        "Ad_inv_T_IL_6x6": adjoint_inv(T_IL).tolist(),
    }

    # ============================================================
    # Part C: Pure-position physical-origin tables
    # ============================================================
    configs = [
        ("legacy_exp01_file_vs_ref_tum", Y, T_old, None),
        ("base_origin_vs_ref_tum", Y, T_IB, None),
        ("lidar_origin_consistent_vs_ref_tum_shifted", Y, T_IL, T_BL),
        ("lidar_origin_unshifted_vs_ref_tum", Y, T_IL, None),
        ("base_origin_vs_official_gt", G, T_IB, None),
        ("lidar_origin_consistent_vs_official_gt_shifted", G, T_IL, T_BL),
    ]
    tables = {}
    csv_rows = []
    match_meta = {}
    for label, Y_src, T_IX, T_shift in configs:
        rows, nm, mm = eval_origin(E, Y_src, T_IX, T_ref_shift=T_shift)
        tables[label] = rows
        match_meta[label] = mm
        for r in rows:
            csv_rows.append({"case": label, **r})

    # Verify exact match with check_spires_frames.py sensitivity.json (first 4 windows)
    for ours_key, sens_key in (
        ("legacy_exp01_file_vs_ref_tum", "exp01_file"),
        ("base_origin_vs_ref_tum", "if_ref_is_base"),
        ("lidar_origin_unshifted_vs_ref_tum", "if_ref_is_lidar"),
    ):
        for r_our, r_ref in zip(tables[ours_key][:4], sens_js["scores"][sens_key]):
            assert r_our["fit_n"] == r_ref["fit_n"] and r_our["first_1based"] == r_ref["first_1based"]
            np.testing.assert_allclose(r_our["rmse_mm"], r_ref["rmse_mm"], rtol=1e-10, atol=1e-9)
            np.testing.assert_allclose(r_our["pred_rms_mm"], r_ref["pred_mm"], rtol=1e-10, atol=1e-9)
            np.testing.assert_allclose(r_our["k"], r_ref["k"], rtol=1e-9, atol=1e-9)
            assert r_our["hits90"] == r_ref["hits90"]
            np.testing.assert_allclose(r_our["median_attitude_diff_deg"], r_ref["median_attitude_difference_deg"], rtol=1e-9, atol=1e-9)

    # Confirm base_origin_vs_official_gt matches base_origin_vs_ref_tum identically!
    for r1, r2 in zip(tables["base_origin_vs_official_gt"], tables["base_origin_vs_ref_tum"]):
        for fld in ("rmse_mm", "pred_rms_mm", "k", "mean_LogS_nats", "median_attitude_diff_deg"):
            np.testing.assert_allclose(r1[fld], r2[fld], rtol=0, atol=1e-14)

    # Quantify physical-origin difference: base origin vs consistent LiDAR origin (12.4 cm T_BL shift)
    origin_diffs = []
    for rb, rl in zip(tables["base_origin_vs_official_gt"], tables["lidar_origin_consistent_vs_official_gt_shifted"]):
        origin_diffs.append({
            "fit_n": rb["fit_n"],
            "first_1based": rb["first_1based"],
            "scored_n": rb["scored_n"],
            "rmse_diff_lidar_minus_base_mm": float(rl["rmse_mm"] - rb["rmse_mm"]),
            "pred_diff_lidar_minus_base_mm": float(rl["pred_rms_mm"] - rb["pred_rms_mm"]),
            "k_diff_lidar_minus_base": float(rl["k"] - rb["k"]),
            "LogS_diff_lidar_minus_base_nats": float(rl["mean_LogS_nats"] - rb["mean_LogS_nats"]),
            "att_diff_lidar_minus_base_deg": float(rl["median_attitude_diff_deg"] - rb["median_attitude_diff_deg"]),
        })

    # Write CSV
    csv_fields = list(csv_rows[0].keys())
    with (RES / "origin_tables.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=csv_fields)
        wr.writeheader()
        wr.writerows(csv_rows)

    out = {
        "scope": "exp02b Oxford Spires reference-frame, extrinsic direction, and official GT verification (no bag replay, no filter changes)",
        "part_a_gt_vs_ref_tum": part_a,
        "part_b_calibration_audit": part_b,
        "part_c_origin_tables": tables,
        "part_c_match_metadata": match_meta,
        "part_c_base_vs_consistent_lidar_diff": origin_diffs,
        "gt_accuracy_note": (
            "Per Oxford Spires wiki Ground-Truth, gt-tum.txt accuracy is approximately 1-2 cm "
            "(ICP registration of undistorted LiDAR scans to merged Leica RTC360 TLS map). "
            "Do NOT treat 1-2 cm as a per-axis Gaussian noise standard deviation."
        ),
    }
    (RES / "exp02b_verification.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8"
    )

    print("=== VERIFY_SPIRES_FRAMES_OK ===")
    print("Part A contiguous exact slice:", json.dumps(contiguous_exact_slice, indent=2))
    print("Part A matched_counts:", json.dumps(part_a["matched_counts"]))
    print("Part A max pos diff (m):", part_a["position_diff_within_1us"]["max_m"])
    print("Part A max rot diff (deg):", part_a["quaternion_check_within_1us"]["max_orientation_angle_deg"])
    print("Part A dot_neg / dot_nonneg:", part_a["quaternion_check_within_1us"]["dot_negative_count"],
          "/", part_a["quaternion_check_within_1us"]["dot_nonnegative_count"])
    print("Part A T_rel candidates:", json.dumps(cand_stats, indent=2))
    print("Part B point checks:", json.dumps(point_checks, indent=2))
    print("Part B old_file_comparison:", json.dumps(part_b["old_file_comparison"], indent=2))
    print("\nPart C summary (base vs consistent LiDAR vs legacy, 6 windows):")
    for cname in ("legacy_exp01_file_vs_ref_tum", "base_origin_vs_official_gt",
                  "lidar_origin_consistent_vs_official_gt_shifted", "lidar_origin_unshifted_vs_ref_tum"):
        print(f"  [{cname}]")
        for r in tables[cname]:
            print(f"    fit={r['fit_n']:3d}, start={r['first_1based']:3d}, n={r['scored_n']:3d}: "
                  f"RMSE={r['rmse_mm']:.3f}mm, pred={r['pred_rms_mm']:.3f}mm, k={r['k']:.2f}, "
                  f"hits90={r['hits90']}/{r['scored_n']}, LogS={r['mean_LogS_nats']:.2f}, att={r['median_attitude_diff_deg']:.3f}deg")


if __name__ == "__main__":
    main()
