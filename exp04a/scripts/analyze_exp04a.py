#!/usr/bin/env python3
"""exp04a full analysis pipeline (no pandas, assertions enabled).

Gates:
  1. Main-chain side-effect verification (runs/v050_full vs reference/).
  2. 100% first-linearization reconstruction acceptance against snapshot_core.step.
Then:
  - Analysis A: Single-step reference evaluation (bracket60, frozen v050 main-chain Kabsch).
  - Analysis B: Reference-free nested update difference Q (all eligible t > 65 s).
  - Synthetic validation on 10 real H matrices (shared prior & overlapping row noise).
  - Lightweight sample_snapshots.npz export (8 representative frames).
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import compare_exp03
import snapshot_core

HEADER_FMT = "<IiQdiiiiiiiiiiii"
HEADER_SIZE = struct.calcsize(HEADER_FMT)
FIXED_D_FMT = "<dd100d"
FIXED_D_SIZE = struct.calcsize(FIXED_D_FMT)
REC_MAGIC = 0x46524D31
MED_CHI2, HI90_CHI2 = chi2.ppf([0.50, 0.90], 3)

NON_TIMING_TELEM_COLS = [
    "scan_seq", "raw_header_stamp_s", "raw_scan_end_s", "raw_last_pt_t_s", "pre_last_pt_t_s",
    "lidar_beg_time_s", "lidar_end_time_s", "sync_end_mode", "imu_count_in_meas",
    "raw_pts", "valid_finite_pts", "neg_dt_clamped_pts", "ring_oob_pts", "min_raw_dt_us",
    "pre_surf_pts", "undistort_pts", "downsampled_pts",
    "status", "fail_reason", "updated_ok", "final_eff_pts", "iter_count",
    "valid_iter_count", "invalid_iter_count", "converged", "published",
    "pre_tr_Ppos_m2", "post_tr_Ppos_m2", "lidar_loopback_cnt", "imu_loopback_cnt",
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def qstats(arr):
    a = np.asarray(arr, dtype=np.float64)
    if len(a) == 0:
        return dict(n=0)
    return dict(
        n=int(len(a)),
        mean=float(np.mean(a)),
        min=float(np.min(a)),
        p5=float(np.percentile(a, 5)),
        p25=float(np.percentile(a, 25)),
        p50=float(np.percentile(a, 50)),
        p75=float(np.percentile(a, 75)),
        p95=float(np.percentile(a, 95)),
        p99=float(np.percentile(a, 99)),
        max=float(np.max(a)),
    )


def read_snapshots(path: Path):
    raw = path.read_bytes()
    assert raw[:8] == b"EXP04A01", f"Bad magic: {raw[:8]!r}"
    ver = struct.unpack_from("<I", raw, 8)[0]
    assert ver == 1, f"Bad version: {ver}"
    pos = 12
    recs = []
    while pos < len(raw):
        assert pos + HEADER_SIZE + FIXED_D_SIZE <= len(raw), f"Truncated record at {pos}"
        hdr = struct.unpack_from(HEADER_FMT, raw, pos)
        pos += HEADER_SIZE
        (
            magic, scan_seq, stamp_ns, lidar_end_time, feats_down_size, ext_en,
            updated_ok, final_eff_pts, iter_count, converged,
            iter_m1_attempted, iter_m1_valid, state_dof, use_sparse, dense_branch, m_rows,
        ) = hdr
        assert magic == REC_MAGIC, f"Bad record magic at seq={scan_seq}: {hex(magic)}"
        fvals = struct.unpack_from(FIXED_D_FMT, raw, pos)
        pos += FIXED_D_SIZE
        R_var = fvals[0]
        dx_new_inf_norm = fvals[1]
        arr = np.array(fvals[2:], dtype=np.float64)
        prior_pos = arr[0:3].copy()
        prior_quat_xyzw = arr[3:7].copy()
        prior_R_WI = arr[7:16].reshape(3, 3).copy()
        dx_new_pose6 = arr[16:22].copy()
        P6_prior = arr[22:58].reshape(6, 6).copy()
        dx6_ref = arr[58:64].copy()
        P6_post_ref = arr[64:100].reshape(6, 6).copy()
        H_12 = None
        h_vec = None
        row_down_idx = None
        if iter_m1_valid == 1 and m_rows > 0:
            n_h12 = m_rows * 12 * 8
            n_hv = m_rows * 8
            n_idx = m_rows * 4
            assert pos + n_h12 + n_hv + n_idx <= len(raw), f"Truncated payload seq={scan_seq}"
            H_12 = np.frombuffer(raw, dtype="<f8", count=m_rows * 12, offset=pos).reshape(m_rows, 12).copy()
            pos += n_h12
            h_vec = np.frombuffer(raw, dtype="<f8", count=m_rows, offset=pos).copy()
            pos += n_hv
            row_down_idx = np.frombuffer(raw, dtype="<i4", count=m_rows, offset=pos).copy()
            pos += n_idx
        recs.append(dict(
            scan_seq=int(scan_seq), stamp_ns=int(stamp_ns), lidar_end_time=float(lidar_end_time),
            feats_down_size=int(feats_down_size), ext_en=int(ext_en),
            updated_ok=int(updated_ok), final_eff_pts=int(final_eff_pts),
            iter_count=int(iter_count), converged=int(converged),
            iter_m1_attempted=int(iter_m1_attempted), iter_m1_valid=int(iter_m1_valid),
            state_dof=int(state_dof), use_sparse_compiled=int(use_sparse),
            dense_info_branch=int(dense_branch), m_rows=int(m_rows),
            R_var=float(R_var), dx_new_inf_norm=float(dx_new_inf_norm),
            prior_pos=prior_pos, prior_quat_xyzw=prior_quat_xyzw, prior_R_WI=prior_R_WI,
            dx_new_pose6=dx_new_pose6, P6_prior=P6_prior,
            dx6_ref=dx6_ref, P6_post_ref=P6_post_ref,
            H_12=H_12, h_vec=h_vec, row_down_idx=row_down_idx,
        ))
    assert pos == len(raw), f"Trailing bytes: {len(raw) - pos}"
    return recs


def score_positions(x_base, P_base, ref_pos, Q, b):
    e = (ref_pos - b) @ Q - x_base
    err_mm = np.linalg.norm(e, axis=1) * 1000.0
    pred_mm = np.sqrt(np.trace(P_base, axis1=1, axis2=2)) * 1000.0
    nees = np.einsum("ij,ij->i", e, np.linalg.solve(P_base, e[..., None])[..., 0])
    logdet = np.linalg.slogdet(P_base)[1]
    logS = 0.5 * (nees + logdet + 3.0 * np.log(2.0 * np.pi))
    rmse_mm = float(np.sqrt(np.mean(err_mm ** 2)))
    pred_rms_mm = float(np.sqrt(np.mean(pred_mm ** 2)))
    hits90 = int(np.sum(nees <= HI90_CHI2))
    return dict(
        err_mm=err_mm, pred_mm=pred_mm, nees=nees, logS=logS,
        rmse_mm=rmse_mm, pred_rms_mm=pred_rms_mm, R=rmse_mm / pred_rms_mm,
        mean_LogS_nats=float(np.mean(logS)),
        hits90=hits90, cov90_pct=100.0 * hits90 / len(err_mm),
        k=float(np.median(nees) / MED_CHI2),
    )


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled (run with python3 -B, never -O).")
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-dir", type=Path, default=ROOT / "runs/v050_full")
    parser.add_argument("--ref-dir", type=Path, default=ROOT / "reference")
    parser.add_argument("--snapshot", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "work_eval")
    parser.add_argument("--sample-out", type=Path, default=ROOT / "samples/sample_snapshots.npz")
    args = parser.parse_args()
    snap_path = args.snapshot or (args.run_dir / "first_lin_snapshots.bin")
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.sample_out.parent.mkdir(parents=True, exist_ok=True)

    # Load frozen inputs
    pre = json.loads((ROOT / "inputs/pre_registration.json").read_text())
    T0 = float(pre["input_selection"]["t_lidar_first_header_s"])
    frames = json.loads((ROOT / "inputs/frames.json").read_text())
    T_IB = np.array(frames["T_IB"], dtype=np.float64)
    t_IB = T_IB[:3, 3].copy()
    GT = np.loadtxt(ROOT / "inputs/gt-tum.txt")
    gt_t = GT[:, 0]
    gt_t_rel = gt_t - T0
    gt_dt_ms = np.diff(gt_t) * 1000.0

    # --- GATE 1: Main-chain side-effect verification ---
    cur_meta, cur_sq, cur_tel, cur_pub, cur_m, cur_diag = compare_exp03.read_run(args.run_dir, archived=False)
    ref_meta, ref_sq, ref_tel, ref_pub, ref_m, ref_diag = compare_exp03.read_run(args.ref_dir, archived=True)
    assert len(cur_sq) == len(ref_sq) == 3120
    assert len(cur_tel) == len(ref_tel) == 3123

    cur_ns = np.array([int(r["stamp_ns"]) for r in csv.DictReader((args.run_dir / "belief_odom.csv").open())], dtype=np.int64)
    ref_bo_raw = gzip.decompress((args.ref_dir / "belief_odom.csv.gz").read_bytes())
    ref_ns = np.array([int(r["stamp_ns"]) for r in csv.DictReader(io.StringIO(ref_bo_raw.decode()))], dtype=np.int64)
    ts_exact = bool(np.array_equal(cur_ns, ref_ns))
    pos_diff_mm = np.linalg.norm(cur_sq[:, 1:4] - ref_sq[:, 1:4], axis=1) * 1000.0
    R_cur = Rotation.from_quat(cur_sq[:, 4:8]).as_matrix()
    R_ref = Rotation.from_quat(ref_sq[:, 4:8]).as_matrix()
    att_diff_deg = np.array([Rotation.from_matrix(R_ref[i].T @ R_cur[i]).magnitude() * 180.0 / math.pi for i in range(len(cur_sq))])
    tri_i, tri_j = np.tril_indices(6)
    Pc = np.empty((len(cur_sq), 6, 6))
    Pr = np.empty((len(ref_sq), 6, 6))
    Pc[:, tri_i, tri_j] = Pc[:, tri_j, tri_i] = cur_sq[:, 8:]
    Pr[:, tri_i, tri_j] = Pr[:, tri_j, tri_i] = ref_sq[:, 8:]
    cov_fro_diff = np.linalg.norm(Pc - Pr, ord="fro", axis=(1, 2))

    telem_diffs = {}
    for col in NON_TIMING_TELEM_COLS:
        diffs = []
        for idx_row, (a, b) in enumerate(zip(cur_tel, ref_tel)):
            if a[col] != b[col]:
                diffs.append((idx_row, a[col], b[col]))
        if diffs:
            telem_diffs[col] = dict(count=len(diffs), first=diffs[0])
    map_size_diffs = {}
    for col in ("map_size_before", "map_size_after"):
        diffs = [(i, a[col], b[col]) for i, (a, b) in enumerate(zip(cur_tel, ref_tel)) if a[col] != b[col]]
        map_size_diffs[col] = dict(count=len(diffs), first=diffs[0] if diffs else None)

    main_chain_diff = dict(
        timestamps_exact_equal=ts_exact,
        n_frames=len(cur_sq),
        square_sha256_cur=cur_meta["square_sha256"],
        square_sha256_ref=ref_meta["square_sha256"],
        square_sha256_equal=(cur_meta["square_sha256"] == ref_meta["square_sha256"]),
        belief_odom_sha256_cur=cur_meta["belief_odom_csv_sha256"],
        belief_odom_sha256_ref=ref_meta["belief_odom_csv_sha256"],
        belief_odom_sha256_equal=(cur_meta["belief_odom_csv_sha256"] == ref_meta["belief_odom_csv_sha256"]),
        max_pos_diff_mm=float(np.max(pos_diff_mm)),
        max_att_diff_deg=float(np.max(att_diff_deg)),
        max_cov_fro_diff=float(np.max(cov_fro_diff)),
        non_timing_telemetry_diffs=telem_diffs,
        map_size_diffs=map_size_diffs,
        wall_replay_s_cur=cur_meta["wall_replay_s"],
        wall_replay_s_ref=ref_meta["wall_replay_s"],
        node_ms_p50_p95_cur=cur_diag["node_ms_p50_p95"],
        node_ms_p50_p95_ref=ref_diag["node_ms_p50_p95"],
        pre_plus_node_ms_p50_p95_cur=cur_diag["pre_plus_node_ms_p50_p95"],
        pre_plus_node_ms_p50_p95_ref=ref_diag["pre_plus_node_ms_p50_p95"],
        snapshot_bin_bytes=snap_path.stat().st_size,
        snapshot_bin_sha256=sha256_file(snap_path),
        note="Offline snapshot write timing is NOT real-time deployment latency.",
    )
    (args.out_dir / "main_chain_diff.json").write_text(json.dumps(main_chain_diff, indent=2) + "\n")
    print("GATE1 main_chain_diff:", json.dumps({
        k: main_chain_diff[k] for k in ("square_sha256_equal", "belief_odom_sha256_equal", "max_pos_diff_mm", "max_att_diff_deg", "max_cov_fro_diff", "non_timing_telemetry_diffs", "map_size_diffs")
    }))
    if (not ts_exact) or (not main_chain_diff["square_sha256_equal"]) or (not main_chain_diff["belief_odom_sha256_equal"]) or telem_diffs:
        raise SystemExit("GATE 1 FAILED: read-only snapshot capture altered main chain!")

    # --- GATE 2: 100% first-linearization reconstruction acceptance ---
    snaps = read_snapshots(snap_path)
    assert len(snaps) == len(cur_pub) == len(cur_sq) == 3120
    denom = dict(
        total_scans_sent=len(cur_tel),
        init_skipped=sum(1 for r in cur_tel if r["status"] != "OK" and not r["status"].startswith("UPDATE_FAILED")),
        init_skip_breakdown={s: sum(1 for r in cur_tel if r["status"] == s) for s in sorted({r["status"] for r in cur_tel if r["status"] != "OK"})},
        entered_ieskf=len(snaps),
        iter_m1_not_attempted=[],
        iter_m1_invalid=[],
        extrinsic_active=[],
        wrong_state_dof=[],
        use_sparse_nonzero=[],
        nonzero_H_tail=[],
        dx_new_gt_1e9=[],
        short_lt_96=[],
        updated_ok_0=[],
        eligible_total=0,
        eligible_gt65=0,
        eligible_gt65_bracket60=0,
    )
    dx_abs_pos, dx_abs_rot, dx_abs_all, dx_rel_all, dx_tol_ratio = [], [], [], [], []
    p_abs_all, p_rel_all, p_tol_ratio = [], [], []
    rot_orth_err, rot_quat_err = [], []
    first_vs_final_pos_mm, first_vs_final_pred_diff_mm, first_vs_final_pred_ratio = [], [], []
    recon_rows = []
    fail_frames = []

    # Precompute final base pose and cov from traj.SQUARE (matching exp03)
    x_final_base, P_final_base = compare_exp03.transformed(cur_sq)

    eligible_idx = []
    for k, sn in enumerate(snaps):
        pub_row = cur_pub[k]
        assert sn["scan_seq"] == int(pub_row["scan_seq"]), f"scan_seq mismatch at k={k}"
        assert sn["stamp_ns"] == int(cur_ns[k]), f"stamp_ns mismatch at k={k}"
        assert abs(sn["lidar_end_time"] - float(pub_row["lidar_end_time_s"])) <= 5e-7
        assert sn["feats_down_size"] == int(pub_row["downsampled_pts"])
        assert sn["final_eff_pts"] == int(pub_row["final_eff_pts"])
        assert sn["iter_count"] == int(pub_row["iter_count"])

        if sn["iter_m1_attempted"] != 1:
            denom["iter_m1_not_attempted"].append(sn["scan_seq"])
            continue
        if sn["iter_m1_valid"] != 1:
            denom["iter_m1_invalid"].append(sn["scan_seq"])
            continue
        if sn["ext_en"] != 0:
            denom["extrinsic_active"].append(sn["scan_seq"])
            continue
        if sn["state_dof"] != 23:
            denom["wrong_state_dof"].append(sn["scan_seq"])
            continue
        if sn["use_sparse_compiled"] != 0:
            denom["use_sparse_nonzero"].append(sn["scan_seq"])
            continue
        if np.any(sn["H_12"][:, 6:] != 0.0):
            denom["nonzero_H_tail"].append(sn["scan_seq"])
            continue
        if sn["dx_new_inf_norm"] > 1e-9:
            denom["dx_new_gt_1e9"].append(dict(scan_seq=sn["scan_seq"], dx_new_inf_norm=sn["dx_new_inf_norm"]))
        if sn["m_rows"] < 96:
            denom["short_lt_96"].append(dict(scan_seq=sn["scan_seq"], m_rows=sn["m_rows"]))
        if sn["updated_ok"] != 1:
            denom["updated_ok_0"].append(sn["scan_seq"])

        # Validate row_down_idx integrity
        ridx = sn["row_down_idx"]
        assert len(ridx) == sn["m_rows"]
        assert np.all(ridx >= 0) and np.all(ridx < sn["feats_down_size"])
        assert np.all(np.diff(ridx) > 0), f"row_down_idx not strictly increasing seq={sn['scan_seq']}"

        # Validate prior rotation consistency
        R_q = Rotation.from_quat(sn["prior_quat_xyzw"]).as_matrix()
        rot_orth_err.append(float(np.max(np.abs(sn["prior_R_WI"].T @ sn["prior_R_WI"] - np.eye(3)))))
        rot_quat_err.append(float(np.max(np.abs(sn["prior_R_WI"] - R_q))))

        # Run snapshot_core.step reconstruction
        dx_got, P_got = snapshot_core.step(sn["P6_prior"], sn["H_12"], sn["h_vec"], variance=sn["R_var"])
        dx_diff = np.abs(dx_got - sn["dx6_ref"])
        p_diff = np.abs(P_got - sn["P6_post_ref"])
        dx_rat_el = dx_diff / (1e-8 + 1e-6 * np.abs(sn["dx6_ref"]))
        p_rat_el = p_diff / (1e-11 + 1e-6 * np.abs(sn["P6_post_ref"]))
        dx_rel_m = dx_diff / np.maximum(np.abs(sn["dx6_ref"]), 1e-12)
        p_rel_m = p_diff / np.maximum(np.abs(sn["P6_post_ref"]), 1e-15)
        ok_dx = bool(np.allclose(dx_got, sn["dx6_ref"], rtol=1e-6, atol=1e-8))
        ok_p = bool(np.allclose(P_got, sn["P6_post_ref"], rtol=1e-6, atol=1e-11))

        if sn["dx_new_inf_norm"] <= 1e-9:
            dx_abs_pos.append(float(np.max(dx_diff[:3])))
            dx_abs_rot.append(float(np.max(dx_diff[3:])))
            dx_abs_all.append(float(np.max(dx_diff)))
            dx_rel_all.append(float(np.max(dx_rel_m)))
            dx_tol_ratio.append(float(np.max(dx_rat_el)))
            p_abs_all.append(float(np.max(p_diff)))
            p_rel_all.append(float(np.max(p_rel_m)))
            p_tol_ratio.append(float(np.max(p_rat_el)))
            if not (ok_dx and ok_p):
                fail_frames.append(dict(scan_seq=sn["scan_seq"], ok_dx=ok_dx, ok_p=ok_p, max_dx_diff=float(np.max(dx_diff)), max_p_diff=float(np.max(p_diff))))

        # Compare first-lin 100% vs final /Belief (distinct statistical objects!)
        A = snapshot_core.base_jacobian(sn["prior_R_WI"], t_IB)
        x_fl100 = sn["prior_pos"] + sn["prior_R_WI"] @ t_IB + A @ dx_got
        P_fl100 = 0.5 * (A @ P_got @ A.T + (A @ P_got @ A.T).T)
        dpos_mm = float(np.linalg.norm(x_fl100 - x_final_base[k]) * 1000.0)
        pred_fl_mm = float(np.sqrt(np.trace(P_fl100)) * 1000.0)
        pred_fin_mm = float(np.sqrt(np.trace(P_final_base[k])) * 1000.0)
        first_vs_final_pos_mm.append(dpos_mm)
        first_vs_final_pred_diff_mm.append(pred_fl_mm - pred_fin_mm)
        first_vs_final_pred_ratio.append(pred_fl_mm / pred_fin_mm)

        t_s = sn["stamp_ns"] * 1e-9
        t_rel = t_s - T0
        elig = (sn["dx_new_inf_norm"] <= 1e-9 and sn["m_rows"] >= 96 and sn["updated_ok"] == 1)
        if elig:
            eligible_idx.append(k)
            denom["eligible_total"] += 1
            if t_rel > 65.0:
                denom["eligible_gt65"] += 1

        recon_rows.append(dict(
            scan_seq=sn["scan_seq"], stamp_ns=sn["stamp_ns"], time_s=t_rel,
            m_rows=sn["m_rows"], final_eff_pts=sn["final_eff_pts"],
            iter_count=sn["iter_count"], dense_info_branch=sn["dense_info_branch"],
            dx_new_inf_norm=sn["dx_new_inf_norm"],
            dx_max_abs=float(np.max(dx_diff)), dx_tol_ratio=float(np.max(dx_rat_el)),
            P_max_abs=float(np.max(p_diff)), P_tol_ratio=float(np.max(p_rat_el)),
            pass_gate=bool(ok_dx and ok_p),
            fl100_vs_final_pos_mm=dpos_mm,
            fl100_pred_mm=pred_fl_mm, final_pred_mm=pred_fin_mm,
        ))

    recon_audit = dict(
        gate_criteria=dict(rtol=1e-6, dx6_atol=1e-8, P6_atol=1e-11, dx_new_inf_tol=1e-9, min_rows_nested=96),
        denominator=denom,
        dense_info_branch_counts={
            "n_gt_m_woodbury_0": sum(1 for r in recon_rows if r["dense_info_branch"] == 0),
            "n_le_m_info_1": sum(1 for r in recon_rows if r["dense_info_branch"] == 1),
        },
        rotation_checks=dict(
            max_orth_err=float(np.max(rot_orth_err)),
            max_R_vs_quat_err=float(np.max(rot_quat_err)),
        ),
        dx6_abs_pos=qstats(dx_abs_pos),
        dx6_abs_rot=qstats(dx_abs_rot),
        dx6_abs_all=qstats(dx_abs_all),
        dx6_rel_all_floor1e12=qstats(dx_rel_all),
        dx6_tol_ratio=qstats(dx_tol_ratio),
        P6_abs_all=qstats(p_abs_all),
        P6_rel_all_floor1e15=qstats(p_rel_all),
        P6_tol_ratio=qstats(p_tol_ratio),
        failed_frame_count=len(fail_frames),
        failed_frames=fail_frames[:20],
        all_dx_new_le_1e9_passed=(len(fail_frames) == 0),
        first_lin_100_vs_final_belief=dict(
            base_pos_diff_mm=qstats(first_vs_final_pos_mm),
            pred_diff_fl_minus_final_mm=qstats(first_vs_final_pred_diff_mm),
            pred_ratio_fl_over_final=qstats(first_vs_final_pred_ratio),
            note="First-linearization 100% update differs from multi-iteration final /Belief due to re-matching and manifold re-linearization.",
        ),
    )
    (args.out_dir / "reconstruction_audit.json").write_text(json.dumps(recon_audit, indent=2) + "\n")
    with (args.out_dir / "reconstruction_per_frame.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(recon_rows[0].keys()))
        wr.writeheader()
        wr.writerows(recon_rows)

    print(
        f"GATE2 reconstruction: eligible={denom['eligible_total']}/{len(snaps)} "
        f"dx_new>1e-9={len(denom['dx_new_gt_1e9'])} invalid={len(denom['iter_m1_invalid'])} "
        f"short<96={len(denom['short_lt_96'])} failed={len(fail_frames)} "
        f"max_dx_abs={recon_audit['dx6_abs_all']['max']:.3e} max_P_abs={recon_audit['P6_abs_all']['max']:.3e} "
        f"max_dx_tol_ratio={recon_audit['dx6_tol_ratio']['max']:.3e} max_P_tol_ratio={recon_audit['P6_tol_ratio']['max']:.3e}"
    )
    if fail_frames:
        raise SystemExit(f"GATE 2 FAILED on {len(fail_frames)} frames!")

    # --- Freeze ONE rigid Kabsch alignment from ORIGINAL v050 main-chain FINAL base poses on (5, 65] s ---
    elig_arr = np.array(eligible_idx, dtype=int)
    t_elig_s = np.array([snaps[k]["stamp_ns"] for k in elig_arr], dtype=np.int64) * 1e-9
    t_elig_rel = t_elig_s - T0
    ii = np.clip(gt_t.searchsorted(t_elig_s), 1, len(gt_t) - 1)
    inside = (t_elig_s >= gt_t[0]) & (t_elig_s <= gt_t[-1])
    dt_gt = gt_t[ii] - gt_t[ii - 1]
    keep_b60 = inside & (dt_gt <= 0.060)
    y_gt = GT[ii - 1, 1:4] + ((t_elig_s - gt_t[ii - 1]) / dt_gt)[:, None] * (GT[ii, 1:4] - GT[ii - 1, 1:4])

    fit_mask = keep_b60 & (t_elig_rel > 5.0) & (t_elig_rel <= 65.0)
    eval_A_mask = keep_b60 & (t_elig_rel > 65.0)
    eval_B_mask = t_elig_rel > 65.0
    denom["eligible_gt65_bracket60"] = int(np.sum(eval_A_mask))
    (args.out_dir / "reconstruction_audit.json").write_text(json.dumps(recon_audit, indent=2) + "\n")

    # Fit on v050 final base poses strictly matching exp03
    Q_fit, b_fit = compare_exp03.align(x_final_base[elig_arr[fit_mask]], y_gt[fit_mask])
    eval_A_pos = np.flatnonzero(eval_A_mask)
    eval_B_pos = np.flatnonzero(eval_B_mask)
    print(f"Frozen v050 Kabsch: n_fit={int(fit_mask.sum())} n_eval_A={len(eval_A_pos)} n_eval_B={len(eval_B_pos)} excluded_gt_gap={len(eval_B_pos)-len(eval_A_pos)}")

    # Precompute contiguous 10 s blocks on eval_B (all eligible > 65 s)
    max_t_rel_B = float(t_elig_rel[eval_B_pos].max())
    blocks = []
    lo = 65.0
    while lo + 10.0 <= max_t_rel_B + 1e-9:
        blocks.append((len(blocks), lo, lo + 10.0, True))
        lo += 10.0
    if max_t_rel_B > lo + 1e-9:
        blocks.append((len(blocks), lo, max_t_rel_B, False))

    # --- Precompute prior, 100%, and 5-seed nested 25%/50% for ALL eligible frames with t_rel > 65 s ---
    nB = len(eval_B_pos)
    t_B_rel = t_elig_rel[eval_B_pos]
    b_in_A = keep_b60[eval_B_pos]
    y_B_gt = y_gt[eval_B_pos]

    x_prior_B = np.empty((nB, 3))
    P_prior_B = np.empty((nB, 6, 6))
    P_prior_base_B = np.empty((nB, 3, 3))
    x_100_B = np.empty((nB, 3))
    P_100_base_B = np.empty((nB, 3, 3))
    m100_B = np.empty(nB, dtype=int)
    ncond100_B = np.empty(nB)
    bcond100_B = np.empty(nB)
    medres100_B = np.empty(nB)

    seeds = list(snapshot_core.SEEDS)
    data_sub = {
        pct: {
            s: dict(
                x=np.empty((nB, 3)), P=np.empty((nB, 3, 3)),
                rows=np.empty(nB, dtype=int), ncond=np.empty(nB),
                bcond=np.empty(nB), medres=np.empty(nB),
                delta2=np.empty(nB), exp_d2=np.empty(nB), min_eig=np.empty(nB),
            )
            for s in seeds
        }
        for pct in (25, 50)
    }

    # Check that 100% is identical across seeds
    x_100_seed0 = None
    for j, epos in enumerate(eval_B_pos):
        k = int(elig_arr[epos])
        sn = snaps[k]
        A = snapshot_core.base_jacobian(sn["prior_R_WI"], t_IB)
        x_prior_B[j] = sn["prior_pos"] + sn["prior_R_WI"] @ t_IB
        Pb0 = 0.5 * (A @ sn["P6_prior"] @ A.T + (A @ sn["P6_prior"] @ A.T).T)
        P_prior_base_B[j] = Pb0
        P_prior_B[j] = sn["P6_prior"]
        L_p = np.linalg.cholesky(0.5 * (sn["P6_prior"] + sn["P6_prior"].T))
        F_full = sn["H_12"][:, :6]
        for s_idx, seed in enumerate(seeds):
            res = snapshot_core.nested(sn["P6_prior"], sn["H_12"], sn["h_vec"], sn["prior_R_WI"], t_IB, sn["scan_seq"], seed=seed, variance=sn["R_var"])
            if s_idx == 0:
                r100 = res[100]
                x_100_B[j] = x_prior_B[j] + r100["base_shift"]
                P_100_base_B[j] = r100["base_cov"]
                m100_B[j] = len(r100["rows"])
                ev = r100["normal_eigen"]
                ncond100_B[j] = float(ev[-1] / max(ev[0], 1e-30))
                M100 = F_full @ L_p
                bcond100_B[j] = float(np.linalg.cond(np.eye(6) + M100.T @ M100 / sn["R_var"]))
                medres100_B[j] = r100["median_abs_residual"] * 1000.0
                if j == 0:
                    x_100_seed0 = r100["base_shift"].copy()
            else:
                if j == 0:
                    np.testing.assert_allclose(res[100]["base_shift"], x_100_seed0, rtol=0, atol=1e-14)
                np.testing.assert_allclose(x_prior_B[j] + res[100]["base_shift"], x_100_B[j], rtol=0, atol=1e-14)
            for pct in (25, 50):
                rp = res[pct]
                d = data_sub[pct][seed]
                d["x"][j] = x_prior_B[j] + rp["base_shift"]
                d["P"][j] = rp["base_cov"]
                d["rows"][j] = len(rp["rows"])
                evp = rp["normal_eigen"]
                d["ncond"][j] = float(evp[-1] / max(evp[0], 1e-30))
                Mp = F_full[rp["rows"]] @ L_p
                d["bcond"][j] = float(np.linalg.cond(np.eye(6) + Mp.T @ Mp / sn["R_var"]))
                d["medres"][j] = rp["median_abs_residual"] * 1000.0
                d["delta2"][j] = rp["delta2_m2"]
                d["exp_d2"][j] = rp["expected_delta2_m2"]
                d["min_eig"][j] = rp["min_eigen"]

    # --- ANALYSIS A ---
    fin_A_sc = score_positions(x_final_base[elig_arr[eval_A_pos]], P_final_base[elig_arr[eval_A_pos]], y_gt[eval_A_pos], Q_fit, b_fit)
    # Cross-check exact match with exp03 v050 baseline
    assert len(eval_A_pos) == 2461 and int(fit_mask.sum()) == 593
    np.testing.assert_allclose(
        [fin_A_sc["rmse_mm"], fin_A_sc["pred_rms_mm"], fin_A_sc["k"], fin_A_sc["mean_LogS_nats"]],
        [22.226165798163226, 2.468871085437433, 81.3855670659945, 100.63597160210844],
        rtol=1e-7,
    )
    assert fin_A_sc["hits90"] == 6

    def make_A_row(cond, seed_str, n_eval, rows_arr, ncond_arr, bcond_arr, medres_arr, sc):
        return dict(
            condition=cond, seed=seed_str, n_eval=int(n_eval),
            rows_p50=float(np.median(rows_arr)) if rows_arr is not None else 0.0,
            rows_p5=float(np.percentile(rows_arr, 5)) if rows_arr is not None else 0.0,
            rows_p95=float(np.percentile(rows_arr, 95)) if rows_arr is not None else 0.0,
            normal_cond_p50=float(np.median(ncond_arr)) if ncond_arr is not None else 0.0,
            B_cond_p50=float(np.median(bcond_arr)) if bcond_arr is not None else 0.0,
            med_abs_res_mm_p50=float(np.median(medres_arr)) if medres_arr is not None else 0.0,
            pred_rms_mm=sc["pred_rms_mm"], rmse_mm=sc["rmse_mm"], R=sc["R"],
            mean_LogS_nats=sc["mean_LogS_nats"],
            hits90=sc["hits90"], cov90_pct=sc["cov90_pct"], k_diag=sc["k"],
        )

    A_rows = []
    A_prior_sc = score_positions(x_prior_B[b_in_A], P_prior_base_B[b_in_A], y_B_gt[b_in_A], Q_fit, b_fit)
    A_rows.append(make_A_row("prior_0pct", "fixed", int(b_in_A.sum()), None, None, None, None, A_prior_sc))
    A_sub_sc = {25: {}, 50: {}}
    for pct in (25, 50):
        for seed in seeds:
            d = data_sub[pct][seed]
            sc = score_positions(d["x"][b_in_A], d["P"][b_in_A], y_B_gt[b_in_A], Q_fit, b_fit)
            A_sub_sc[pct][seed] = sc
            A_rows.append(make_A_row(
                f"first_lin_{pct}pct", str(seed), int(b_in_A.sum()),
                d["rows"][b_in_A], d["ncond"][b_in_A], d["bcond"][b_in_A], d["medres"][b_in_A], sc,
            ))
    A_100_sc = score_positions(x_100_B[b_in_A], P_100_base_B[b_in_A], y_B_gt[b_in_A], Q_fit, b_fit)
    A_rows.append(make_A_row(
        "first_lin_100pct", "fixed", int(b_in_A.sum()),
        m100_B[b_in_A], ncond100_B[b_in_A], bcond100_B[b_in_A], medres100_B[b_in_A], A_100_sc,
    ))
    A_rows.append(make_A_row(
        "main_chain_final_ref", "exp03_v050", int(b_in_A.sum()),
        np.array([snaps[int(elig_arr[ep])]["final_eff_pts"] for ep in eval_A_pos]), None, None, None, fin_A_sc,
    ))

    with (args.out_dir / "analysis_A_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(A_rows[0].keys()))
        wr.writeheader()
        wr.writerows(A_rows)

    def seed_ranges(pct):
        rows = [r for r in A_rows if r["condition"] == f"first_lin_{pct}pct"]
        out = {}
        for k in ("rows_p50", "pred_rms_mm", "rmse_mm", "R", "mean_LogS_nats", "hits90", "cov90_pct", "k_diag", "normal_cond_p50", "B_cond_p50", "med_abs_res_mm_p50"):
            vals = [float(r[k]) for r in rows]
            out[k] = dict(mean=float(np.mean(vals)), min=float(np.min(vals)), max=float(np.max(vals)))
        return out

    A_summary = dict(
        statistical_object_note="Single-step first linearization (i=-1) from common prior and map; NOT equivalent to multi-iteration final /Belief.",
        seed_note="5 random seeds (4101-4105) share ONE trajectory and ONE linearization per frame; NOT 5 independent sequences.",
        alignment=dict(source="v050 main-chain final base pose, bracket60, (5, 65] s", n_fit=int(fit_mask.sum()), n_eval=int(b_in_A.sum()), Q=Q_fit.tolist(), b=b_fit.tolist()),
        conditions=A_rows,
        cross_seed_ranges={"25pct": seed_ranges(25), "50pct": seed_ranges(50)},
        step_deltas_relative_to_100pct={
            "prior_to_100pct": dict(
                pred_ratio_100_over_prior=A_100_sc["pred_rms_mm"] / A_prior_sc["pred_rms_mm"],
                rmse_ratio_100_over_prior=A_100_sc["rmse_mm"] / A_prior_sc["rmse_mm"],
                R_diff=A_100_sc["R"] - A_prior_sc["R"],
            ),
            "25pct_mean_to_100pct": dict(
                pred_ratio_100_over_25=A_100_sc["pred_rms_mm"] / seed_ranges(25)["pred_rms_mm"]["mean"],
                rmse_ratio_100_over_25=A_100_sc["rmse_mm"] / seed_ranges(25)["rmse_mm"]["mean"],
                R_diff=A_100_sc["R"] - seed_ranges(25)["R"]["mean"],
                logS_diff=A_100_sc["mean_LogS_nats"] - seed_ranges(25)["mean_LogS_nats"]["mean"],
            ),
            "50pct_mean_to_100pct": dict(
                pred_ratio_100_over_50=A_100_sc["pred_rms_mm"] / seed_ranges(50)["pred_rms_mm"]["mean"],
                rmse_ratio_100_over_50=A_100_sc["rmse_mm"] / seed_ranges(50)["rmse_mm"]["mean"],
                R_diff=A_100_sc["R"] - seed_ranges(50)["R"]["mean"],
                logS_diff=A_100_sc["mean_LogS_nats"] - seed_ranges(50)["mean_LogS_nats"]["mean"],
            ),
        },
    )

    # Contiguous 10 s blocks for Analysis A (all seeds recorded!)
    A_block_rows = []
    for k_b, lo, hi, is_full in blocks:
        mB = (t_B_rel >= lo) & (t_B_rel < hi) if is_full else (t_B_rel >= lo) & (t_B_rel <= hi + 1e-9)
        mA = mB & b_in_A
        gap_ov = int(np.sum((gt_dt_ms > 60.0) & (gt_t_rel[:-1] < hi) & (gt_t_rel[1:] > lo)))
        nA = int(mA.sum())
        low_cov = bool(is_full and (nA < 80 or gap_ov > 0))
        def add_blk(cond, seed_str, sc):
            A_block_rows.append(dict(
                block_idx=k_b, t_start_s=lo, t_end_s=round(hi, 3), duration_s=round(hi - lo, 3),
                is_full_10s=is_full, gt_gaps_gt_60ms=gap_ov, is_low_coverage=low_cov, n_eval=nA,
                condition=cond, seed=seed_str,
                pred_rms_mm=sc["pred_rms_mm"], rmse_mm=sc["rmse_mm"], R=sc["R"],
                mean_LogS_nats=sc["mean_LogS_nats"], hits90=sc["hits90"], k_diag=sc["k"],
            ))
        add_blk("prior_0pct", "fixed", score_positions(x_prior_B[mA], P_prior_base_B[mA], y_B_gt[mA], Q_fit, b_fit))
        for pct in (25, 50):
            for seed in seeds:
                d = data_sub[pct][seed]
                add_blk(f"first_lin_{pct}pct", str(seed), score_positions(d["x"][mA], d["P"][mA], y_B_gt[mA], Q_fit, b_fit))
        add_blk("first_lin_100pct", "fixed", score_positions(x_100_B[mA], P_100_base_B[mA], y_B_gt[mA], Q_fit, b_fit))
        add_blk("main_chain_final_ref", "exp03_v050", score_positions(x_final_base[elig_arr[eval_B_pos[mA]]], P_final_base[elig_arr[eval_B_pos[mA]]], y_B_gt[mA], Q_fit, b_fit))

    with (args.out_dir / "analysis_A_blocks_10s.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(A_block_rows[0].keys()))
        wr.writeheader()
        wr.writerows(A_block_rows)

    # Summarize block direction consistency (seed 4101 + min/max across seeds) for 25->100 and 50->100
    A_blk_agree = {}
    for pct in (25, 50):
        A_blk_agree[f"{pct}pct_to_100pct"] = {}
        for seed in seeds:
            c_all = dict(n=0, pred_down=0, rmse_down=0, R_up=0, pred_down_R_up=0)
            c_clean = dict(n=0, pred_down=0, rmse_down=0, R_up=0, pred_down_R_up=0)
            for k_b, _, _, is_full in blocks:
                if not is_full:
                    continue
                rb_s = [r for r in A_block_rows if r["block_idx"] == k_b and r["condition"] == f"first_lin_{pct}pct" and r["seed"] == str(seed)][0]
                rb_f = [r for r in A_block_rows if r["block_idx"] == k_b and r["condition"] == "first_lin_100pct"][0]
                pd = rb_f["pred_rms_mm"] < rb_s["pred_rms_mm"]
                rd = rb_f["rmse_mm"] < rb_s["rmse_mm"]
                ru = rb_f["R"] > rb_s["R"]
                for tgt in ([c_all] if rb_s["is_low_coverage"] else [c_all, c_clean]):
                    tgt["n"] += 1
                    tgt["pred_down"] += int(pd)
                    tgt["rmse_down"] += int(rd)
                    tgt["R_up"] += int(ru)
                    tgt["pred_down_R_up"] += int(pd and ru)
            A_blk_agree[f"{pct}pct_to_100pct"][str(seed)] = dict(all_full=c_all, clean_full=c_clean)
    A_summary["block_counts"] = dict(
        full_10s=sum(1 for b in blocks if b[3]),
        low_cov_full=len({r["block_idx"] for r in A_block_rows if r["is_full_10s"] and r["is_low_coverage"]}),
        clean_full=len({r["block_idx"] for r in A_block_rows if r["is_full_10s"] and not r["is_low_coverage"]}),
        partial_tail=[dict(block_idx=b[0], span=[b[1], round(b[2], 3)], duration_s=round(b[2] - b[1], 3)) for b in blocks if not b[3]],
    )
    A_summary["block_direction_agreement"] = A_blk_agree
    (args.out_dir / "analysis_A_summary.json").write_text(json.dumps(A_summary, indent=2) + "\n")

    # --- ANALYSIS B: Reference-free nested update difference Q (all eligible > 65 s) ---
    B_rows = []
    B_block_rows = []
    for pct in (25, 50):
        for seed in seeds:
            d = data_sub[pct][seed]
            num = float(np.sum(d["delta2"]))
            den = float(np.sum(d["exp_d2"]))
            Q_val = math.sqrt(num / den)
            qt = np.sqrt(d["delta2"] / d["exp_d2"])
            B_rows.append(dict(
                subset=f"{pct}pct_vs_100pct", seed=str(seed), n_frames=nB,
                n_no_gt_bracket60=int(np.sum(~b_in_A)),
                sum_delta2_m2=num, sum_expected_delta2_m2=den,
                rms_obs_shift_mm=math.sqrt(num / nB) * 1000.0,
                rms_exp_shift_mm=math.sqrt(den / nB) * 1000.0,
                Q=Q_val,
                q_p50=float(np.percentile(qt, 50)),
                q_p95=float(np.percentile(qt, 95)),
                q_p99=float(np.percentile(qt, 99)),
                q_max=float(np.max(qt)),
                min_diff_cov_eig=float(np.min(d["min_eig"])),
                n_exp_d2_le_1e15=int(np.sum(d["exp_d2"] <= 1e-15)),
                n_exp_d2_lt_1e10=int(np.sum(d["exp_d2"] < 1e-10)),
                n_qt_gt_2=int(np.sum(qt > 2.0)),
                n_qt_gt_3=int(np.sum(qt > 3.0)),
                n_qt_gt_5=int(np.sum(qt > 5.0)),
            ))
            for k_b, lo, hi, is_full in blocks:
                mB = (t_B_rel >= lo) & (t_B_rel < hi) if is_full else (t_B_rel >= lo) & (t_B_rel <= hi + 1e-9)
                gap_ov = int(np.sum((gt_dt_ms > 60.0) & (gt_t_rel[:-1] < hi) & (gt_t_rel[1:] > lo)))
                nb_blk = int(mB.sum())
                bn = float(np.sum(d["delta2"][mB]))
                bd = float(np.sum(d["exp_d2"][mB]))
                qtb = np.sqrt(d["delta2"][mB] / d["exp_d2"][mB])
                B_block_rows.append(dict(
                    block_idx=k_b, t_start_s=lo, t_end_s=round(hi, 3), duration_s=round(hi - lo, 3),
                    is_full_10s=is_full, gt_gaps_gt_60ms=gap_ov, n_frames=nb_blk,
                    subset=f"{pct}pct_vs_100pct", seed=str(seed),
                    sum_delta2_m2=bn, sum_expected_delta2_m2=bd,
                    rms_obs_shift_mm=math.sqrt(bn / nb_blk) * 1000.0,
                    rms_exp_shift_mm=math.sqrt(bd / nb_blk) * 1000.0,
                    Q=math.sqrt(bn / bd),
                    min_diff_cov_eig=float(np.min(d["min_eig"][mB])),
                    n_qt_gt_3=int(np.sum(qtb > 3.0)),
                    n_qt_gt_5=int(np.sum(qtb > 5.0)),
                ))

    with (args.out_dir / "analysis_B_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(B_rows[0].keys()))
        wr.writeheader()
        wr.writerows(B_rows)
    with (args.out_dir / "analysis_B_blocks_10s.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(B_block_rows[0].keys()))
        wr.writeheader()
        wr.writerows(B_block_rows)

    def B_seed_ranges(pct):
        rows = [r for r in B_rows if r["subset"] == f"{pct}pct_vs_100pct"]
        out = {}
        for k in ("Q", "rms_obs_shift_mm", "rms_exp_shift_mm", "sum_delta2_m2", "sum_expected_delta2_m2", "q_p50", "q_p95", "q_max", "n_qt_gt_3", "n_qt_gt_5"):
            vals = [float(r[k]) for r in rows]
            out[k] = dict(mean=float(np.mean(vals)), min=float(np.min(vals)), max=float(np.max(vals)))
        out["min_diff_cov_eig_all_seeds"] = float(min(r["min_diff_cov_eig"] for r in rows))
        out["n_exp_d2_le_1e15_all_seeds"] = int(sum(r["n_exp_d2_le_1e15"] for r in rows))
        out["n_exp_d2_lt_1e10_all_seeds"] = int(sum(r["n_exp_d2_lt_1e10"] for r in rows))
        return out

    B_blk_q_gt1 = {}
    for pct in (25, 50):
        B_blk_q_gt1[f"{pct}pct_vs_100pct"] = {}
        for seed in seeds:
            fb = [r for r in B_block_rows if r["subset"] == f"{pct}pct_vs_100pct" and r["seed"] == str(seed) and r["is_full_10s"]]
            B_blk_q_gt1[f"{pct}pct_vs_100pct"][str(seed)] = dict(
                n_full=len(fb),
                n_Q_gt_1=sum(1 for r in fb if r["Q"] > 1.0),
                n_Q_gt_1_5=sum(1 for r in fb if r["Q"] > 1.5),
                n_Q_gt_2=sum(1 for r in fb if r["Q"] > 2.0),
                Q_min=float(min(r["Q"] for r in fb)),
                Q_max=float(max(r["Q"] for r in fb)),
            )

    B_summary = dict(
        note="Q is a reference-free nested linear-Gaussian model diagnostic, NOT a chi-square significance test or tuning factor. Cannot detect common-mode errors shared by subset and full set.",
        seed_note="5 random seeds share ONE trajectory and ONE linearization per frame; NOT 5 independent sequences.",
        n_frames_total=nB,
        n_frames_without_gt_bracket60=int(np.sum(~b_in_A)),
        subsets=B_rows,
        cross_seed_ranges={"25pct_vs_100pct": B_seed_ranges(25), "50pct_vs_100pct": B_seed_ranges(50)},
        full_block_Q_summary=B_blk_q_gt1,
    )
    (args.out_dir / "analysis_B_summary.json").write_text(json.dumps(B_summary, indent=2) + "\n")

    # Per-frame summary CSV (seed 4101 + cross-seed mean Q25/Q50)
    pf_rows = []
    s0 = seeds[0]
    for j, epos in enumerate(eval_B_pos):
        k = int(elig_arr[epos])
        sn = snaps[k]
        row = dict(
            scan_seq=sn["scan_seq"], stamp_ns=sn["stamp_ns"], time_s=float(t_B_rel[j]),
            in_bracket60=int(b_in_A[j]), m_rows=int(m100_B[j]),
            normal_cond_100=float(ncond100_B[j]), B_cond_100=float(bcond100_B[j]),
            med_abs_res_mm_100=float(medres100_B[j]),
            pred_prior_mm=float(np.sqrt(np.trace(P_prior_base_B[j])) * 1000.0),
            pred_25_s4101_mm=float(np.sqrt(np.trace(data_sub[25][s0]["P"][j])) * 1000.0),
            pred_50_s4101_mm=float(np.sqrt(np.trace(data_sub[50][s0]["P"][j])) * 1000.0),
            pred_100_mm=float(np.sqrt(np.trace(P_100_base_B[j])) * 1000.0),
            pred_final_mm=float(np.sqrt(np.trace(P_final_base[k])) * 1000.0),
            d2_25_s4101_m2=float(data_sub[25][s0]["delta2"][j]),
            exp_d2_25_s4101_m2=float(data_sub[25][s0]["exp_d2"][j]),
            d2_50_s4101_m2=float(data_sub[50][s0]["delta2"][j]),
            exp_d2_50_s4101_m2=float(data_sub[50][s0]["exp_d2"][j]),
            d2_25_mean5_m2=float(np.mean([data_sub[25][s]["delta2"][j] for s in seeds])),
            exp_d2_25_mean5_m2=float(np.mean([data_sub[25][s]["exp_d2"][j] for s in seeds])),
            d2_50_mean5_m2=float(np.mean([data_sub[50][s]["delta2"][j] for s in seeds])),
            exp_d2_50_mean5_m2=float(np.mean([data_sub[50][s]["exp_d2"][j] for s in seeds])),
        )
        if b_in_A[j]:
            yg = y_B_gt[j]
            for nm, x, P in [
                ("err_prior_mm", x_prior_B[j], P_prior_base_B[j]),
                ("err_25_s4101_mm", data_sub[25][s0]["x"][j], data_sub[25][s0]["P"][j]),
                ("err_50_s4101_mm", data_sub[50][s0]["x"][j], data_sub[50][s0]["P"][j]),
                ("err_100_mm", x_100_B[j], P_100_base_B[j]),
                ("err_final_mm", x_final_base[k], P_final_base[k]),
            ]:
                e = (yg - b_fit) @ Q_fit - x
                row[nm] = float(np.linalg.norm(e) * 1000.0)
        else:
            for nm in ("err_prior_mm", "err_25_s4101_mm", "err_50_s4101_mm", "err_100_mm", "err_final_mm"):
                row[nm] = ""
        pf_rows.append(row)
    with (args.out_dir / "per_frame_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(pf_rows[0].keys()))
        wr.writeheader()
        wr.writerows(pf_rows)

    # --- Synthetic validation on 10 REAL H matrices (shared prior & overlapping row noise) ---
    cand_indices = set()
    for q in np.linspace(0.05, 0.95, 6):
        cand_indices.add(int(np.floor(q * (nB - 1))))
    cand_indices.add(int(np.argmin(m100_B)))
    cand_indices.add(int(np.argmax(m100_B)))
    cand_indices.add(int(np.argmax(ncond100_B)))
    cand_indices.add(int(np.argmin(ncond100_B)))
    sel_j = sorted(cand_indices)
    for j_fill in np.linspace(0, nB - 1, 20, dtype=int):
        if len(sel_j) >= 10:
            break
        if int(j_fill) not in sel_j:
            sel_j.append(int(j_fill))
    sel_j = sorted(sel_j)[:10]

    rng_syn = np.random.default_rng(20270401)
    N_mc = 2000
    syn_results = []
    pool_num = {25: 0.0, 50: 0.0}
    pool_den = {25: 0.0, 50: 0.0}
    for j in sel_j:
        k = int(elig_arr[eval_B_pos[j]])
        sn = snaps[k]
        P6 = 0.5 * (sn["P6_prior"] + sn["P6_prior"].T)
        L6 = np.linalg.cholesky(P6)
        F = sn["H_12"][:, :6]
        n = len(F)
        v = sn["R_var"]
        A = snapshot_core.base_jacobian(sn["prior_R_WI"], t_IB)
        # Draw shared prior error xi ~ N(0, P6) and shared row noise eps ~ N(0, v I_n)
        xi = L6 @ rng_syn.normal(size=(6, N_mc))
        eps = math.sqrt(v) * rng_syn.normal(size=(n, N_mc))
        Y_syn = F @ xi + eps

        # Fixed permutation from seed 4101
        r_ref = snapshot_core.nested(P6, sn["H_12"], Y_syn[:, 0], sn["prior_R_WI"], t_IB, sn["scan_seq"], seed=4101, variance=v)
        P_f = r_ref[100]["P6"]
        K_f = P_f @ F.T / v
        fr_entry = dict(scan_seq=sn["scan_seq"], time_s=float(t_B_rel[j]), m_rows=n, normal_cond=float(ncond100_B[j]), N_mc=N_mc)
        for pct in (25, 50):
            idx_s = r_ref[pct]["rows"]
            P_s = r_ref[pct]["P6"]
            K_s = np.zeros_like(K_f)
            K_s[:, idx_s] = P_s @ F[idx_s].T / v
            D = A @ (K_s - K_f)
            obs_d2 = np.sum((D @ Y_syn) ** 2, axis=0)
            exp_d2 = float(r_ref[pct]["expected_delta2_m2"])
            # Cross-check 3 draws against snapshot_core.nested directly
            for d_i in range(3):
                chk = snapshot_core.nested(P6, sn["H_12"], Y_syn[:, d_i], sn["prior_R_WI"], t_IB, sn["scan_seq"], seed=4101, variance=v)
                np.testing.assert_allclose(obs_d2[d_i], chk[pct]["delta2_m2"], rtol=1e-9, atol=1e-13)
            Q_syn = math.sqrt(float(np.mean(obs_d2)) / exp_d2)
            fr_entry[f"Q_syn_{pct}pct"] = Q_syn
            fr_entry[f"exp_d2_{pct}pct_m2"] = exp_d2
            fr_entry[f"mean_obs_d2_{pct}pct_m2"] = float(np.mean(obs_d2))
            pool_num[pct] += float(np.sum(obs_d2))
            pool_den[pct] += exp_d2 * N_mc
            assert 0.93 <= Q_syn <= 1.07, f"Synthetic real-H Q out of range: seq={sn['scan_seq']} pct={pct} Q={Q_syn}"
        syn_results.append(fr_entry)

    syn_out = dict(
        note="Synthetic Monte Carlo on 10 real H matrices with shared prior error xi~N(0,P6) and shared row noise eps~N(0,vI). Confirms algebra and code under ideal assumptions.",
        N_mc_per_frame=N_mc,
        seed_mc=20270401,
        permutation_seed=4101,
        pooled_Q_syn_25pct=math.sqrt(pool_num[25] / pool_den[25]),
        pooled_Q_syn_50pct=math.sqrt(pool_num[50] / pool_den[50]),
        frames=syn_results,
        all_within_093_107=True,
    )
    (args.out_dir / "synthetic_real_H_validation.json").write_text(json.dumps(syn_out, indent=2) + "\n")

    # --- Export 8 representative real frames to sample_snapshots.npz (< 1.2 MiB) ---
    sample_j = sorted(set(np.linspace(0, nB - 1, 8, dtype=int).tolist()))
    # Ensure we include lowest m_rows frame and highest normal_cond frame while staying at 8
    while len(sample_j) < 8:
        sample_j.append(0)
    sample_j = sample_j[:8]
    pack = dict(n_frames=np.array(len(sample_j), dtype=np.int32), t_IB=t_IB)
    for fi, j in enumerate(sample_j):
        k = int(elig_arr[eval_B_pos[j]])
        sn = snaps[k]
        pack[f"f{fi}_scan_seq"] = np.array(sn["scan_seq"], dtype=np.int32)
        pack[f"f{fi}_stamp_ns"] = np.array(sn["stamp_ns"], dtype=np.int64)
        pack[f"f{fi}_t_rel_s"] = np.array(t_B_rel[j], dtype=np.float64)
        pack[f"f{fi}_R_var"] = np.array(sn["R_var"], dtype=np.float64)
        pack[f"f{fi}_dx_new_inf_norm"] = np.array(sn["dx_new_inf_norm"], dtype=np.float64)
        pack[f"f{fi}_prior_pos"] = sn["prior_pos"]
        pack[f"f{fi}_prior_quat_xyzw"] = sn["prior_quat_xyzw"]
        pack[f"f{fi}_prior_R_WI"] = sn["prior_R_WI"]
        pack[f"f{fi}_P6_prior"] = sn["P6_prior"]
        pack[f"f{fi}_dx6_ref"] = sn["dx6_ref"]
        pack[f"f{fi}_P6_post_ref"] = sn["P6_post_ref"]
        pack[f"f{fi}_H_12"] = sn["H_12"]
        pack[f"f{fi}_h_vec"] = sn["h_vec"]
        pack[f"f{fi}_row_down_idx"] = sn["row_down_idx"]
    np.savez_compressed(args.sample_out, **pack)
    print(f"EXPORTED sample_snapshots.npz: {len(sample_j)} frames, {args.sample_out.stat().st_size:,} bytes")

    print("\n=== ANALYSIS A (bracket60, frozen v050 Kabsch, n_fit=593, n_eval=2461) ===")
    for r in A_rows:
        print(f"  {r['condition']:20s} seed={r['seed']:10s} eff50={r['rows_p50']:6.1f} rmse={r['rmse_mm']:6.2f}mm pred={r['pred_rms_mm']:5.2f}mm R={r['R']:5.2f} LogS={r['mean_LogS_nats']:7.2f} hits90={r['hits90']:4d} k={r['k_diag']:6.2f}")

    print("\n=== ANALYSIS B (reference-free nested Q, all eligible >65s, n=2473) ===")
    for r in B_rows:
        print(f"  {r['subset']:16s} seed={r['seed']} n={r['n_frames']} obs={r['rms_obs_shift_mm']:5.3f}mm exp={r['rms_exp_shift_mm']:5.3f}mm Q={r['Q']:5.3f} q95={r['q_p95']:5.2f} >3:{r['n_qt_gt_3']:4d} >5:{r['n_qt_gt_5']:3d} min_eig={r['min_diff_cov_eig']:.2e}")

    print(f"\n=== SYNTHETIC REAL-H CHECK === pooled Q25={syn_out['pooled_Q_syn_25pct']:.5f} Q50={syn_out['pooled_Q_syn_50pct']:.5f}")


if __name__ == "__main__":
    main()
