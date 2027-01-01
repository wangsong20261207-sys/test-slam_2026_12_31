#!/usr/bin/env python3
"""Independent deep audit, v050-vs-reference check, latency/reconciliation, and 10 s block pairing for exp03.

Uses Python stdlib + NumPy + SciPy only (no pandas). Assertions enabled (run with python -B).
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parent
IN = ROOT / "inputs"
PRE = json.loads((IN / "pre_registration.json").read_text(encoding="utf-8"))
T0 = float(PRE["input_selection"]["t_lidar_first_header_s"])
T_IB = np.array(json.loads((IN / "frames.json").read_text(encoding="utf-8"))["T_IB"], dtype=float)
GT = np.loadtxt(IN / "gt-tum.txt")
MED_CHI2, HI_CHI2 = chi2.ppf([0.50, 0.90], 3)


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def quantiles(arr):
    a = np.asarray(arr, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return {}
    return dict(
        n=int(len(a)),
        mean=float(a.mean()),
        min=float(a.min()),
        p5=float(np.percentile(a, 5)),
        p25=float(np.percentile(a, 25)),
        p50=float(np.percentile(a, 50)),
        p75=float(np.percentile(a, 75)),
        p95=float(np.percentile(a, 95)),
        p99=float(np.percentile(a, 99)),
        max=float(a.max()),
    )


def load_run_full(path: Path, archived=False):
    def get(name):
        return gzip.decompress((path / (name + ".gz")).read_bytes()) if archived else (path / name).read_bytes()

    meta = json.loads((path / "replay_meta.json").read_text(encoding="utf-8"))
    for name, key in [("telemetry.csv", "telemetry_csv"), ("traj.SQUARE", "square"), ("belief_odom.csv", "belief_odom_csv")]:
        b = get(name)
        assert sha256_bytes(b) == meta[key + "_sha256"], (path.name, name)

    telem = list(csv.DictReader(io.StringIO(get("telemetry.csv").decode("utf-8"))))
    pub = [r for r in telem if int(r["published"]) == 1]
    bo = list(csv.DictReader(io.StringIO(get("belief_odom.csv").decode("utf-8"))))
    sq = np.loadtxt(io.BytesIO(get("traj.SQUARE")))
    assert len(pub) == len(bo) == len(sq)
    ns = np.array([int(r["stamp_ns"]) for r in bo], dtype=np.int64)
    return dict(meta=meta, telem=telem, pub=pub, bo=bo, sq=sq, ns=ns)


def audit_belief_odom_and_cov(run):
    bo = run["bo"]
    sq = run["sq"]
    N = len(sq)
    b_cols = [f"belief_c{i}{j}" for i in range(6) for j in range(6)]
    o_cols = [f"odom_c{i}{j}" for i in range(6) for j in range(6)]
    P_b = np.array([[float(r[c]) for c in b_cols] for r in bo], dtype=float).reshape(N, 6, 6)
    P_o = np.array([[float(r[c]) for c in o_cols] for r in bo], dtype=float).reshape(N, 6, 6)
    pose_diff = float(max(float(r["odom_pose_max_abs_diff"]) for r in bo))
    assert pose_diff == 0.0

    perm = [3, 4, 5, 0, 1, 2]
    mapped = P_b[:, perm][:, :, perm]
    odom_first_zero = float(np.max(np.abs(P_o[0])))
    odom_lag1_diff = float(np.max(np.abs(P_o[1:] - mapped[:-1])))
    odom_curr_min_diff = float(np.min(np.max(np.abs(P_o[1:] - mapped[1:]), axis=(1, 2))))
    assert odom_first_zero == 0.0 and odom_lag1_diff == 0.0 and odom_curr_min_diff > 0.0

    P_sq = np.zeros((N, 6, 6), dtype=float)
    ii, jj = np.tril_indices(6)
    P_sq[:, ii, jj] = P_sq[:, jj, ii] = sq[:, 8:]
    sym_b = float(np.max(np.abs(P_b - P_b.transpose(0, 2, 1))))
    sym_sq = float(np.max(np.abs(P_sq - P_sq.transpose(0, 2, 1))))
    eigs_b6 = np.linalg.eigvalsh(0.5 * (P_b + P_b.transpose(0, 2, 1)))
    eigs_sq6 = np.linalg.eigvalsh(0.5 * (P_sq + P_sq.transpose(0, 2, 1)))
    assert eigs_b6.min() > 0.0 and eigs_sq6.min() > 0.0
    np.linalg.cholesky(P_b)
    np.linalg.cholesky(P_sq)

    R_WI = Rotation.from_quat(sq[:, 4:8]).as_matrix()
    J = np.zeros((N, 6, 6), dtype=float)
    J[:, :3, :3] = R_WI.transpose(0, 2, 1)
    J[:, 3:, 3:] = np.eye(3)
    single_J_diff = float(np.max(np.abs(J @ P_b @ J.transpose(0, 2, 1) - P_sq)))
    assert single_J_diff < 1e-12
    return dict(
        n_frames=N,
        belief_odom_pose_max_abs_diff=pose_diff,
        odom_first_frame_max_abs=odom_first_zero,
        odom_lag1_permuted_max_abs_diff=odom_lag1_diff,
        odom_curr_permuted_min_max_abs_diff=odom_curr_min_diff,
        sym_max_abs_belief=sym_b,
        sym_max_abs_square=sym_sq,
        min_eig_belief_6x6=float(eigs_b6.min()),
        min_eig_square_6x6=float(eigs_sq6.min()),
        single_J_recompute_max_abs_diff=single_J_diff,
    )


def compare_v050_vs_ref(v050, ref):
    same_ns = bool(np.array_equal(v050["ns"], ref["ns"]))
    common_ns, i1, i2 = np.intersect1d(v050["ns"], ref["ns"], return_indices=True)
    pos_diff_mm = 1000.0 * np.linalg.norm(v050["sq"][i1, 1:4] - ref["sq"][i2, 1:4], axis=1)
    R1 = Rotation.from_quat(v050["sq"][i1, 4:8]).as_matrix()
    R2 = Rotation.from_quat(ref["sq"][i2, 4:8]).as_matrix()
    att_diff_deg = np.degrees(Rotation.from_matrix(R1.transpose(0, 2, 1) @ R2).magnitude())
    P1 = np.zeros((len(i1), 6, 6))
    P2 = np.zeros((len(i2), 6, 6))
    ii, jj = np.tril_indices(6)
    P1[:, ii, jj] = P1[:, jj, ii] = v050["sq"][i1, 8:]
    P2[:, ii, jj] = P2[:, jj, ii] = ref["sq"][i2, 8:]
    cov_fro = np.linalg.norm(P1 - P2, axis=(1, 2))
    eff1 = np.array([int(v050["pub"][k]["final_eff_pts"]) for k in i1])
    eff2 = np.array([int(ref["pub"][k]["final_eff_pts"]) for k in i2])
    eff_diff = np.abs(eff1 - eff2)

    lat1 = np.array([float(r["t_total_node_ms"]) for r in v050["pub"]])
    lat2 = np.array([float(r["t_total_node_ms"]) for r in ref["pub"]])
    pre1 = np.array([float(r["t_preprocess_ms"]) for r in v050["pub"]])
    pre2 = np.array([float(r["t_preprocess_ms"]) for r in ref["pub"]])

    out = dict(
        timestamps_exact_equal=same_ns,
        common_frames=int(len(common_ns)),
        v050_only_frames=int(len(v050["ns"]) - len(common_ns)),
        ref_only_frames=int(len(ref["ns"]) - len(common_ns)),
        binary_sha256_v050=v050["meta"]["binary_sha256"],
        binary_sha256_ref=ref["meta"]["binary_sha256"],
        binary_sha256_equal=(v050["meta"]["binary_sha256"] == ref["meta"]["binary_sha256"]),
        config_sha256_v050=v050["meta"]["config_sha256"],
        config_sha256_ref=ref["meta"]["config_sha256"],
        config_sha256_equal=(v050["meta"]["config_sha256"] == ref["meta"]["config_sha256"]),
        square_sha256_v050=v050["meta"]["square_sha256"],
        square_sha256_ref=ref["meta"]["square_sha256"],
        square_sha256_equal=(v050["meta"]["square_sha256"] == ref["meta"]["square_sha256"]),
        belief_odom_sha256_v050=v050["meta"]["belief_odom_csv_sha256"],
        belief_odom_sha256_ref=ref["meta"]["belief_odom_csv_sha256"],
        belief_odom_sha256_equal=(v050["meta"]["belief_odom_csv_sha256"] == ref["meta"]["belief_odom_csv_sha256"]),
        telemetry_sha256_v050=v050["meta"]["telemetry_csv_sha256"],
        telemetry_sha256_ref=ref["meta"]["telemetry_csv_sha256"],
        pos_diff_mm=quantiles(pos_diff_mm),
        att_diff_deg=quantiles(att_diff_deg),
        cov_6x6_fro_diff=quantiles(cov_fro),
        eff_pts_abs_diff=quantiles(eff_diff),
        wall_replay_s=dict(v050=float(v050["meta"]["wall_replay_s"]), ref=float(ref["meta"]["wall_replay_s"])),
        node_ms_p50_p95=dict(v050=np.percentile(lat1, [50, 95]).tolist(), ref=np.percentile(lat2, [50, 95]).tolist()),
        pre_plus_node_ms_p50_p95=dict(v050=np.percentile(pre1 + lat1, [50, 95]).tolist(), ref=np.percentile(pre2 + lat2, [50, 95]).tolist()),
        first_diff_idx=(None if (pos_diff_mm.max() == 0 and att_diff_deg.max() == 0 and cov_fro.max() == 0 and eff_diff.max() == 0)
                        else int(np.flatnonzero((pos_diff_mm > 0) | (att_diff_deg > 0) | (cov_fro > 0) | (eff_diff > 0))[0])),
    )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v050-only", action="store_true")
    parser.add_argument("--runs", type=Path, default=ROOT / "runs")
    parser.add_argument("--comparison", type=Path, default=ROOT / "comparison")
    parser.add_argument("--out", type=Path, default=ROOT / "work_eval")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Assertions must be enabled (do not pass -O)")
    args.out.mkdir(parents=True, exist_ok=True)

    ref = load_run_full(ROOT / "reference", archived=True)
    v050 = load_run_full(args.runs / "v050", archived=False)
    v050_cmp = compare_v050_vs_ref(v050, ref)
    (args.out / "v050_vs_reference.json").write_text(json.dumps(v050_cmp, indent=2, allow_nan=False) + "\n")
    print("V050_VS_REF:", json.dumps({
        "square_sha256_equal": v050_cmp["square_sha256_equal"],
        "belief_odom_sha256_equal": v050_cmp["belief_odom_sha256_equal"],
        "binary_sha256_equal": v050_cmp["binary_sha256_equal"],
        "max_pos_diff_mm": v050_cmp["pos_diff_mm"]["max"],
        "max_att_diff_deg": v050_cmp["att_diff_deg"]["max"],
        "max_cov_fro_diff": v050_cmp["cov_6x6_fro_diff"]["max"],
        "max_eff_pts_diff": v050_cmp["eff_pts_abs_diff"]["max"],
        "wall_s": v050_cmp["wall_replay_s"],
        "node_ms_p50_p95": v050_cmp["node_ms_p50_p95"],
    }, indent=2))
    if args.v050_only:
        return

    runs = {"v025": load_run_full(args.runs / "v025"), "v050": v050, "v100": load_run_full(args.runs / "v100")}

    # 1. Read compare_exp03.py outputs & verify independently
    comp_rows = list(csv.DictReader((args.comparison / "comparison.csv").open(encoding="utf-8")))
    paired_rows = list(csv.DictReader((args.comparison / "paired.csv").open(encoding="utf-8")))
    counts_json = json.loads((args.comparison / "counts.json").read_text(encoding="utf-8"))

    # Independent recomputation of bracket60 rows from paired.csv
    for r in comp_rows:
        if r["protocol"] != "bracket60":
            continue
        lbl = r["label"]
        err = np.array([float(p[f"{lbl}_err_mm"]) for p in paired_rows])
        pred = np.array([float(p[f"{lbl}_pred_mm"]) for p in paired_rows])
        nees = np.array([float(p[f"{lbl}_nees"]) for p in paired_rows])
        ls = np.array([float(p[f"{lbl}_logS"]) for p in paired_rows])
        eff = np.array([float(p[f"{lbl}_eff_pts"]) for p in paired_rows])
        rmse_chk = float(np.sqrt(np.mean(err ** 2)))
        pred_chk = float(np.sqrt(np.mean(pred ** 2)))
        ratio_chk = rmse_chk / pred_chk
        k_chk = float(np.median(nees) / MED_CHI2)
        hits_chk = int(np.sum(nees <= HI_CHI2))
        ls_chk = float(np.mean(ls))
        eff_med_chk = float(np.median(eff))
        assert len(paired_rows) == int(r["n_eval"])
        np.testing.assert_allclose(rmse_chk, float(r["rmse_mm"]), rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(pred_chk, float(r["pred_mm"]), rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(ratio_chk, float(r["ratio"]), rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(k_chk, float(r["k"]), rtol=1e-9, atol=1e-9)
        assert hits_chk == int(r["hits90"])
        np.testing.assert_allclose(ls_chk, float(r["mean_LogS_nats"]), rtol=1e-9, atol=1e-9)
        np.testing.assert_allclose(eff_med_chk, float(r["effective_median"]), rtol=1e-9, atol=1e-9)

    # 2. Full per-tier reconciliation, covariance audit, and latency
    gt_t = GT[:, 0]
    common_eval_ns = {int(p["stamp_ns"]) for p in paired_rows}
    recon = {}
    recon_csv_rows = []
    cov_audits = {}
    for lbl in ("v025", "v050", "v100"):
        run = runs[lbl]
        cov_audits[lbl] = audit_belief_odom_and_cov(run)
        tel = run["telem"]
        pub = run["pub"]
        status_counts = {str(k): int(v) for k, v in sorted(Counter(r["status"] for r in tel).items())}
        assert sum(status_counts.values()) == 3123
        sync_modes = {str(k): int(v) for k, v in sorted(Counter(r["sync_end_mode"] for r in tel).items())}
        not_upd = [r for r in tel if int(r["updated_ok"]) == 0]
        assert all(r["final_eff_pts"].strip() == "" for r in not_upd)
        assert all(r["post_tr_Ppos_m2"].strip() == "" for r in not_upd)

        ok_rows = [r for r in pub if int(r["updated_ok"]) == 1 and r["status"] == "OK"]
        ns_pub = run["ns"]
        t_pub = ns_pub * 1e-9
        inside = (t_pub >= gt_t[0]) & (t_pub <= gt_t[-1])
        ri = np.clip(np.searchsorted(gt_t, t_pub), 1, len(gt_t) - 1)
        dt_gt = gt_t[ri] - gt_t[ri - 1]
        pick = np.where(t_pub - gt_t[ri - 1] <= gt_t[ri] - t_pub, ri - 1, ri)
        nn10 = inside & (np.abs(t_pub - gt_t[pick]) <= 0.010)
        b60 = inside & (dt_gt <= 0.060)

        pre_ms = np.array([float(r["t_preprocess_ms"]) for r in pub])
        node_ms = np.array([float(r["t_total_node_ms"]) for r in pub])
        tot_ms = pre_ms + node_ms
        eff_all = np.array([float(r["final_eff_pts"]) for r in ok_rows])
        down_all = np.array([float(r["downsampled_pts"]) for r in ok_rows])
        kdt_end = np.array([float(r["map_size_after"]) for r in ok_rows])
        eff_eval = np.array([float(p[f"{lbl}_eff_pts"]) for p in paired_rows])
        iter_counts = {str(k): int(v) for k, v in sorted(Counter(int(r["iter_count"]) for r in ok_rows).items())}
        at_limit = sum(1 for r in ok_rows if r["converged"] == "0")
        lidar_lb = int(tel[-1]["lidar_loopback_cnt"])
        imu_lb = int(tel[-1]["imu_loopback_cnt"])
        neg_dt_scans = sum(1 for r in tel if int(r["neg_dt_clamped_pts"]) > 0)
        neg_dt_pts = sum(int(r["neg_dt_clamped_pts"]) for r in tel)
        ring_oob = sum(int(r["ring_oob_pts"]) for r in tel)

        gt_100_pre_plus_node = int(np.sum(tot_ms > 100.0))
        gt_100_node_only = int(np.sum(node_ms > 100.0))

        recon[lbl] = dict(
            filter_size_surf_m=float(run["meta"]["params"]["filter_size_surf"]),
            binary_sha256=run["meta"]["binary_sha256"],
            config_sha256=run["meta"]["config_sha256"],
            square_sha256=run["meta"]["square_sha256"],
            raw_scans=len(tel),
            imu_sent=int(run["meta"]["imu_sent"]),
            ack_count=int(run["meta"]["ack_count"]),
            status_counts=status_counts,
            sync_end_mode_counts=sync_modes,
            neg_dt_clamped_scans=neg_dt_scans,
            neg_dt_clamped_pts_total=neg_dt_pts,
            ring_oob_pts_total=ring_oob,
            lidar_loopback_cnt_final=lidar_lb,
            imu_loopback_cnt_final=imu_lb,
            published=len(pub),
            valid_updates=len(ok_rows),
            update_failed_no_writeback=sum(1 for r in tel if r["status"].startswith("UPDATE_FAILED")),
            at_iter_limit=at_limit,
            iter_count_counts=iter_counts,
            converged_rate=float((len(ok_rows) - at_limit) / len(ok_rows)),
            in_gt=int(inside.sum()),
            outside_gt=int((~inside).sum()),
            bracket60_matched=int(b60.sum()),
            bracket60_excluded_gap=int((inside & (~b60)).sum()),
            nn10_matched=int(nn10.sum()),
            nn10_unmatched=int((inside & (~nn10)).sum()),
            common_valid=int(counts_json["common_valid"]),
            common_bracket60_eval=len(common_eval_ns),
            downsampled_pts_all_valid=quantiles(down_all),
            final_eff_pts_all_valid=quantiles(eff_all),
            final_eff_pts_common_bracket60_eval=quantiles(eff_eval),
            ikdtree_map_size_after_note="Includes unremoved invalid nodes; MUST NOT substitute for final_eff_pts.",
            ikdtree_map_size_after=quantiles(kdt_end),
            wall_replay_s=float(run["meta"]["wall_replay_s"]),
            preprocess_ms=quantiles(pre_ms),
            node_main_loop_ms=quantiles(node_ms),
            pre_plus_node_ms=quantiles(tot_ms),
            frames_node_gt_100ms=gt_100_node_only,
            frames_pre_plus_node_gt_100ms=gt_100_pre_plus_node,
            frac_pre_plus_node_gt_100ms=float(gt_100_pre_plus_node / len(tot_ms)),
            offline_latency_caveat="Offline replay wall speed and per-frame timings are NOT real-time deployment guarantees.",
        )
        recon_csv_rows.append(dict(
            tier=lbl,
            filter_size_surf_m=recon[lbl]["filter_size_surf_m"],
            raw_scans=len(tel),
            skip_first_scan=status_counts.get("SKIP_FIRST_SCAN", 0),
            skip_imu_init=status_counts.get("SKIP_IMU_INIT", 0),
            skip_map_init=status_counts.get("SKIP_MAP_INIT", 0),
            skip_empty=status_counts.get("SKIP_EMPTY_UNDISTORT", 0),
            skip_few_down=status_counts.get("SKIP_FEW_DOWNSAMPLED", 0),
            update_failed=recon[lbl]["update_failed_no_writeback"],
            valid_updates=len(ok_rows),
            at_iter_limit=at_limit,
            published=len(pub),
            in_gt=int(inside.sum()),
            outside_gt=int((~inside).sum()),
            bracket60_matched=int(b60.sum()),
            bracket60_excluded_gap=int((inside & (~b60)).sum()),
            nn10_matched=int(nn10.sum()),
            nn10_unmatched=int((inside & (~nn10)).sum()),
            common_valid=int(counts_json["common_valid"]),
            common_eval_b60=len(common_eval_ns),
            eff_pts_eval_p50=recon[lbl]["final_eff_pts_common_bracket60_eval"]["p50"],
            downsampled_p50=recon[lbl]["downsampled_pts_all_valid"]["p50"],
            wall_replay_s=round(recon[lbl]["wall_replay_s"], 3),
            pre_ms_p50=round(recon[lbl]["preprocess_ms"]["p50"], 3),
            pre_ms_p95=round(recon[lbl]["preprocess_ms"]["p95"], 3),
            node_ms_p50=round(recon[lbl]["node_main_loop_ms"]["p50"], 3),
            node_ms_p95=round(recon[lbl]["node_main_loop_ms"]["p95"], 3),
            sum_ms_p50=round(recon[lbl]["pre_plus_node_ms"]["p50"], 3),
            sum_ms_p95=round(recon[lbl]["pre_plus_node_ms"]["p95"], 3),
            sum_ms_max=round(recon[lbl]["pre_plus_node_ms"]["max"], 3),
            sum_gt_100ms_n=gt_100_pre_plus_node,
            sum_gt_100ms_pct=round(100.0 * gt_100_pre_plus_node / len(tot_ms), 3),
        ))

    (args.out / "latency_and_reconciliation.json").write_text(json.dumps(dict(tiers=recon, covariance_audits=cov_audits), indent=2, allow_nan=False) + "\n")
    with (args.out / "latency_and_reconciliation.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(recon_csv_rows[0].keys()))
        wr.writeheader()
        wr.writerows(recon_csv_rows)

    # 3. Pairwise H1 summary across all 3 protocols
    by_proto = {}
    for r in comp_rows:
        p = r["protocol"]
        by_proto.setdefault(p, {})[r["label"]] = {
            k: (int(r[k]) if k in ("n_fit", "n_eval", "hits90") else (r[k] if k in ("label", "protocol") else float(r[k])))
            for k in r.keys()
        }
    pairwise = {}
    pairs = [("v025", "v050"), ("v050", "v100"), ("v025", "v100")]
    for p_name, tbl in by_proto.items():
        pairwise[p_name] = {}
        for hi, lo in pairs:
            a, b = tbl[hi], tbl[lo]
            eff_up = a["effective_median"] > b["effective_median"]
            pred_dn = a["pred_mm"] < b["pred_mm"]
            r_up = a["ratio"] > b["ratio"]
            rmse_dn = a["rmse_mm"] < b["rmse_mm"]
            pairwise[p_name][f"{hi}_vs_{lo}"] = dict(
                denser=hi, sparser=lo,
                eff_pts_diff=a["effective_median"] - b["effective_median"],
                eff_pts_ratio=a["effective_median"] / b["effective_median"],
                rmse_diff_mm=a["rmse_mm"] - b["rmse_mm"],
                rmse_ratio=a["rmse_mm"] / b["rmse_mm"],
                pred_diff_mm=a["pred_mm"] - b["pred_mm"],
                pred_ratio=a["pred_mm"] / b["pred_mm"],
                ratio_R_diff=a["ratio"] - b["ratio"],
                ratio_R_mult=a["ratio"] / b["ratio"],
                k_diff=a["k"] - b["k"],
                k_ratio=a["k"] / b["k"],
                logS_diff_nats=a["mean_LogS_nats"] - b["mean_LogS_nats"],
                hits90_pair=[a["hits90"], b["hits90"]],
                n_eval=a["n_eval"],
                denser_has_more_eff_pts=eff_up,
                denser_has_lower_pred_mm=pred_dn,
                denser_has_lower_rmse_mm=rmse_dn,
                denser_has_higher_R=r_up,
                h1_closed_loop_pattern_pred_down_R_up=bool(eff_up and pred_dn and r_up),
            )

    summary = dict(
        independent_recomputation_verified=True,
        tolerance="rtol=1e-9, atol=1e-9",
        pre_defined_metric_R="RMSE / sqrt(mean(tr(P_pp)))",
        by_protocol=by_proto,
        pairwise_comparisons=pairwise,
        counts=counts_json,
        scientific_caveats=[
            "Changing filter_size_surf also alters subsequent ikd-Tree map building and point-to-plane matching (closed-loop).",
            "This experiment tests the H1 closed-loop empirical pattern only; it CANNOT prove duplicate/correlated observations are the root cause.",
            "Oxford Spires official GT nominal accuracy is ~1-2 cm; do NOT treat k as a filter tuning target.",
            "No filter update formulas were modified; no H2-H4 experiments, 2D robot adaptation, or new algorithms were performed.",
        ],
    )
    (args.out / "summary_exp03.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")

    # 4. Contiguous 10 s block pairing from t_rel = 65 s (using frozen global-aligned residuals from paired.csv)
    t_rel = np.array([float(p["time_s"]) for p in paired_rows])
    gt_t_rel = gt_t - T0
    gt_dt_ms = np.diff(gt_t) * 1000.0
    max_t_rel = float(t_rel.max())
    blocks = []
    lo = 65.0
    while lo + 10.0 <= max_t_rel + 1e-9:
        blocks.append((len(blocks), lo, lo + 10.0, True))
        lo += 10.0
    if max_t_rel > lo + 1e-9:
        blocks.append((len(blocks), lo, max_t_rel, False))

    block_rows = []
    for k_b, lo, hi, is_full in blocks:
        if is_full:
            mask = (t_rel >= lo) & (t_rel < hi)
        else:
            mask = (t_rel >= lo) & (t_rel <= hi + 1e-9)
        idx = np.flatnonzero(mask)
        n_fr = len(idx)
        # Check if any GT gap > 60 ms overlaps [lo, hi)
        gap_overlap = int(np.sum((gt_dt_ms > 60.0) & (gt_t_rel[:-1] < hi) & (gt_t_rel[1:] > lo)))
        low_cov = bool(is_full and (n_fr < 80 or gap_overlap > 0))
        row = dict(
            block_idx=k_b,
            t_start_s=lo,
            t_end_s=round(hi, 3),
            duration_s=round(hi - lo, 3),
            is_full_10s=is_full,
            gt_gaps_gt_60ms=gap_overlap,
            is_low_coverage=low_cov,
            n_frames=n_fr,
        )
        for lbl in ("v025", "v050", "v100"):
            err = np.array([float(paired_rows[j][f"{lbl}_err_mm"]) for j in idx])
            pred = np.array([float(paired_rows[j][f"{lbl}_pred_mm"]) for j in idx])
            nees = np.array([float(paired_rows[j][f"{lbl}_nees"]) for j in idx])
            ls = np.array([float(paired_rows[j][f"{lbl}_logS"]) for j in idx])
            eff = np.array([float(paired_rows[j][f"{lbl}_eff_pts"]) for j in idx])
            rmse = float(np.sqrt(np.mean(err ** 2)))
            prms = float(np.sqrt(np.mean(pred ** 2)))
            row[f"{lbl}_eff_p50"] = float(np.median(eff))
            row[f"{lbl}_rmse_mm"] = rmse
            row[f"{lbl}_pred_mm"] = prms
            row[f"{lbl}_R"] = rmse / prms
            row[f"{lbl}_k"] = float(np.median(nees) / MED_CHI2)
            row[f"{lbl}_logS"] = float(np.mean(ls))
        for hi_l, lo_l in pairs:
            row[f"dR_{hi_l}_minus_{lo_l}"] = row[f"{hi_l}_R"] - row[f"{lo_l}_R"]
            row[f"dPred_{hi_l}_minus_{lo_l}"] = row[f"{hi_l}_pred_mm"] - row[f"{lo_l}_pred_mm"]
            row[f"dRMSE_{hi_l}_minus_{lo_l}"] = row[f"{hi_l}_rmse_mm"] - row[f"{lo_l}_rmse_mm"]
        block_rows.append(row)

    with (args.out / "block_10s_analysis.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(block_rows[0].keys()))
        wr.writeheader()
        wr.writerows(block_rows)

    def summarize_blocks(sub_rows):
        res = {}
        n_b = len(sub_rows)
        for hi_l, lo_l in pairs:
            res[f"{hi_l}_vs_{lo_l}"] = dict(
                n_blocks=n_b,
                eff_pts_higher=sum(1 for r in sub_rows if r[f"{hi_l}_eff_p50"] > r[f"{lo_l}_eff_p50"]),
                pred_lower=sum(1 for r in sub_rows if r[f"{hi_l}_pred_mm"] < r[f"{lo_l}_pred_mm"]),
                rmse_lower=sum(1 for r in sub_rows if r[f"{hi_l}_rmse_mm"] < r[f"{lo_l}_rmse_mm"]),
                R_higher=sum(1 for r in sub_rows if r[f"{hi_l}_R"] > r[f"{lo_l}_R"]),
                k_higher=sum(1 for r in sub_rows if r[f"{hi_l}_k"] > r[f"{lo_l}_k"]),
                logS_higher=sum(1 for r in sub_rows if r[f"{hi_l}_logS"] > r[f"{lo_l}_logS"]),
                pred_down_and_R_up=sum(1 for r in sub_rows if (r[f"{hi_l}_pred_mm"] < r[f"{lo_l}_pred_mm"]) and (r[f"{hi_l}_R"] > r[f"{lo_l}_R"])),
            )
        return res

    full_blocks = [r for r in block_rows if r["is_full_10s"]]
    clean_full = [r for r in full_blocks if not r["is_low_coverage"]]
    low_cov_blocks = [r for r in full_blocks if r["is_low_coverage"]]
    partial_blocks = [r for r in block_rows if not r["is_full_10s"]]
    block_summary = dict(
        note="Adjacent 10 s blocks share map/trajectory history and are NOT statistically independent trials; used only to assess directional consistency across time.",
        total_full_10s_blocks=len(full_blocks),
        low_coverage_definition="n_frames < 80 OR overlaps >=1 GT gap > 60 ms",
        low_coverage_full_blocks=[dict(block_idx=r["block_idx"], span=[r["t_start_s"], r["t_end_s"]], n_frames=r["n_frames"], gt_gaps_gt_60ms=r["gt_gaps_gt_60ms"]) for r in low_cov_blocks],
        final_partial_blocks=partial_blocks,
        agreement_all_full_10s=summarize_blocks(full_blocks),
        agreement_excluding_low_coverage=summarize_blocks(clean_full),
    )
    (args.out / "block_10s_summary.json").write_text(json.dumps(block_summary, indent=2, allow_nan=False) + "\n")

    print("=== ANALYZE_EXP03 COMPLETE ===")
    for p_name in ("bracket60", "nearest10", "linear_same10"):
        print(f"\n[{p_name}]")
        for lbl in ("v100", "v050", "v025"):
            r = by_proto[p_name][lbl]
            print(f"  {lbl}: eff50={r['effective_median']:6.1f} rmse={r['rmse_mm']:6.2f}mm pred={r['pred_mm']:5.2f}mm R={r['ratio']:5.2f} k={r['k']:6.2f} hits90={r['hits90']:3d}/{r['n_eval']} LogS={r['mean_LogS_nats']:7.2f}")
    print("\n10s full blocks:", len(full_blocks), "low_cov:", len(low_cov_blocks), "partial:", len(partial_blocks))
    print("Agreement (all full 10s):", json.dumps(block_summary["agreement_all_full_10s"], indent=2))


if __name__ == "__main__":
    main()
