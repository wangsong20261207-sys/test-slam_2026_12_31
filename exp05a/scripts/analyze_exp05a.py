#!/usr/bin/env python3
"""exp05a comprehensive verification and digest script (pure Python + NumPy + SciPy, no pandas)."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import moments as m
import trace05 as tr


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def pct_stats(vals):
    if not vals:
        return {"count": 0}
    arr = np.asarray(vals, dtype=np.float64)
    return {
        "count": int(len(arr)),
        "mean": float(np.mean(arr)),
        "std": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
        "min": float(np.min(arr)),
        "p5": float(np.percentile(arr, 5)),
        "p25": float(np.percentile(arr, 25)),
        "p50": float(np.percentile(arr, 50)),
        "p75": float(np.percentile(arr, 75)),
        "p95": float(np.percentile(arr, 95)),
        "max": float(np.max(arr)),
    }


def make_empty_venn():
    return {
        "frames": 0,
        "total_rows": 0,
        "neighbor_refs": 0,
        "unknown_refs": 0,
        "ambiguous_refs": 0,
        "initial_refs": 0,
        "offered_1": 0,
        "offered_2": 0,
        "offered_3": 0,
        "unique_rows": 0,
        "not_unique_rows_A": 0,
        "has_initial_rows_B": 0,
        "duplicate_point_rows_C": 0,
        "eligible_rows": 0,
        "venn_A_only": 0,
        "venn_B_only": 0,
        "venn_C_only": 0,
        "venn_AB_only": 0,
        "venn_AC_only": 0,
        "venn_BC_only": 0,
        "venn_ABC": 0,
        "venn_union": 0,
        "sources_1": 0,
        "sources_2": 0,
        "sources_3": 0,
        "sources_4": 0,
        "sources_5": 0,
    }


def finalize_venn(v):
    union = (
        v["venn_A_only"] + v["venn_B_only"] + v["venn_C_only"]
        + v["venn_AB_only"] + v["venn_AC_only"] + v["venn_BC_only"] + v["venn_ABC"]
    )
    assert union == v["venn_union"]
    assert v["total_rows"] - union == v["eligible_rows"]
    assert sum(v[f"sources_{k}"] for k in range(1, 6)) == v["eligible_rows"]
    assert v["unique_rows"] + v["not_unique_rows_A"] == v["total_rows"]
    tot_r = max(v["total_rows"], 1)
    tot_refs = max(v["neighbor_refs"], 1)
    el = max(v["eligible_rows"], 1)
    mean_src = sum(k * v[f"sources_{k}"] for k in range(1, 6)) / el
    # Median distinct sources across eligible rows
    cum = 0
    med_src = 0
    for k in range(1, 6):
        cum += v[f"sources_{k}"]
        if cum * 2 >= v["eligible_rows"]:
            med_src = k
            break
    out = dict(v)
    out.update({
        "ref_unknown_rate": v["unknown_refs"] / tot_refs,
        "ref_ambiguous_rate": v["ambiguous_refs"] / tot_refs,
        "ref_initial_rate": v["initial_refs"] / tot_refs,
        "ref_traceable_non_init_rate": (v["neighbor_refs"] - v["unknown_refs"] - v["ambiguous_refs"] - v["initial_refs"]) / tot_refs,
        "row_unique_rate": v["unique_rows"] / tot_r,
        "row_eligible_rate": v["eligible_rows"] / tot_r,
        "row_excluded_rate": union / tot_r,
        "row_A_rate": v["not_unique_rows_A"] / tot_r,
        "row_B_rate": v["has_initial_rows_B"] / tot_r,
        "row_C_rate": v["duplicate_point_rows_C"] / tot_r,
        "sources_dist_eligible": {str(k): v[f"sources_{k}"] / el for k in range(1, 6)},
        "mean_sources_eligible": mean_src,
        "median_sources_eligible": med_src,
    })
    return out


def main():
    if not __debug__:
        raise SystemExit("Keep Python assertions enabled (do not use -O).")
    ap = argparse.ArgumentParser()
    ap.add_argument("--task-dir", type=Path, required=True)
    ap.add_argument("--run-dir", type=Path, required=True)
    ap.add_argument("--ref-exp04a-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    task = args.task_dir
    run = args.run_dir
    ref04 = args.ref_exp04a_dir
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    # --- 1. Smoke & Full Main-Chain / Telemetry Acceptance ---
    ref_mc = json.loads((task / "inputs/main_chain_diff.json").read_text(encoding="utf-8"))
    smoke_off_sq = sha256_file(run / "smoke/off/traj.SQUARE")
    smoke_on_sq = sha256_file(run / "smoke/on/traj.SQUARE")
    smoke_off_bo = sha256_file(run / "smoke/off/belief_odom.csv")
    smoke_on_bo = sha256_file(run / "smoke/on/belief_odom.csv")
    assert smoke_off_sq == smoke_on_sq
    assert smoke_off_bo == smoke_on_bo
    smoke_lin = json.loads((run / "smoke/trace/lineage.json").read_text(encoding="utf-8"))
    assert smoke_lin["snapshots"] == 147
    smoke_on_inspect = (run / "smoke/on/docker_inspect.txt").read_text(encoding="utf-8").strip()
    smoke_off_inspect = (run / "smoke/off/docker_inspect.txt").read_text(encoding="utf-8").strip()

    full_dir = run / "full"
    full_meta = json.loads((full_dir / "replay_meta.json").read_text(encoding="utf-8"))
    full_inspect = (full_dir / "docker_inspect.txt").read_text(encoding="utf-8").strip()
    sq_sha = sha256_file(full_dir / "traj.SQUARE")
    bo_sha = sha256_file(full_dir / "belief_odom.csv")
    snap_p = full_dir / "first_lin_snapshots.bin"
    lin_p = full_dir / "first_lin_snapshots.bin.lineage"
    snap_sha = sha256_file(snap_p)
    lin_sha = sha256_file(lin_p)
    assert sq_sha == ref_mc["square_sha256_ref"]
    assert bo_sha == ref_mc["belief_odom_sha256_ref"]
    assert snap_p.stat().st_size == ref_mc["snapshot_bin_bytes"] == 470999064
    assert snap_sha == ref_mc["snapshot_bin_sha256"] == m.AUTH

    # Row-by-row telemetry comparison vs exp04a
    cur_tel = list(csv.DictReader((full_dir / "telemetry.csv").open(encoding="utf-8")))
    ref_tel = list(csv.DictReader((ref04 / "telemetry.csv").open(encoding="utf-8")))
    assert len(cur_tel) == len(ref_tel) == 3123
    non_timing_cols = [
        "scan_seq", "raw_header_stamp_s", "raw_scan_end_s", "lidar_beg_time_s", "lidar_end_time_s",
        "sync_end_mode", "imu_count_in_meas", "raw_pts", "valid_finite_pts", "neg_dt_clamped_pts",
        "ring_oob_pts", "pre_surf_pts", "undistort_pts", "downsampled_pts", "status", "fail_reason",
        "updated_ok", "final_eff_pts", "iter_count", "valid_iter_count", "invalid_iter_count",
        "converged", "published", "pre_tr_Ppos_m2", "post_tr_Ppos_m2", "lidar_loopback_cnt", "imu_loopback_cnt",
    ]
    non_timing_diffs = {}
    for c in non_timing_cols:
        diffs = []
        for idx, (rc, rr) in enumerate(zip(cur_tel, ref_tel)):
            if rc[c] != rr[c]:
                diffs.append([idx, rc[c], rr[c]])
        if diffs:
            non_timing_diffs[c] = {"count": len(diffs), "first": diffs[0]}

    map_diffs = {}
    for c in ("map_size_before", "map_size_after"):
        diffs = [[idx, rc[c], rr[c]] for idx, (rc, rr) in enumerate(zip(cur_tel, ref_tel)) if rc[c] != rr[c]]
        map_diffs[c] = {"count": len(diffs), "first": diffs[0] if diffs else None}

    def timing_p50_p95(rows, cols):
        vals = []
        for r in rows:
            if r["status"] == "OK" or r["updated_ok"] == "1":
                s = sum(float(r[c]) for c in cols if r[c] != "")
                vals.append(s)
        return [float(np.percentile(vals, 50)), float(np.percentile(vals, 95))]

    ref_meta = json.loads((ref04 / "replay_meta.json").read_text(encoding="utf-8"))
    mc_accept = {
        "smoke": {
            "off_traj_square_sha256": smoke_off_sq,
            "on_traj_square_sha256": smoke_on_sq,
            "traj_square_byte_identical": (smoke_off_sq == smoke_on_sq),
            "off_belief_odom_sha256": smoke_off_bo,
            "on_belief_odom_sha256": smoke_on_bo,
            "belief_odom_byte_identical": (smoke_off_bo == smoke_on_bo),
            "smoke_trace_snapshots": smoke_lin["snapshots"],
            "off_docker_inspect": smoke_off_inspect,
            "on_docker_inspect": smoke_on_inspect,
        },
        "full": {
            "imu_sent": full_meta["imu_sent"],
            "scans_sent": full_meta["scans_sent"],
            "ack_count": full_meta["ack_count"],
            "last_ack_seq": full_meta["last_ack_seq"],
            "square_rows": full_meta["square_rows"],
            "belief_odom_csv_rows": full_meta["belief_odom_csv_rows"],
            "belief_count": full_meta["belief_count"],
            "fastlio_exit_code": full_meta["fastlio_exit_code"],
            "bag_to_square_rc": full_meta["bag_to_square_rc"],
            "docker_inspect": full_inspect,
            "traj_square_sha256": sq_sha,
            "traj_square_matches_exp04a": (sq_sha == ref_mc["square_sha256_ref"]),
            "belief_odom_sha256": bo_sha,
            "belief_odom_matches_exp04a": (bo_sha == ref_mc["belief_odom_sha256_ref"]),
            "snapshot_bin_bytes": snap_p.stat().st_size,
            "snapshot_bin_sha256": snap_sha,
            "snapshot_bin_matches_exp04a": (snap_sha == m.AUTH),
            "lineage_sidecar_bytes_not_committed": lin_p.stat().st_size,
            "lineage_sidecar_sha256_not_committed": lin_sha,
            "telemetry_rows_checked": len(cur_tel),
            "non_timing_telemetry_diffs": non_timing_diffs,
            "map_size_diffs_vs_exp04a": map_diffs,
            "wall_replay_s_cur": full_meta.get("wall_elapsed_s"),
            "wall_replay_s_exp04a": ref_meta.get("wall_elapsed_s"),
            "node_ms_p50_p95_cur": timing_p50_p95(cur_tel, ["t_total_node_ms"]),
            "node_ms_p50_p95_exp04a": timing_p50_p95(ref_tel, ["t_total_node_ms"]),
            "pre_plus_node_ms_p50_p95_cur": timing_p50_p95(cur_tel, ["t_preprocess_ms", "t_total_node_ms"]),
            "pre_plus_node_ms_p50_p95_exp04a": timing_p50_p95(ref_tel, ["t_preprocess_ms", "t_total_node_ms"]),
            "note": "Offline read-only snapshot+lineage write timing is NOT real-time deployment latency.",
        },
    }
    (out / "main_chain_acceptance.json").write_text(json.dumps(mc_accept, indent=2) + "\n", encoding="utf-8")

    # --- 2. Independent Lineage Streaming Pass & Exact 3-Set Exclusion Venn Breakdown ---
    with gzip.open(task / "inputs/per_frame_summary.csv.gz", "rt", encoding="utf-8") as f:
        times = {int(r["scan_seq"]): float(r["time_s"]) for r in csv.DictReader(f)}
    bins = {}
    for seq, t in sorted(times.items()):
        if 65.0 <= t < 305.0:
            bins.setdefault(int(t - 65.0), seq)
    assert set(bins) == set(range(240))
    probe_set = set(bins.values())
    # Also write probe_seqs.txt for verify_esti_plane.cpp
    (out / "probe_seqs.txt").write_text("\n".join(str(bins[i]) for i in range(240)) + "\n", encoding="utf-8")

    hist_rows = list(csv.DictReader((run / "traced/history_frames.csv").open(encoding="utf-8")))
    hist_by_seq = {int(r["seq"]): r for r in hist_rows}
    assert len(hist_by_seq) == 3120

    venn_all = make_empty_venn()
    venn_a65 = make_empty_venn()
    venn_p240 = make_empty_venn()

    lookup = {}
    records = iter(tr.read(lin_p))
    snaps = iter(m.binary(snap_p))
    kind, init_seq, init_pts = next(records)
    assert kind == 1 and init_seq == 2
    tr.register(lookup, init_pts, init_seq)
    offered_1_init = len(init_pts)

    for kind, seq, rec in records:
        s = next(snaps)
        assert kind == 4 and seq == s["scan_seq"]
        _, ix, src = tr.trace(lookup, rec["nb"], seq)
        origins = src[ix]
        A = ~(origins >= 0).all(axis=1)  # not unique (unknown or ambiguous)
        B = (origins == init_seq).any(axis=1)  # has initial build neighbor
        C = ~np.all(np.diff(np.sort(ix, axis=1), axis=1) > 0, axis=1)  # duplicate xyz within row
        eligible = (~A) & (~B) & (~C)
        # Sanity check vs trace05 logic: unique=(origins>=0).all(), valid=unique & (origins>=3).all()
        unique = ~A
        assert int(unique.sum()) == int(hist_by_seq[seq]["unique_rows"])
        assert int(C.sum()) == int(hist_by_seq[seq]["duplicate_point_rows"])
        assert int(eligible.sum()) == int(hist_by_seq[seq]["eligible_rows"])
        ns = 1 + np.count_nonzero(np.diff(np.sort(origins[eligible], axis=1), axis=1), axis=1)

        k2, i2, pts2 = next(records)
        k3, i3, pts3 = next(records)
        assert k2 == 2 and i2 == seq and k3 == 3 and i3 == seq
        tr.register(lookup, pts2, seq)
        tr.register(lookup, pts3, seq)

        targets = [venn_all]
        if seq in times:
            targets.append(venn_a65)
        if seq in probe_set:
            targets.append(venn_p240)
        n_rows = len(origins)
        for v in targets:
            v["frames"] += 1
            v["total_rows"] += n_rows
            v["neighbor_refs"] += 5 * n_rows
            v["unknown_refs"] += int((origins == -1).sum())
            v["ambiguous_refs"] += int((origins == -2).sum())
            v["initial_refs"] += int((origins == init_seq).sum())
            v["offered_2"] += len(pts2)
            v["offered_3"] += len(pts3)
            v["unique_rows"] += int(unique.sum())
            v["not_unique_rows_A"] += int(A.sum())
            v["has_initial_rows_B"] += int(B.sum())
            v["duplicate_point_rows_C"] += int(C.sum())
            v["eligible_rows"] += int(eligible.sum())
            v["venn_A_only"] += int((A & ~B & ~C).sum())
            v["venn_B_only"] += int((~A & B & ~C).sum())
            v["venn_C_only"] += int((~A & ~B & C).sum())
            v["venn_AB_only"] += int((A & B & ~C).sum())
            v["venn_AC_only"] += int((A & ~B & C).sum())
            v["venn_BC_only"] += int((~A & B & C).sum())
            v["venn_ABC"] += int((A & B & C).sum())
            v["venn_union"] += int((A | B | C).sum())
            for k in range(1, 6):
                v[f"sources_{k}"] += int((ns == k).sum())

    venn_all["offered_1"] = offered_1_init
    lin_json = json.loads((run / "traced/lineage.json").read_text(encoding="utf-8"))
    venn_summary = {
        "definition": {
            "A_not_unique": "row has >=1 neighbor ref with src == -1 (unknown) or -2 (ambiguous)",
            "B_has_initial": "row has >=1 neighbor ref with src == 2 (initial ikdtree.Build)",
            "C_duplicate_point": "row has >=2 of its 5 neighbor refs sharing identical float32 xyz",
            "eligible": "~A & ~B & ~C (all 5 neighbors unique, non-initial seq>=3, and pairwise distinct float32 xyz)",
        },
        "total_lookup_keys": len(lookup),
        "total_collisions": sum(1 for sv in lookup.values() if sv == -2),
        "offered_1_initial_build": offered_1_init,
        "matches_trace05_lineage_json": (len(lookup) == lin_json["keys"] and sum(1 for sv in lookup.values() if sv == -2) == lin_json["collisions"]),
        "all_3120_frames": finalize_venn(venn_all),
        "after65_2473_frames": finalize_venn(venn_a65),
        "probe_240_frames": finalize_venn(venn_p240),
    }
    assert venn_summary["matches_trace05_lineage_json"]
    (out / "lineage_exclusion_venn.json").write_text(json.dumps(venn_summary, indent=2) + "\n", encoding="utf-8")

    # --- 3. Probe Digest & probe_inputs.zip Privacy/Schema Audit ---
    pframes = list(csv.DictReader((run / "probe/probe_frames.csv").open(encoding="utf-8")))
    pblocks = list(csv.DictReader((run / "probe/probe_blocks.csv").open(encoding="utf-8")))
    assert len(pframes) == 240
    with_pairs = [r for r in pframes if int(r["pairs"]) > 0]
    missing_pairs = [r for r in pframes if int(r["pairs"]) == 0]
    no_comp = [r for r in pframes if int(r["pairs"]) == 0 or float(r["shared"]) == 0.0 or float(r["shared"]) == 1.0]
    zero_switch = [r for r in pframes if float(r["switch"]) == 0.0]

    def fcol(rows, col):
        return [float(r[col]) for r in rows if r[col] != ""]

    blk_summary = {"pre": {}, "post": {}}
    for res in ("pre", "post"):
        sub24 = [r for r in pblocks if r["residual"] == res and r["block"].isdigit()]
        pos_b = [int(r["block"]) for r in sub24 if r["excess"] != "" and float(r["excess"]) > 0]
        neg_b = [int(r["block"]) for r in sub24 if r["excess"] != "" and float(r["excess"]) < 0]
        zero_b = [int(r["block"]) for r in sub24 if r["excess"] != "" and float(r["excess"]) == 0]
        miss_b = [int(r["block"]) for r in sub24 if r["excess"] == ""]
        agg = {r["block"]: r for r in pblocks if r["residual"] == res and r["block"] in ("early", "late", "all")}
        blk_summary[res] = {
            "pos_excess_blocks": pos_b,
            "neg_excess_blocks": neg_b,
            "zero_excess_blocks": zero_b,
            "missing_blocks": miss_b,
            "early": agg["early"],
            "late": agg["late"],
            "all": agg["all"],
        }

    # Audit probe_inputs.zip schema (strictly NO raw coordinates!)
    pinp_p = run / "traced/probe_inputs.zip"
    expected_keys = {"seq", "pidx", "src", "group", "i", "j", "products"}
    with zipfile.ZipFile(pinp_p, "r") as zf:
        assert zf.testzip() is None
        names = zf.namelist()
        assert len(names) == 240
        for nm in names:
            with np.load(io.BytesIO(zf.read(nm)), allow_pickle=False) as z:
                assert set(z.files) == expected_keys, f"Unexpected keys in {nm}: {z.files}"

    probe_audit = {
        "probe_inputs_zip_bytes": pinp_p.stat().st_size,
        "probe_inputs_zip_sha256": sha256_file(pinp_p),
        "probe_inputs_zip_entries": len(names),
        "probe_inputs_keys_verified": sorted(expected_keys),
        "raw_coordinates_present": False,
        "frame_counts": {
            "total_selected": 240,
            "with_pairs": len(with_pairs),
            "missing_pairs_zero": len(missing_pairs),
            "missing_pair_seqs": [int(r["seq"]) for r in missing_pairs],
            "no_comparison_group": len(no_comp),
            "switch_eq_0": len(zero_switch),
        },
        "distributions_all_240": {
            "pairs": pct_stats(fcol(pframes, "pairs")),
            "moved": pct_stats(fcol(pframes, "moved")),
        },
        "distributions_with_pairs": {
            "pairs": pct_stats(fcol(with_pairs, "pairs")),
            "shared": pct_stats(fcol(with_pairs, "shared")),
            "null_fraction": pct_stats(fcol(with_pairs, "null_fraction")),
            "moved": pct_stats(fcol(with_pairs, "moved")),
            "switch": pct_stats(fcol(with_pairs, "switch")),
        },
        "results_by_residual": blk_summary,
        "probe_recheck_identical": (
            (run / "probe/probe_frames.csv").read_bytes() == (run / "probe_recheck/probe_frames.csv").read_bytes()
            and (run / "probe/probe_blocks.csv").read_bytes() == (run / "probe_recheck/probe_blocks.csv").read_bytes()
        ),
    }
    (out / "probe_audit_summary.json").write_text(json.dumps(probe_audit, indent=2) + "\n", encoding="utf-8")

    # Compact console summary
    print("=== MAIN CHAIN ===")
    print(f"smoke identical: sq={mc_accept['smoke']['traj_square_byte_identical']} bo={mc_accept['smoke']['belief_odom_byte_identical']}")
    print(f"full match exp04a: sq={mc_accept['full']['traj_square_matches_exp04a']} bo={mc_accept['full']['belief_odom_matches_exp04a']} snap={mc_accept['full']['snapshot_bin_matches_exp04a']}")
    print(f"non_timing_telemetry_diffs={non_timing_diffs}")
    print(f"map_diffs={map_diffs}")
    print(f"lineage size={lin_p.stat().st_size} B ({lin_p.stat().st_size/1e6:.1f} MB) sha={lin_sha[:16]}...")
    print("=== LINEAGE VENN ===")
    for lbl in ("all_3120_frames", "after65_2473_frames", "probe_240_frames"):
        v = venn_summary[lbl]
        print(f"  {lbl}: rows={v['total_rows']} uniq={v['row_unique_rate']:.4f} elig={v['eligible_rows']}({v['row_eligible_rate']:.4f}) A={v['not_unique_rows_A']} B={v['has_initial_rows_B']} C={v['duplicate_point_rows_C']} mean_src={v['mean_sources_eligible']:.3f} med_src={v['median_sources_eligible']} src1..5={[v[f'sources_{k}'] for k in range(1,6)]}")
    print("=== PROBE AUDIT ===")
    print(f"probe_inputs.zip: {pinp_p.stat().st_size} B ({pinp_p.stat().st_size/1024/1024:.2f} MiB) sha={probe_audit['probe_inputs_zip_sha256'][:16]}...")
    print(f"counts: {probe_audit['frame_counts']}")
    for k in ("pairs", "shared", "moved", "switch"):
        st = probe_audit["distributions_with_pairs"][k]
        print(f"  {k}: mean={st['mean']:.4f} p5={st['p5']:.4f} p50={st['p50']:.4f} p95={st['p95']:.4f} max={st['max']:.4f}")
    for res in ("pre", "post"):
        bs = blk_summary[res]
        print(f"  [{res}] pos_blocks={len(bs['pos_excess_blocks'])} neg_blocks={len(bs['neg_excess_blocks'])} ({bs['neg_excess_blocks']}) miss={bs['missing_blocks']}")
        for sname in ("early", "late", "all"):
            r = bs[sname]
            print(f"    {sname:5s}: frames={r['frames']} obs={float(r['observed']):+.4f} null={float(r['null']):+.4f} [{float(r['null_p05']):+.4f},{float(r['null_p95']):+.4f}] excess={float(r['excess']):+.4f}")


if __name__ == "__main__":
    main()
