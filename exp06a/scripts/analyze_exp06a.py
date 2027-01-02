#!/usr/bin/env python3
"""Comprehensive quantitative audit for exp06a (pure Python + NumPy + SciPy, no pandas)."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation


DENSITIES = ("v100", "v050", "v025")
MODELS = ("raw", "scalar", "fixed", "shape", "scale", "count", "travel", "both")


def load_csv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_gz_csv(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write_csv(path: Path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def corr_mat(cols: dict):
    keys = list(cols.keys())
    X = np.column_stack([np.asarray(cols[k], dtype=np.float64) for k in keys])
    C = np.corrcoef(X, rowvar=False)
    return {
        "keys": keys,
        "matrix": [[float(C[i, j]) for j in range(len(keys))] for i in range(len(keys))],
        "stds": {k: float(np.std(cols[k], ddof=1)) for k in keys},
        "means": {k: float(np.mean(cols[k])) for k in keys},
        "mins": {k: float(np.min(cols[k])) for k in keys},
        "maxs": {k: float(np.max(cols[k])) for k in keys},
    }


def main():
    if not __debug__:
        raise SystemExit("Do not disable Python assertions (-O).")
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--results-dir", type=Path, required=True)
    ap.add_argument("--verify-json", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    ver = json.loads(args.verify_json.read_text(encoding="utf-8"))
    assert ver["status"] == "PASS"

    pars = load_csv(args.results_dir / "parameters.csv")
    summ = load_csv(args.results_dir / "summary.csv")
    blks = load_csv(args.results_dir / "blocks.csv")
    cons = load_csv(args.results_dir / "contrasts.csv")

    pars_idx = {(r["density"], int(r["reverse"]), r["model"]): r for r in pars}
    summ_idx = {(r["density"], int(r["reverse"]), r["model"], r["set"]): r for r in summ}
    blk_idx = {(r["density"], int(r["reverse"]), r["model"], int(r["block"])): r for r in blks}

    # --- 1. Enriched models_eval_table.csv ---
    eval_rows = []
    for d in DENSITIES:
        for rev in (0, 1):
            for st in ("train", "test", "tail"):
                ls_sc = float(summ_idx[(d, rev, "scalar", st)]["mean_LogS"])
                ls_fx = float(summ_idx[(d, rev, "fixed", st)]["mean_LogS"])
                ls_sh = float(summ_idx[(d, rev, "shape", st)]["mean_LogS"])
                for m in MODELS:
                    pr = pars_idx[(d, rev, m)]
                    sr = summ_idx[(d, rev, m, st)]
                    alpha = float(pr["alpha"])
                    eval_rows.append({
                        "density": d,
                        "reverse": rev,
                        "set": st,
                        "model": m,
                        "frames": int(sr["frames"]),
                        "n_train": int(pr["n_train"]),
                        "alpha": alpha,
                        "exp_alpha": math.exp(alpha),
                        "beta_N": float(pr["beta_N"]),
                        "beta_L": float(pr["beta_L"]),
                        "mean_LogS": float(sr["mean_LogS"]),
                        "gain_vs_scalar_nats": ls_sc - float(sr["mean_LogS"]),
                        "gain_vs_fixed_nats": ls_fx - float(sr["mean_LogS"]),
                        "gain_vs_shape_nats": ls_sh - float(sr["mean_LogS"]),
                        "rmse_mm": float(sr["rmse_mm"]),
                        "pred_mm": float(sr["pred_mm"]),
                        "mean_NEES": float(sr["mean_NEES"]),
                        "cover50": float(sr["cover50"]),
                        "cover90": float(sr["cover90"]),
                        "cover95": float(sr["cover95"]),
                    })
    write_csv(out / "models_eval_table.csv", eval_rows)

    # --- 2. Enriched contrasts_full.csv (54 original + 18 extra fixed/shape/scale pairs) ---
    contrasts_full = []
    extra_pairs = [("fixed", "shape"), ("fixed", "scale"), ("shape", "scale")]
    for r in cons:
        d, rev = r["density"], int(r["reverse"])
        base_m, cand_m = r["baseline"], r["candidate"]
        eval_blks = list(range(12, 24)) if rev == 0 else list(range(0, 12))
        gains_b = {b: float(blk_idx[(d, rev, base_m, b)]["mean_LogS"]) - float(blk_idx[(d, rev, cand_m, b)]["mean_LogS"]) for b in eval_blks}
        pos_ids = [b for b in eval_blks if gains_b[b] > 0.0]
        neg_ids = [b for b in eval_blks if gains_b[b] <= 0.0]
        tail_gain = float(summ_idx[(d, rev, base_m, "tail")]["mean_LogS"]) - float(summ_idx[(d, rev, cand_m, "tail")]["mean_LogS"])
        c90_diff = float(summ_idx[(d, rev, cand_m, "test")]["cover90"]) - float(summ_idx[(d, rev, base_m, "test")]["cover90"])
        c95_diff = float(summ_idx[(d, rev, cand_m, "test")]["cover95"]) - float(summ_idx[(d, rev, base_m, "test")]["cover95"])
        c50_diff = float(summ_idx[(d, rev, cand_m, "test")]["cover50"]) - float(summ_idx[(d, rev, base_m, "test")]["cover50"])
        tail_c90_diff = float(summ_idx[(d, rev, cand_m, "tail")]["cover90"]) - float(summ_idx[(d, rev, base_m, "tail")]["cover90"])
        contrasts_full.append({
            "source_table": "score06a_contrasts",
            "density": d,
            "reverse": rev,
            "baseline": base_m,
            "candidate": cand_m,
            "gain_nats": float(r["gain_nats"]),
            "wins": int(r["wins"]),
            "blocks": int(r["blocks"]),
            "worst_omit": float(r["worst_omit"]),
            "best_omit": float(r["best_omit"]),
            "min_block": float(r["min_block"]),
            "max_block": float(r["max_block"]),
            "tail_gain_nats": tail_gain,
            "cover50_diff_cand_minus_base": c50_diff,
            "cover90_diff_cand_minus_base": c90_diff,
            "cover95_diff_cand_minus_base": c95_diff,
            "tail_cover90_diff_cand_minus_base": tail_c90_diff,
            "pos_block_ids": ";".join(str(b) for b in pos_ids),
            "neg_block_ids": ";".join(str(b) for b in neg_ids),
        })

    for d in DENSITIES:
        for rev in (0, 1):
            eval_blks = list(range(12, 24)) if rev == 0 else list(range(0, 12))
            for base_m, cand_m in extra_pairs:
                gains_b = {b: float(blk_idx[(d, rev, base_m, b)]["mean_LogS"]) - float(blk_idx[(d, rev, cand_m, b)]["mean_LogS"]) for b in eval_blks}
                ns_b = {b: int(blk_idx[(d, rev, base_m, b)]["frames"]) for b in eval_blks}
                tot_n = sum(ns_b.values())
                gain_mean = sum(gains_b[b] * ns_b[b] for b in eval_blks) / tot_n
                omits = [
                    sum(gains_b[k] * ns_b[k] for k in eval_blks if k != j) / sum(ns_b[k] for k in eval_blks if k != j)
                    for j in eval_blks
                ]
                pos_ids = [b for b in eval_blks if gains_b[b] > 0.0]
                neg_ids = [b for b in eval_blks if gains_b[b] <= 0.0]
                tail_gain = float(summ_idx[(d, rev, base_m, "tail")]["mean_LogS"]) - float(summ_idx[(d, rev, cand_m, "tail")]["mean_LogS"])
                # Check consistency with summary.csv mean_LogS
                sum_gain = float(summ_idx[(d, rev, base_m, "test")]["mean_LogS"]) - float(summ_idx[(d, rev, cand_m, "test")]["mean_LogS"])
                assert abs(gain_mean - sum_gain) < 1e-11
                contrasts_full.append({
                    "source_table": "derived_from_blocks",
                    "density": d,
                    "reverse": rev,
                    "baseline": base_m,
                    "candidate": cand_m,
                    "gain_nats": gain_mean,
                    "wins": len(pos_ids),
                    "blocks": len(eval_blks),
                    "worst_omit": min(omits),
                    "best_omit": max(omits),
                    "min_block": min(gains_b.values()),
                    "max_block": max(gains_b.values()),
                    "tail_gain_nats": tail_gain,
                    "cover50_diff_cand_minus_base": float(summ_idx[(d, rev, cand_m, "test")]["cover50"]) - float(summ_idx[(d, rev, base_m, "test")]["cover50"]),
                    "cover90_diff_cand_minus_base": float(summ_idx[(d, rev, cand_m, "test")]["cover90"]) - float(summ_idx[(d, rev, base_m, "test")]["cover90"]),
                    "cover95_diff_cand_minus_base": float(summ_idx[(d, rev, cand_m, "test")]["cover95"]) - float(summ_idx[(d, rev, base_m, "test")]["cover95"]),
                    "tail_cover90_diff_cand_minus_base": float(summ_idx[(d, rev, cand_m, "tail")]["cover90"]) - float(summ_idx[(d, rev, base_m, "tail")]["cover90"]),
                    "pos_block_ids": ";".join(str(b) for b in pos_ids),
                    "neg_block_ids": ";".join(str(b) for b in neg_ids),
                })
    write_csv(out / "contrasts_full.csv", contrasts_full)

    # --- 3. Large-error / low-coverage blocks & coverage-vs-LogS tradeoff audit ---
    large_rows = []
    for d in DENSITIES:
        # Rank blocks 0..24 by RMSE (independent of rev/model)
        blk_rmse = [(b, float(blk_idx[(d, 0, "scalar", b)]["rmse_mm"])) for b in range(25)]
        top_rmse_blks = {b for b, _ in sorted(blk_rmse, key=lambda x: -x[1])[:5]}
        top_rmse_blks.add(24)  # always include tail
        for rev in (0, 1):
            for b in range(25):
                br_sc = blk_idx[(d, rev, "scalar", b)]
                br_fx = blk_idx[(d, rev, "fixed", b)]
                br_sh = blk_idx[(d, rev, "shape", b)]
                br_bo = blk_idx[(d, rev, "both", b)]
                br_tr = blk_idx[(d, rev, "travel", b)]
                c90_sc = float(br_sc["cover90"])
                ls_sc = float(br_sc["mean_LogS"])
                # Include if top RMSE, tail, or cover90 < 0.70 on scalar/fixed/both
                is_low_cov = min(c90_sc, float(br_fx["cover90"]), float(br_bo["cover90"])) < 0.70
                if b in top_rmse_blks or is_low_cov:
                    tradeoffs = []
                    for cand_m, br_c in (("fixed", br_fx), ("shape", br_sh), ("travel", br_tr), ("both", br_bo)):
                        dc = float(br_c["cover90"]) - c90_sc
                        dg = ls_sc - float(br_c["mean_LogS"])  # positive means cand LogS better
                        if dc > 0.0 and dg < 0.0:
                            tradeoffs.append(f"{cand_m}:+c90({dc:+.3f})/worseLogS({dg:+.3f})")
                    large_rows.append({
                        "density": d,
                        "reverse": rev,
                        "block": b,
                        "set": br_sc["set"],
                        "frames": int(br_sc["frames"]),
                        "rmse_mm": float(br_sc["rmse_mm"]),
                        "scalar_pred_mm": float(br_sc["pred_mm"]),
                        "scalar_LogS": ls_sc,
                        "scalar_cover90": c90_sc,
                        "scalar_NEES": float(br_sc["mean_NEES"]),
                        "fixed_LogS": float(br_fx["mean_LogS"]),
                        "fixed_cover90": float(br_fx["cover90"]),
                        "shape_LogS": float(br_sh["mean_LogS"]),
                        "shape_cover90": float(br_sh["cover90"]),
                        "travel_LogS": float(br_tr["mean_LogS"]),
                        "travel_cover90": float(br_tr["cover90"]),
                        "both_LogS": float(br_bo["mean_LogS"]),
                        "both_cover90": float(br_bo["cover90"]),
                        "cov_up_logs_down_vs_scalar": ";".join(tradeoffs),
                    })
    write_csv(out / "large_error_blocks_audit.csv", large_rows)

    # --- 4. Covariate correlations (using paired.csv.gz + cumulative dist_m from belief_odom) ---
    paired = load_gz_csv(args.work_dir / "inputs/paired.csv.gz")
    cfg = json.loads((args.work_dir / "inputs/frames.json").read_bytes())
    arm = np.asarray(cfg["T_IB"], dtype=np.float64)[:3, 3]
    paired_ns = np.array([int(r["stamp_ns"]) for r in paired], dtype=np.int64)
    time_s = np.array([float(r["time_s"]) for r in paired], dtype=np.float64)
    blocks = np.floor((time_s - 65.0) / 10.0).astype(np.int64)

    cov_corrs = {}
    for d in DENSITIES:
        odom = load_gz_csv(args.work_dir / f"inputs/{d}_belief_odom.csv.gz")
        ns_o = np.array([int(r["stamp_ns"]) for r in odom], dtype=np.int64)
        q = np.column_stack([[float(r[k]) for r in odom] for k in ("qx", "qy", "qz", "qw")])
        tvec = np.column_stack([[float(r[k]) for r in odom] for k in ("tx", "ty", "tz")])
        R = Rotation.from_quat(q).as_matrix()
        pos = tvec + R @ arm
        path = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(pos, axis=0), axis=1))]
        # Map paired timestamps to path
        idx_map = {int(ns_val): i for i, ns_val in enumerate(ns_o)}
        dist_p = np.array([path[idx_map[int(nv)]] for nv in paired_ns], dtype=np.float64)

        eff_pts = np.array([float(r[f"{d}_eff_pts"]) for r in paired], dtype=np.float64)
        err_m = np.array([float(r[f"{d}_err_mm"]) for r in paired], dtype=np.float64) * 1e-3
        pred_m = np.array([float(r[f"{d}_pred_mm"]) for r in paired], dtype=np.float64) * 1e-3
        z_raw = np.array([float(r[f"{d}_nees"]) for r in paired], dtype=np.float64)

        cov_corrs[d] = {}
        for wname, msk in (("early", blocks < 12), ("late", (blocks >= 12) & (blocks < 24)), ("tail", blocks == 24), ("all_2461", blocks >= 0)):
            cov_corrs[d][wname] = corr_mat({
                "log_eff_pts": np.log(eff_pts[msk] / 1000.0),
                "log1p_dist_m": np.log1p(dist_p[msk]),
                "time_s": time_s[msk],
                "log_trP": np.log(pred_m[msk] ** 2),
                "log_err2": np.log(err_m[msk] ** 2),
                "log_nees_raw": np.log(z_raw[msk]),
            })
            cov_corrs[d][wname]["dist_m_range"] = [float(dist_p[msk].min()), float(dist_p[msk].max())]
            cov_corrs[d][wname]["eff_pts_range"] = [float(eff_pts[msk].min()), float(eff_pts[msk].max())]

    # --- 5. Pre-registered §4 item 3 gate check on v050 ---
    c_idx = {(r["density"], int(r["reverse"]), r["baseline"], r["candidate"]): r for r in cons}
    v050_both_vs_tr = [float(c_idx[("v050", rev, "travel", "both")]["gain_nats"]) for rev in (0, 1)]
    v050_both_vs_sc = [float(c_idx[("v050", rev, "scalar", "both")]["gain_nats"]) for rev in (0, 1)]
    v050_betaN = [float(pars_idx[("v050", rev, "both")]["beta_N"]) for rev in (0, 1)]
    other_both_vs_tr = {
        d: [float(c_idx[(d, rev, "travel", "both")]["gain_nats"]) for rev in (0, 1)]
        for d in ("v100", "v025")
    }
    gate_pass = (
        all(x > 0.0 for x in v050_both_vs_tr)
        and all(x > 0.0 for x in v050_both_vs_sc)
        and ((v050_betaN[0] > 0.0 and v050_betaN[1] > 0.0) or (v050_betaN[0] < 0.0 and v050_betaN[1] < 0.0))
        and all(all(x > 0.0 for x in vals) for vals in other_both_vs_tr.values())
    )

    summary = {
        "independent_verification": {
            "status": ver["status"],
            "overall_max_abs_diff": ver["overall_max_abs_diff"],
            "rmse_max_spread_summary_mm": ver["rmse_max_spread_across_8_models_mm"]["summary_csv"],
            "rmse_max_spread_blocks_mm": ver["rmse_max_spread_across_8_models_mm"]["blocks_csv"],
        },
        "pre_registered_gate_v050": {
            "v050_both_beats_travel_rev0_rev1": v050_both_vs_tr,
            "v050_both_beats_scalar_rev0_rev1": v050_both_vs_sc,
            "v050_both_beta_N_rev0_rev1": v050_betaN,
            "v050_beta_N_same_sign": bool(v050_betaN[0] * v050_betaN[1] > 0.0),
            "other_densities_both_beats_travel": other_both_vs_tr,
            "meets_all_candidate_criteria": bool(gate_pass),
        },
        "parameters": {
            f"{d}|rev={rev}|{m}": {
                "alpha": float(pars_idx[(d, rev, m)]["alpha"]),
                "exp_alpha": math.exp(float(pars_idx[(d, rev, m)]["alpha"])),
                "beta_N": float(pars_idx[(d, rev, m)]["beta_N"]),
                "beta_L": float(pars_idx[(d, rev, m)]["beta_L"]),
                "n_train": int(pars_idx[(d, rev, m)]["n_train"]),
            }
            for d in DENSITIES for rev in (0, 1) for m in MODELS
        },
        "eval_summary": {
            f"{d}|rev={rev}|{st}|{m}": {
                k: (int(summ_idx[(d, rev, m, st)][k]) if k == "frames" else float(summ_idx[(d, rev, m, st)][k]))
                for k in ("frames", "mean_LogS", "rmse_mm", "pred_mm", "mean_NEES", "cover50", "cover90", "cover95")
            }
            for d in DENSITIES for rev in (0, 1) for st in ("train", "test", "tail") for m in MODELS
        },
        "contrasts_digest": {
            f"{r['density']}|rev={r['reverse']}|{r['baseline']}_vs_{r['candidate']}": {
                k: r[k] for k in ("source_table", "gain_nats", "wins", "blocks", "worst_omit", "best_omit", "min_block", "max_block", "tail_gain_nats", "cover90_diff_cand_minus_base", "pos_block_ids", "neg_block_ids")
            }
            for r in contrasts_full
        },
        "covariate_correlations": cov_corrs,
        "large_error_blocks_count": len(large_rows),
        "blocks_with_cov_up_logs_down_count": sum(1 for r in large_rows if r["cov_up_logs_down_vs_scalar"] != ""),
    }
    (out / "exp06a_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Compact console report
    print("=== PRE-REGISTERED GATE (§4 item 3) ===")
    print(json.dumps(summary["pre_registered_gate_v050"], indent=2))
    print("\n=== TEST SET SUMMARY (mean_LogS | pred_mm | rmse_mm | NEES | c50/c90/c95 | exp(a) | bN | bL) ===")
    for d in DENSITIES:
        for rev in (0, 1):
            print(f"-- {d} rev={rev} (train={'late' if rev else 'early'} -> test={'early' if rev else 'late'}) --")
            for m in MODELS:
                sr = summ_idx[(d, rev, m, "test")]
                pr = pars_idx[(d, rev, m)]
                print(
                    f"  {m:6s}: LogS={float(sr['mean_LogS']):+8.4f} pred={float(sr['pred_mm']):7.2f} "
                    f"rmse={float(sr['rmse_mm']):6.2f} NEES={float(sr['mean_NEES']):8.3f} "
                    f"cov={float(sr['cover50']):.3f}/{float(sr['cover90']):.3f}/{float(sr['cover95']):.3f} "
                    f"expA={math.exp(float(pr['alpha'])):7.4f} bN={float(pr['beta_N']):+7.4f} bL={float(pr['beta_L']):+7.4f}"
                )
    print("\n=== KEY CONTRASTS (baseline - candidate, positive favors candidate) ===")
    for r in contrasts_full:
        if (r["baseline"], r["candidate"]) in {
            ("fixed", "scalar"), ("shape", "scalar"), ("scale", "scalar"),
            ("fixed", "shape"), ("fixed", "scale"), ("shape", "scale"),
            ("scalar", "count"), ("scalar", "travel"), ("scalar", "both"),
            ("travel", "both"), ("fixed", "both"), ("shape", "both"),
        }:
            print(
                f"  {r['density']} r={r['reverse']} {r['baseline']:6s}->{r['candidate']:6s}: "
                f"gain={r['gain_nats']:+.4f} ({r['wins']:2d}/{r['blocks']}) "
                f"omit=[{r['worst_omit']:+.4f},{r['best_omit']:+.4f}] "
                f"blk=[{r['min_block']:+.4f},{r['max_block']:+.4f}] "
                f"tail={r['tail_gain_nats']:+.4f} c90d={r['cover90_diff_cand_minus_base']:+.3f} "
                f"neg=[{r['neg_block_ids']}]"
            )
    print(f"\nLARGE_BLOCKS={len(large_rows)} COV_UP_LOGS_DOWN_BLOCKS={summary['blocks_with_cov_up_logs_down_count']}")


if __name__ == "__main__":
    main()
