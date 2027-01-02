#!/usr/bin/env python3
"""Independent analytical verifier for exp06a.

Reads ONLY inputs/paired.csv.gz (never imports score06a.py, never reads
*_belief_odom.csv.gz or gt-tum.txt) and checks raw, scalar, fixed, scale, and
count against results/{parameters,summary,blocks,contrasts}.csv.
Also checks that rmse_mm is identical across all 8 models in each split/block.
"""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
from scipy.stats import chi2


CHI2_Q = (float(chi2.ppf(0.50, 3)), float(chi2.ppf(0.90, 3)), float(chi2.ppf(0.95, 3)))
CONST_3LOG2PI = 3.0 * math.log(2.0 * math.pi)
DENSITIES = ("v100", "v050", "v025")
MODELS_CHECKED = ("raw", "scalar", "fixed", "scale", "count")
STAT_FIELDS = ("frames", "mean_LogS", "rmse_mm", "pred_mm", "mean_NEES", "cover50", "cover90", "cover95")


def load_csv(path: Path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load_gz_csv(path: Path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def compute_stats(err_m2, z, ls, tr_m2, mask):
    zm = z[mask]
    return {
        "frames": int(np.sum(mask)),
        "mean_LogS": float(np.mean(ls[mask])),
        "rmse_mm": 1000.0 * math.sqrt(float(np.mean(err_m2[mask]))),
        "pred_mm": 1000.0 * math.sqrt(float(np.mean(tr_m2[mask]))),
        "mean_NEES": float(np.mean(zm)),
        "cover50": float(np.mean(zm <= CHI2_Q[0])),
        "cover90": float(np.mean(zm <= CHI2_Q[1])),
        "cover95": float(np.mean(zm <= CHI2_Q[2])),
    }


def fit_count_1d_independent(z_tr, x_tr):
    """Solve convex profiled negative log-likelihood in 1D via Brent + exact Newton polish."""
    assert np.all(z_tr >= 0.0) and np.sum(z_tr) > 0.0
    xc = x_tr - np.mean(x_tr)
    lz = np.full_like(z_tr, -np.inf, dtype=np.float64)
    np.log(z_tr, out=lz, where=z_tr > 0.0)

    def obj(b):
        return float(logsumexp(lz - b * xc))

    res = minimize_scalar(obj, bracket=(-5.0, 0.0, 5.0), method="brent", options={"xtol": 1e-13})
    assert res.success, res
    beta = float(res.x)
    # Exact 1D Newton polish (independent of BFGS) to reach tight gradient norm
    for _ in range(10):
        a = lz - beta * xc
        w = np.exp(a - logsumexp(a))
        wbar = float(np.sum(w * xc))
        grad = -wbar
        if abs(grad) < 1e-13:
            break
        hess = float(np.sum(w * (xc - wbar) ** 2))
        beta -= grad / hess
    a = lz - beta * xc
    w = np.exp(a - logsumexp(a))
    grad = float(-np.sum(w * xc))
    assert abs(grad) < 1e-11, f"1D count grad too large: {grad}"
    alpha = float(logsumexp(lz - beta * x_tr) - math.log(len(z_tr) * 3.0))
    return alpha, beta, grad


def track_max(bucket, key, val):
    bucket[key] = max(bucket.get(key, 0.0), float(val))


def main():
    if not __debug__:
        raise SystemExit("Do not disable Python assertions (-O).")
    ap = argparse.ArgumentParser()
    ap.add_argument("--paired", type=Path, required=True)
    ap.add_argument("--results-dir", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()

    paired = load_gz_csv(args.paired)
    assert len(paired) == 2461, len(paired)

    time_s = np.array([float(r["time_s"]) for r in paired], dtype=np.float64)
    blocks = np.floor((time_s - 65.0) / 10.0).astype(np.int64)
    assert set(blocks.tolist()) == set(range(25))
    block_counts = np.bincount(blocks, minlength=25).tolist()

    pars_tbl = load_csv(args.results_dir / "parameters.csv")
    sum_tbl = load_csv(args.results_dir / "summary.csv")
    blk_tbl = load_csv(args.results_dir / "blocks.csv")
    con_tbl = load_csv(args.results_dir / "contrasts.csv")

    assert len(pars_tbl) == 48, len(pars_tbl)
    assert len(sum_tbl) == 144, len(sum_tbl)
    assert len(blk_tbl) == 1200, len(blk_tbl)
    assert len(con_tbl) == 54, len(con_tbl)

    pars_idx = {(r["density"], int(r["reverse"]), r["model"]): r for r in pars_tbl}
    sum_idx = {(r["density"], int(r["reverse"]), r["model"], r["set"]): r for r in sum_tbl}
    blk_idx = {(r["density"], int(r["reverse"]), r["model"], int(r["block"])): r for r in blk_tbl}
    con_idx = {(r["density"], int(r["reverse"]), r["baseline"], r["candidate"]): r for r in con_tbl}

    # Check RMSE identity across all 8 models in summary.csv and blocks.csv
    all_models = ("raw", "scalar", "fixed", "shape", "scale", "count", "travel", "both")
    rmse_max_spread_summary = 0.0
    rmse_max_spread_blocks = 0.0
    for d in DENSITIES:
        for rev in (0, 1):
            for st in ("train", "test", "tail"):
                vals = [float(sum_idx[(d, rev, m, st)]["rmse_mm"]) for m in all_models]
                rmse_max_spread_summary = max(rmse_max_spread_summary, max(vals) - min(vals))
            for b in range(25):
                vals = [float(blk_idx[(d, rev, m, b)]["rmse_mm"]) for m in all_models]
                rmse_max_spread_blocks = max(rmse_max_spread_blocks, max(vals) - min(vals))
    assert rmse_max_spread_summary <= 1e-12, rmse_max_spread_summary
    assert rmse_max_spread_blocks <= 1e-12, rmse_max_spread_blocks

    max_diff_by_model = {m: {} for m in MODELS_CHECKED}
    contrast_max_diff = {}
    scalar_fixed_params = []
    count_grads = []

    for d in DENSITIES:
        err_m = np.array([float(r[f"{d}_err_mm"]) for r in paired], dtype=np.float64) * 1e-3
        pred_m = np.array([float(r[f"{d}_pred_mm"]) for r in paired], dtype=np.float64) * 1e-3
        z_raw = np.array([float(r[f"{d}_nees"]) for r in paired], dtype=np.float64)
        ls_raw = np.array([float(r[f"{d}_logS"]) for r in paired], dtype=np.float64)
        eff_pts = np.array([float(r[f"{d}_eff_pts"]) for r in paired], dtype=np.float64)
        err_m2 = err_m * err_m
        tr_raw = pred_m * pred_m
        x_cnt = np.log(eff_pts / 1000.0)

        for rev in (0, 1):
            train_m = ((blocks >= 12) & (blocks < 24)) if rev else (blocks < 12)
            test_m = (~train_m) & (blocks < 24)
            tail_m = blocks == 24
            ls_store = {}

            # raw
            recomp = {
                "raw": (0.0, 0.0, z_raw, ls_raw, tr_raw),
            }

            # scalar: analytical s = mean_train(z_raw) / 3
            s_sc = float(np.mean(z_raw[train_m]) / 3.0)
            a_sc = math.log(s_sc)
            z_sc = z_raw / s_sc
            ls_sc = ls_raw + 0.5 * (3.0 * a_sc + (1.0 / s_sc - 1.0) * z_raw)
            tr_sc = s_sc * tr_raw
            recomp["scalar"] = (a_sc, 0.0, z_sc, ls_sc, tr_sc)

            # fixed: C_i = (s/3) I, s = mean_train(||e||^2)
            s_fx = float(np.mean(err_m2[train_m]))
            a_fx = math.log(s_fx)
            z_fx = 3.0 * err_m2 / s_fx
            ls_fx = 0.5 * (z_fx + 3.0 * math.log(s_fx / 3.0) + CONST_3LOG2PI)
            tr_fx = np.full_like(err_m2, s_fx)
            recomp["fixed"] = (a_fx, 0.0, z_fx, ls_fx, tr_fx)

            # scale: B_i = (tr(P_i)/3) I, z_unscaled = 3 * ||e||^2 / tr(P_i)
            z_scl_u = 3.0 * err_m2 / tr_raw
            s_scl = float(np.mean(z_scl_u[train_m]) / 3.0)
            a_scl = math.log(s_scl)
            z_scl = z_scl_u / s_scl
            tr_scl = s_scl * tr_raw
            ls_scl = 0.5 * (z_scl + 3.0 * np.log(tr_scl / 3.0) + CONST_3LOG2PI)
            recomp["scale"] = (a_scl, 0.0, z_scl, ls_scl, tr_scl)

            # count: independent 1D Brent convex optimization
            a_cn, b_cn, g_cn = fit_count_1d_independent(z_raw[train_m], x_cnt[train_m])
            count_grads.append({"density": d, "reverse": rev, "grad": g_cn})
            mult_cn = np.exp(a_cn + b_cn * x_cnt)
            z_cn = z_raw / mult_cn
            ls_cn = ls_raw + 0.5 * (3.0 * (a_cn + b_cn * x_cnt) + (1.0 / mult_cn - 1.0) * z_raw)
            tr_cn = mult_cn * tr_raw
            recomp["count"] = (a_cn, b_cn, z_cn, ls_cn, tr_cn)

            scalar_fixed_params.append({
                "density": d,
                "reverse": rev,
                "scalar_s": s_sc,
                "scalar_sqrt_s": math.sqrt(s_sc),
                "scalar_alpha": a_sc,
                "fixed_s_m2": s_fx,
                "fixed_pred_mm": 1000.0 * math.sqrt(s_fx),
                "fixed_alpha": a_fx,
            })

            for mname in MODELS_CHECKED:
                alpha_r, beta_n_r, z_r, ls_r, tr_r = recomp[mname]
                ls_store[mname] = ls_r
                pr = pars_idx[(d, rev, mname)]
                track_max(max_diff_by_model[mname], "alpha", abs(alpha_r - float(pr["alpha"])))
                track_max(max_diff_by_model[mname], "beta_N", abs(beta_n_r - float(pr["beta_N"])))
                if mname != "raw":
                    assert abs(float(np.mean(z_r[train_m])) - 3.0) < 1e-8

                for st_name, mask in (("train", train_m), ("test", test_m), ("tail", tail_m)):
                    st_r = compute_stats(err_m2, z_r, ls_r, tr_r, mask)
                    st_t = sum_idx[(d, rev, mname, st_name)]
                    for fld in STAT_FIELDS:
                        track_max(max_diff_by_model[mname], f"summary_{fld}", abs(st_r[fld] - float(st_t[fld])))

                for b in range(25):
                    bm = blocks == b
                    st_r = compute_stats(err_m2, z_r, ls_r, tr_r, bm)
                    st_t = blk_idx[(d, rev, mname, b)]
                    for fld in STAT_FIELDS:
                        track_max(max_diff_by_model[mname], f"blocks_{fld}", abs(st_r[fld] - float(st_t[fld])))

            # Verify contrasts computable purely from paired.csv.gz
            eval_ids = sorted(set(blocks[test_m].tolist()))
            for base_m, cand_m in (("fixed", "scalar"), ("scale", "scalar"), ("scalar", "count")):
                gain = ls_store[base_m] - ls_store[cand_m]
                gains_blk = [float(np.mean(gain[blocks == j])) for j in eval_ids]
                omits = [float(np.mean(gain[test_m & (blocks != j)])) for j in eval_ids]
                row_t = con_idx[(d, rev, base_m, cand_m)]
                tag = f"{base_m}_vs_{cand_m}"
                track_max(contrast_max_diff, f"{tag}_gain_nats", abs(float(np.mean(gain[test_m])) - float(row_t["gain_nats"])))
                track_max(contrast_max_diff, f"{tag}_wins", abs(sum(x > 0.0 for x in gains_blk) - int(row_t["wins"])))
                track_max(contrast_max_diff, f"{tag}_worst_omit", abs(min(omits) - float(row_t["worst_omit"])))
                track_max(contrast_max_diff, f"{tag}_best_omit", abs(max(omits) - float(row_t["best_omit"])))
                track_max(contrast_max_diff, f"{tag}_min_block", abs(min(gains_blk) - float(row_t["min_block"])))
                track_max(contrast_max_diff, f"{tag}_max_block", abs(max(gains_blk) - float(row_t["max_block"])))

    overall_max = 0.0
    for m in MODELS_CHECKED:
        overall_max = max(overall_max, max(max_diff_by_model[m].values()))
    overall_max = max(overall_max, max(contrast_max_diff.values()))
    assert overall_max <= 1e-6, f"Verification tolerance exceeded: {overall_max}"

    report = {
        "source_file": "inputs/paired.csv.gz",
        "imports_score06a": False,
        "reads_belief_odom_or_gt": False,
        "frames_total": 2461,
        "block_counts_0_to_24": block_counts,
        "table_row_counts_excl_header": {
            "parameters.csv": len(pars_tbl),
            "summary.csv": len(sum_tbl),
            "blocks.csv": len(blk_tbl),
            "contrasts.csv": len(con_tbl),
        },
        "chi2_thresholds_df3": {"cover50": CHI2_Q[0], "cover90": CHI2_Q[1], "cover95": CHI2_Q[2]},
        "rmse_max_spread_across_8_models_mm": {
            "summary_csv": rmse_max_spread_summary,
            "blocks_csv": rmse_max_spread_blocks,
        },
        "overall_max_abs_diff": overall_max,
        "tolerance_atol": 1e-6,
        "status": "PASS",
        "max_abs_diff_by_model": max_diff_by_model,
        "contrast_max_abs_diff": contrast_max_diff,
        "count_1d_brent_final_grads": count_grads,
        "scalar_and_fixed_params": scalar_fixed_params,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"INDEPENDENT_VERIFY_PASS overall_max_abs_diff={overall_max:.3e} (atol=1e-6)")
    print(f"RMSE_SPREAD summary={rmse_max_spread_summary:.3e} blocks={rmse_max_spread_blocks:.3e}")
    for m in MODELS_CHECKED:
        mx = max(max_diff_by_model[m].values())
        mx_k = max(max_diff_by_model[m], key=max_diff_by_model[m].get)
        print(f"  {m:6s}: max_diff={mx:.3e} ({mx_k})")
    mx_c = max(contrast_max_diff.values())
    mx_ck = max(contrast_max_diff, key=contrast_max_diff.get)
    print(f"  contrasts: max_diff={mx_c:.3e} ({mx_ck})")


if __name__ == "__main__":
    main()
