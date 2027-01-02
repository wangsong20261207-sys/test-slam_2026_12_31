#!/usr/bin/env python3
"""exp04b comprehensive analysis (no pandas, assertions enabled, unmodified moments.py)."""
import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import nnls

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import moments


def load_gz_csv(path: Path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def parse_moment_rows(rows):
    out = []
    num_keys = ("obs", "model", "model_prior", "model_noise", "obs_diag", "model_diag", "model_prior_diag", "obs_cross", "model_cross")
    for r in rows:
        item = dict(seq=int(r["seq"]), stamp_ns=int(r["stamp_ns"]), seed=int(r["seed"]), pct=int(r["pct"]), n=int(r["n"]))
        for k in num_keys:
            item[k] = float(r[k])
        out.append(item)
    return out


def agg_raw(rows):
    keys = ("obs", "obs_diag", "obs_cross", "model", "model_diag", "model_cross", "model_prior", "model_prior_diag", "model_noise")
    sums = {f"sum_{k}": float(sum(r[k] for r in rows)) for k in keys}
    s = moments.summary(rows)
    return dict(n_rows=len(rows), **sums, **s)


def block_of_time(t_s: float) -> int:
    if t_s >= 305.0:
        return 24
    idx = int(math.floor((t_s - 65.0) / 10.0))
    assert 0 <= idx <= 23, f"Unexpected time_s={t_s}"
    return idx


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions (do not use -O).")
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, default=HERE)
    parser.add_argument("--check8-dir", type=Path, default=None)
    parser.add_argument("--full-dir", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args()

    work = args.work_dir
    inp = work / "inputs"
    c8_dir = args.check8_dir or (work / "check8")
    fu_dir = args.full_dir or (work / "full")
    out = args.out_dir or (work / "work_eval")
    out.mkdir(parents=True, exist_ok=True)

    arm = np.asarray(json.loads((inp / "frames.json").read_text())["T_IB"], dtype=np.float64)[:3, 3]
    pf_rows = load_gz_csv(inp / "per_frame_summary.csv.gz")
    time_by_seq = {int(r["scan_seq"]): float(r["time_s"]) for r in pf_rows}
    ns_by_seq = {int(r["scan_seq"]): int(r["stamp_ns"]) for r in pf_rows}
    max_t_rel = max(time_by_seq.values())
    assert len(time_by_seq) == 2473

    full_rows = parse_moment_rows(load_gz_csv(fu_dir / "moments.csv.gz"))
    c8_rows = parse_moment_rows(load_gz_csv(c8_dir / "moments.csv.gz"))
    assert len(full_rows) == 24730, f"Expected 24730 rows, got {len(full_rows)}"
    assert len(c8_rows) == 80, f"Expected 80 rows, got {len(c8_rows)}"

    # Annotate block_idx
    for r in full_rows:
        assert r["stamp_ns"] == ns_by_seq[r["seq"]]
        r["time_s"] = time_by_seq[r["seq"]]
        r["block_idx"] = block_of_time(r["time_s"])

    # --- 1. 250-row block reconciliation against exp04a analysis_B_blocks_10s.csv ---
    ref_blks = list(csv.DictReader((inp / "analysis_B_blocks_10s.csv").open(encoding="utf-8")))
    assert len(ref_blks) == 250
    by_b_p_s = {}
    for r in full_rows:
        by_b_p_s.setdefault((r["block_idx"], r["pct"], r["seed"]), []).append(r)

    max_obs_rel = 0.0
    max_mod_rel = 0.0
    max_q_rel = 0.0
    blk_meta = {}
    for rb in ref_blks:
        bi = int(rb["block_idx"])
        pct = int(rb["subset"].split("pct")[0])
        sd = int(rb["seed"])
        grp = by_b_p_s[(bi, pct, sd)]
        assert len(grp) == int(rb["n_frames"]), f"Count mismatch blk={bi} pct={pct} seed={sd}"
        s_obs = sum(x["obs"] for x in grp)
        s_mod = sum(x["model"] for x in grp)
        q_got = math.sqrt(s_obs / s_mod)
        o_ref, m_ref, q_ref = float(rb["sum_delta2_m2"]), float(rb["sum_expected_delta2_m2"]), float(rb["Q"])
        np.testing.assert_allclose(s_obs, o_ref, rtol=2e-7, atol=1e-12)
        np.testing.assert_allclose(s_mod, m_ref, rtol=2e-7, atol=1e-12)
        np.testing.assert_allclose(q_got, q_ref, rtol=2e-7, atol=1e-12)
        max_obs_rel = max(max_obs_rel, abs(s_obs - o_ref) / max(abs(o_ref), 1e-15))
        max_mod_rel = max(max_mod_rel, abs(s_mod - m_ref) / max(abs(m_ref), 1e-15))
        max_q_rel = max(max_q_rel, abs(q_got - q_ref) / max(abs(q_ref), 1e-15))
        blk_meta[bi] = dict(
            block_idx=bi,
            t_start_s=float(rb["t_start_s"]),
            t_end_s=float(rb["t_end_s"]),
            duration_s=float(rb["duration_s"]),
            is_full_10s=(rb["is_full_10s"] == "True"),
            gt_gaps_gt_60ms=int(rb["gt_gaps_gt_60ms"]),
            n_frames=int(rb["n_frames"]),
        )
    recon250 = dict(
        verified=True,
        rows_checked=250,
        tolerance="rtol=2e-7, atol=1e-12",
        max_obs_rel_diff=max_obs_rel,
        max_model_rel_diff=max_mod_rel,
        max_Q_rel_diff=max_q_rel,
        full_blocks=sum(1 for m in blk_meta.values() if m["is_full_10s"]),
        partial_tail_blocks=[m for m in blk_meta.values() if not m["is_full_10s"]],
    )
    (out / "block_reconciliation_250.json").write_text(json.dumps(recon250, indent=2) + "\n")
    print(f"RECON_250_OK max_obs_rel={max_obs_rel:.2e} max_mod_rel={max_mod_rel:.2e} max_Q_rel={max_q_rel:.2e}")

    # --- 2. Full & check8 & per-block signed diagonal/cross decomposition ---
    decomp_rows = []
    decomp_json = dict(note="All normalized ratios sum first across rows, then divide by sum(model). Signed quantities retained without masking cancellations.", full={}, check8={})
    for ds_name, ds_rows in [("full", full_rows), ("check8", c8_rows)]:
        for pct in (25, 50):
            p_rows = [r for r in ds_rows if r["pct"] == pct]
            pooled = agg_raw(p_rows)
            decomp_rows.append(dict(dataset=ds_name, pct=pct, seed="pooled_5seeds", **pooled))
            per_seed = []
            for sd in moments.SEEDS:
                sr = agg_raw([r for r in p_rows if r["seed"] == sd])
                decomp_rows.append(dict(dataset=ds_name, pct=pct, seed=str(sd), **sr))
                per_seed.append(sr)
            ranges = {}
            for k in ("Q", "Q2_minus_1", "diagonal_excess", "cross_excess", "diag_observed", "diag_nominal", "cross_observed", "cross_nominal", "prior_fraction", "noise_fraction"):
                vals = [x[k] for x in per_seed]
                ranges[k] = dict(min=float(min(vals)), max=float(max(vals)), mean=float(np.mean(vals)))
            decomp_json[ds_name][str(pct)] = dict(pooled=pooled, per_seed={str(s): x for s, x in zip(moments.SEEDS, per_seed)}, cross_seed_range=ranges)

    with (out / "decomposition_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(decomp_rows[0].keys()))
        wr.writeheader()
        wr.writerows(decomp_rows)

    # Per-block decomposition (5-seed pooled AND per-seed)
    blk_decomp_rows = []
    blk_pooled = {}
    counterexamples = {"25": [], "50": []}
    for bi in sorted(blk_meta.keys()):
        bm = blk_meta[bi]
        for pct in (25, 50):
            grp_all = [r for r in full_rows if r["block_idx"] == bi and r["pct"] == pct]
            ap = agg_raw(grp_all)
            flags = []
            if ap["sum_obs_cross"] < 0:
                flags.append("obs_cross_neg")
            if ap["cross_excess"] < 0:
                flags.append("cross_excess_neg")
            if ap["diagonal_excess"] < 0:
                flags.append("diag_excess_neg")
            if (ap["diagonal_excess"] * ap["cross_excess"]) < 0:
                flags.append("opposite_sign_excess")
            if ap["Q"] <= 1.0:
                flags.append("Q_le_1")
            if flags:
                counterexamples[str(pct)].append(dict(block_idx=bi, span=[bm["t_start_s"], bm["t_end_s"]], is_full_10s=bm["is_full_10s"], flags=flags, Q=ap["Q"], diagonal_excess=ap["diagonal_excess"], cross_excess=ap["cross_excess"], sum_obs_cross=ap["sum_obs_cross"], sum_model_cross=ap["sum_model_cross"]))
            row_p = dict(
                block_idx=bi, t_start_s=bm["t_start_s"], t_end_s=bm["t_end_s"], duration_s=bm["duration_s"],
                is_full_10s=bm["is_full_10s"], gt_gaps_gt_60ms=bm["gt_gaps_gt_60ms"], n_frames=bm["n_frames"],
                pct=pct, seed="pooled_5seeds", flags=";".join(flags), **ap,
            )
            blk_decomp_rows.append(row_p)
            blk_pooled[(bi, pct)] = row_p
            for sd in moments.SEEDS:
                gs = [r for r in grp_all if r["seed"] == sd]
                aps = agg_raw(gs)
                sflags = []
                if aps["cross_excess"] < 0:
                    sflags.append("cross_excess_neg")
                if aps["diagonal_excess"] < 0:
                    sflags.append("diag_excess_neg")
                if aps["sum_obs_cross"] < 0:
                    sflags.append("obs_cross_neg")
                blk_decomp_rows.append(dict(
                    block_idx=bi, t_start_s=bm["t_start_s"], t_end_s=bm["t_end_s"], duration_s=bm["duration_s"],
                    is_full_10s=bm["is_full_10s"], gt_gaps_gt_60ms=bm["gt_gaps_gt_60ms"], n_frames=bm["n_frames"],
                    pct=pct, seed=str(sd), flags=";".join(sflags), **aps,
                ))

    with (out / "decomposition_blocks_10s.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(blk_decomp_rows[0].keys()))
        wr.writeheader()
        wr.writerows(blk_decomp_rows)

    decomp_json["block_counterexamples_pooled"] = counterexamples
    decomp_json["check8_vs_full_delta"] = {
        str(p): {
            k: decomp_json["check8"][str(p)]["pooled"][k] - decomp_json["full"][str(p)]["pooled"][k]
            for k in ("Q", "Q2_minus_1", "diagonal_excess", "cross_excess", "diag_nominal", "cross_nominal", "prior_fraction", "noise_fraction")
        }
        for p in (25, 50)
    }
    (out / "decomposition_summary.json").write_text(json.dumps(decomp_json, indent=2) + "\n")

    # --- 3. Extra 128 seeds (8101..8228) on 8 sample frames ONLY ---
    extra_seeds = list(range(8101, 8229))
    assert len(extra_seeds) == 128
    extra_all = []
    for s in moments.samples(inp / "sample_snapshots.npz"):
        extra_all.extend(moments.draws(s, arm, seeds=extra_seeds))
    assert len(extra_all) == 8 * 128 * 2

    e128_rows = []
    e128_sum = dict(note="128 extra seeds (8101-8228) evaluated ONLY on the 8 sample frames. Must NOT be extrapolated to the full 2473-frame sequence.", seeds_range=[8101, 8228], n_seeds=128, n_frames=8, by_pct={})
    for pct in (25, 50):
        pr = [r for r in extra_all if r["pct"] == pct]
        per_sd = []
        for sd in extra_seeds:
            sm = agg_raw([r for r in pr if r["seed"] == sd])
            row = dict(pct=pct, seed=sd, **sm)
            e128_rows.append(row)
            per_sd.append(row)
        stats = {}
        for k in ("Q", "Q2_minus_1", "diagonal_excess", "cross_excess", "diag_observed", "cross_observed", "prior_fraction", "noise_fraction"):
            arr = np.array([x[k] for x in per_sd], dtype=np.float64)
            stats[k] = dict(
                mean=float(np.mean(arr)), std=float(np.std(arr, ddof=1)),
                min=float(np.min(arr)), p5=float(np.percentile(arr, 5)),
                p25=float(np.percentile(arr, 25)), p50=float(np.percentile(arr, 50)),
                p75=float(np.percentile(arr, 75)), p95=float(np.percentile(arr, 95)),
                max=float(np.max(arr)),
            )
        e128_sum["by_pct"][str(pct)] = dict(
            pooled_128seeds=agg_raw(pr),
            distribution_across_128seeds=stats,
            check8_orig5_pooled={k: decomp_json["check8"][str(pct)]["pooled"][k] for k in ("Q", "Q2_minus_1", "diagonal_excess", "cross_excess")},
            full_orig5_pooled={k: decomp_json["full"][str(pct)]["pooled"][k] for k in ("Q", "Q2_minus_1", "diagonal_excess", "cross_excess")},
            frac_seeds_Q_gt_1=float(np.mean([x["Q"] > 1.0 for x in per_sd])),
            frac_seeds_cross_excess_gt_0=float(np.mean([x["cross_excess"] > 0.0 for x in per_sd])),
            frac_seeds_diag_excess_gt_0=float(np.mean([x["diagonal_excess"] > 0.0 for x in per_sd])),
        )
    with (out / "eight_frame_128seeds.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(e128_rows[0].keys()))
        wr.writeheader()
        wr.writerows(e128_rows)
    (out / "eight_frame_128seeds_summary.json").write_text(json.dumps(e128_sum, indent=2) + "\n")

    # --- 4. Five fixed-gain variance scaling models (train [65,185), holdout [185,305), tail [305,312.008]) ---
    train_ids = list(range(0, 12))
    hold_ids = list(range(12, 24))
    tail_ids = [24]
    # Build 48 equal-weight rows: 12 blocks x 2 pct x 2 equations (total & diag), normalized by nominal total M
    X_rows, y_rows, meta_rows = [], [], []
    for bi in train_ids:
        for pct in (25, 50):
            bp = blk_pooled[(bi, pct)]
            M = bp["sum_model"]
            Mp, Mv, Mpd = bp["sum_model_prior"], bp["sum_model_noise"], bp["sum_model_prior_diag"]
            assert abs((Mp + Mv) - M) / M < 1e-12
            X_rows.append([Mp / M, Mv / M])
            y_rows.append(bp["sum_obs"] / M)
            meta_rows.append((bi, pct, "total"))
            X_rows.append([Mpd / M, Mv / M])
            y_rows.append(bp["sum_obs_diag"] / M)
            meta_rows.append((bi, pct, "diag"))
    X = np.array(X_rows, dtype=np.float64)
    y = np.array(y_rows, dtype=np.float64)
    assert X.shape == (48, 2)
    sv = np.linalg.svd(X, compute_uv=False)
    cond_sep = float(sv[0] / sv[-1])

    # Fit 5 models
    models = {}
    # 1. Nominal (1, 1)
    models["nominal_1_1"] = dict(label="Nominal (1,1)", a=1.0, b=1.0, ols=[1.0, 1.0], boundary_hit=False, cond_X=None, sv=None)
    # 2. Common (c, c)
    Xc = X.sum(axis=1, keepdims=True)
    cc_nnls, _ = nnls(Xc, y)
    cc_ols = float(np.linalg.lstsq(Xc, y, rcond=None)[0][0])
    models["common_c_c"] = dict(label="Common (c,c)", a=float(cc_nnls[0]), b=float(cc_nnls[0]), ols=[cc_ols, cc_ols], boundary_hit=bool(cc_nnls[0] <= 1e-12), cond_X=1.0, sv=np.linalg.svd(Xc, compute_uv=False).tolist())
    # 3. Noise only (1, b)
    Xn = X[:, 1:2]
    yn = y - X[:, 0]
    bn_nnls, _ = nnls(Xn, yn)
    bn_ols = float(np.linalg.lstsq(Xn, yn, rcond=None)[0][0])
    models["noise_only_1_b"] = dict(label="Noise-only (1,b)", a=1.0, b=float(bn_nnls[0]), ols=[1.0, bn_ols], boundary_hit=bool(bn_nnls[0] <= 1e-12), cond_X=1.0, sv=np.linalg.svd(Xn, compute_uv=False).tolist())
    # 4. Prior only (a, 1)
    Xp = X[:, 0:1]
    yp = y - X[:, 1]
    ap_nnls, _ = nnls(Xp, yp)
    ap_ols = float(np.linalg.lstsq(Xp, yp, rcond=None)[0][0])
    models["prior_only_a_1"] = dict(label="Prior-only (a,1)", a=float(ap_nnls[0]), b=1.0, ols=[ap_ols, 1.0], boundary_hit=bool(ap_nnls[0] <= 1e-12), cond_X=1.0, sv=np.linalg.svd(Xp, compute_uv=False).tolist())
    # 5. Separate (a, b)
    ab_nnls, _ = nnls(X, y)
    ab_ols = np.linalg.lstsq(X, y, rcond=None)[0]
    models["separate_a_b"] = dict(label="Separate (a,b)", a=float(ab_nnls[0]), b=float(ab_nnls[1]), ols=[float(ab_ols[0]), float(ab_ols[1])], boundary_hit=bool(ab_nnls[0] <= 1e-12 or ab_nnls[1] <= 1e-12), cond_X=cond_sep, sv=sv.tolist())

    # Evaluate across train / holdout / tail with sign convention res = (pred - obs) / M_nominal
    blk_eval_rows = []
    nom_hold_abs = {}
    for mkey, md in models.items():
        a, b = md["a"], md["b"]
        for bi in sorted(blk_meta.keys()):
            bm = blk_meta[bi]
            split = "train" if bi in train_ids else ("holdout" if bi in hold_ids else "tail")
            for pct in (25, 50):
                bp = blk_pooled[(bi, pct)]
                M = bp["sum_model"]
                Mp, Mv, Mpd = bp["sum_model_prior"], bp["sum_model_noise"], bp["sum_model_prior_diag"]
                M_hat = a * Mp + b * Mv
                Md_hat = a * Mpd + b * Mv
                Mc_hat = M_hat - Md_hat
                np.testing.assert_allclose(Mc_hat, a * (Mp - Mpd), rtol=1e-12, atol=1e-15)
                r_tot = (M_hat - bp["sum_obs"]) / M
                r_diag = (Md_hat - bp["sum_obs_diag"]) / M
                r_cross = (Mc_hat - bp["sum_obs_cross"]) / M
                np.testing.assert_allclose(r_tot - r_diag, r_cross, rtol=0, atol=1e-12)
                if mkey == "nominal_1_1" and split == "holdout":
                    nom_hold_abs[(bi, pct)] = (abs(r_tot), abs(r_diag), abs(r_cross))
                blk_eval_rows.append(dict(
                    model=mkey, a=a, b=b, split=split,
                    block_idx=bi, t_start_s=bm["t_start_s"], t_end_s=bm["t_end_s"],
                    is_full_10s=bm["is_full_10s"], pct=pct,
                    r_tot=r_tot, r_diag=r_diag, r_cross=r_cross,
                    abs_r_tot=abs(r_tot), abs_r_diag=abs(r_diag), abs_r_cross=abs(r_cross),
                    M_nom=M, M_hat=M_hat, Md_hat=Md_hat, Mc_hat=Mc_hat,
                    O_tot=bp["sum_obs"], O_diag=bp["sum_obs_diag"], O_cross=bp["sum_obs_cross"],
                ))

    with (out / "variance_models_blocks_eval.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(blk_eval_rows[0].keys()))
        wr.writeheader()
        wr.writerows(blk_eval_rows)

    vm_summary_rows = []
    vm_eval = {}
    for mkey, md in models.items():
        vm_eval[mkey] = dict(**md, metrics={})
        for split in ("train", "holdout", "tail"):
            vm_eval[mkey]["metrics"][split] = {}
            for scope, pcts in [("both", (25, 50)), ("25", (25,)), ("50", (50,))]:
                sub = [r for r in blk_eval_rows if r["model"] == mkey and r["split"] == split and r["pct"] in pcts]
                entry = dict(model=mkey, a=md["a"], b=md["b"], split=split, scope=scope, n_pairs=len(sub))
                for col in ("tot", "diag", "cross"):
                    vals = np.array([r[f"r_{col}"] for r in sub], dtype=np.float64)
                    entry[f"mae_{col}"] = float(np.mean(np.abs(vals)))
                    entry[f"bias_{col}"] = float(np.mean(vals))
                    entry[f"rmse_{col}"] = float(np.sqrt(np.mean(vals ** 2)))
                    entry[f"n_over_{col}"] = int(np.sum(vals > 0))
                    entry[f"n_under_{col}"] = int(np.sum(vals < 0))
                    if split == "holdout":
                        idx_c = {"tot": 0, "diag": 1, "cross": 2}[col]
                        entry[f"n_improved_vs_nom_{col}"] = int(sum(1 for r in sub if abs(r[f"r_{col}"]) < nom_hold_abs[(r["block_idx"], r["pct"])][idx_c]))
                    else:
                        entry[f"n_improved_vs_nom_{col}"] = ""
                    worst = max(sub, key=lambda r: abs(r[f"r_{col}"]))
                    entry[f"worst_{col}_blk"] = int(worst["block_idx"])
                    entry[f"worst_{col}_pct"] = int(worst["pct"])
                    entry[f"worst_{col}_span"] = f"{worst['t_start_s']:.0f}-{worst['t_end_s']:.3g}s"
                    entry[f"worst_{col}_res"] = float(worst[f"r_{col}"])
                vm_eval[mkey]["metrics"][split][scope] = entry
                vm_summary_rows.append(entry)

    with (out / "variance_models_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(vm_summary_rows[0].keys()))
        wr.writeheader()
        wr.writerows(vm_summary_rows)

    vm_json = dict(
        residual_sign_convention="res = (pred - obs) / M_nominal. Positive = model over-predicts; Negative = model under-predicts.",
        training_spec=dict(blocks="0..11 ([65, 185) s)", n_rows=48, weighting="equal weight on total and diag residuals divided by block-proportion nominal M", cross_used_in_fit=False),
        holdout_spec=dict(blocks="12..23 ([185, 305) s)", n_blocks=12),
        tail_spec=dict(block=24, span=[305.0, 312.008], duration_s=7.008, n_frames=71),
        separate_design_matrix=dict(shape=[48, 2], singular_values=sv.tolist(), condition_number=cond_sep),
        models=vm_eval,
    )
    (out / "variance_models_fit_and_eval.json").write_text(json.dumps(vm_json, indent=2) + "\n")

    # --- 5. Synthetic ideal + 2 positive controls on 8 real H matrices with fixed gain D ---
    rng_syn = np.random.default_rng(20270402)
    N_mc = 4000
    regimes = [("ideal_1_1", 1.0, 1.0), ("noise_amp_1_3", 1.0, 3.0), ("prior_amp_4_1", 4.0, 1.0)]
    syn_out = dict(
        note="Fixed original gain D (v=0.001) on the 8 real H matrices from sample_snapshots.npz. Shared prior error xi~N(0, a*P) and shared overlapping row noise eps~N(0, b*v*I).",
        seed_mc=20270402, permutation_seed=4101, N_mc_per_frame=N_mc, n_frames=8, regimes={},
    )
    s8_list = list(moments.samples(inp / "sample_snapshots.npz"))
    for reg_name, a_true, b_true in regimes:
        per_pct = {}
        fit_X, fit_y = [], []
        for pct in (25, 50):
            fr_list = []
            pool_obs = pool_od = pool_oc = 0.0
            pool_M = pool_Md = pool_Mc = 0.0
            pool_Mp = pool_Mv = pool_Mpd = 0.0
            for s in s8_list:
                P, F, h_real, A, v = moments.checked(s, arm)
                seq = int(s["scan_seq"])
                n = len(h_real)
                K, _ = moments.gain_from_qr(P, F, v)
                order = np.random.Generator(np.random.PCG64([4101, seq])).permutation(n)
                sub = order[: n * pct // 100]
                Ks, _ = moments.gain_from_qr(P, F[sub], v)
                D = -(A @ K)
                D[:, sub] += A @ Ks
                p_nom = moments.parts(D, F, h_real, P, v)
                Mp, Mv, Mpd = p_nom["model_prior"], p_nom["model_noise"], p_nom["model_prior_diag"]
                M_exp = a_true * Mp + b_true * Mv
                Md_exp = a_true * Mpd + b_true * Mv
                Mc_exp = M_exp - Md_exp

                L6 = np.linalg.cholesky(P)
                xi = math.sqrt(a_true) * (L6 @ rng_syn.normal(size=(6, N_mc)))
                eps = math.sqrt(b_true * v) * rng_syn.normal(size=(n, N_mc))
                H_syn = F @ xi + eps
                w = np.sum(D ** 2, axis=0)
                obs_arr = np.sum((D @ H_syn) ** 2, axis=0)
                od_arr = w @ (H_syn * H_syn)
                oc_arr = obs_arr - od_arr
                # Cross-check first 2 draws with moments.parts directly
                for di in range(2):
                    chk = moments.parts(D, F, H_syn[:, di], P, v)
                    np.testing.assert_allclose(obs_arr[di], chk["obs"], rtol=1e-10, atol=1e-15)
                    np.testing.assert_allclose(od_arr[di], chk["obs_diag"], rtol=1e-10, atol=1e-15)
                    np.testing.assert_allclose(oc_arr[di], chk["obs_cross"], rtol=1e-10, atol=1e-15)

                mo, mod, moc = float(np.mean(obs_arr)), float(np.mean(od_arr)), float(np.mean(oc_arr))
                fr_list.append(dict(
                    scan_seq=seq, n=n,
                    emp_obs=mo, ana_obs=M_exp, rel_err_obs=(mo - M_exp) / M_exp,
                    emp_diag=mod, ana_diag=Md_exp, rel_err_diag=(mod - Md_exp) / Md_exp,
                    emp_cross=moc, ana_cross=Mc_exp, cross_err_over_M=(moc - Mc_exp) / M_exp,
                ))
                pool_obs += mo; pool_od += mod; pool_oc += moc
                pool_M += M_exp; pool_Md += Md_exp; pool_Mc += Mc_exp
                pool_Mp += Mp; pool_Mv += Mv; pool_Mpd += Mpd

            M_nom_p = pool_Mp + pool_Mv
            fit_X.append([pool_Mp / M_nom_p, pool_Mv / M_nom_p]); fit_y.append(pool_obs / M_nom_p)
            fit_X.append([pool_Mpd / M_nom_p, pool_Mv / M_nom_p]); fit_y.append(pool_od / M_nom_p)
            re_obs = (pool_obs - pool_M) / pool_M
            re_diag = (pool_od - pool_Md) / pool_Md
            assert abs(re_obs) <= 0.03 and abs(re_diag) <= 0.03, f"Synthetic control mismatch {reg_name} pct={pct}: re_obs={re_obs} re_diag={re_diag}"
            per_pct[str(pct)] = dict(
                pooled_emp_obs=pool_obs, pooled_ana_obs=pool_M, pooled_rel_err_obs=re_obs,
                pooled_emp_diag=pool_od, pooled_ana_diag=pool_Md, pooled_rel_err_diag=re_diag,
                pooled_emp_cross=pool_oc, pooled_ana_cross=pool_Mc, pooled_cross_err_over_M=(pool_oc - pool_Mc) / pool_M,
                pooled_Q_vs_nominal=math.sqrt(pool_obs / M_nom_p),
                frames=fr_list,
            )
        ab_rec, _ = nnls(np.array(fit_X), np.array(fit_y))
        syn_out["regimes"][reg_name] = dict(
            a_true=a_true, b_true=b_true,
            recovered_nnls_a=float(ab_rec[0]), recovered_nnls_b=float(ab_rec[1]),
            by_pct=per_pct,
        )
    (out / "synthetic_controls_real_H.json").write_text(json.dumps(syn_out, indent=2) + "\n")

    # Console summary
    print("\n=== FULL POOLED DECOMPOSITION (2473 frames x 5 seeds) ===")
    for p in ("25", "50"):
        d = decomp_json["full"][p]["pooled"]
        print(f"  {p}%: Q={d['Q']:.5f} Q2-1={d['Q2_minus_1']:+.5f} diag_exc={d['diagonal_excess']:+.5f} cross_exc={d['cross_excess']:+.5f} | prior_f={d['prior_fraction']:.4f} noise_f={d['noise_fraction']:.4f} | diag_obs/nom={d['diag_observed']:.4f}/{d['diag_nominal']:.4f} cross_obs/nom={d['cross_observed']:.4f}/{d['cross_nominal']:.4f}")
    print("\n=== CHECK8 vs FULL ===")
    for p in ("25", "50"):
        d = decomp_json["check8"][p]["pooled"]
        print(f"  check8 {p}%: Q={d['Q']:.5f} Q2-1={d['Q2_minus_1']:+.5f} diag_exc={d['diagonal_excess']:+.5f} cross_exc={d['cross_excess']:+.5f}")
    print("\n=== 8-FRAME 128 EXTRA SEEDS (8101-8228) ===")
    for p in ("25", "50"):
        st = e128_sum["by_pct"][p]["distribution_across_128seeds"]
        print(f"  {p}%: Q mean={st['Q']['mean']:.4f} std={st['Q']['std']:.4f} [min,max]=[{st['Q']['min']:.4f},{st['Q']['max']:.4f}] p5-p95=[{st['Q']['p5']:.4f},{st['Q']['p95']:.4f}] diag_exc_p5-p95=[{st['diagonal_excess']['p5']:+.4f},{st['diagonal_excess']['p95']:+.4f}] cross_exc_p5-p95=[{st['cross_excess']['p5']:+.4f},{st['cross_excess']['p95']:+.4f}]")
    print("\n=== FIVE FIXED-GAIN MODELS (Train [65,185), Holdout [185,305), Tail [305,312.008]) ===")
    print(f"  Design cond(X)={cond_sep:.3f}, sv={sv.round(4).tolist()}")
    for mk, md in vm_eval.items():
        mh = md["metrics"]["holdout"]["both"]
        mt = md["metrics"]["train"]["both"]
        tl = md["metrics"]["tail"]["both"]
        print(f"  {mk:16s} a={md['a']:.4f} b={md['b']:.4f} (ols={round(md['ols'][0],4)},{round(md['ols'][1],4)}, bnd={md['boundary_hit']}) | TR MAE(t/d/c)={mt['mae_tot']:.3f}/{mt['mae_diag']:.3f}/{mt['mae_cross']:.3f} | HO MAE(t/d/c)={mh['mae_tot']:.3f}/{mh['mae_diag']:.3f}/{mh['mae_cross']:.3f} bias={mh['bias_tot']:+.3f}/{mh['bias_diag']:+.3f}/{mh['bias_cross']:+.3f} | TAIL MAE={tl['mae_tot']:.3f}/{tl['mae_diag']:.3f}/{tl['mae_cross']:.3f}")
    print("\n=== SYNTHETIC REAL-H CONTROLS (8 frames x 4000 MC) ===")
    for rn, rv in syn_out["regimes"].items():
        print(f"  {rn:14s} true=({rv['a_true']},{rv['b_true']}) rec=({rv['recovered_nnls_a']:.3f},{rv['recovered_nnls_b']:.3f}) | 25% rel_err(obs/diag)={rv['by_pct']['25']['pooled_rel_err_obs']:+.4f}/{rv['by_pct']['25']['pooled_rel_err_diag']:+.4f} | 50% rel_err={rv['by_pct']['50']['pooled_rel_err_obs']:+.4f}/{rv['by_pct']['50']['pooled_rel_err_diag']:+.4f}")
    print("\n=== BLOCK COUNTEREXAMPLES (pooled) ===")
    for p in ("25", "50"):
        print(f"  {p}%: {len(counterexamples[p])} flagged blocks -> {[c['block_idx'] for c in counterexamples[p]]}")


if __name__ == "__main__":
    main()
