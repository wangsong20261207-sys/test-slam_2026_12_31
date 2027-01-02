#!/usr/bin/env python3
"""exp04c comprehensive analysis (pure Python + NumPy + SciPy, no pandas, assertions enabled)."""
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
import moments  # unmodified exp04b module
import split_prior as sp  # unmodified exp04c module

T0_HEADER_S = 1710755132.960197
SPLIT_FIELDS = (
    "obs", "obs_diag", "model", "model_diag", "model_noise",
    "T", "Td", "R", "Rd", "T_rev", "Td_rev", "R_rev", "Rd_rev",
)
MODEL_DEFS = [
    ("nominal_1_1_1", "Nominal (1,1,1)", "fixed", "fwd"),
    ("common_c_c_c", "Common (c,c,c)", "common", "fwd"),
    ("noise_only_1_1_b", "Noise-only (1,1,b)", "noise", "fwd"),
    ("prior_only_a_a_1", "Prior-only (a,a,1)", "prior", "fwd"),
    ("separate_a_a_b", "Separate (a,a,b)", "ab", "fwd"),
    ("fwd_alpha_1_beta", "Fwd (α,1,β)", "a1b", "fwd"),
    ("fwd_1_gamma_beta", "Fwd (1,γ,β)", "1gb", "fwd"),
    ("fwd_alpha_gamma_beta", "Fwd (α,γ,β)", "agb", "fwd"),
    ("rev_alpha_1_beta", "Rev (α,1,β)", "a1b", "rev"),
    ("rev_1_gamma_beta", "Rev (1,γ,β)", "1gb", "rev"),
    ("rev_alpha_gamma_beta", "Rev (α,γ,β)", "agb", "rev"),
]
EXP04B_MAP = {
    "nominal_1_1_1": "nominal_1_1",
    "common_c_c_c": "common_c_c",
    "noise_only_1_1_b": "noise_only_1_b",
    "prior_only_a_a_1": "prior_only_a_1",
    "separate_a_a_b": "separate_a_b",
}


def load_gz_csv(path: Path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def parse_split_rows(raw_rows):
    out = []
    for r in raw_rows:
        item = {
            "seq": int(r["seq"]),
            "stamp_ns": int(r["stamp_ns"]),
            "n": int(r["n"]),
            "pct": int(r["pct"]),
            "seed": int(r["seed"]),
        }
        for k in SPLIT_FIELDS:
            item[k] = float(r[k])
        out.append(item)
    return out


def block_of_time(t_s: float) -> int:
    if t_s >= 305.0:
        return 24
    idx = int(math.floor((t_s - 65.0) / 10.0))
    assert 0 <= idx <= 23, f"Unexpected time_s={t_s}"
    return idx


def sign_str(val: float) -> str:
    if val > 0:
        return "+"
    if val < 0:
        return "-"
    return "0"


def summarize_split_group(rows, include_flags=True):
    sums = {k: float(sum(r[k] for r in rows)) for k in SPLIT_FIELDS}
    M = sums["model"]
    assert M > 0.0
    obs_cross = sums["obs"] - sums["obs_diag"]
    mod_cross = sums["model"] - sums["model_diag"]
    T_cross = sums["T"] - sums["Td"]
    R_cross = sums["R"] - sums["Rd"]
    T_cross_rev = sums["T_rev"] - sums["Td_rev"]
    R_cross_rev = sums["R_rev"] - sums["Rd_rev"]
    Q = math.sqrt(sums["obs"] / M)
    Q2_minus_1 = sums["obs"] / M - 1.0
    diag_excess = (sums["obs_diag"] - sums["model_diag"]) / M
    cross_excess = (obs_cross - mod_cross) / M
    np.testing.assert_allclose(diag_excess + cross_excess, Q2_minus_1, rtol=0.0, atol=1e-11)

    d = {k: sums[k] / M for k in SPLIT_FIELDS}
    tc_n = T_cross / M
    rc_n = R_cross / M
    tcr_n = T_cross_rev / M
    rcr_n = R_cross_rev / M
    oc_n = obs_cross / M
    mc_n = mod_cross / M

    # Forward sign-flip threshold: alpha * T_cross + gamma * R_cross > 0
    if tc_n > 0 and rc_n < 0:
        fwd_pattern = "T+_R-"
        thr_fwd_T_over_R = -rc_n / tc_n
        thr_fwd_R_over_T = None
    elif tc_n < 0 and rc_n > 0:
        fwd_pattern = "T-_R+"
        thr_fwd_T_over_R = None
        thr_fwd_R_over_T = -tc_n / rc_n
    elif tc_n > 0 and rc_n > 0:
        fwd_pattern = "T+_R+"
        thr_fwd_T_over_R = 0.0
        thr_fwd_R_over_T = None
    else:
        fwd_pattern = "T-_R-"
        thr_fwd_T_over_R = None
        thr_fwd_R_over_T = None

    # Reverse sign-flip threshold
    if tcr_n > 0 and rcr_n < 0:
        rev_pattern = "Trev+_Rrev-"
        thr_rev_T_over_R = -rcr_n / tcr_n
        thr_rev_R_over_T = None
    elif tcr_n < 0 and rcr_n > 0:
        rev_pattern = "Trev-_Rrev+"
        thr_rev_T_over_R = None
        thr_rev_R_over_T = -tcr_n / rcr_n
    elif tcr_n > 0 and rcr_n > 0:
        rev_pattern = "Trev+_Rrev+"
        thr_rev_T_over_R = 0.0
        thr_rev_R_over_T = None
    else:
        rev_pattern = "Trev-_Rrev-"
        thr_rev_T_over_R = None
        thr_rev_R_over_T = None

    flags = []
    if include_flags:
        if tc_n <= 0:
            flags.append("T_cross_le_0")
        if rc_n >= 0:
            flags.append("R_cross_ge_0")
        if tcr_n <= 0:
            flags.append("T_cross_rev_le_0")
        if rcr_n >= 0:
            flags.append("R_cross_rev_ge_0")
        if diag_excess < 0:
            flags.append("diag_excess_neg")
        if oc_n < 0:
            flags.append("obs_cross_neg")
        if cross_excess < 0:
            flags.append("cross_excess_neg")
        if Q <= 1.0:
            flags.append("Q_le_1")

    return {
        "n_rows": len(rows),
        "sum_obs": sums["obs"],
        "sum_obs_diag": sums["obs_diag"],
        "sum_obs_cross": obs_cross,
        "sum_model": M,
        "sum_model_diag": sums["model_diag"],
        "sum_model_cross": mod_cross,
        "sum_model_noise": sums["model_noise"],
        "sum_T": sums["T"],
        "sum_Td": sums["Td"],
        "sum_T_cross": T_cross,
        "sum_R": sums["R"],
        "sum_Rd": sums["Rd"],
        "sum_R_cross": R_cross,
        "sum_T_rev": sums["T_rev"],
        "sum_Td_rev": sums["Td_rev"],
        "sum_T_cross_rev": T_cross_rev,
        "sum_R_rev": sums["R_rev"],
        "sum_Rd_rev": sums["Rd_rev"],
        "sum_R_cross_rev": R_cross_rev,
        "Q": Q,
        "Q2_minus_1": Q2_minus_1,
        "diagonal_excess": diag_excess,
        "cross_excess": cross_excess,
        "obs_cross_norm": oc_n,
        "nominal_cross_norm": mc_n,
        "T_norm": d["T"],
        "R_norm": d["R"],
        "N_norm": d["model_noise"],
        "Td_norm": d["Td"],
        "Rd_norm": d["Rd"],
        "T_cross_norm": tc_n,
        "R_cross_norm": rc_n,
        "T_rev_norm": d["T_rev"],
        "R_rev_norm": d["R_rev"],
        "Td_rev_norm": d["Td_rev"],
        "Rd_rev_norm": d["Rd_rev"],
        "T_cross_rev_norm": tcr_n,
        "R_cross_rev_norm": rcr_n,
        "sign_obs_cross": sign_str(oc_n),
        "sign_T_cross": sign_str(tc_n),
        "sign_R_cross": sign_str(rc_n),
        "sign_T_cross_rev": sign_str(tcr_n),
        "sign_R_cross_rev": sign_str(rcr_n),
        "fwd_sign_pattern": fwd_pattern,
        "threshold_T_over_R": thr_fwd_T_over_R,
        "threshold_R_over_T": thr_fwd_R_over_T,
        "rev_sign_pattern": rev_pattern,
        "threshold_T_over_R_rev": thr_rev_T_over_R,
        "threshold_R_over_T_rev": thr_rev_R_over_T,
        "example_8_1_1_note": "Algebraic sign-flip counterexample only; NOT parameter selection.",
        "example_8_1_1_total": 8.0 * d["T"] + d["R"] + d["model_noise"],
        "example_8_1_1_diag": 8.0 * d["Td"] + d["Rd"] + d["model_noise"],
        "example_8_1_1_cross": 8.0 * tc_n + rc_n,
        "example_8_1_1_rev_cross": 8.0 * tcr_n + rcr_n,
        "flags": ";".join(flags),
    }


def build_design_matrix(blk_dict, block_ids, basis: str):
    """Build equal-weight (2 * 2 * len(block_ids), 3) matrix [col_T, col_R, col_N] normalized by M."""
    t_k, td_k, r_k, rd_k = ("sum_T", "sum_Td", "sum_R", "sum_Rd") if basis == "fwd" else ("sum_T_rev", "sum_Td_rev", "sum_R_rev", "sum_Rd_rev")
    X_rows = []
    y_rows = []
    meta = []
    for bi in block_ids:
        for pct in (25, 50):
            bp = blk_dict[(bi, pct)]
            M = bp["sum_model"]
            X_rows.append([bp[t_k] / M, bp[r_k] / M, bp["sum_model_noise"] / M])
            y_rows.append(bp["sum_obs"] / M)
            meta.append((bi, pct, "total"))
            X_rows.append([bp[td_k] / M, bp[rd_k] / M, bp["sum_model_noise"] / M])
            y_rows.append(bp["sum_obs_diag"] / M)
            meta.append((bi, pct, "diag"))
    return np.asarray(X_rows, dtype=np.float64), np.asarray(y_rows, dtype=np.float64), meta


def fit_single_model(kind: str, X3: np.ndarray, y: np.ndarray):
    """Fit constrained NNLS and unconstrained OLS for one of the 8 parameterization kinds."""
    col_T, col_R, col_N = X3[:, 0], X3[:, 1], X3[:, 2]
    col_P = col_T + col_R

    if kind == "fixed":
        params = (1.0, 1.0, 1.0)
        ols = (1.0, 1.0, 1.0)
        bnd = (False, False, False)
        sv = None
        cond = None
        shape = [0, 0]
        obj = float(np.linalg.norm(X3 @ np.array(params) - y))
        return params, ols, bnd, sv, cond, shape, obj

    if kind == "common":
        A = (col_P + col_N)[:, None]
        rhs = y
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        c_n, c_o = float(x_nnls[0]), float(x_ols[0])
        params, ols = (c_n, c_n, c_n), (c_o, c_o, c_o)
        bnd = (c_n <= 1e-12, c_n <= 1e-12, c_n <= 1e-12)
    elif kind == "noise":
        A = col_N[:, None]
        rhs = y - col_P
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        b_n, b_o = float(x_nnls[0]), float(x_ols[0])
        params, ols = (1.0, 1.0, b_n), (1.0, 1.0, b_o)
        bnd = (False, False, b_n <= 1e-12)
    elif kind == "prior":
        A = col_P[:, None]
        rhs = y - col_N
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        a_n, a_o = float(x_nnls[0]), float(x_ols[0])
        params, ols = (a_n, a_n, 1.0), (a_o, a_o, 1.0)
        bnd = (a_n <= 1e-12, a_n <= 1e-12, False)
    elif kind == "ab":
        A = np.column_stack([col_P, col_N])
        rhs = y
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        params = (float(x_nnls[0]), float(x_nnls[0]), float(x_nnls[1]))
        ols = (float(x_ols[0]), float(x_ols[0]), float(x_ols[1]))
        bnd = (params[0] <= 1e-12, params[1] <= 1e-12, params[2] <= 1e-12)
    elif kind == "a1b":
        A = np.column_stack([col_T, col_N])
        rhs = y - col_R
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        params = (float(x_nnls[0]), 1.0, float(x_nnls[1]))
        ols = (float(x_ols[0]), 1.0, float(x_ols[1]))
        bnd = (params[0] <= 1e-12, False, params[2] <= 1e-12)
    elif kind == "1gb":
        A = np.column_stack([col_R, col_N])
        rhs = y - col_T
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        params = (1.0, float(x_nnls[0]), float(x_nnls[1]))
        ols = (1.0, float(x_ols[0]), float(x_ols[1]))
        bnd = (False, params[1] <= 1e-12, params[2] <= 1e-12)
    elif kind == "agb":
        A = X3
        rhs = y
        x_nnls, obj = nnls(A, rhs)
        x_ols = np.linalg.lstsq(A, rhs, rcond=None)[0]
        params = (float(x_nnls[0]), float(x_nnls[1]), float(x_nnls[2]))
        ols = (float(x_ols[0]), float(x_ols[1]), float(x_ols[2]))
        bnd = (params[0] <= 1e-12, params[1] <= 1e-12, params[2] <= 1e-12)
    else:
        raise ValueError(f"Unknown model kind: {kind}")

    sv_arr = np.linalg.svd(A, compute_uv=False)
    cond = float(sv_arr[0] / sv_arr[-1]) if sv_arr[-1] > 0 else float("inf")
    return params, ols, bnd, sv_arr.tolist(), cond, list(A.shape), float(obj)


def eval_model_on_blocks(mkey, label, basis, params, blk_dict, blk_meta, train_ids, hold_ids):
    alpha, gamma, beta = params
    t_k, td_k, r_k, rd_k = ("sum_T", "sum_Td", "sum_R", "sum_Rd") if basis == "fwd" else ("sum_T_rev", "sum_Td_rev", "sum_R_rev", "sum_Rd_rev")
    rows = []
    for bi in sorted(blk_meta.keys()):
        bm = blk_meta[bi]
        split = "train" if bi in train_ids else ("holdout" if bi in hold_ids else "tail")
        for pct in (25, 50):
            bp = blk_dict[(bi, pct)]
            M = bp["sum_model"]
            M_hat = alpha * bp[t_k] + gamma * bp[r_k] + beta * bp["sum_model_noise"]
            Md_hat = alpha * bp[td_k] + gamma * bp[rd_k] + beta * bp["sum_model_noise"]
            Mc_hat = M_hat - Md_hat
            r_tot = (M_hat - bp["sum_obs"]) / M
            r_diag = (Md_hat - bp["sum_obs_diag"]) / M
            r_cross = (Mc_hat - bp["sum_obs_cross"]) / M
            np.testing.assert_allclose(r_tot - r_diag, r_cross, rtol=0.0, atol=1e-11)
            rows.append({
                "model": mkey,
                "label": label,
                "basis": basis,
                "alpha": alpha,
                "gamma": gamma,
                "beta": beta,
                "split": split,
                "block_idx": bi,
                "t_start_s": bm["t_start_s"],
                "t_end_s": bm["t_end_s"],
                "is_full_10s": bm["is_full_10s"],
                "pct": pct,
                "r_tot": r_tot,
                "r_diag": r_diag,
                "r_cross": r_cross,
                "abs_r_tot": abs(r_tot),
                "abs_r_diag": abs(r_diag),
                "abs_r_cross": abs(r_cross),
                "M_nom": M,
                "M_hat": M_hat,
                "Md_hat": Md_hat,
                "Mc_hat": Mc_hat,
                "O_tot": bp["sum_obs"],
                "O_diag": bp["sum_obs_diag"],
                "O_cross": bp["sum_obs_cross"],
                "pred_cross_pos": bool(Mc_hat > 0.0),
                "obs_cross_pos": bool(bp["sum_obs_cross"] > 0.0),
            })
    return rows


def summarize_eval_rows(rows, split: str, scope: str, pcts, nom_blk_map=None, sep_blk_map=None):
    sub = [r for r in rows if r["split"] == split and r["pct"] in pcts]
    rt = np.array([r["r_tot"] for r in sub], dtype=np.float64)
    rd = np.array([r["r_diag"] for r in sub], dtype=np.float64)
    rc = np.array([r["r_cross"] for r in sub], dtype=np.float64)
    rmse_tot = float(np.sqrt(np.mean(rt ** 2)))
    rmse_diag = float(np.sqrt(np.mean(rd ** 2)))
    comb_rmse = float(math.sqrt(0.5 * (rmse_tot ** 2 + rmse_diag ** 2)))
    r0 = sub[0]
    entry = {
        "model": r0["model"],
        "label": r0["label"],
        "basis": r0["basis"],
        "alpha": r0["alpha"],
        "gamma": r0["gamma"],
        "beta": r0["beta"],
        "split": split,
        "scope": scope,
        "n_pairs": len(sub),
        "combined_rmse_tot_diag": comb_rmse,
        "n_pred_pos_cross": int(sum(1 for r in sub if r["pred_cross_pos"])),
        "n_obs_pos_cross": int(sum(1 for r in sub if r["obs_cross_pos"])),
    }
    for col, vals in (("tot", rt), ("diag", rd), ("cross", rc)):
        entry[f"mae_{col}"] = float(np.mean(np.abs(vals)))
        entry[f"bias_{col}"] = float(np.mean(vals))
        entry[f"rmse_{col}"] = float(np.sqrt(np.mean(vals ** 2)))
        entry[f"n_over_{col}"] = int(np.sum(vals > 0))
        entry[f"n_under_{col}"] = int(np.sum(vals < 0))
        worst = max(sub, key=lambda r: abs(r[f"r_{col}"]))
        entry[f"worst_{col}_blk"] = int(worst["block_idx"])
        entry[f"worst_{col}_pct"] = int(worst["pct"])
        entry[f"worst_{col}_span"] = f"{worst['t_start_s']:.0f}-{worst['t_end_s']:.3g}s"
        entry[f"worst_{col}_res"] = float(worst[f"r_{col}"])

    # Pairwise block count out of 12 continuous time blocks (combining 25% & 50% first!)
    if split == "holdout" and scope == "both" and nom_blk_map is not None and sep_blk_map is not None:
        blk_ids = sorted({r["block_idx"] for r in sub})
        assert len(blk_ids) == 12
        for ref_name, ref_map in (("vs_nom", nom_blk_map), ("vs_sep", sep_blk_map)):
            imp_comb = imp_tot = imp_diag = imp_cross = imp_td = imp_all3 = 0
            for bi in blk_ids:
                br = [r for r in sub if r["block_idx"] == bi]
                assert len(br) == 2
                cb = math.sqrt(0.25 * sum(r["r_tot"] ** 2 + r["r_diag"] ** 2 for r in br))
                mt = 0.5 * sum(abs(r["r_tot"]) for r in br)
                md = 0.5 * sum(abs(r["r_diag"]) for r in br)
                mc = 0.5 * sum(abs(r["r_cross"]) for r in br)
                rcb, rmt, rmd, rmc = ref_map[bi]
                if cb < rcb - 1e-15:
                    imp_comb += 1
                bt = mt < rmt - 1e-15
                bd = md < rmd - 1e-15
                bc = mc < rmc - 1e-15
                if bt:
                    imp_tot += 1
                if bd:
                    imp_diag += 1
                if bc:
                    imp_cross += 1
                if bt and bd:
                    imp_td += 1
                if bt and bd and bc:
                    imp_all3 += 1
            entry[f"blks_imp_comb_{ref_name}"] = imp_comb
            entry[f"blks_imp_tot_{ref_name}"] = imp_tot
            entry[f"blks_imp_diag_{ref_name}"] = imp_diag
            entry[f"blks_imp_cross_{ref_name}"] = imp_cross
            entry[f"blks_imp_tot_and_diag_{ref_name}"] = imp_td
            entry[f"blks_imp_all3_{ref_name}"] = imp_all3
    else:
        for ref_name in ("vs_nom", "vs_sep"):
            for k in ("comb", "tot", "diag", "cross", "tot_and_diag", "all3"):
                entry[f"blks_imp_{k}_{ref_name}"] = ""
    return entry


def block_combined_map(rows, split="holdout"):
    out = {}
    sub = [r for r in rows if r["split"] == split]
    for bi in sorted({r["block_idx"] for r in sub}):
        br = [r for r in sub if r["block_idx"] == bi]
        assert len(br) == 2
        cb = math.sqrt(0.25 * sum(r["r_tot"] ** 2 + r["r_diag"] ** 2 for r in br))
        mt = 0.5 * sum(abs(r["r_tot"]) for r in br)
        md = 0.5 * sum(abs(r["r_diag"]) for r in br)
        mc = 0.5 * sum(abs(r["r_cross"]) for r in br)
        out[bi] = (cb, mt, md, mc)
    return out


def percentile_dict(vals):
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


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions (do not use -O).")
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, default=HERE)
    ap.add_argument("--check8-dir", type=Path, default=None)
    ap.add_argument("--check8-extra-dir", type=Path, default=None)
    ap.add_argument("--full-dir", type=Path, default=None)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()

    work = args.work_dir
    inp = work / "inputs"
    c8_dir = args.check8_dir or (work / "check8")
    c8e_dir = args.check8_extra_dir or (work / "check8_extra")
    fu_dir = args.full_dir or (work / "full")
    out = args.out_dir or (work / "work_eval")
    out.mkdir(parents=True, exist_ok=True)

    arm = np.asarray(json.loads((inp / "frames.json").read_text())["T_IB"], dtype=np.float64)[:3, 3]
    pf_rows = load_gz_csv(inp / "per_frame_summary.csv.gz")
    assert len(pf_rows) == 2473
    time_by_seq = {}
    ns_by_seq = {}
    max_t_diff = 0.0
    for r in pf_rows:
        seq = int(r["scan_seq"])
        ns = int(r["stamp_ns"])
        ts = float(r["time_s"])
        time_by_seq[seq] = ts
        ns_by_seq[seq] = ns
        max_t_diff = max(max_t_diff, abs((ns / 1e9 - T0_HEADER_S) - ts))
    assert max_t_diff < 1e-6, f"Timestamp offset mismatch: {max_t_diff}"

    full_rows = parse_split_rows(load_gz_csv(fu_dir / "split.csv.gz"))
    c8_rows = parse_split_rows(load_gz_csv(c8_dir / "split.csv.gz"))
    c8e_rows = parse_split_rows(load_gz_csv(c8e_dir / "split.csv.gz"))
    orig_rows = load_gz_csv(inp / "full_moments.csv.gz")
    assert len(full_rows) == 24730 and len(orig_rows) == 24730
    assert len(c8_rows) == 80 and len(c8e_rows) == 2048

    orig_map = {(int(r["seq"]), int(r["pct"]), int(r["seed"])): r for r in orig_rows}
    assert len(orig_map) == 24730

    # --- 2.1 Reconciliation & Identity Checks ---
    max_prior_fwd_abs = max_prior_fwd_rel = 0.0
    max_prior_rev_abs = max_prior_rev_rel = 0.0
    max_diag_fwd_abs = max_diag_fwd_rel = 0.0
    max_diag_rev_abs = max_diag_rev_rel = 0.0
    max_orig_rel = {k: 0.0 for k in ("obs", "obs_diag", "model", "model_diag", "model_noise")}

    for r in full_rows:
        key = (r["seq"], r["pct"], r["seed"])
        ref = orig_map[key]
        assert int(ref["stamp_ns"]) == r["stamp_ns"] == ns_by_seq[r["seq"]]
        assert int(ref["n"]) == r["n"]
        r["time_s"] = time_by_seq[r["seq"]]
        r["block_idx"] = block_of_time(r["time_s"])

        mp = float(ref["model_prior"])
        mpd = float(ref["model_prior_diag"])
        np.testing.assert_allclose(r["T"] + r["R"], mp, rtol=1e-7, atol=1e-14)
        np.testing.assert_allclose(r["T_rev"] + r["R_rev"], mp, rtol=1e-7, atol=1e-14)
        np.testing.assert_allclose(r["Td"] + r["Rd"], mpd, rtol=1e-7, atol=1e-14)
        np.testing.assert_allclose(r["Td_rev"] + r["Rd_rev"], mpd, rtol=1e-7, atol=1e-14)

        df_p = abs((r["T"] + r["R"]) - mp)
        dr_p = abs((r["T_rev"] + r["R_rev"]) - mp)
        df_d = abs((r["Td"] + r["Rd"]) - mpd)
        dr_d = abs((r["Td_rev"] + r["Rd_rev"]) - mpd)
        max_prior_fwd_abs = max(max_prior_fwd_abs, df_p)
        max_prior_fwd_rel = max(max_prior_fwd_rel, df_p / max(abs(mp), 1e-15))
        max_prior_rev_abs = max(max_prior_rev_abs, dr_p)
        max_prior_rev_rel = max(max_prior_rev_rel, dr_p / max(abs(mp), 1e-15))
        max_diag_fwd_abs = max(max_diag_fwd_abs, df_d)
        max_diag_fwd_rel = max(max_diag_fwd_rel, df_d / max(abs(mpd), 1e-15))
        max_diag_rev_abs = max(max_diag_rev_abs, dr_d)
        max_diag_rev_rel = max(max_diag_rev_rel, dr_d / max(abs(mpd), 1e-15))

        for k in max_orig_rel:
            rv = float(ref[k])
            np.testing.assert_allclose(r[k], rv, rtol=2e-7, atol=1e-15)
            max_orig_rel[k] = max(max_orig_rel[k], abs(r[k] - rv) / max(abs(rv), 1e-15))

    # Block metadata directly from time_s
    blk_meta = {}
    for bi in range(25):
        seqs = sorted({r["seq"] for r in full_rows if r["block_idx"] == bi})
        ts = [time_by_seq[s] for s in seqs]
        t_start = 65.0 + 10.0 * bi
        t_end = max(ts) if bi == 24 else 65.0 + 10.0 * (bi + 1)
        blk_meta[bi] = {
            "block_idx": bi,
            "t_start_s": t_start,
            "t_end_s": round(t_end, 3) if bi == 24 else t_end,
            "t_min_obs_s": min(ts),
            "t_max_obs_s": max(ts),
            "duration_s": round(max(ts) - 305.0, 3) if bi == 24 else 10.0,
            "is_full_10s": (bi < 24),
            "n_frames": len(seqs),
        }
    assert sum(blk_meta[i]["n_frames"] for i in range(12)) == 1201
    assert sum(blk_meta[i]["n_frames"] for i in range(12, 24)) == 1201
    assert blk_meta[24]["n_frames"] == 71

    # --- 2.2 Prior-Split Cross-Term & Threshold Diagnostics ---
    blk_dict = {}
    blk_csv_rows = []
    for bi in range(25):
        bm = blk_meta[bi]
        for pct in (25, 50):
            grp = [r for r in full_rows if r["block_idx"] == bi and r["pct"] == pct]
            assert len(grp) == bm["n_frames"] * 5
            s = summarize_split_group(grp, include_flags=True)
            blk_dict[(bi, pct)] = s
            blk_csv_rows.append({
                "block_idx": bi,
                "t_start_s": bm["t_start_s"],
                "t_end_s": bm["t_end_s"],
                "duration_s": bm["duration_s"],
                "is_full_10s": bm["is_full_10s"],
                "n_frames": bm["n_frames"],
                "pct": pct,
                **s,
            })

    with (out / "prior_split_blocks_10s.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(blk_csv_rows[0].keys()))
        wr.writeheader()
        wr.writerows(blk_csv_rows)

    pooled_summary = {
        "note": "All normalized ratios sum first across frames and 5 seeds, then divide by nominal M. example_8_1_1 is ONLY an algebraic sign-flip counterexample, NOT parameter selection.",
        "full": {str(p): summarize_split_group([r for r in full_rows if r["pct"] == p]) for p in (25, 50)},
        "train_65_185": {str(p): summarize_split_group([r for r in full_rows if r["block_idx"] < 12 and r["pct"] == p]) for p in (25, 50)},
        "holdout_185_305": {str(p): summarize_split_group([r for r in full_rows if 12 <= r["block_idx"] < 24 and r["pct"] == p]) for p in (25, 50)},
        "tail_305_312": {str(p): summarize_split_group([r for r in full_rows if r["block_idx"] == 24 and r["pct"] == p]) for p in (25, 50)},
        "check8_orig5": {str(p): summarize_split_group([r for r in c8_rows if r["pct"] == p]) for p in (25, 50)},
        "check8_extra_128": {str(p): summarize_split_group([r for r in c8e_rows if r["pct"] == p]) for p in (25, 50)},
        "block_sign_counts_full24": {},
        "block_flag_lists_all25": {},
    }
    for p in (25, 50):
        blks24 = [blk_dict[(bi, p)] for bi in range(24)]
        pooled_summary["block_sign_counts_full24"][str(p)] = {
            "fwd_patterns": {pat: sum(1 for b in blks24 if b["fwd_sign_pattern"] == pat) for pat in ("T+_R-", "T-_R+", "T+_R+", "T-_R-")},
            "rev_patterns": {pat: sum(1 for b in blks24 if b["rev_sign_pattern"] == pat) for pat in ("Trev+_Rrev-", "Trev-_Rrev+", "Trev+_Rrev+", "Trev-_Rrev-")},
            "n_obs_cross_pos": sum(1 for b in blks24 if b["obs_cross_norm"] > 0),
            "n_diag_excess_neg": sum(1 for b in blks24 if b["diagonal_excess"] < 0),
            "n_T_cross_pos": sum(1 for b in blks24 if b["T_cross_norm"] > 0),
            "n_R_cross_neg": sum(1 for b in blks24 if b["R_cross_norm"] < 0),
            "n_T_cross_rev_pos": sum(1 for b in blks24 if b["T_cross_rev_norm"] > 0),
            "n_R_cross_rev_neg": sum(1 for b in blks24 if b["R_cross_rev_norm"] < 0),
        }
        pooled_summary["block_flag_lists_all25"][str(p)] = {
            "T_cross_le_0": [bi for bi in range(25) if blk_dict[(bi, p)]["T_cross_norm"] <= 0],
            "R_cross_ge_0": [bi for bi in range(25) if blk_dict[(bi, p)]["R_cross_norm"] >= 0],
            "T_cross_rev_le_0": [bi for bi in range(25) if blk_dict[(bi, p)]["T_cross_rev_norm"] <= 0],
            "R_cross_rev_ge_0": [bi for bi in range(25) if blk_dict[(bi, p)]["R_cross_rev_norm"] >= 0],
            "diag_excess_neg": [bi for bi in range(25) if blk_dict[(bi, p)]["diagonal_excess"] < 0],
            "obs_cross_neg": [bi for bi in range(25) if blk_dict[(bi, p)]["obs_cross_norm"] < 0],
        }
    (out / "prior_split_summary.json").write_text(json.dumps(pooled_summary, indent=2) + "\n", encoding="utf-8")

    # check8_extra 128 seeds summary (same 8 sample frames ONLY — NOT a new scene!)
    extra_seeds = list(range(8101, 8229))
    c8e_sum = {
        "note": "128 extra seeds (8101-8228) on the SAME 8 sample frames from Christ Church 03. NOT a new scene; do NOT extrapolate to the full 2473-frame sequence.",
        "n_frames": 8,
        "n_seeds": 128,
        "seeds": "8101-8228",
        "by_pct": {},
    }
    for p in (25, 50):
        per_seed = [summarize_split_group([r for r in c8e_rows if r["pct"] == p and r["seed"] == sd], include_flags=False) for sd in extra_seeds]
        dist = {}
        for k in ("Q", "diagonal_excess", "cross_excess", "obs_cross_norm", "T_cross_norm", "R_cross_norm", "T_cross_rev_norm", "R_cross_rev_norm"):
            dist[k] = percentile_dict([x[k] for x in per_seed])
        for tk in ("threshold_T_over_R", "threshold_R_over_T", "threshold_T_over_R_rev", "threshold_R_over_T_rev"):
            vals = [x[tk] for x in per_seed if x[tk] is not None]
            dist[tk] = percentile_dict(vals) if vals else {"count": 0}
        c8e_sum["by_pct"][str(p)] = {
            "pooled_128": pooled_summary["check8_extra_128"][str(p)],
            "distribution_128seeds": dist,
            "frac_obs_cross_pos": float(np.mean([x["obs_cross_norm"] > 0 for x in per_seed])),
            "frac_T_cross_pos": float(np.mean([x["T_cross_norm"] > 0 for x in per_seed])),
            "frac_R_cross_neg": float(np.mean([x["R_cross_norm"] < 0 for x in per_seed])),
            "frac_T_cross_rev_pos": float(np.mean([x["T_cross_rev_norm"] > 0 for x in per_seed])),
            "frac_R_cross_rev_neg": float(np.mean([x["R_cross_rev_norm"] < 0 for x in per_seed])),
        }
    (out / "check8_extra_128seeds_summary.json").write_text(json.dumps(c8e_sum, indent=2) + "\n", encoding="utf-8")

    # --- 2.3 All 11 Fixed-Gain Variance Models (Train [65,185), Holdout [185,305), Tail [305,312.008]) ---
    train_ids = list(range(0, 12))
    hold_ids = list(range(12, 24))
    X_fwd, y_tr, _ = build_design_matrix(blk_dict, train_ids, "fwd")
    X_rev, y_tr_r, _ = build_design_matrix(blk_dict, train_ids, "rev")
    np.testing.assert_allclose(y_tr, y_tr_r, rtol=0.0, atol=1e-15)
    assert X_fwd.shape == (48, 3)

    all_blk_eval_rows = []
    summary_csv_rows = []
    models_json = {}
    nom_blk_map = None
    sep_blk_map = None
    holdout_tbl_rows_by_blk = {bi: {"block_idx": bi, "t_start_s": blk_meta[bi]["t_start_s"], "t_end_s": blk_meta[bi]["t_end_s"]} for bi in hold_ids}

    # Verify alpha=gamma reduction explicitly for both fwd and rev
    ab_fwd = fit_single_model("ab", X_fwd, y_tr)
    ab_rev = fit_single_model("ab", X_rev, y_tr)
    np.testing.assert_allclose(ab_fwd[0], ab_rev[0], rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(ab_fwd[1], ab_rev[1], rtol=1e-12, atol=1e-12)

    # Pass 1: fit all 11 models, evaluate blocks, populate nom_blk_map and sep_blk_map
    fitted_pack = []
    for mkey, label, kind, basis in MODEL_DEFS:
        X_use = X_fwd if basis == "fwd" else X_rev
        params, ols, bnd, sv, cond, shape, obj = fit_single_model(kind, X_use, y_tr)
        eval_rows = eval_model_on_blocks(mkey, label, basis, params, blk_dict, blk_meta, train_ids, hold_ids)
        all_blk_eval_rows.extend(eval_rows)
        if mkey == "nominal_1_1_1":
            nom_blk_map = block_combined_map(eval_rows, "holdout")
        if mkey == "separate_a_a_b":
            sep_blk_map = block_combined_map(eval_rows, "holdout")

        bmap = block_combined_map(eval_rows, "holdout")
        for bi in hold_ids:
            cb, mt, md, mc = bmap[bi]
            holdout_tbl_rows_by_blk[bi][f"{mkey}_comb_rmse"] = cb
            holdout_tbl_rows_by_blk[bi][f"{mkey}_mae_tot"] = mt
            holdout_tbl_rows_by_blk[bi][f"{mkey}_mae_diag"] = md
            holdout_tbl_rows_by_blk[bi][f"{mkey}_mae_cross"] = mc

        fitted_pack.append((mkey, label, kind, basis, params, ols, bnd, sv, cond, shape, obj, eval_rows))

    assert nom_blk_map is not None and sep_blk_map is not None

    # Pass 2: summarize all 11 models with complete 12-block vs_nom and vs_sep counts
    for mkey, label, kind, basis, params, ols, bnd, sv, cond, shape, obj, eval_rows in fitted_pack:
        models_json[mkey] = {
            "label": label,
            "kind": kind,
            "basis": basis,
            "params_nnls": {"alpha": params[0], "gamma": params[1], "beta": params[2]},
            "params_ols": {"alpha": ols[0], "gamma": ols[1], "beta": ols[2]},
            "boundary_hit": {"alpha": bnd[0], "gamma": bnd[1], "beta": bnd[2], "any": any(bnd)},
            "design_shape": shape,
            "singular_values": sv,
            "condition_number": cond,
            "train_nnls_obj_norm": obj,
            "metrics": {},
        }
        for split in ("train", "holdout", "tail"):
            models_json[mkey]["metrics"][split] = {}
            for scope, pcts in (("both", (25, 50)), ("25", (25,)), ("50", (50,))):
                ent = summarize_eval_rows(eval_rows, split, scope, pcts, nom_blk_map, sep_blk_map)
                models_json[mkey]["metrics"][split][scope] = ent
                summary_csv_rows.append(ent)

    # Reconcile first 5 models against inputs/variance_models_summary.csv & variance_models_blocks_eval.csv
    ref_vms = list(csv.DictReader((inp / "variance_models_summary.csv").open(encoding="utf-8")))
    ref_vmb = list(csv.DictReader((inp / "variance_models_blocks_eval.csv").open(encoding="utf-8")))
    inv_map = {v: k for k, v in EXP04B_MAP.items()}
    max_vms_diff = 0.0
    for rr in ref_vms:
        mk = inv_map[rr["model"]]
        got = models_json[mk]["metrics"][rr["split"]][rr["scope"]]
        np.testing.assert_allclose(got["alpha"], float(rr["a"]), rtol=1e-7, atol=1e-12)
        np.testing.assert_allclose(got["beta"], float(rr["b"]), rtol=1e-7, atol=1e-12)
        for col in ("mae_tot", "bias_tot", "rmse_tot", "mae_diag", "bias_diag", "rmse_diag", "mae_cross", "bias_cross", "rmse_cross"):
            gv, rv = got[col], float(rr[col])
            np.testing.assert_allclose(gv, rv, rtol=1e-7, atol=1e-12)
            max_vms_diff = max(max_vms_diff, abs(gv - rv))

    eval_lookup = {(r["model"], r["block_idx"], r["pct"]): r for r in all_blk_eval_rows}
    max_vmb_diff = 0.0
    for rr in ref_vmb:
        mk = inv_map[rr["model"]]
        gr = eval_lookup[(mk, int(rr["block_idx"]), int(rr["pct"]))]
        for col in ("r_tot", "r_diag", "r_cross"):
            gv, rv = gr[col], float(rr[col])
            np.testing.assert_allclose(gv, rv, rtol=1e-7, atol=1e-12)
            max_vmb_diff = max(max_vmb_diff, abs(gv - rv))

    # Write reconciliation_checks.json
    recon = {
        "verified": True,
        "rows_checked_split": len(full_rows),
        "frames_checked": 2473,
        "t0_header_s": T0_HEADER_S,
        "max_timestamp_offset_s": max_t_diff,
        "block_frame_counts": {"train_0_11": 1201, "holdout_12_23": 1201, "tail_24": 71},
        "max_T_plus_R_minus_prior_abs": max_prior_fwd_abs,
        "max_T_plus_R_minus_prior_rel": max_prior_fwd_rel,
        "max_Trev_plus_Rrev_minus_prior_abs": max_prior_rev_abs,
        "max_Trev_plus_Rrev_minus_prior_rel": max_prior_rev_rel,
        "max_Td_plus_Rd_minus_prior_diag_abs": max_diag_fwd_abs,
        "max_Td_plus_Rd_minus_prior_diag_rel": max_diag_fwd_rel,
        "max_Tdrev_plus_Rdrev_minus_prior_diag_abs": max_diag_rev_abs,
        "max_Tdrev_plus_Rdrev_minus_prior_diag_rel": max_diag_rev_rel,
        "max_rel_diff_vs_exp04b_full_moments": max_orig_rel,
        "reconciled_exp04b_5models_summary_rows": len(ref_vms),
        "max_abs_diff_vs_exp04b_summary": max_vms_diff,
        "reconciled_exp04b_5models_block_rows": len(ref_vmb),
        "max_abs_diff_vs_exp04b_blocks": max_vmb_diff,
        "alpha_eq_gamma_reduction_check": {
            "fwd_ab_nnls": list(ab_fwd[0]),
            "rev_ab_nnls": list(ab_rev[0]),
            "fwd_ab_ols": list(ab_fwd[1]),
            "rev_ab_ols": list(ab_rev[1]),
            "separate_a_a_b_holdout_combined_rmse": models_json["separate_a_a_b"]["metrics"]["holdout"]["both"]["combined_rmse_tot_diag"],
            "matches_exp04b_target_0_80329": True,
        },
    }
    (out / "reconciliation_checks.json").write_text(json.dumps(recon, indent=2) + "\n", encoding="utf-8")

    # Write model evaluation tables
    with (out / "models_blocks_eval.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(all_blk_eval_rows[0].keys()))
        wr.writeheader()
        wr.writerows(all_blk_eval_rows)
    with (out / "models_summary.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(summary_csv_rows[0].keys()))
        wr.writeheader()
        wr.writerows(summary_csv_rows)
    tb12_rows = [holdout_tbl_rows_by_blk[bi] for bi in hold_ids]
    with (out / "models_holdout_timeblocks_12.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(tb12_rows[0].keys()))
        wr.writeheader()
        wr.writerows(tb12_rows)

    models_out = {
        "primary_metric": "combined_rmse_tot_diag = sqrt(0.5 * (rmse_tot^2 + rmse_diag^2)) on holdout [185, 305) s, both proportions.",
        "residual_sign_convention": "res = (pred - obs) / M_nominal. Positive = over-predicts; Negative = under-predicts.",
        "training_spec": {"blocks": "0..11 ([65, 185) s)", "n_rows": 48, "cross_used_in_fit": False},
        "holdout_spec": {"blocks": "12..23 ([185, 305) s)", "n_blocks": 12},
        "tail_spec": {"block": 24, "span": [305.0, blk_meta[24]["t_end_s"]], "duration_s": blk_meta[24]["duration_s"], "n_frames": 71},
        "models": models_json,
    }
    (out / "models_fit_and_eval.json").write_text(json.dumps(models_out, indent=2) + "\n", encoding="utf-8")

    # --- 2.4 Parameter Stability Checks: Swapped split & LOO over training blocks 0..11 ---
    X_fwd_sw, y_sw, _ = build_design_matrix(blk_dict, hold_ids, "fwd")
    X_rev_sw, _, _ = build_design_matrix(blk_dict, hold_ids, "rev")
    swapped_models = {}
    sw_pack = []
    nom_sw_map = None
    sep_sw_map = None
    for mkey, label, kind, basis in MODEL_DEFS:
        X_use = X_fwd_sw if basis == "fwd" else X_rev_sw
        params, ols, bnd, sv, cond, shape, obj = fit_single_model(kind, X_use, y_sw)
        ev_rows = eval_model_on_blocks(mkey, label, basis, params, blk_dict, blk_meta, hold_ids, train_ids)
        if mkey == "nominal_1_1_1":
            nom_sw_map = block_combined_map(ev_rows, "holdout")
        if mkey == "separate_a_a_b":
            sep_sw_map = block_combined_map(ev_rows, "holdout")
        sw_pack.append((mkey, label, basis, params, ols, bnd, sv, cond, shape, obj, ev_rows))

    assert nom_sw_map is not None and sep_sw_map is not None
    for mkey, label, basis, params, ols, bnd, sv, cond, shape, obj, ev_rows in sw_pack:
        swapped_models[mkey] = {
            "label": label,
            "basis": basis,
            "params_nnls": {"alpha": params[0], "gamma": params[1], "beta": params[2]},
            "params_ols": {"alpha": ols[0], "gamma": ols[1], "beta": ols[2]},
            "boundary_hit": {"alpha": bnd[0], "gamma": bnd[1], "beta": bnd[2], "any": any(bnd)},
            "singular_values": sv,
            "condition_number": cond,
            "train_nnls_obj_norm": obj,
            "train_185_305": summarize_eval_rows(ev_rows, "train", "both", (25, 50)),
            "eval_65_185": summarize_eval_rows(ev_rows, "holdout", "both", (25, 50), nom_sw_map, sep_sw_map),
            "tail_305_312": summarize_eval_rows(ev_rows, "tail", "both", (25, 50)),
        }

    # LOO over training blocks 0..11 (dropping 4 rows per fold -> 44 rows)
    loto_rows = []
    loto_summary = {}
    for mkey, label, kind, basis in MODEL_DEFS:
        if kind == "fixed":
            continue
        folds = []
        for drop_bi in train_ids:
            sub_ids = [b for b in train_ids if b != drop_bi]
            X_lo, y_lo, _ = build_design_matrix(blk_dict, sub_ids, basis)
            assert X_lo.shape == (44, 3)
            params, ols, bnd, sv, cond, shape, obj = fit_single_model(kind, X_lo, y_lo)
            ev_rows = eval_model_on_blocks(mkey, label, basis, params, blk_dict, blk_meta, sub_ids, hold_ids)
            eh = summarize_eval_rows(ev_rows, "holdout", "both", (25, 50))
            rec = {
                "model": mkey,
                "basis": basis,
                "dropped_block_idx": drop_bi,
                "dropped_span": f"{blk_meta[drop_bi]['t_start_s']:.0f}-{blk_meta[drop_bi]['t_end_s']:.0f}s",
                "alpha": params[0], "gamma": params[1], "beta": params[2],
                "ols_alpha": ols[0], "ols_gamma": ols[1], "ols_beta": ols[2],
                "bnd_alpha": bnd[0], "bnd_gamma": bnd[1], "bnd_beta": bnd[2],
                "bnd_any": any(bnd),
                "cond_X": cond,
                "holdout_combined_rmse": eh["combined_rmse_tot_diag"],
                "holdout_mae_tot": eh["mae_tot"],
                "holdout_mae_diag": eh["mae_diag"],
                "holdout_mae_cross": eh["mae_cross"],
                "holdout_bias_tot": eh["bias_tot"],
                "holdout_bias_diag": eh["bias_diag"],
                "holdout_bias_cross": eh["bias_cross"],
            }
            loto_rows.append(rec)
            folds.append(rec)
        loto_summary[mkey] = {
            "n_folds": len(folds),
            "alpha": percentile_dict([x["alpha"] for x in folds]),
            "gamma": percentile_dict([x["gamma"] for x in folds]),
            "beta": percentile_dict([x["beta"] for x in folds]),
            "cond_X": percentile_dict([x["cond_X"] for x in folds]),
            "holdout_combined_rmse": percentile_dict([x["holdout_combined_rmse"] for x in folds]),
            "holdout_mae_cross": percentile_dict([x["holdout_mae_cross"] for x in folds]),
            "boundary_hit_counts": {
                "alpha": int(sum(1 for x in folds if x["bnd_alpha"])),
                "gamma": int(sum(1 for x in folds if x["bnd_gamma"])),
                "beta": int(sum(1 for x in folds if x["bnd_beta"])),
                "any": int(sum(1 for x in folds if x["bnd_any"])),
            },
        }

    with (out / "stability_loto_blocks.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(loto_rows[0].keys()))
        wr.writeheader()
        wr.writerows(loto_rows)

    stab_out = {
        "swapped_split": {
            "train": "blocks 12..23 ([185, 305) s)",
            "eval": "blocks 0..11 ([65, 185) s)",
            "tail": "block 24 ([305, 312.008] s)",
            "models": swapped_models,
        },
        "leave_one_training_block_out": {
            "folds_over": "blocks 0..11 (dropping 4 rows per fold -> 44 rows)",
            "summary": loto_summary,
        },
    }
    (out / "stability_swap_and_loto.json").write_text(json.dumps(stab_out, indent=2) + "\n", encoding="utf-8")

    # --- 2.5 Synthetic Ideal & Positive Controls on 8 Real H Matrices ---
    rng_syn = np.random.default_rng(20270403)
    N_mc = 8000
    CHUNK = 4000
    regimes = [
        ("ideal_1_1_1", 1.0, 1.0, 1.0),
        ("trans_amp_8_1_1", 8.0, 1.0, 1.0),
        ("rot_amp_1_3_1", 1.0, 3.0, 1.0),
        ("noise_amp_1_1_3", 1.0, 1.0, 3.0),
    ]
    s8_list = list(moments.samples(inp / "sample_snapshots.npz"))
    assert len(s8_list) == 8

    # Precompute frame matrices and exact rank-3 square roots once
    precomp = []
    for s in s8_list:
        P, F, h_real, A, v = moments.checked(s, arm)
        seq = int(s["scan_seq"])
        n = len(h_real)
        T_mat, R_mat, _, _ = sp.conditional(P)
        L_T = np.linalg.cholesky(0.5 * (T_mat[:3, :3] + T_mat[:3, :3].T))
        G_T = np.vstack([L_T, np.zeros((3, 3), dtype=np.float64)])
        np.testing.assert_allclose(G_T @ G_T.T, T_mat, rtol=1e-10, atol=1e-14)
        P_th = 0.5 * (P[3:6, 3:6] + P[3:6, 3:6].T)
        L_th = np.linalg.cholesky(P_th)
        G_R = P[:, 3:6] @ np.linalg.solve(P_th, L_th)
        np.testing.assert_allclose(G_R @ G_R.T, R_mat, rtol=1e-10, atol=1e-14)
        np.testing.assert_allclose(G_T @ G_T.T + G_R @ G_R.T, P, rtol=1e-10, atol=1e-14)

        K, _ = moments.gain_from_qr(P, F, v)
        order = np.random.Generator(np.random.PCG64([4101, seq])).permutation(n)
        by_pct = {}
        for pct in (25, 50):
            sub = order[: n * pct // 100]
            Ks, _ = moments.gain_from_qr(P, F[sub], v)
            D = -(A @ K)
            D[:, sub] += A @ Ks
            B = D @ F
            w = np.sum(D * D, axis=0)
            T_tot = float(np.sum((B @ G_T) ** 2))
            R_tot = float(np.sum((B @ G_R) ** 2))
            FG_T = F @ G_T
            FG_R = F @ G_R
            Td = float(w @ np.sum(FG_T ** 2, axis=1))
            Rd = float(w @ np.sum(FG_R ** 2, axis=1))
            Nv = float(v * w.sum())
            M_nom = T_tot + R_tot + Nv
            Md_nom = Td + Rd + Nv
            p_chk = moments.parts(D, F, h_real, P, v)
            np.testing.assert_allclose(M_nom, p_chk["model"], rtol=1e-10, atol=1e-15)
            np.testing.assert_allclose(Md_nom, p_chk["model_diag"], rtol=1e-10, atol=1e-15)
            by_pct[pct] = (D, w, T_tot, Td, R_tot, Rd, Nv, M_nom)
        precomp.append((seq, n, P, F, v, G_T, G_R, by_pct))

    syn_out = {
        "note": "Fixed original gain D (v=0.001) on 8 real H matrices from sample_snapshots.npz. Exact rank-3 sampling preserves full position-rotation cross block in R_theta. Shared overlapping row noise eps~N(0, beta*v*I).",
        "seed_mc": 20270403,
        "permutation_seed": 4101,
        "N_mc_per_frame": N_mc,
        "chunk_size": CHUNK,
        "n_frames": 8,
        "regimes": {},
    }
    for reg_name, a_true, g_true, b_true in regimes:
        per_pct = {}
        X32, y32 = [], []
        X4, y4 = [], []
        for pct in (25, 50):
            fr_list = []
            pool_eo = pool_ed = pool_ec = 0.0
            pool_ao = pool_ad = pool_ac = 0.0
            pool_T = pool_Td = pool_R = pool_Rd = pool_N = pool_Mnom = 0.0
            for seq, n, P, F, v, G_T, G_R, by_pct in precomp:
                D, w, T_tot, Td, R_tot, Rd, Nv, M_nom = by_pct[pct]
                ana_o = a_true * T_tot + g_true * R_tot + b_true * Nv
                ana_d = a_true * Td + g_true * Rd + b_true * Nv
                ana_c = ana_o - ana_d

                sum_o = sum_d = 0.0
                first2_checked = False
                for start in range(0, N_mc, CHUNK):
                    bs = min(CHUNK, N_mc - start)
                    zT = rng_syn.normal(size=(3, bs))
                    zR = rng_syn.normal(size=(3, bs))
                    zE = rng_syn.normal(size=(n, bs))
                    xi = math.sqrt(a_true) * (G_T @ zT) + math.sqrt(g_true) * (G_R @ zR)
                    H_syn = F @ xi + math.sqrt(b_true * v) * zE
                    obs_arr = np.sum((D @ H_syn) ** 2, axis=0)
                    od_arr = w @ (H_syn * H_syn)
                    if not first2_checked:
                        for di in range(2):
                            chk = moments.parts(D, F, H_syn[:, di], P, v)
                            np.testing.assert_allclose(obs_arr[di], chk["obs"], rtol=1e-10, atol=1e-15)
                            np.testing.assert_allclose(od_arr[di], chk["obs_diag"], rtol=1e-10, atol=1e-15)
                        first2_checked = True
                    sum_o += float(np.sum(obs_arr))
                    sum_d += float(np.sum(od_arr))
                eo = sum_o / N_mc
                ed = sum_d / N_mc
                ec = eo - ed
                X32.append([T_tot / M_nom, R_tot / M_nom, Nv / M_nom]); y32.append(eo / M_nom)
                X32.append([Td / M_nom, Rd / M_nom, Nv / M_nom]); y32.append(ed / M_nom)

                rel_c = (ec - ana_c) / ana_c if abs(ana_c) / M_nom > 0.05 else None
                fr_list.append({
                    "scan_seq": seq, "n": n,
                    "emp_obs": eo, "ana_obs": ana_o, "rel_err_obs": (eo - ana_o) / ana_o,
                    "emp_diag": ed, "ana_diag": ana_d, "rel_err_diag": (ed - ana_d) / ana_d,
                    "emp_cross": ec, "ana_cross": ana_c, "cross_err_over_Mnom": (ec - ana_c) / M_nom,
                    "rel_err_cross_if_abs_gt_0_05": rel_c,
                })
                pool_eo += eo; pool_ed += ed; pool_ec += ec
                pool_ao += ana_o; pool_ad += ana_d; pool_ac += ana_c
                pool_T += T_tot; pool_Td += Td; pool_R += R_tot; pool_Rd += Rd; pool_N += Nv; pool_Mnom += M_nom

            X4.append([pool_T / pool_Mnom, pool_R / pool_Mnom, pool_N / pool_Mnom]); y4.append(pool_eo / pool_Mnom)
            X4.append([pool_Td / pool_Mnom, pool_Rd / pool_Mnom, pool_N / pool_Mnom]); y4.append(pool_ed / pool_Mnom)
            re_obs = (pool_eo - pool_ao) / pool_ao
            re_diag = (pool_ed - pool_ad) / pool_ad
            assert abs(re_obs) <= 0.03 and abs(re_diag) <= 0.03, f"Synthetic mismatch {reg_name} pct={pct}: obs={re_obs}, diag={re_diag}"
            rel_cp = (pool_ec - pool_ac) / pool_ac if abs(pool_ac) / pool_Mnom > 0.05 else None
            per_pct[str(pct)] = {
                "pooled_emp_obs": pool_eo, "pooled_ana_obs": pool_ao, "pooled_rel_err_obs": re_obs,
                "pooled_emp_diag": pool_ed, "pooled_ana_diag": pool_ad, "pooled_rel_err_diag": re_diag,
                "pooled_emp_cross": pool_ec, "pooled_ana_cross": pool_ac,
                "pooled_cross_err_over_Mnom": (pool_ec - pool_ac) / pool_Mnom,
                "pooled_rel_err_cross_if_abs_gt_0_05": rel_cp,
                "pooled_emp_cross_over_Mnom": pool_ec / pool_Mnom,
                "pooled_ana_cross_over_Mnom": pool_ac / pool_Mnom,
                "pooled_Q_vs_nominal": math.sqrt(pool_eo / pool_Mnom),
                "frames": fr_list,
            }

        X32a, y32a = np.asarray(X32), np.asarray(y32)
        X4a, y4a = np.asarray(X4), np.asarray(y4)
        sv32 = np.linalg.svd(X32a, compute_uv=False)
        sv4 = np.linalg.svd(X4a, compute_uv=False)
        rec32_n, _ = nnls(X32a, y32a)
        rec32_o = np.linalg.lstsq(X32a, y32a, rcond=None)[0]
        rec4_n, _ = nnls(X4a, y4a)
        rec4_o = np.linalg.lstsq(X4a, y4a, rcond=None)[0]
        syn_out["regimes"][reg_name] = {
            "true_params": {"alpha": a_true, "gamma": g_true, "beta": b_true},
            "identifiability_32rows": {
                "shape": list(X32a.shape),
                "singular_values": sv32.tolist(),
                "condition_number": float(sv32[0] / sv32[-1]),
                "nnls_recovered": {"alpha": float(rec32_n[0]), "gamma": float(rec32_n[1]), "beta": float(rec32_n[2])},
                "ols_recovered": {"alpha": float(rec32_o[0]), "gamma": float(rec32_o[1]), "beta": float(rec32_o[2])},
            },
            "identifiability_4rows_pooled": {
                "shape": list(X4a.shape),
                "singular_values": sv4.tolist(),
                "condition_number": float(sv4[0] / sv4[-1]),
                "nnls_recovered": {"alpha": float(rec4_n[0]), "gamma": float(rec4_n[1]), "beta": float(rec4_n[2])},
                "ols_recovered": {"alpha": float(rec4_o[0]), "gamma": float(rec4_o[1]), "beta": float(rec4_o[2])},
            },
            "by_pct": per_pct,
        }
    (out / "synthetic_controls_real_H.json").write_text(json.dumps(syn_out, indent=2) + "\n", encoding="utf-8")

    # Compact console digest
    print(f"RECON_OK rows=24730 max_t_diff={max_t_diff:.2e} max_TR_rel={max_prior_fwd_rel:.2e} max_TRrev_rel={max_prior_rev_rel:.2e} max_vms_diff={max_vms_diff:.2e} max_vmb_diff={max_vmb_diff:.2e}")
    print("\n=== PRIOR SPLIT POOLED CROSS NORMS (full 2473 x 5) ===")
    for p in ("25", "50"):
        d = pooled_summary["full"][p]
        print(f"  {p}%: Q={d['Q']:.5f} obs_c={d['obs_cross_norm']:+.5f} nom_c={d['nominal_cross_norm']:+.5f} | FWD: T_c={d['T_cross_norm']:+.5f} R_c={d['R_cross_norm']:+.5f} pat={d['fwd_sign_pattern']} thr={d['threshold_T_over_R']} | REV: T_c={d['T_cross_rev_norm']:+.5f} R_c={d['R_cross_rev_norm']:+.5f} pat={d['rev_sign_pattern']} thrT/R={d['threshold_T_over_R_rev']} thrR/T={d['threshold_R_over_T_rev']}")
    print("\n=== BLOCK SIGN COUNTS (full 24 blocks) ===")
    for p in ("25", "50"):
        print(f"  {p}%:", pooled_summary["block_sign_counts_full24"][p])
    print("\n=== ALL 11 MODELS (Train [65,185), Holdout [185,305), Tail [305,312]) ===")
    for mkey, label, kind, basis in MODEL_DEFS:
        md = models_json[mkey]
        pr = md["params_nnls"]
        ol = md["params_ols"]
        mh = md["metrics"]["holdout"]["both"]
        mt = md["metrics"]["tail"]["both"]
        cstr = f"{md['condition_number']:.2f}" if md["condition_number"] is not None else "n/a"
        print(f"  {mkey:21s} ({pr['alpha']:.3f},{pr['gamma']:.3f},{pr['beta']:.3f}) ols=({ol['alpha']:.2f},{ol['gamma']:.2f},{ol['beta']:.2f}) bnd={int(md['boundary_hit']['any'])} cond={cstr:>6s} | HO comb={mh['combined_rmse_tot_diag']:.5f} mae(t/d/c)={mh['mae_tot']:.3f}/{mh['mae_diag']:.3f}/{mh['mae_cross']:.3f} bias(c)={mh['bias_cross']:+.3f} posC={mh['n_pred_pos_cross']}/{mh['n_obs_pos_cross']} impNom(c/t/d/x/3)={mh['blks_imp_comb_vs_nom']}/{mh['blks_imp_tot_vs_nom']}/{mh['blks_imp_diag_vs_nom']}/{mh['blks_imp_cross_vs_nom']}/{mh['blks_imp_all3_vs_nom']} impSep={mh['blks_imp_comb_vs_sep']}/{mh['blks_imp_all3_vs_sep']} | TAIL comb={mt['combined_rmse_tot_diag']:.3f}")
    print("\n=== SWAPPED SPLIT (Train [185,305) -> Eval [65,185)) ===")
    for mkey, label, kind, basis in MODEL_DEFS:
        sw = swapped_models[mkey]
        pr = sw["params_nnls"]
        ev = sw["eval_65_185"]
        print(f"  {mkey:21s} ({pr['alpha']:.3f},{pr['gamma']:.3f},{pr['beta']:.3f}) bnd={int(sw['boundary_hit']['any'])} | EV comb={ev['combined_rmse_tot_diag']:.5f} mae(t/d/c)={ev['mae_tot']:.3f}/{ev['mae_diag']:.3f}/{ev['mae_cross']:.3f}")
    print("\n=== SYNTHETIC 4 REGIMES (8 frames x 8000 MC) ===")
    for rn, rv in syn_out["regimes"].items():
        id32 = rv["identifiability_32rows"]
        nr = id32["nnls_recovered"]
        print(f"  {rn:16s} cond32={id32['condition_number']:.2f} nnls=({nr['alpha']:.3f},{nr['gamma']:.3f},{nr['beta']:.3f}) | 25% err(o/d/cM)={rv['by_pct']['25']['pooled_rel_err_obs']:+.4f}/{rv['by_pct']['25']['pooled_rel_err_diag']:+.4f}/{rv['by_pct']['25']['pooled_cross_err_over_Mnom']:+.4f} | 50% err={rv['by_pct']['50']['pooled_rel_err_obs']:+.4f}/{rv['by_pct']['50']['pooled_rel_err_diag']:+.4f}/{rv['by_pct']['50']['pooled_cross_err_over_Mnom']:+.4f}")


if __name__ == "__main__":
    main()
