#!/usr/bin/env python3
"""exp05b comprehensive quantitative audit and diagnostics (pure Python + NumPy + SciPy, no pandas)."""
import argparse
import csv
import io
import json
import math
import sys
import zipfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import moments as m
import trace05 as trace
import refit05b as r5b


def pct_dist(vals):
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
        raise SystemExit("Keep Python assertions enabled (do not use -O).")
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--results-dir", type=Path, required=True)
    ap.add_argument("--recheck-dir", type=Path, required=True)
    ap.add_argument("--snapshot-bin", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    work = args.work_dir
    res = args.results_dir
    rechk = args.recheck_dir
    snap_p = args.snapshot_bin
    lin_p = Path(str(snap_p) + ".lineage")
    out = args.out_dir
    out.mkdir(parents=True, exist_ok=True)

    # Confirm recheck byte identity
    fits_identical = (res / "fits.csv").read_bytes() == (rechk / "fits.csv").read_bytes()
    wc_identical = (res / "weighted_contrasts.csv").read_bytes() == (rechk / "weighted_contrasts.csv").read_bytes()
    assert fits_identical and wc_identical

    frames = list(csv.DictReader((res / "frames.csv").open(encoding="utf-8")))
    ref_pf = list(csv.DictReader((work / "inputs/probe_frames.csv").open(encoding="utf-8")))
    assert len(frames) == len(ref_pf) == 240
    for fr, rp in zip(frames, ref_pf):
        assert int(fr["seq"]) == int(rp["seq"])
        assert int(fr["pairs"]) == int(rp["pairs"])

    # --- 1. Alignment & Denominators ---
    tot_n = sum(int(r["n"]) for r in frames)
    tot_used = sum(int(r["used"]) for r in frames)
    tot_pairs = sum(int(r["pairs"]) for r in frames)
    tot_shared = sum(int(r["shared"]) for r in frames)
    tot_excl = tot_n - tot_used
    tot_sv_pairs = sum(int(r["n_sv_pairs"]) for r in frames)
    tot_lt_1e4 = sum(int(r["n_ratio_lt_1e4"]) for r in frames)
    tot_flips = sum(int(r["flips"]) for r in frames)
    tot_near0_g = sum(int(r["near_zero_g"]) for r in frames)
    tot_neg_g = sum(int(r["negative_g"]) for r in frames)

    assert (tot_n, tot_used, tot_excl, tot_pairs, tot_shared) == (305744, 300753, 4991, 730052, 68649), (
        tot_n, tot_used, tot_excl, tot_pairs, tot_shared
    )

    denom_summary = {
        "frames": 240,
        "total_rows_n": tot_n,
        "eligible_rows_used": tot_used,
        "excluded_rows_in_original_gain_only": tot_excl,
        "eligible_rate": tot_used / tot_n,
        "total_pairs": tot_pairs,
        "shared_pairs": tot_shared,
        "shared_pair_rate": tot_shared / tot_pairs,
        "sv_ge_1e4_pairs": tot_sv_pairs,
        "sv_ge_1e4_pair_rate": tot_sv_pairs / tot_pairs,
    }

    # --- 2. Double SVD vs Float32 QR Plane Audit + Extreme Frames ---
    plane_audit = {
        "max_h_mm": pct_dist([float(r["max_h_mm"]) for r in frames]),
        "p99_h_mm": pct_dist([float(r["p99_h_mm"]) for r in frames]),
        "max_normal_norm": pct_dist([float(r["max_normal_norm"]) for r in frames]),
        "min_sv_ratio": pct_dist([float(r["min_sv_ratio"]) for r in frames]),
        "max_g_norm": pct_dist([float(r["max_g_norm"]) for r in frames]),
        "total_flips": tot_flips,
        "total_n_ratio_lt_1e4": tot_lt_1e4,
        "frac_ratio_lt_1e4_of_used": tot_lt_1e4 / tot_used,
        "total_near_zero_g_pairs": tot_near0_g,
        "total_negative_g_pairs": tot_neg_g,
        "frac_negative_g_pairs": tot_neg_g / tot_pairs,
        "top5_max_h_frames": [
            {
                "seq": int(r["seq"]),
                "used": int(r["used"]),
                "max_h_mm": float(r["max_h_mm"]),
                "p99_h_mm": float(r["p99_h_mm"]),
                "max_normal_norm": float(r["max_normal_norm"]),
                "min_sv_ratio": float(r["min_sv_ratio"]),
                "n_ratio_lt_1e4": int(r["n_ratio_lt_1e4"]),
                "flips": int(r["flips"]),
                "max_g_norm": float(r["max_g_norm"]),
            }
            for r in sorted(frames, key=lambda x: float(x["max_h_mm"]), reverse=True)[:5]
        ],
    }

    # Exact row-level inspection of top-5 max_h_mm frames + worst min_sv_ratio + FD outlier 1721 + 1mm flip 1621
    top_seqs = {x["seq"] for x in plane_audit["top5_max_h_frames"]}
    worst_sv_row = min(frames, key=lambda x: float(x["min_sv_ratio"]))
    top_seqs.add(int(worst_sv_row["seq"]))
    top_seqs.add(1721)
    flip_1mm_seqs = [int(r["seq"]) for r in frames if int(r["1mm_nflip"]) > 0]
    top_seqs.update(flip_1mm_seqs)

    arm = np.asarray(json.loads((work / "inputs/frames.json").read_text())["T_IB"], dtype=np.float64)[:3, 3]
    worst_frame_details = []
    lookup = {}
    records = iter(trace.read(lin_p))
    k0, s0, xyz0 = next(records)
    assert k0 == 1 and s0 == 2
    trace.register(lookup, xyz0, s0)
    seen = 0
    for s in m.binary(snap_p):
        kd, seq, rec = next(records)
        assert kd == 4 and seq == int(s["scan_seq"]) == seen + 3
        seen += 1
        if seq in top_seqs:
            _, H, h, _, _ = m.checked(s, arm)
            _, pidx, src = trace.trace(lookup, rec["nb"], seq)
            elig = (src[pidx] >= 3).all(axis=1) & (np.diff(np.sort(pidx, axis=1), axis=1) > 0).all(axis=1)
            sub_p, inv_p = np.unique(pidx[elig], return_inverse=True)
            ix_f = inv_p.reshape(-1, 5)
            src_f = src[sub_p]
            X = rec["nb"][elig].astype(float)
            q = rec["q"][elig].astype(float)
            norm_ref = H[elig, :3]
            h_ref = h[elig]
            ridx = rec["idx"][elig]
            h_svd, n_svd, g_svd, sv_rat, sgn = r5b.plane(X, q, norm_ref)
            dh_mm = np.abs(h_svd - h_ref) * 1000.0
            dn_l2 = np.linalg.norm(n_svd - norm_ref, axis=1)
            wi = int(np.argmax(dh_mm))
            wsi = int(np.argmin(sv_rat))
            detail = {
                "seq": seq,
                "eligible_rows": int(elig.sum()),
                "n_ratio_lt_1e4": int(np.sum(sv_rat < 1e-4)),
                "worst_dh_row": {
                    "row_down_idx": int(ridx[wi]),
                    "double_svd_h_mm": float(h_svd[wi] * 1000.0),
                    "logged_float32_h_mm": float(h_ref[wi] * 1000.0),
                    "abs_dh_mm": float(dh_mm[wi]),
                    "normal_l2_diff": float(dn_l2[wi]),
                    "sv_ratio_double": float(sv_rat[wi]),
                    "sign_flip": int(sgn[wi] < 0),
                    "g_norm": float(np.linalg.norm(g_svd[wi])),
                    "nb_span_m": float(np.linalg.norm(X[wi].max(axis=0) - X[wi].min(axis=0))),
                    "source_scans": [int(v) for v in src[pidx[elig][wi]]],
                },
                "worst_sv_row": {
                    "row_down_idx": int(ridx[wsi]),
                    "abs_dh_mm": float(dh_mm[wsi]),
                    "normal_l2_diff": float(dn_l2[wsi]),
                    "sv_ratio_double": float(sv_rat[wsi]),
                    "sign_flip": int(sgn[wsi] < 0),
                    "g_norm": float(np.linalg.norm(g_svd[wsi])),
                    "nb_span_m": float(np.linalg.norm(X[wsi].max(axis=0) - X[wsi].min(axis=0))),
                    "source_scans": [int(v) for v in src[pidx[elig][wsi]]],
                },
            }
            if seq == 1721 or seq in flip_1mm_seqs:
                motion = np.random.default_rng([5160, seq]).choice([-1., 1.], size=(seq, 3))[src_f[ix_f]]
                pred = (motion * g_svd).sum(axis=(1, 2))
                fd_errs = {}
                flip_dots = {}
                for eps, unit in ((1e-5, "10um"), (1e-4, "100um"), (1e-3, "1mm")):
                    hp, np1, *_ = r5b.plane(X + eps * motion, q, norm_ref)
                    hm, nm1, *_ = r5b.plane(X - eps * motion, q, norm_ref)
                    fd_errs[unit] = np.abs((hp - hm) / (2.0 * eps) - pred)
                    flip_dots[unit] = (np1 * nm1).sum(axis=1)
                if seq == 1721:
                    fi_row = int(np.argmax(fd_errs["100um"]))
                    detail["worst_fd_100um_row"] = {
                        "row_down_idx": int(ridx[fi_row]),
                        "double_svd_h_mm": float(h_svd[fi_row] * 1000.0),
                        "logged_float32_h_mm": float(h_ref[fi_row] * 1000.0),
                        "abs_dh_mm": float(dh_mm[fi_row]),
                        "sv_ratio_double": float(sv_rat[fi_row]),
                        "g_norm": float(np.linalg.norm(g_svd[fi_row])),
                        "pred_dir_deriv": float(pred[fi_row]),
                        "err_10um": float(fd_errs["10um"][fi_row]),
                        "err_100um": float(fd_errs["100um"][fi_row]),
                        "err_1mm": float(fd_errs["1mm"][fi_row]),
                        "dot_1mm_pm": float(flip_dots["1mm"][fi_row]),
                        "nb_span_m": float(np.linalg.norm(X[fi_row].max(axis=0) - X[fi_row].min(axis=0))),
                        "source_scans": [int(v) for v in src_f[ix_f[fi_row]]],
                    }
                if seq in flip_1mm_seqs:
                    fl_idx = np.where(flip_dots["1mm"] < 0.0)[0]
                    detail["normal_flip_1mm_rows"] = [
                        {
                            "row_down_idx": int(ridx[ii]),
                            "double_svd_h_mm": float(h_svd[ii] * 1000.0),
                            "logged_float32_h_mm": float(h_ref[ii] * 1000.0),
                            "sv_ratio_double": float(sv_rat[ii]),
                            "g_norm": float(np.linalg.norm(g_svd[ii])),
                            "pred_dir_deriv": float(pred[ii]),
                            "err_10um": float(fd_errs["10um"][ii]),
                            "err_100um": float(fd_errs["100um"][ii]),
                            "err_1mm": float(fd_errs["1mm"][ii]),
                            "dot_1mm_pm": float(flip_dots["1mm"][ii]),
                            "nb_span_m": float(np.linalg.norm(X[ii].max(axis=0) - X[ii].min(axis=0))),
                            "source_scans": [int(v) for v in src_f[ix_f[ii]]],
                        }
                        for ii in fl_idx
                    ]
            worst_frame_details.append(detail)
        for expected in (2, 3):
            kt, tseq, xyz = next(records)
            assert (kt, tseq) == (expected, seq)
            trace.register(lookup, xyz, seq)
        if seen == 3120 or seq >= max(top_seqs):
            if seen >= max(top_seqs) - 2 and len(worst_frame_details) == len(top_seqs):
                break

    worst_frame_details.sort(key=lambda x: x["worst_dh_row"]["abs_dh_mm"], reverse=True)
    worst_audit = {
        "note": "Extreme double-SVD vs logged float32-QR plane differences, plus row-level audits of FD outlier seq=1721 and 1mm normal-flip frame(s). exp05a verify_esti_plane.cpp already proved exact float32 colPivHouseholderQr reproduces all 4,335,449 logged rows with 0.0 mm error.",
        "1mm_flip_seqs": flip_1mm_seqs,
        "frames_inspected": worst_frame_details,
    }
    (out / "worst_frames_float_audit.json").write_text(json.dumps(worst_audit, indent=2) + "\n", encoding="utf-8")

    # --- 3. Finite-Difference Gradient Verification ---
    fd_summary = {}
    tot_used_excl1721 = sum(int(r["used"]) for r in frames if int(r["seq"]) != 1721)
    for unit in ("10um", "100um", "1mm"):
        w_rms = math.sqrt(sum(int(r["used"]) * float(r[f"{unit}_rms"]) ** 2 for r in frames) / tot_used)
        w_scale = math.sqrt(sum(int(r["used"]) * float(r[f"{unit}_scale"]) ** 2 for r in frames) / tot_used)
        worst_r = max(frames, key=lambda r: float(r[f"{unit}_max"]))
        n_flips = sum(int(r[f"{unit}_nflip"]) for r in frames)
        rel_per_frame = [100.0 * float(r[f"{unit}_rms"]) / float(r[f"{unit}_scale"]) for r in frames]
        sub239 = [r for r in frames if int(r["seq"]) != 1721]
        w_rms_e = math.sqrt(sum(int(r["used"]) * float(r[f"{unit}_rms"]) ** 2 for r in sub239) / tot_used_excl1721)
        w_scale_e = math.sqrt(sum(int(r["used"]) * float(r[f"{unit}_scale"]) ** 2 for r in sub239) / tot_used_excl1721)
        fd_summary[unit] = {
            "weighted_rms_err": w_rms,
            "weighted_rms_pred_scale": w_scale,
            "rel_rms_ratio": w_rms / w_scale,
            "rel_rms_pct": 100.0 * w_rms / w_scale,
            "worst_row_err": float(worst_r[f"{unit}_max"]),
            "worst_row_seq": int(worst_r["seq"]),
            "total_normal_flips": n_flips,
            "per_frame_rel_rms_pct": pct_dist(rel_per_frame),
            "excl_seq_1721": {
                "frames": len(sub239),
                "weighted_rms_err": w_rms_e,
                "weighted_rms_pred_scale": w_scale_e,
                "rel_rms_pct": 100.0 * w_rms_e / w_scale_e,
                "worst_row_err": max(float(r[f"{unit}_max"]) for r in sub239),
                "total_normal_flips": sum(int(r[f"{unit}_nflip"]) for r in sub239),
            },
        }
    fd_summary["1mm_flip_seqs"] = flip_1mm_seqs
    fd_summary["convergence_ratios"] = {
        "100um_over_10um": fd_summary["100um"]["weighted_rms_err"] / fd_summary["10um"]["weighted_rms_err"],
        "1mm_over_100um": fd_summary["1mm"]["weighted_rms_err"] / fd_summary["100um"]["weighted_rms_err"],
        "median_100um_over_10um": fd_summary["100um"]["per_frame_rel_rms_pct"]["p50"] / fd_summary["10um"]["per_frame_rel_rms_pct"]["p50"],
        "median_1mm_over_100um": fd_summary["1mm"]["per_frame_rel_rms_pct"]["p50"] / fd_summary["100um"]["per_frame_rel_rms_pct"]["p50"],
        "10um_rel_rms_le_1pct": bool(fd_summary["10um"]["rel_rms_ratio"] <= 0.01),
    }

    # --- 4. Frozen-Gain Power Comparison (source vs point, 25% & 50%) ---
    power_rows = []
    power_summary = {"25": {}, "50": {}}
    blk_groups = [(str(b), frames[b * 10 : (b + 1) * 10]) for b in range(24)]
    agg_groups = blk_groups + [
        ("early", frames[:120]),
        ("late", frames[120:]),
        ("all", frames),
    ]
    for gname, grp in agg_groups:
        row = {"block": gname, "frames": len(grp)}
        for p in ("25", "50"):
            ss = sum(float(r[f"{p}_source"]) for r in grp)
            sp = sum(float(r[f"{p}_point"]) for r in grp)
            sn = sum(float(r[f"{p}_nom_mm2"]) for r in grp)
            so = sum(float(r[f"{p}_obs_mm2"]) for r in grp)
            row[f"{p}_sum_source_mm2"] = ss
            row[f"{p}_sum_point_mm2"] = sp
            row[f"{p}_sum_nom_mm2"] = sn
            row[f"{p}_sum_obs_mm2"] = so
            row[f"{p}_source_over_point"] = ss / sp
            row[f"{p}_source_over_nom"] = ss / sn
            row[f"{p}_point_over_nom"] = sp / sn
            row[f"{p}_obs_over_nom"] = so / sn
        power_rows.append(row)

    with (out / "power_blocks_10s.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(power_rows[0].keys()))
        wr.writeheader()
        wr.writerows(power_rows)

    for p in ("25", "50"):
        b24 = power_rows[:24]
        gt1 = [int(r["block"]) for r in b24 if r[f"{p}_source_over_point"] > 1.0]
        lt1 = [int(r["block"]) for r in b24 if r[f"{p}_source_over_point"] < 1.0]
        ratios = [r[f"{p}_source_over_point"] for r in b24]
        f_ratios = [float(r[f"{p}_source"]) / float(r[f"{p}_point"]) for r in frames]
        f_lt1 = [
            {
                "seq": int(r["seq"]),
                "ratio": float(r[f"{p}_source"]) / float(r[f"{p}_point"]),
                "source_mm2": float(r[f"{p}_source"]),
                "point_mm2": float(r[f"{p}_point"]),
            }
            for r in frames
            if float(r[f"{p}_source"]) < float(r[f"{p}_point"])
        ]
        power_summary[p] = {
            "blocks_gt_1": gt1,
            "blocks_lt_1": lt1,
            "count_gt_1": len(gt1),
            "count_lt_1": len(lt1),
            "block_ratio_min": min(ratios),
            "block_ratio_max": max(ratios),
            "frame_count_gt_1": sum(1 for x in f_ratios if x > 1.0),
            "frame_count_lt_1": sum(1 for x in f_ratios if x < 1.0),
            "frame_ratio_min": min(f_ratios),
            "frame_ratio_p50": float(np.median(f_ratios)),
            "frame_ratio_max": max(f_ratios),
            "frames_lt_1": f_lt1,
            "early": {k: power_rows[24][k] for k in power_rows[24] if k.startswith(f"{p}_")},
            "late": {k: power_rows[25][k] for k in power_rows[25] if k.startswith(f"{p}_")},
            "all": {k: power_rows[26][k] for k in power_rows[26] if k.startswith(f"{p}_")},
        }

    # --- 5. All 5 Linear Models Comparison (fits.csv) + Gram Rank & Corr Diagnostics ---
    pack = np.load(res / "statistics.npz", allow_pickle=False)
    grams = pack["grams"]  # (240, 2, 9, 9)
    bank = pack["bank"]    # (240, 2, 64, 3)
    bl = np.arange(240) // 10

    MODEL_IDS = {
        "geometry_age": [0, 1, 2, 3],
        "binary": [0, 1, 2, 3, 4],
        "binary_exact": [0, 1, 2, 3, 4, 6],
        "binary_time": [0, 1, 2, 3, 4, 5],
        "both": [0, 1, 2, 3, 4, 5, 6],
    }

    feature_correlations = {}
    for fi, study in ((0, "all"), (1, "sv_ratio_ge_1e-4")):
        G = grams[:, fi]
        ok = np.isfinite(G).all(axis=(1, 2))
        for wname, mask in (("early", bl < 12), ("late", bl >= 12)):
            avg = G[mask & ok].mean(axis=0)
            stds = np.sqrt(np.diag(avg))
            corr = avg / np.outer(stds, stds)
            feature_correlations[f"{study}|{wname}"] = {
                "n_train_frames": int(np.sum(mask & ok)),
                "feature_names_7": r5b.KEYS[:7],
                "stds_9": {r5b.KEYS[i]: float(stds[i]) for i in range(9)},
                "corr_features_7x7": [[float(corr[i, j]) for j in range(7)] for i in range(7)],
                "corr_y_pre": {r5b.KEYS[i]: float(corr[i, 7]) for i in range(7)},
                "corr_y_post": {r5b.KEYS[i]: float(corr[i, 8]) for i in range(7)},
                "key_pairs": {
                    "lag10_sens10": float(corr[3, 5]),
                    "sens10_sens0": float(corr[5, 6]),
                    "shared_sens0": float(corr[4, 6]),
                    "shared_sens10": float(corr[4, 5]),
                    "cosine_sens10": float(corr[1, 5]),
                },
            }

    fits = list(csv.DictReader((res / "fits.csv").open(encoding="utf-8")))
    fits_comp_rows = []
    fits_digest = {}
    for fi, study in ((0, "all"), (1, "sv_ratio_ge_1e-4")):
        G = grams[:, fi]
        ok = np.isfinite(G).all(axis=(1, 2))
        for yname in ("y_pre", "y_post"):
            for rev in (0, 1):
                train_mask = (bl >= 12) if rev else (bl < 12)
                avg_tr = G[train_mask & ok].mean(axis=0)
                stds_tr = np.sqrt(np.diag(avg_tr))
                corr_tr = avg_tr / np.outer(stds_tr, stds_tr)

                sub = [r for r in fits if r["study"] == study and r["y"] == yname and int(r["reverse"]) == rev]
                ev_tot = {r["model"]: r for r in sub if int(r["block"]) == -1}
                ev_blks = {}
                for mname in ("geometry_age", "binary", "binary_exact", "binary_time", "both"):
                    ev_blks[mname] = {
                        int(r["block"]): (float(r["mse"]) if r["mse"] != "" else None)
                        for r in sub if r["model"] == mname and int(r["evaluation"]) == 1 and int(r["block"]) >= 0
                    }

                def blk_wins(m_a, m_b):
                    wins = []
                    losses = []
                    for bi in sorted(ev_blks[m_a]):
                        va, vb = ev_blks[m_a][bi], ev_blks[m_b][bi]
                        if va is None or vb is None:
                            continue
                        if va < vb:
                            wins.append(bi)
                        else:
                            losses.append(bi)
                    return len(wins), len(wins) + len(losses), losses

                mse_bt = float(ev_tot["binary_time"]["mse"])
                mse_b = float(ev_tot["binary"]["mse"])
                mse_g = float(ev_tot["geometry_age"]["mse"])
                mse_be = float(ev_tot["binary_exact"]["mse"])
                mse_bo = float(ev_tot["both"]["mse"])

                w_bo_bt, tot_bt, loss_bo_bt = blk_wins("both", "binary_time")
                w_be_b, tot_b, loss_be_b = blk_wins("binary_exact", "binary")
                w_bt_b, _, loss_bt_b = blk_wins("binary_time", "binary")
                w_bo_b, _, loss_bo_b = blk_wins("both", "binary")

                key_tag = f"{study}|{yname}|rev={rev}"
                fits_digest[key_tag] = {
                    "study": study,
                    "y": yname,
                    "reverse": rev,
                    "n_eval_frames": int(ev_tot["both"]["n"]),
                    "primary_pct_imp_both_vs_binary_time": 100.0 * (1.0 - mse_bo / mse_bt),
                    "pct_imp_binary_exact_vs_binary": 100.0 * (1.0 - mse_be / mse_b),
                    "pct_imp_binary_time_vs_binary": 100.0 * (1.0 - mse_bt / mse_b),
                    "pct_imp_binary_vs_geometry_age": 100.0 * (1.0 - mse_b / mse_g),
                    "pct_imp_both_vs_geometry_age": 100.0 * (1.0 - mse_bo / mse_g),
                    "wins_both_vs_binary_time": f"{w_bo_bt}/{tot_bt}",
                    "losses_both_vs_binary_time": loss_bo_bt,
                    "wins_binary_exact_vs_binary": f"{w_be_b}/{tot_b}",
                    "losses_binary_exact_vs_binary": loss_be_b,
                    "wins_binary_time_vs_binary": f"{w_bt_b}/{tot_b}",
                    "losses_binary_time_vs_binary": loss_bt_b,
                    "wins_both_vs_binary": f"{w_bo_b}/{tot_b}",
                    "losses_both_vs_binary": loss_bo_b,
                    "models": {},
                }
                for mname in ("geometry_age", "binary", "binary_exact", "binary_time", "both"):
                    mr = ev_tot[mname]
                    svmin = float(mr["svmin_gram"])
                    svmax = float(mr["svmax_gram"])
                    cond = svmax / svmin if svmin > 0 else float("inf")
                    ids = MODEL_IDS[mname]
                    q_vals = np.linalg.eigvalsh(avg_tr[np.ix_(ids, ids)])
                    rank = int(np.sum(q_vals > 1e-11 * q_vals.max()))
                    c_vals = np.linalg.eigvalsh(corr_tr[np.ix_(ids, ids)])
                    corr_svmin = float(c_vals[0])
                    corr_cond = float(c_vals[-1] / c_vals[0]) if c_vals[0] > 0 else float("inf")
                    c_dict = {c: float(mr[c]) for c in r5b.KEYS[:7]}
                    neg_flags = [c for c in ("shared", "sens10", "sens0") if c_dict[c] < 0.0]
                    fits_digest[key_tag]["models"][mname] = {
                        "mse": float(mr["mse"]),
                        "rank": rank,
                        "svmin_gram": svmin,
                        "svmax_gram": svmax,
                        "cond_gram": cond,
                        "corr_svmin": corr_svmin,
                        "corr_cond": corr_cond,
                        "coefs": c_dict,
                        "negative_key_coefs": neg_flags,
                    }
                    fits_comp_rows.append({
                        "study": study,
                        "y": yname,
                        "reverse": rev,
                        "model": mname,
                        "n_eval": int(mr["n"]),
                        "mse": float(mr["mse"]),
                        "pct_imp_vs_binary_time": 100.0 * (1.0 - float(mr["mse"]) / mse_bt),
                        "pct_imp_vs_binary": 100.0 * (1.0 - float(mr["mse"]) / mse_b),
                        "rank": rank,
                        "svmin_gram": svmin,
                        "svmax_gram": svmax,
                        "cond_gram": cond,
                        "corr_svmin": corr_svmin,
                        "corr_cond": corr_cond,
                        "negative_key_coefs": ";".join(neg_flags),
                        **c_dict,
                    })

    with (out / "fits_comparison.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(fits_comp_rows[0].keys()))
        wr.writeheader()
        wr.writerows(fits_comp_rows)

    # --- 6. Weighted sens0 Contrasts (main vs fine10) + Exact Support ---
    wc_rows = list(csv.DictReader((res / "weighted_contrasts.csv").open(encoding="utf-8")))

    wc_digest = {}
    for k, yname in enumerate(("y_pre", "y_post")):
        col = 7 + k
        obs_arr = grams[:, 0, 6, col]
        for fi, gname in enumerate(("main", "fine10")):
            sub_rows = [r for r in wc_rows if r["y"] == yname and r["strata"] == gname]
            sub24 = [r for r in sub_rows if r["block"].isdigit()]
            pos_b = [int(r["block"]) for r in sub24 if float(r["excess"]) > 0]
            neg_b = [int(r["block"]) for r in sub24 if float(r["excess"]) < 0]
            agg = {}
            for tag, mask in (("early", bl < 12), ("late", bl >= 12), ("all", bl >= 0)):
                rr = [r for r in sub_rows if r["block"] == tag][0]
                obs_v = float(obs_arr[mask].mean())
                null_draws = bank[mask, fi, :, k].mean(axis=0)
                n_ge = int(np.sum(null_draws >= obs_v))
                agg[tag] = {
                    "observed": float(rr["observed"]),
                    "null": float(rr["null"]),
                    "excess": float(rr["excess"]),
                    "q05": float(rr["q05"]),
                    "q95": float(rr["q95"]),
                    "null_ge_obs_of_64": n_ge,
                }
            wc_digest[f"{yname}|{gname}"] = {
                "pos_blocks": len(pos_b),
                "neg_blocks": len(neg_b),
                "neg_block_ids": neg_b,
                "aggregates": agg,
            }

    # Exact moved & switch rates for BOTH main and fine10 using refit05b.permutations
    support_rows = []
    with zipfile.ZipFile(work / "inputs/probe_inputs.zip", "r") as zf:
        names = sorted(zf.namelist())
        assert len(names) == 240
        for fi, nm in enumerate(names):
            with np.load(io.BytesIO(zf.read(nm)), allow_pickle=False) as d:
                seq = int(d["seq"])
                src = d["src"]
                ix = d["pidx"]
                i = d["i"]
                j = d["j"]
                grp_main = d["group"]
                grp_fine = grp_main.astype(np.int64) * 500 + (seq - src - 1) // 10
                # Compute moved & switch across 64 draws
                rec_s = {"idx": fi, "seq": seq, "pairs": len(i)}
                for gi, (gname, grp) in enumerate((("main", grp_main), ("fine10", grp_fine))):
                    s0 = np.zeros(len(i), dtype=bool)
                    for col_a in range(5):
                        s0 |= (src[ix[i, col_a, None]] == src[ix[j]]).any(axis=1)
                    moved_sum = 0.0
                    sw_sum = 0.0
                    for lab in r5b.permutations(seq, src, grp):
                        moved_sum += float(np.mean(lab != src))
                        sd = np.zeros(len(i), dtype=bool)
                        for col_a in range(5):
                            sd |= (lab[ix[i, col_a, None]] == lab[ix[j]]).any(axis=1)
                        sw_sum += float(np.mean(sd != s0))
                    rec_s[f"{gname}_moved"] = moved_sum / 64.0
                    rec_s[f"{gname}_switch"] = sw_sum / 64.0
                    rec_s[f"{gname}_mean_g2"] = float(bank[fi, gi, :, 2].mean())
                rec_s["obs_sens0_g2"] = float(grams[fi, 0, 6, 6])
                # Verify against exp05a probe_frames.csv
                np.testing.assert_allclose(rec_s["main_moved"], float(ref_pf[fi]["moved"]), rtol=1e-6, atol=1e-7)
                np.testing.assert_allclose(rec_s["main_switch"], float(ref_pf[fi]["switch"]), rtol=1e-6, atol=1e-7)
                support_rows.append(rec_s)

    with (out / "weighted_contrasts_support.csv").open("w", newline="", encoding="utf-8") as f:
        wr = csv.DictWriter(f, fieldnames=list(support_rows[0].keys()))
        wr.writeheader()
        wr.writerows(support_rows)

    support_summary = {}
    for gname in ("main", "fine10"):
        support_summary[gname] = {
            "moved": pct_dist([r[f"{gname}_moved"] for r in support_rows]),
            "switch": pct_dist([r[f"{gname}_switch"] for r in support_rows]),
            "null_mean_g2": pct_dist([r[f"{gname}_mean_g2"] for r in support_rows]),
            "frames_switch_eq_0": int(sum(1 for r in support_rows if r[f"{gname}_switch"] == 0.0)),
        }
    support_summary["obs_sens0_g2"] = pct_dist([r["obs_sens0_g2"] for r in support_rows])
    support_summary["main_matches_exp05a_probe_frames"] = True

    summary = {
        "recheck_byte_identical": {"fits_csv": fits_identical, "weighted_contrasts_csv": wc_identical},
        "denominators": denom_summary,
        "double_svd_vs_float32_plane": plane_audit,
        "finite_difference_gradients": fd_summary,
        "frozen_gain_power": power_summary,
        "feature_correlations": feature_correlations,
        "fits_digest": fits_digest,
        "weighted_contrasts_digest": wc_digest,
        "permutation_support_main_vs_fine10": support_summary,
    }
    (out / "exp05b_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    # Compact console printout
    print(f"DENOM_OK n={tot_n} used={tot_used} excl={tot_excl} pairs={tot_pairs} shared={tot_shared} sv_pairs={tot_sv_pairs} ({100*tot_sv_pairs/tot_pairs:.2f}%)")
    print(f"PLANE: max_h_mm max={plane_audit['max_h_mm']['max']:.4f} p50={plane_audit['max_h_mm']['p50']:.4f} | p99_h_mm max={plane_audit['p99_h_mm']['max']:.4f} | flips={tot_flips} | ratio<1e-4={tot_lt_1e4} ({100*tot_lt_1e4/tot_used:.4f}%) | near0_g={tot_near0_g} neg_g={tot_neg_g} ({100*tot_neg_g/tot_pairs:.2f}%)")
    print(f"FINITE_DIFF (1mm_flip_seqs={flip_1mm_seqs}):")
    for u in ("10um", "100um", "1mm"):
        f = fd_summary[u]
        print(f"  {u:5s}: wRMS={f['weighted_rms_err']:.3e} rel={f['rel_rms_pct']:.5f}% (p50={f['per_frame_rel_rms_pct']['p50']:.5f}%, excl1721={f['excl_seq_1721']['rel_rms_pct']:.5f}%) worst={f['worst_row_err']:.3e} (seq={f['worst_row_seq']}) flips={f['total_normal_flips']}")
    print("  conv:", fd_summary["convergence_ratios"])
    print("POWER (source/point | source/nom | obs/nom):")
    for p in ("25", "50"):
        ps = power_summary[p]
        print(f"  {p}%: blk>1={ps['count_gt_1']}/24 frm>1={ps['frame_count_gt_1']}/240 frm<1={ps['frame_count_lt_1']}/240 range=[{ps['block_ratio_min']:.4f},{ps['block_ratio_max']:.4f}] | early s/p={ps['early'][f'{p}_source_over_point']:.4f} s/n={ps['early'][f'{p}_source_over_nom']:.4f} | late s/p={ps['late'][f'{p}_source_over_point']:.4f} s/n={ps['late'][f'{p}_source_over_nom']:.4f} | all s/p={ps['all'][f'{p}_source_over_point']:.4f} s/n={ps['all'][f'{p}_source_over_nom']:.4f}")
    print("FITS (primary = 100*(1 - MSE_both/MSE_binary_time)):")
    for k, v in fits_digest.items():
        b_m = v["models"]["both"]
        print(f"  {k:28s}: imp(both/bt)={v['primary_pct_imp_both_vs_binary_time']:+.3f}% ({v['wins_both_vs_binary_time']}) | be/b={v['pct_imp_binary_exact_vs_binary']:+.3f}% ({v['wins_binary_exact_vs_binary']}) | bt/b={v['pct_imp_binary_time_vs_binary']:+.3f}% ({v['wins_binary_time_vs_binary']}) | rk={b_m['rank']} cond={b_m['cond_gram']:.2e} ccond={b_m['corr_cond']:.2f} neg={b_m['negative_key_coefs']} sens0={b_m['coefs']['sens0']:+.2f} sens10={b_m['coefs']['sens10']:+.2f}")
    print("WEIGHTED CONTRASTS:")
    for k, v in wc_digest.items():
        a = v["aggregates"]
        print(f"  {k:14s}: pos={v['pos_blocks']}/24 neg={v['neg_block_ids']} | early={a['early']['excess']:+.3f}({a['early']['null_ge_obs_of_64']}/64) late={a['late']['excess']:+.3f}({a['late']['null_ge_obs_of_64']}/64) all={a['all']['excess']:+.3f}({a['all']['null_ge_obs_of_64']}/64)")
    print("SUPPORT:")
    for g in ("main", "fine10"):
        s = support_summary[g]
        print(f"  {g:6s}: moved={s['moved']['mean']*100:.2f}% switch={s['switch']['mean']*100:.2f}% (min={s['switch']['min']*100:.2f}%, eq0={s['frames_switch_eq_0']}) null_g2={s['null_mean_g2']['mean']:.4f} (obs={support_summary['obs_sens0_g2']['mean']:.4f})")


if __name__ == "__main__":
    main()
