#!/usr/bin/env python3
"""Verify exported exp04a sample_snapshots.npz against snapshot_core.py."""
import argparse
import sys
from pathlib import Path
import numpy as np

def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions (do not use -O).")
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", type=Path, required=True)
    parser.add_argument("--core-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()

    sys.path.insert(0, str(args.core_dir))
    import snapshot_core

    z = np.load(args.sample, allow_pickle=False)
    n_frames = int(z["n_frames"])
    t_IB = z["t_IB"]
    assert n_frames >= 1
    max_dx_ratio = 0.0
    max_p_ratio = 0.0
    for k in range(n_frames):
        P = z[f"f{k}_P6_prior"]
        H = z[f"f{k}_H_12"]
        h = z[f"f{k}_h_vec"]
        R_WI = z[f"f{k}_prior_R_WI"]
        var = float(z[f"f{k}_R_var"])
        seq = int(z[f"f{k}_scan_seq"])
        dx_ref = z[f"f{k}_dx6_ref"]
        P_ref = z[f"f{k}_P6_post_ref"]
        assert float(z[f"f{k}_dx_new_inf_norm"]) <= 1e-9

        dx_got, P_got = snapshot_core.step(P, H, h, variance=var)
        np.testing.assert_allclose(dx_got, dx_ref, rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(P_got, P_ref, rtol=1e-6, atol=1e-11)
        dx_rat = float(np.max(np.abs(dx_got - dx_ref) / (1e-8 + 1e-6 * np.abs(dx_ref))))
        p_rat = float(np.max(np.abs(P_got - P_ref) / (1e-11 + 1e-6 * np.abs(P_ref))))
        max_dx_ratio = max(max_dx_ratio, dx_rat)
        max_p_ratio = max(max_p_ratio, p_rat)

        # Verify nested subset checks for seed 4101
        res = snapshot_core.nested(P, H, h, R_WI, t_IB, seq, seed=4101, variance=var)
        np.testing.assert_allclose(res[100]["dx6"], dx_ref, rtol=1e-6, atol=1e-8)
        np.testing.assert_allclose(res[100]["P6"], P_ref, rtol=1e-6, atol=1e-11)
        assert res[25]["pred2_m2"] >= res[50]["pred2_m2"] >= res[100]["pred2_m2"] - 1e-15
        for pct in (25, 50):
            assert res[pct]["min_eigen"] >= -1e-12
            assert res[pct]["expected_delta2_m2"] > 1e-15

    print(
        f"SAMPLE_VERIFY_OK frames={n_frames} bytes={args.sample.stat().st_size} "
        f"max_dx_tol_ratio={max_dx_ratio:.4e} max_P_tol_ratio={max_p_ratio:.4e}"
    )


if __name__ == "__main__":
    main()
