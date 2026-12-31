"""Independent translation-only audit of a pinned, public smfeval regression excerpt.

Run with python3 -B 06_experiments/score_fixture.py. Dependencies: numpy, scipy.
Inputs are saved FAST-LIO2 outputs and a TUM reference, not raw sensor data.
"""
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.spatial.transform import Rotation, Slerp
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "03_baselines" / "real_fast_lio2"
OUT = ROOT / "07_results"
REV = "d9b3e037c18a2dc98e9bf934cb24f3f1f672249a"


def skew(t):
    x, y, z = t
    return np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def read_inputs():
    required = {"#%FORMAT SQUARE/0.4", "#%REPRESENTATION gaussian",
                "#%TANGENT_CONVENTION right_perturbation", "#%BODY_FRAME imu",
                "#%TANGENT_ORDER translation_rotation", "#%TIMESTAMP_UNIT seconds",
                "#%GAUGE_FREEDOM position_orientation"}
    pose_file = DATA / "est.smfeval"
    if not required.issubset(pose_file.read_text().splitlines()):
        raise ValueError("Unexpected SQUARE header")
    est, ref = np.loadtxt(pose_file), np.loadtxt(DATA / "ref.tum")
    assert est.shape[1] == 29 and ref.shape[1] == 8
    for arr in (est, ref):
        assert np.isfinite(arr).all() and (np.diff(arr[:, 0]) > 0).all()
    p = np.zeros((len(est), 6, 6))
    i, j = np.tril_indices(6)
    p[:, i, j] = p[:, j, i] = est[:, 8:]
    np.linalg.cholesky(p)
    cfg = json.loads((DATA / "args.json").read_text())
    assert cfg["ref_body_frame"] == "lidar" and cfg["body_frame_transform"] == "imu_to_lidar.json"
    offset = json.loads((DATA / "imu_to_lidar.json").read_text())
    r = np.array(offset["R"]).reshape(3, 3)
    assert np.linalg.det(r) > 0 and np.allclose(r @ r.T, np.eye(3), atol=1e-5)
    return est, ref, p, np.array(offset["t"]), r


def kabsch(x, y):
    """Fit a single proper rigid transform, without scale."""
    xc, yc = x.mean(0), y.mean(0)
    a, _, bt = np.linalg.svd((y - yc).T @ (x - xc))
    q = a @ np.diag([1., 1., np.sign(np.linalg.det(a @ bt))]) @ bt
    return q, yc - q @ xc


def metrics(e, cov):
    d = np.einsum("ni,ni->n", e, np.linalg.solve(cov, e[..., None])[..., 0])
    logdet = 2 * np.log(np.diagonal(np.linalg.cholesky(cov), axis1=1, axis2=2)).sum(1)
    nll = 0.5 * (d + logdet + 3 * np.log(2*np.pi))
    err = np.linalg.norm(e, axis=1)
    hits = (d <= chi2.ppf(.90, 3))
    summary = dict(n=len(d), rmse_m=float(np.sqrt(np.mean(err**2))),
                   median_error_m=float(np.median(err)), nees_mean=float(d.mean()),
                   nees_median=float(np.median(d)), k=float(np.median(d)/chi2.ppf(.5, 3)),
                   hits90=int(hits.sum()), coverage90=float(hits.mean()), nll_mean_nats=float(nll.mean()))
    return summary, err, d, nll


def log_translation(body_error, relrot):
    """Apply the inverse SO(3) left Jacobian to the relative translation."""
    phi = Rotation.from_matrix(relrot).as_rotvec()
    theta = np.linalg.norm(phi, axis=1)
    coeff = 1/12 + theta**2/720
    mask = theta > 1.e-4
    h = theta[mask] / 2
    coeff[mask] = (1 - h/np.tan(h)) / (4*h*h)
    w = np.cross(phi, body_error)
    return body_error - .5*w + coeff[:, None]*np.cross(phi, w)


def score(est, ref, p, t, r, mode="nearest", factor=1., fit_count=None, direct=False):
    s, u = est[:, 0], ref[:, 0]
    j = np.searchsorted(u, s)
    assert np.all((j > 0) & (j < len(u)))
    k = np.where(s-u[j-1] <= u[j]-s, j-1, j)
    gap = np.abs(u[k] - s)
    use = gap <= .010
    if mode == "nearest":
        target = ref[k, 1:4]
        ref_rot = Rotation.from_quat(ref[k, 4:8]).as_matrix()
    elif mode == "linear_same_pairs":
        target = np.column_stack([np.interp(s, u, a) for a in ref[:, 1:4].T])
        ref_rot = Slerp(u, Rotation.from_quat(ref[:, 4:8]))(s).as_matrix()
    else:
        raise ValueError(mode)
    y = target[use]
    rot = Rotation.from_quat(est[use, 4:8]).as_matrix()
    # p_WL = p_WI + R_WI t_IL. Right perturbation of the IMU pose.
    x = est[use, 1:4] + rot @ t
    # Translational rows of Ad(T_IL^-1), including position/attitude cross terms.
    g = np.hstack([r.T, skew(-r.T @ t) @ r.T])
    q, b = kabsch(x[:fit_count], y[:fit_count])
    sel = slice(fit_count, None)
    delta = (y - (x @ q.T + b))[sel]
    w = (q @ Rotation.from_matrix(rot @ r).as_matrix())[sel]
    body = np.einsum("nji,nj->ni", w, delta)
    e = body if direct else log_translation(body, w.transpose(0, 2, 1) @ ref_rot[use][sel])
    cov = (g @ p[use][sel] @ g.T) * factor
    summary, _, d, nll = metrics(e, cov)
    err = np.linalg.norm(delta, axis=1)
    summary.update(rmse_m=float(np.sqrt(np.mean(err**2))), median_error_m=float(np.median(err)))
    world_d = metrics(np.einsum("nij,nj->ni", w, e), w @ cov @ w.transpose(0, 2, 1))[2]
    np.testing.assert_allclose(d, world_d, rtol=1e-10, atol=1e-10)
    summary.update(n_aligned=len(x[:fit_count]), gap_p95_ms=float(np.percentile(gap[use][sel]*1000, 95)))
    return summary, dict(timestamp=s[use][sel], position_error_m=err, nees=d,
                         log_score_translation=nll, gap_ms=gap[use][sel]*1000), q, b


def main():
    OUT.mkdir(exist_ok=True)
    est, ref, p, t, r = read_inputs()
    base, rows, q, b = score(est, ref, p, t, r)
    scaled, other, _, _ = score(est, ref, p, t, r, factor=4.)
    np.testing.assert_allclose(rows["nees"], other["nees"] * 4, rtol=1e-12)
    assert scaled["rmse_m"] == base["rmse_m"]
    cases = dict(official_settings=base, covariance_x4=scaled,
                 direct_position=score(est, ref, p, t, r, direct=True)[0],
                 linear_same_pairs=score(est, ref, p, t, r, mode="linear_same_pairs")[0],
                 inverse_extrinsic_sensitivity=score(est, ref, p, -r.T @ t, r.T)[0],
                 fit_first_100_test_rest=score(est, ref, p, t, r, fit_count=100)[0])
    # Reference outputs are accessed only after all scores have been computed.
    expected = json.loads((DATA / "expected_report.json").read_text())
    assert base["n"] == expected["poses"]["scored"]
    gaps = {}
    for name, arr in rows.items():
        if name == "gap_ms":
            continue
        want = np.array(expected["per_pose"][name])
        gaps[name] = float(np.max(np.abs(arr-want)))
        if name == "timestamp":
            # expected_report.json stores Unix times to two decimal places.
            # Matching above always uses the original, full resolution times.
            np.testing.assert_array_equal([float(format(ti, ".12g")) for ti in arr], want)
        else:
            np.testing.assert_allclose(arr, want, rtol=2e-8, atol=2e-7)
    np.testing.assert_allclose(q, expected["alignment"]["rotation_matrix"], atol=2e-9, rtol=0)
    np.testing.assert_allclose(b, expected["alignment"]["translation"], atol=2e-9, rtol=0)
    np.testing.assert_allclose(base["coverage90"], expected["calibration"]["coverage"], atol=1e-12)
    np.testing.assert_allclose(base["k"], expected["calibration"]["k"], rtol=1e-8)
    ref_nll = expected["scores"]["log_score_translation"]["mean"]
    np.testing.assert_allclose(base["nll_mean_nats"], ref_nll, rtol=1e-8)
    result = dict(smfeval_revision=REV, source_estimate_rows=len(est), source_reference_rows=len(ref),
                  python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                  comparison_to_expected_max_abs=gaps, cases=cases,
                  sha256={f.name: hashlib.sha256(f.read_bytes()).hexdigest()
                          for f in sorted(DATA.iterdir()) if f.is_file()})
    (OUT / "trajectory_check.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    with (OUT / "trajectory_poses.csv").open("w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(list(rows.keys()))
        wr.writerows(zip(*rows.values()))
    print(json.dumps(dict(max_abs=gaps, cases=cases), indent=2))


if __name__ == "__main__":
    main()
