"""Check Spires frame assumptions on the fixed exp01 slice, without choosing by score.
NumPy and SciPy. Optional --gt is the unmodified Christ Church 03 gt-tum.txt.
"""
from pathlib import Path
import argparse
import json
from hashlib import sha256
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import chi2

# Oxford Spires configs/sensor.yaml, front camera; [tx,ty,tz,qx,qy,qz,qw].
SOURCE = "https://github.com/ori-drs/oxford_spires_dataset/blob/main/configs/sensor.yaml"
CL = [0.00035060884033447846,-0.079574053851818,-0.053826061545697405,0.5034725628949727,0.5003337192107279,-0.4947539264483171,0.5013981452864594]
CI = [-0.0008544600980918986,0.005115741648037186,-0.06898747851173177,0.0042909719518877815,-0.7085293318962699,0.705668106144218,0.0005453193252705428]
BL = [0., 0., .124, 0., 0., 1., 0.]
HASHES = {"est.smfeval": "9cdf323a88d79358c1ac12da6cb047c783d67237cc689d6c9aad8720e8aad7d3",
          "ref.tum": "abd75bd5f158d6ec8151b28e3184fd75a89bf395b1e0505cea805020a40c8183",
          "imu_to_lidar.json": "d96484f655d21ebcb80781820dea721e2934153c9af6a7c80040d0b393965814"}


def transform(v):
    T = np.eye(4)
    T[:3, :3] = Rotation.from_quat(v[3:]).as_matrix()
    T[:3, 3] = v[:3]
    return T


def flatten(T):
    return dict(R=T[:3, :3].ravel().tolist(), t=T[:3, 3].tolist())


def angle(R):
    return np.degrees(Rotation.from_matrix(R).magnitude())


def compare_gt(path, Y):
    # Check same time, same numeric coordinates. No spatial fit or interpolation.
    gt = np.loadtxt(path)
    assert gt.shape[1] == 8 and np.all(np.diff(gt[:, 0]) > 0)
    j = np.clip(np.searchsorted(gt[:, 0], Y[:, 0]), 1, len(gt)-1)
    j -= np.abs(gt[j-1, 0] - Y[:, 0]) < np.abs(gt[j, 0] - Y[:, 0])
    keep = np.abs(gt[j, 0] - Y[:, 0]) <= 1e-6
    assert len(np.unique(j[keep])) == int(keep.sum())
    out = dict(gt_sha256=sha256(path.read_bytes()).hexdigest(),
               reference_rows=len(Y), within_1us=int(keep.sum()))
    if keep.any():
        ref, match = Y[keep], gt[j[keep]]
        delta = np.linalg.norm(match[:, 1:4] - ref[:, 1:4], axis=1)
        rel = Rotation.from_quat(match[:, 4:8]).inv() * Rotation.from_quat(ref[:, 4:8])
        out.update(max_position_diff_m=float(delta.max()),
                   max_orientation_diff_deg=float(np.degrees(rel.magnitude()).max()))
    return out


def evaluate(E, Y, T):
    # Pure position. Move the mean AND the entire right-error covariance to the same point.
    U = Rotation.from_quat(E[:, 4:8]).as_matrix()
    V = Rotation.from_quat(Y[:, 4:8]).as_matrix()
    t = T[:3, 3]
    x, y = E[:, 1:4] + U @ t, Y[:, 1:4]
    a, b, c = t
    cross = np.array([[0, -c, b], [c, 0, -a], [-b, a, 0]])
    A = np.concatenate((U, -U @ cross), axis=2)
    i, j = np.tril_indices(6)
    P = np.zeros((len(E), 6, 6))
    P[:, i, j] = P[:, j, i] = E[:, 8:]
    C = A @ P @ A.transpose(0, 2, 1)
    rows = []
    for n, start in [(309, 0), (309, 100), (100, 100), (100, 150)]:
        u, v = x[:n].mean(0), y[:n].mean(0)
        L, _, H = np.linalg.svd((y[:n]-v).T @ (x[:n]-u))
        Q = L @ np.diag([1, 1, np.sign(np.linalg.det(L @ H))]) @ H
        e = y[start:] - v - (x[start:] - u) @ Q.T
        cov = Q @ C[start:] @ Q.T
        z = np.linalg.solve(np.linalg.cholesky(cov), e[:, :, None])
        d = np.square(z).sum((1, 2))
        ang = angle(V[start:].transpose(0, 2, 1) @ Q @ U[start:] @ T[:3, :3])
        rows.append(dict(fit_n=n, first_1based=start+1, scored_n=len(e),
                         rmse_mm=float(1000*np.sqrt((e*e).sum(1).mean())),
                         pred_mm=float(1000*np.sqrt(np.trace(cov, axis1=1, axis2=2).mean())),
                         k=float(np.median(d)/chi2.ppf(.5, 3)), hits90=int(sum(d <= chi2.ppf(.9, 3))),
                         median_attitude_difference_deg=float(np.median(ang))))
    return rows


def audit(folder, gt):
    for f, expected in HASHES.items():
        assert sha256((folder / f).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == expected, f
    original = json.loads((folder / "imu_to_lidar.json").read_text(encoding="utf-8"))
    old = np.eye(4)
    old[:3, :3] = np.reshape(original["R"], (3, 3))
    old[:3, 3] = original["t"]
    IL = np.linalg.inv(transform(CI)) @ transform(CL)
    IB = IL @ np.linalg.inv(transform(BL))
    np.testing.assert_allclose(IL @ old, np.eye(4), atol=2e-10, rtol=0)
    E, Y = (np.loadtxt(folder / f) for f in ("est.smfeval", "ref.tum"))
    gap = np.abs(E[:, None, 0] - Y[:, 0])
    valid = gap.min(1) <= .010
    j = gap.argmin(1)[valid]
    assert len(j) == 309 and np.all(np.diff(j) > 0)
    cases = {"exp01_file": old, "if_ref_is_lidar": IL, "if_ref_is_base": IB}
    scores = {name: evaluate(E[valid], Y[j], T) for name, T in cases.items()}
    np.testing.assert_allclose(scores["exp01_file"][0]["rmse_mm"], 15.16282024, atol=1e-6)
    return dict(scope="Conditional diagnostics, not an identification of ref.tum or corrected benchmark",
                calibration_source=SOURCE, frame_convention="T_AB maps coordinates from B to A",
                T_IL=flatten(IL), T_IB=flatten(IB), input_sha256_lf=HASHES,
                max_abs_T_IL_times_file_minus_identity=float(np.abs(IL @ old-np.eye(4)).max()),
                official_gt_comparison=compare_gt(gt, Y) if gt is not None else None,
                scores=scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--gt", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    output = json.dumps(audit(args.fixture, args.gt), allow_nan=False, indent=2) + "\n"
    if args.out:
        args.out.write_text(output, encoding="utf-8")
    else:
        print(output, end="")
