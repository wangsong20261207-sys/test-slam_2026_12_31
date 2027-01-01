#!/usr/bin/env python3
"""Pre-register exp02b1 baseline config and evaluation windows from GT geometry BEFORE replays."""
import datetime
import hashlib
import json
from pathlib import Path
import numpy as np

WORK = Path(__file__).resolve().parent
INPUTS = WORK / "inputs"
CFG = WORK / "config" / "fast_lio2_spires_qt64_baseline.yaml"
BAG_INSP = WORK / "work_diag" / "bag_inspection.json"
OUT = WORK / "config" / "pre_registration.json"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def window_geom(t, p, t_start, t_end):
    m = (t >= t_start) & (t <= t_end)
    pw = p[m]
    tw = t[m]
    assert len(pw) >= 10
    pc = pw - pw.mean(0)
    s = np.linalg.svd(pc, compute_uv=False)
    # Rotational Hessian eigenvalues for proper rigid Kabsch/Umeyama alignment:
    # H = sum([x]_x^T [x]_x) has eigenvalues s2^2+s3^2, s1^2+s3^2, s1^2+s2^2.
    eigs = np.array([s[1] ** 2 + s[2] ** 2, s[0] ** 2 + s[2] ** 2, s[0] ** 2 + s[1] ** 2])
    kappa_rot = float(eigs.max() / eigs.min())
    path = float(np.linalg.norm(np.diff(pw, axis=0), axis=1).sum())
    net = float(np.linalg.norm(pw[-1] - pw[0]))
    max_gap_ms = float(np.diff(tw).max() * 1000.0)
    return dict(
        n_gt_rows=int(m.sum()),
        t_start_s=float(t_start),
        t_end_s=float(t_end),
        duration_s=float(t_end - t_start),
        path_length_m=path,
        net_displacement_m=net,
        straightness_ratio=float(net / path) if path > 0 else None,
        singular_values_m=[float(v) for v in s],
        s2_over_s1=float(s[1] / s[0]),
        s3_over_s1=float(s[2] / s[0]),
        kappa_rot_kabsch=kappa_rot,
        max_gt_gap_ms=max_gap_ms,
    )


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    gt = np.loadtxt(INPUTS / "gt-tum.txt")
    assert gt.shape == (7969, 8) and np.all(np.diff(gt[:, 0]) > 0)
    t = gt[:, 0]
    p = gt[:, 1:4]
    dt_ms = np.diff(t) * 1000.0

    insp = json.loads(BAG_INSP.read_text(encoding="utf-8"))
    t_lidar0 = float(insp["lidar"]["first_header_s"])
    t_lidar_last = float(insp["lidar"]["last_header_s"])
    n_lidar = int(insp["lidar"]["count"])
    assert n_lidar == 3123

    warmup_end = t_lidar0 + 5.0
    align_end = t_lidar0 + 65.0

    gaps_gt_60 = [
        dict(idx=int(i), t_left_s=float(t[i]), t_right_s=float(t[i + 1]),
             t_rel_left_s=float(t[i] - t_lidar0), gap_ms=float(dt_ms[i]))
        for i in np.where(dt_ms > 60.0)[0]
    ]
    gaps_gt_100 = [g for g in gaps_gt_60 if g["gap_ms"] > 100.0]

    # Check frames.json SHA and note sensor.yaml
    frames_path = INPUTS / "frames.json"
    gt_path = INPUTS / "gt-tum.txt"
    sensor_path = INPUTS / "sensor.yaml"

    prereg = dict(
        created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        note="Pre-registered strictly from GT geometry and input audit BEFORE launching FAST-LIO2 replays.",
        locked_versions=dict(
            FAST_LIO="7cc4175de6f8ba2edf34bab02a42195b141027e9",
            ikd_Tree="e2e3f4e9d3b95a9e66b1ba83dc98d4a05ed8a3c4",
            livox_ros_driver="3d240d5666129e1a3052e78ee8487a04b08fdda3",
            smfeval="d9b3e037c18a2dc98e9bf934cb24f3f1f672249a",
        ),
        hashes_sha256=dict(
            baseline_yaml=sha256_file(CFG),
            frames_json=sha256_file(frames_path),
            gt_tum_txt=sha256_file(gt_path),
            sensor_yaml=sha256_file(sensor_path),
            bag_inspection_json=sha256_file(BAG_INSP),
        ),
        input_selection=dict(
            sequence="2024-03-18-christ-church-03",
            raw_scan_indices=[0, n_lidar - 1],
            raw_scan_count=n_lidar,
            t_lidar_first_header_s=t_lidar0,
            t_lidar_last_header_s=t_lidar_last,
            range_blind_m=0.5,
            range_det_m=100.0,
        ),
        primary_evaluation_spec=dict(
            body_frame="base",
            pose_transform="T_WB = T_WI @ T_IB",
            covariance_transform="Ad(inv(T_IB)) @ P_SQUARE @ Ad(inv(T_IB)).T (full 6x6 including cross terms)",
            residual_definition="pure 3D position residual in world/base frame (no SE(3) log translation mixing)",
            alignment_method="proper rigid Kabsch (det=+1, no scale), fit once on frozen window and apply to eval window",
            common_timestamp_rule="both independent restarts must be valid at the exact same scan timestamps",
            official_gt_accuracy_note="~1-2 cm nominal accuracy per Oxford Spires docs; not treated as per-axis independent variance or used to tune k",
        ),
        windows=dict(
            warmup_init=dict(
                rel_s=[0.0, 5.0],
                abs_s=[t_lidar0, warmup_end],
                rationale="Covers scan 0 anchor, IMU init, initial ikd-Tree build, and initial walking acceleration ramp (0.54->0.97 m/s).",
                geometry=window_geom(t, p, t_lidar0, warmup_end),
            ),
            frozen_alignment=dict(
                rel_s=[5.0, 65.0],
                abs_s=[warmup_end, align_end],
                rationale="Includes turning excitation (path=61.8 m, net=11.0 m, s2/s1=0.314, kappa_rot_kabsch=11.14) while ending strictly before the largest GT gap (144.14 ms at +73.905 s).",
                geometry=window_geom(t, p, warmup_end, align_end),
            ),
            out_of_sample_eval=dict(
                rel_s=[65.0, float(t[-1] - t_lidar0)],
                abs_s=[align_end, float(t[-1])],
                boundary="strictly t > align_end",
                geometry=window_geom(t, p, align_end, float(t[-1])),
            ),
        ),
        gt_gap_audit=dict(
            gt_t0_s=float(t[0]),
            gt_t1_s=float(t[-1]),
            dt_ms_quantiles=dict(
                min=float(dt_ms.min()),
                p50=float(np.percentile(dt_ms, 50)),
                p95=float(np.percentile(dt_ms, 95)),
                p99=float(np.percentile(dt_ms, 99)),
                max=float(dt_ms.max()),
            ),
            count_gt_60ms=len(gaps_gt_60),
            count_gt_100ms=len(gaps_gt_100),
            gaps_gt_100ms=gaps_gt_100,
        ),
        time_protocols=dict(
            nn_10ms="Nearest GT row with |t_gt - t_est| <= 10.0 ms (no interpolation).",
            interp_same_10ms="Linear position + SO(3) SLERP at the exact timestamps matched by nn_10ms.",
            interp_reliable_bracket_60ms="Linear position + SO(3) SLERP for all in-GT timestamps whose bracketing GT interval satisfies (t_right - t_left) <= 60.0 ms (no extrapolation, no bridging gaps > 60 ms).",
            interp_reliable_bracket_105ms_sensitivity="Sensitivity check with bracketing GT interval <= 105.0 ms (excludes the 144.14 ms gap at +73.905 s; still reports exact count of frames inside (60, 105] ms intervals).",
        ),
    )

    OUT.write_text(json.dumps(prereg, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Wrote", OUT)
    print("  warmup path:", round(prereg["windows"]["warmup_init"]["geometry"]["path_length_m"], 2), "m")
    print("  align  path:", round(prereg["windows"]["frozen_alignment"]["geometry"]["path_length_m"], 2),
          "m, net:", round(prereg["windows"]["frozen_alignment"]["geometry"]["net_displacement_m"], 2),
          "m, kappa_rot:", round(prereg["windows"]["frozen_alignment"]["geometry"]["kappa_rot_kabsch"], 2),
          "max_gt_gap_ms:", round(prereg["windows"]["frozen_alignment"]["geometry"]["max_gt_gap_ms"], 2))
    print("  eval   dur :", round(prereg["windows"]["out_of_sample_eval"]["geometry"]["duration_s"], 2),
          "s, path:", round(prereg["windows"]["out_of_sample_eval"]["geometry"]["path_length_m"], 2), "m")


if __name__ == "__main__":
    main()
