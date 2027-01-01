"""Single-pass read-only ROS 1 bag inspection for Oxford Spires 2024-03-18-christ-church-03.

Usage (inside ROS Noetic container):
    /usr/bin/python3 -B inspect_bag.py <bag_path> <gt_tum_path> <out_json>
"""
import json
import sys
import time
import numpy as np
import rosbag

DT_MAP = {
    1: ("INT8", "b", 1),
    2: ("UINT8", "B", 1),
    3: ("INT16", "h", 2),
    4: ("UINT16", "H", 2),
    5: ("INT32", "i", 4),
    6: ("UINT32", "I", 4),
    7: ("FLOAT32", "f", 4),
    8: ("FLOAT64", "d", 8),
}


def decode_cloud_arrays(msg):
    """Fast vectorized decode of PointCloud2 byte buffer into structured numpy array."""
    endian = ">" if msg.is_bigendian else "<"
    n_pts = int(msg.width) * int(msg.height)
    step = int(msg.point_step)
    names = [f.name for f in msg.fields]
    formats = [endian + DT_MAP[f.datatype][1] for f in msg.fields]
    offsets = [int(f.offset) for f in msg.fields]
    dt = np.dtype({"names": names, "formats": formats, "offsets": offsets, "itemsize": step})
    arr = np.frombuffer(msg.data, dtype=dt, count=n_pts)
    return arr, n_pts


def quantiles(vals, qs=(0, 5, 50, 95, 99, 100)):
    a = np.asarray(vals, dtype=np.float64)
    if len(a) == 0:
        return None
    out = np.percentile(a, qs)
    keys = ["min", "p5", "median", "p95", "p99", "max"]
    return {k: float(v) for k, v in zip(keys, out)}


def main():
    t_wall0 = time.monotonic()
    bag_path, gt_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
    gt = np.loadtxt(gt_path)
    gt_t0, gt_t1 = float(gt[0, 0]), float(gt[-1, 0])

    with rosbag.Bag(bag_path, "r") as bag:
        info = bag.get_type_and_topic_info()
        t_bag_start = float(bag.get_start_time())
        t_bag_end = float(bag.get_end_time())
        topics_summary = {}
        for top, ti in sorted(info.topics.items()):
            topics_summary[top] = {
                "msg_type": ti.msg_type,
                "message_count": int(ti.message_count),
                "frequency_hz": float(ti.frequency) if ti.frequency is not None else None,
                "first_frame_id": None,
            }

        imu_topic = "/alphasense_driver_ros/imu"
        lidar_topic = "/hesai/pandar"
        assert imu_topic in topics_summary and lidar_topic in topics_summary

        # First grab frame_id of camera topics quickly from the very start of the bag
        need_cam = {k for k in topics_summary if k not in (imu_topic, lidar_topic)}
        for top, msg, _ in bag.read_messages(topics=sorted(need_cam)):
            if topics_summary[top]["first_frame_id"] is None:
                hdr = getattr(msg, "header", None)
                topics_summary[top]["first_frame_id"] = getattr(hdr, "frame_id", None) if hdr else None
                need_cam.discard(top)
                if not need_cam:
                    break
        print(f"[+{time.monotonic()-t_wall0:.1f}s] Got camera frame_ids; starting single-pass IMU+LiDAR scan", flush=True)

        n_scans_total = topics_summary[lidar_topic]["message_count"]
        sample_idxs = set([
            0, 1, 2,
            n_scans_total // 2 - 1, n_scans_total // 2, n_scans_total // 2 + 1,
            n_scans_total - 3, n_scans_total - 2, n_scans_total - 1,
        ])
        gt_start_added = 0

        imu_hdr = []
        imu_recv = []
        acc_norms = []
        gyr_norms = []
        quat_norms = []

        schema = None
        pt_time_field = None
        lid_hdr = []
        lid_recv = []
        min_pts_t = []
        max_pts_t = []
        first_pts_t = []
        last_pts_t = []
        n_pts_list = []
        samples = []
        scan_idx = 0

        for top, msg, t in bag.read_messages(topics=[imu_topic, lidar_topic]):
            if topics_summary[top]["first_frame_id"] is None:
                topics_summary[top]["first_frame_id"] = msg.header.frame_id

            if top == imu_topic:
                imu_hdr.append(msg.header.stamp.to_sec())
                imu_recv.append(t.to_sec())
                a = msg.linear_acceleration
                g = msg.angular_velocity
                q = msg.orientation
                acc_norms.append((a.x*a.x + a.y*a.y + a.z*a.z) ** 0.5)
                gyr_norms.append((g.x*g.x + g.y*g.y + g.z*g.z) ** 0.5)
                quat_norms.append((q.x*q.x + q.y*q.y + q.z*q.z + q.w*q.w) ** 0.5)
                continue

            # LiDAR message
            idx = scan_idx
            scan_idx += 1
            hs = msg.header.stamp.to_sec()
            rs = t.to_sec()
            lid_hdr.append(hs)
            lid_recv.append(rs)

            if schema is None:
                fields_meta = []
                for f in msg.fields:
                    tname, _, _ = DT_MAP[f.datatype]
                    fields_meta.append({
                        "name": f.name,
                        "offset": int(f.offset),
                        "datatype": int(f.datatype),
                        "type_name": tname,
                        "count": int(f.count),
                    })
                    if f.name in ("timestamp", "t", "time"):
                        pt_time_field = f.name
                schema = {
                    "frame_id": msg.header.frame_id,
                    "width": int(msg.width),
                    "height": int(msg.height),
                    "point_step": int(msg.point_step),
                    "row_step": int(msg.row_step),
                    "is_bigendian": bool(msg.is_bigendian),
                    "is_dense": bool(msg.is_dense),
                    "fields": fields_meta,
                    "detected_time_field": pt_time_field,
                }

            arr, n_pts = decode_cloud_arrays(msg)
            n_pts_list.append(n_pts)

            if hs >= gt_t0 and gt_start_added < 2:
                sample_idxs.add(idx)
                gt_start_added += 1

            if pt_time_field and n_pts > 0:
                t_arr = arr[pt_time_field].astype(np.float64)
                t_fin_mask = np.isfinite(t_arr)
                t_min = float(t_arr[t_fin_mask].min())
                t_max = float(t_arr[t_fin_mask].max())
                t_first = float(t_arr[0])
                t_last = float(t_arr[-1])
            else:
                t_arr = None
                t_min = t_max = t_first = t_last = float("nan")
            min_pts_t.append(t_min)
            max_pts_t.append(t_max)
            first_pts_t.append(t_first)
            last_pts_t.append(t_last)

            if idx in sample_idxs:
                x = arr["x"].astype(np.float64)
                y = arr["y"].astype(np.float64)
                z = arr["z"].astype(np.float64)
                fin = np.isfinite(x) & np.isfinite(y) & np.isfinite(z)
                rng = np.sqrt(x[fin]**2 + y[fin]**2 + z[fin]**2)
                nz = rng > 0.0
                s_entry = {
                    "scan_idx": int(idx),
                    "header_stamp_s": hs,
                    "bag_recv_s": rs,
                    "n_points": int(n_pts),
                    "n_finite_xyz": int(np.sum(fin)),
                    "n_nonzero_xyz": int(np.sum(nz)),
                    "range_m": quantiles(rng[nz]) if np.any(nz) else None,
                }
                if "ring" in arr.dtype.names:
                    rv = arr["ring"]
                    s_entry["ring"] = {
                        "min": int(rv.min()),
                        "max": int(rv.max()),
                        "unique_count": int(len(np.unique(rv))),
                    }
                if "intensity" in arr.dtype.names:
                    iv = arr["intensity"].astype(np.float64)
                    ivf = iv[np.isfinite(iv)]
                    s_entry["intensity"] = quantiles(ivf)
                if t_arr is not None:
                    dt_pt = np.diff(t_arr)
                    s_entry["pt_time"] = {
                        "field": pt_time_field,
                        "first": t_first,
                        "last": t_last,
                        "min": t_min,
                        "max": t_max,
                        "min_minus_header_s": float(t_min - hs),
                        "max_minus_header_s": float(t_max - hs),
                        "first_minus_header_s": float(t_first - hs),
                        "last_minus_header_s": float(t_last - hs),
                        "last_minus_first_s": float(t_last - t_first),
                        "max_minus_min_s": float(t_max - t_min),
                        "frac_consecutive_nondecreasing": float(np.mean(dt_pt >= 0.0)),
                        "count_lt_header": int(np.sum(t_arr < hs)),
                        "count_gt_header": int(np.sum(t_arr > hs)),
                        "count_nonfinite": int(np.sum(~np.isfinite(t_arr))),
                        "monotonic_strict_increasing": bool(np.all(dt_pt > 0.0)),
                    }
                samples.append(s_entry)

            if scan_idx % 500 == 0 or scan_idx == n_scans_total:
                print(f"[+{time.monotonic()-t_wall0:.1f}s] scans={scan_idx}/{n_scans_total} imu={len(imu_hdr)}", flush=True)

        imu_hdr = np.asarray(imu_hdr, dtype=np.float64)
        imu_recv = np.asarray(imu_recv, dtype=np.float64)
        imu_dt = np.diff(imu_hdr) * 1000.0
        imu_summary = {
            "topic": imu_topic,
            "count": int(len(imu_hdr)),
            "first_header_s": float(imu_hdr[0]),
            "last_header_s": float(imu_hdr[-1]),
            "span_s": float(imu_hdr[-1] - imu_hdr[0]),
            "first_recv_s": float(imu_recv[0]),
            "last_recv_s": float(imu_recv[-1]),
            "recv_minus_header_ms": quantiles((imu_recv - imu_hdr) * 1000.0),
            "dt_ms": quantiles(imu_dt),
            "dt_nonpositive_count": int(np.sum(imu_dt <= 0.0)),
            "dt_gt_10ms_count": int(np.sum(imu_dt > 10.0)),
            "effective_hz": float((len(imu_hdr) - 1) / (imu_hdr[-1] - imu_hdr[0])),
            "acc_norm": quantiles(acc_norms),
            "gyr_norm": quantiles(gyr_norms),
            "quat_norm": quantiles(quat_norms),
        }

        lid_hdr = np.asarray(lid_hdr, dtype=np.float64)
        lid_recv = np.asarray(lid_recv, dtype=np.float64)
        min_pts_t = np.asarray(min_pts_t, dtype=np.float64)
        max_pts_t = np.asarray(max_pts_t, dtype=np.float64)
        first_pts_t = np.asarray(first_pts_t, dtype=np.float64)
        last_pts_t = np.asarray(last_pts_t, dtype=np.float64)
        lid_dt = np.diff(lid_hdr) * 1000.0

        is_abs_sec = bool(np.nanmedian(min_pts_t) > 1e8)
        abs_min = min_pts_t if is_abs_sec else (lid_hdr + min_pts_t)
        abs_max = max_pts_t if is_abs_sec else (lid_hdr + max_pts_t)

        before_imu = int(np.sum(abs_min < imu_hdr[0]))
        after_imu = int(np.sum(abs_max > imu_hdr[-1]))
        before_gt = int(np.sum(abs_max < gt_t0))
        inside_gt = int(np.sum((abs_max >= gt_t0) & (abs_max <= gt_t1)))
        after_gt = int(np.sum(abs_max > gt_t1))
        hdr_inside_gt = int(np.sum((lid_hdr >= gt_t0) & (lid_hdr <= gt_t1)))

        lidar_summary = {
            "topic": lidar_topic,
            "count": int(len(lid_hdr)),
            "first_header_s": float(lid_hdr[0]),
            "last_header_s": float(lid_hdr[-1]),
            "span_s": float(lid_hdr[-1] - lid_hdr[0]),
            "first_recv_s": float(lid_recv[0]),
            "last_recv_s": float(lid_recv[-1]),
            "recv_minus_header_ms": quantiles((lid_recv - lid_hdr) * 1000.0),
            "dt_ms": quantiles(lid_dt),
            "dt_nonpositive_count": int(np.sum(lid_dt <= 0.0)),
            "dt_gt_150ms_indices": [int(i) for i in np.where(lid_dt > 150.0)[0][:20]],
            "dt_gt_150ms_count": int(np.sum(lid_dt > 150.0)),
            "effective_hz": float((len(lid_hdr) - 1) / (lid_hdr[-1] - lid_hdr[0])),
            "n_points_per_scan": quantiles(n_pts_list),
            "schema": schema,
            "point_time_is_absolute_unix_s": is_abs_sec,
            "min_minus_header_s_all_scans": quantiles(min_pts_t - lid_hdr),
            "max_minus_header_s_all_scans": quantiles(max_pts_t - lid_hdr),
            "max_minus_min_s_all_scans": quantiles(max_pts_t - min_pts_t),
            "scans_where_first_neq_min": int(np.sum(first_pts_t != min_pts_t)),
            "scans_where_last_neq_max": int(np.sum(last_pts_t != max_pts_t)),
            "imu_coverage_check": {
                "scans_min_pt_before_imu_start": before_imu,
                "scans_max_pt_after_imu_end": after_imu,
                "scans_fully_covered_by_imu": int(np.sum((abs_min >= imu_hdr[0]) & (abs_max <= imu_hdr[-1]))),
            },
            "gt_coverage_check": {
                "gt_t0_s": gt_t0,
                "gt_t1_s": gt_t1,
                "gt_span_s": float(gt_t1 - gt_t0),
                "scans_max_pt_before_gt": before_gt,
                "scans_max_pt_inside_gt": inside_gt,
                "scans_max_pt_after_gt": after_gt,
                "scans_header_inside_gt": hdr_inside_gt,
            },
            "sampled_scans": sorted(samples, key=lambda x: x["scan_idx"]),
        }

        result = {
            "bag_start_s": t_bag_start,
            "bag_end_s": t_bag_end,
            "bag_duration_s": float(t_bag_end - t_bag_start),
            "elapsed_wall_s": float(time.monotonic() - t_wall0),
            "topics": topics_summary,
            "imu": imu_summary,
            "lidar": lidar_summary,
        }

    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=2, ensure_ascii=False)
    print(f"[+{time.monotonic()-t_wall0:.1f}s] BAG_INSPECTION_OK", flush=True)


if __name__ == "__main__":
    main()
