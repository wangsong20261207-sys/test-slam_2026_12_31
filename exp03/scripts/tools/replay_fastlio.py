#!/usr/bin/env python3
"""Deterministic isolated replay runner for FAST-LIO2 on Oxford Spires (ROS 1 Python 3.8).

Runs inside slam-exp02a:local (--network none). Launches an isolated in-process rosmaster,
loads the baseline YAML params, starts a fresh fastlio_mapping subprocess with empty map,
streams /alphasense_driver_ros/imu and /hesai/pandar sequentially from the derived LZ4 bag
with ACK-based bounded-window flow control (<= 3 scans in flight, zero drops), records
/Belief and /Odometry to outputs.bag, converts /Belief via locked smfeval bag_to_square.py,
and dumps paired belief_odom.csv.
"""
import argparse
import csv
import hashlib
import json
import os
import signal
import subprocess
import sys
import threading
import time
from pathlib import Path
from urllib.parse import urlparse

import rosbag
import rospy
import yaml
from rosgraph.network import get_bind_address
from rosmaster.master import Master

IMU_TOPIC = "/alphasense_driver_ros/imu"
LIDAR_TOPIC = "/hesai/pandar"
BELIEF_TOPIC = "/Belief"
ODOM_TOPIC = "/Odometry"
ACK_TOPIC = "/fastlio_scan_ack"


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_yaml_params(cfg: dict, prefix: str = ""):
    for k, v in cfg.items():
        key = "%s/%s" % (prefix, k) if prefix else "/%s" % k
        if isinstance(v, dict):
            load_yaml_params(v, key)
        else:
            rospy.set_param(key, v)


def dump_belief_odom_csv(bag_path: Path, csv_path: Path):
    belief_msgs = {}
    odom_msgs = {}
    with rosbag.Bag(str(bag_path), "r") as bag:
        for topic, msg, _ in bag.read_messages(topics=[BELIEF_TOPIC, ODOM_TOPIC]):
            ns = msg.header.stamp.to_nsec()
            if topic == BELIEF_TOPIC:
                if ns in belief_msgs:
                    raise AssertionError("Duplicate /Belief timestamp ns=%d" % ns)
                belief_msgs[ns] = msg
            elif topic == ODOM_TOPIC:
                if ns in odom_msgs:
                    raise AssertionError("Duplicate /Odometry timestamp ns=%d" % ns)
                odom_msgs[ns] = msg

    b_keys = sorted(belief_msgs.keys())
    o_keys = sorted(odom_msgs.keys())
    assert b_keys == o_keys, "Timestamp mismatch: |B|=%d |O|=%d" % (len(b_keys), len(o_keys))

    header = [
        "stamp_ns", "stamp_s",
        "tx", "ty", "tz", "qx", "qy", "qz", "qw",
        "odom_pose_max_abs_diff",
        "gauge_freedom",
    ]
    header += ["belief_c%d%d" % (i, j) for i in range(6) for j in range(6)]
    header += ["odom_c%d%d" % (i, j) for i in range(6) for j in range(6)]

    with csv_path.open("w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(header)
        for ns in b_keys:
            b = belief_msgs[ns]
            o = odom_msgs[ns]
            bp = b.pose.position
            bq = b.pose.orientation
            op = o.pose.pose.position
            oq = o.pose.pose.orientation
            pdiff = max(
                abs(bp.x - op.x), abs(bp.y - op.y), abs(bp.z - op.z),
                abs(bq.x - oq.x), abs(bq.y - oq.y), abs(bq.z - oq.z), abs(bq.w - oq.w),
            )
            stamp_s = "%.9f" % (ns * 1e-9)
            row = [
                ns, stamp_s,
                "%.17g" % bp.x, "%.17g" % bp.y, "%.17g" % bp.z,
                "%.17g" % bq.x, "%.17g" % bq.y, "%.17g" % bq.z, "%.17g" % bq.w,
                "%.17g" % pdiff,
                getattr(b, "gauge_freedom", ""),
            ]
            row += ["%.17g" % v for v in b.covariance]
            row += ["%.17g" % v for v in o.pose.covariance]
            wr.writerow(row)
    return len(b_keys)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--bag", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--bag-to-square", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--run-id", type=str, required=True)
    parser.add_argument("--max-in-flight", type=int, default=3)
    args = parser.parse_args()

    assert args.bag.is_file(), args.bag
    assert args.config.is_file(), args.config
    assert args.binary.is_file(), args.binary
    assert args.bag_to_square.is_file(), args.bag_to_square
    args.out_dir.mkdir(parents=True, exist_ok=True)
    assert get_bind_address() == "127.0.0.1"

    cfg = yaml.safe_load(args.config.read_text(encoding="utf-8"))
    telem_csv = args.out_dir / "telemetry.csv"
    out_bag_path = args.out_dir / "outputs.bag"
    square_path = args.out_dir / "traj.SQUARE"
    belief_odom_csv = args.out_dir / "belief_odom.csv"
    node_log_path = args.out_dir / "fastlio_node.log"
    meta_path = args.out_dir / "replay_meta.json"

    master = Master(0)
    master.start()
    try:
        uri = urlparse(master.uri)
        assert uri.hostname in ("localhost", "127.0.0.1") and uri.port != 11311
        os.environ["ROS_MASTER_URI"] = master.uri
        os.environ["ROS_IP"] = "127.0.0.1"

        from fast_lio.msg import Belief
        from nav_msgs.msg import Odometry
        from sensor_msgs.msg import Imu, PointCloud2
        from std_msgs.msg import Int32

        rospy.init_node("exp02b1_replay_%s" % args.run_id, disable_signals=True, disable_rosout=True)
        code, _, pid = rospy.get_master().getPid()
        assert code == 1 and pid == os.getpid()

        load_yaml_params(cfg)
        rospy.set_param("/telemetry/csv_path", str(telem_csv))

        pub_imu = rospy.Publisher(IMU_TOPIC, Imu, queue_size=20000)
        pub_lid = rospy.Publisher(LIDAR_TOPIC, PointCloud2, queue_size=1000)

        bag_lock = threading.Lock()
        out_bag = rosbag.Bag(str(out_bag_path), "w")
        state = dict(belief=0, odom=0, ack=0, last_ack_seq=-1, last_ack_wall=time.monotonic())

        def cb_belief(msg):
            with bag_lock:
                out_bag.write(BELIEF_TOPIC, msg, t=msg.header.stamp)
                state["belief"] += 1

        def cb_odom(msg):
            with bag_lock:
                out_bag.write(ODOM_TOPIC, msg, t=msg.header.stamp)
                state["odom"] += 1

        def cb_ack(msg):
            with bag_lock:
                state["ack"] += 1
                state["last_ack_seq"] = int(msg.data)
                state["last_ack_wall"] = time.monotonic()

        sub_b = rospy.Subscriber(BELIEF_TOPIC, Belief, cb_belief, queue_size=10000)
        sub_o = rospy.Subscriber(ODOM_TOPIC, Odometry, cb_odom, queue_size=10000)
        sub_a = rospy.Subscriber(ACK_TOPIC, Int32, cb_ack, queue_size=10000)

        def wait_pred(pred, timeout_s, desc, proc):
            deadline = time.monotonic() + timeout_s
            while not pred():
                if proc is not None and proc.poll() is not None:
                    raise RuntimeError("fastlio_mapping exited early rc=%s while waiting for %s" % (proc.returncode, desc))
                if time.monotonic() > deadline:
                    raise RuntimeError("Timeout (%.1fs) waiting for %s (state=%s)" % (timeout_s, desc, state))
                time.sleep(0.005)

        t_wall_start = time.monotonic()
        with node_log_path.open("w") as node_log:
            node = subprocess.Popen(
                [str(args.binary)],
                stdout=node_log,
                stderr=subprocess.STDOUT,
                cwd=str(args.out_dir),
            )
            try:
                wait_pred(
                    lambda: all(x.get_num_connections() > 0 for x in (pub_imu, pub_lid, sub_b, sub_o, sub_a)),
                    20.0,
                    "ROS topic connections",
                    node,
                )
                time.sleep(0.25)

                imu_sent = 0
                scans_sent = 0
                with rosbag.Bag(str(args.bag), "r") as in_bag:
                    for topic, msg, _ in in_bag.read_messages(topics=[IMU_TOPIC, LIDAR_TOPIC]):
                        if node.poll() is not None:
                            raise RuntimeError("fastlio_mapping crashed rc=%s at scan=%d imu=%d" % (node.returncode, scans_sent, imu_sent))
                        if topic == IMU_TOPIC:
                            pub_imu.publish(msg)
                            imu_sent += 1
                        elif topic == LIDAR_TOPIC:
                            pub_lid.publish(msg)
                            scans_sent += 1
                            if scans_sent > args.max_in_flight:
                                target_ack = scans_sent - args.max_in_flight
                                wait_pred(
                                    lambda: state["ack"] >= target_ack,
                                    120.0,
                                    "ack>=%d (sent=%d)" % (target_ack, scans_sent),
                                    node,
                                )
                            if scans_sent % 500 == 0:
                                elapsed = time.monotonic() - t_wall_start
                                print("[%s] sent_scans=%d ack=%d belief=%d imu=%d elapsed=%.1fs" % (
                                    args.run_id, scans_sent, state["ack"], state["belief"], imu_sent, elapsed
                                ), flush=True)

                print("[%s] finished streaming bag: sent_scans=%d imu=%d; draining..." % (
                    args.run_id, scans_sent, imu_sent
                ), flush=True)
                wait_pred(lambda: state["ack"] >= scans_sent, 60.0, "final ack==%d" % scans_sent, node)
                time.sleep(0.6)
            finally:
                if node.poll() is None:
                    node.send_signal(signal.SIGINT)
                    try:
                        node.wait(timeout=15.0)
                    except subprocess.TimeoutExpired:
                        node.terminate()
                        node.wait(timeout=5.0)
                with bag_lock:
                    out_bag.close()
                rospy.signal_shutdown("end of %s" % args.run_id)

        wall_replay_s = time.monotonic() - t_wall_start
        print("[%s] node exited rc=%s wall_replay_s=%.2f state=%s" % (
            args.run_id, node.returncode, wall_replay_s, state
        ), flush=True)

        # Export SQUARE/0.4 verbatim using locked smfeval bag_to_square.py
        conv = subprocess.run(
            [sys.executable, "-B", str(args.bag_to_square), str(out_bag_path), str(square_path), BELIEF_TOPIC],
            check=True,
            capture_output=True,
            text=True,
        )
        n_paired_csv = dump_belief_odom_csv(out_bag_path, belief_odom_csv)
        with square_path.open("r") as f:
            sq_lines = [ln for ln in f if ln.strip() and not ln.startswith("#")]

        meta = dict(
            run_id=args.run_id,
            bag_path_basename=args.bag.name,
            config_sha256=sha256_file(args.config),
            binary_sha256=sha256_file(args.binary),
            bag_to_square_sha256=sha256_file(args.bag_to_square),
            max_in_flight=args.max_in_flight,
            imu_sent=imu_sent,
            scans_sent=scans_sent,
            ack_count=state["ack"],
            last_ack_seq=state["last_ack_seq"],
            belief_count=state["belief"],
            odom_count=state["odom"],
            belief_odom_csv_rows=n_paired_csv,
            square_rows=len(sq_lines),
            fastlio_exit_code=node.returncode,
            wall_replay_s=wall_replay_s,
            bag_to_square_rc=conv.returncode,
            outputs_bag_sha256=sha256_file(out_bag_path),
            square_sha256=sha256_file(square_path),
            telemetry_csv_sha256=sha256_file(telem_csv),
            belief_odom_csv_sha256=sha256_file(belief_odom_csv),
            params=cfg,
        )
        meta_path.write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print("[%s] DONE paired=%d square=%d wall=%.2fs" % (args.run_id, n_paired_csv, len(sq_lines), wall_replay_s), flush=True)
    finally:
        master.stop()


if __name__ == "__main__":
    main()
