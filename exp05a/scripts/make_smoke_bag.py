#!/usr/bin/env python3
"""Slice the first N LiDAR scans and covering IMU messages from a verified ROS 1 bag."""
import argparse
import sys
from pathlib import Path
import rosbag

IMU_TOPIC = "/alphasense_driver_ros/imu"
LIDAR_TOPIC = "/hesai/pandar"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--in-bag", type=Path, required=True)
    parser.add_argument("--out-bag", type=Path, required=True)
    parser.add_argument("--max-scans", type=int, default=150)
    parser.add_argument("--imu-tail-s", type=float, default=0.25)
    args = parser.parse_args()

    n_lid = 0
    n_imu = 0
    cutoff_t = None
    args.out_bag.parent.mkdir(parents=True, exist_ok=True)
    with rosbag.Bag(str(args.in_bag), "r") as in_bag, rosbag.Bag(str(args.out_bag), "w", compression="lz4") as out_bag:
        for topic, msg, t in in_bag.read_messages(topics=[IMU_TOPIC, LIDAR_TOPIC]):
            if topic == LIDAR_TOPIC:
                if n_lid >= args.max_scans:
                    continue
                out_bag.write(topic, msg, t=t)
                n_lid += 1
                if n_lid == args.max_scans:
                    cutoff_t = msg.header.stamp.to_sec() + args.imu_tail_s
            elif topic == IMU_TOPIC:
                if cutoff_t is not None and msg.header.stamp.to_sec() > cutoff_t:
                    break
                out_bag.write(topic, msg, t=t)
                n_imu += 1
    assert n_lid == args.max_scans, f"Expected {args.max_scans} scans, got {n_lid}"
    print(f"SMOKE_BAG_OK scans={n_lid} imu={n_imu} cutoff_t={cutoff_t:.6f} out={args.out_bag}")


if __name__ == "__main__":
    main()
