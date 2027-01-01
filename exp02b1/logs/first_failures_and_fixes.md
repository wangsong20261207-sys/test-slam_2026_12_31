# exp02b1 首次失败与修复记录

本文件如实记录本轮执行过程中的全部失败与修复；原始失败日志均保存在同目录 `logs/` 下。

1. **`extract_bag_first_attempt.log`（Exit 1）**
   - **现象**：链接 `extract_bag.cpp` 时报错 `undefined reference to symbol '_ZN14console_bridge3logEPKciNS_8LogLevelES1_z'`（缺少 `libconsole_bridge.so.0.4`）。
   - **修复**：在 `g++` 链接命令行补充 `-lconsole_bridge`，重跑后在 `800.03 s` 内以 `container_rc=0` 完成无损 BZ2→LZ4 提取。

2. **Phase A `inspect_bag.py` 外层超时说明（无损完成）**
   - **现象**：早期双遍 Python BZ2 检查耗时过长后被终止并重写为单遍脚本；单遍容器运行约 600 s 时触发工具外层封装超时，随后通过 `docker wait` 挂接仍在运行的容器，以 `container_rc=0`（`823.82 s`）完整写出 `bag_inspection.json`。因容器使用 `--rm`，最终标准输出未全部落盘，但 JSON 结果完整可复核。

3. **`replay_run1_first_attempt.log`（Exit 1）**
   - **现象**：`replay_fastlio.py` 断言 `assert get_bind_address() == "127.0.0.1"` 失败。
   - **修复**：在 `docker run` 命令中显式传入 `-e ROS_IP=127.0.0.1 -e ROS_HOSTNAME=localhost`（保留原断言不删除）。

4. **`replay_run1_second_attempt.log`（Exit 1）**
   - **现象**：`run1` 在 `<115 s` 内流式回放完成全部 3,123 帧与 124,651 条 IMU，但回调内 `out_bag.write(BELIEF_TOPIC, msg.header.stamp, msg)` 误用了 C++ 参数顺序，导致 Python `rosbag.Bag.write` 报 `AttributeError: type object 'Time' has no attribute '_type'`。
   - **修复**：改为 `out_bag.write(topic, msg, t=msg.header.stamp)`。

5. **`replay_run1_third_attempt.log`（Exit 1）**
   - **现象**：`FAST-LIO2` 节点正常完成 3,123 帧并以 `rc=0` 退出（`104.18 s`），`bag_to_square.py` 导出成功，但收尾函数 `dump_belief_odom_csv` 误写 `o.pose.position`（应为 `o.pose.pose.position`）。
   - **修复**：改为 `o.pose.pose.position` / `o.pose.pose.orientation`，同时补充 `-e ROS_LOG_DIR=/tmp/ros_log` 消除日志目录警告，清空 `run1` 后重新执行干净端到端 `run1` 与 `run2`，均以 `docker_rc=0`、`OOMKilled=false` 完成。

6. **`evaluate_exp02b1.py` 首次运行（依赖与舍入容差）**
   - **现象**：宿主机 `.venv` 未安装 `pandas`；改为纯 stdlib `csv` + NumPy/SciPy 后，首条断言 `max_ts_diff <= 1e-8` 触发（实测 `2.384185791015625e-07 s`，而 `pos`、`quat` 最大差均为 `0.0`）。
   - **根因**：在 Unix 时间戳 `1.71e9 s` 处，IEEE-754 `float64` 的 1 ULP 恰好为 `2⁻²² = 2.384185791015625e-07 s`；`bag_to_square.py` 调用 `msg.header.stamp.to_sec()`（`secs + nsecs * 1e-9`），与 `dump_belief_odom_csv` 中的 `ns * 1e-9` 相差恰好 1 ULP。
   - **修复**：在 `evaluate_exp02b1.py` 中保留 `pos`/`quat <= 1e-12` 断言不变，将时间戳容差显式设为 `<= 5e-7 s` 并注释 IEEE-754 1 ULP 原因，随后全部断言零错误通过。
