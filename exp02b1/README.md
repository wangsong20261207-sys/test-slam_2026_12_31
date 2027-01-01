# exp02b1：Oxford Spires `2024-03-18-christ-church-03` 真实默认回放与评价交付

> **状态声明（分开表述）**
> - **实验状态**：✅ 已完成（两轮独立干净重启默认回放均以 `ExitCode=0`、`OOMKilled=false` 完成，全部 3,123 帧对账闭合、零掉帧、零回退、全部协方差/雅可比/导出断言通过；两轮 `traj.SQUARE` 逐字节完全一致）。
> - **GitHub 远端同步状态**：本文件在推送核验前不预先宣称“已同步”；远端核验以 `git ls-remote --exit-code --heads origin refs/heads/exp02b1` 与本地 `HEAD` 全 SHA 比对结果及交付回执为准。
> - **前置补存 (`exp02b0`)**：独立分支 `exp02b0`（基于 `exp02a` `4473968195891fe69d191c811b6e9448f9a4e4bb`）已提交并完成远端校验，提交 SHA：`7ec7ac7b383832b06e8b1d515058a25ee635db00`。

## 目录结构

| 路径 | 说明 |
| --- | --- |
| `EXP02B1_REPLAY_REPORT.md` | 完整中文实验报告（输入审计、Hesai QT64 适配、补丁说明、对账、三套时间协议、基准/雷达/旧口径对照、两次独立重启差异与边界声明） |
| `EXP02B1_ONE_PAGE_SUMMARY.md` | 中文一页摘要 |
| `DATA_LICENSE.md` | Oxford Spires 衍生数据许可说明（CC BY-NC-SA 4.0）与引用信息 |
| `config/fast_lio2_spires_qt64_baseline.yaml` | 本次适配后的默认基线配置（**非** Oxford Spires 历史启动 YAML） |
| `config/pre_registration.json` | 在回放前仅依据真值几何与输入审计锁定的预注册窗口与口径 |
| `patches/exp02b1_hesai_and_telemetry.patch` | 相对路径补丁（仅含 `HESAI_QT64=5` 解码与无数学改动遥测，不含滤波公式修改） |
| `scripts/` | 复现脚本：`extract_bag.cpp`、`inspect_bag.py`、`make_preregistration.py`、`replay_fastlio.py`、`evaluate_exp02b1.py`、`plot_exp02b1.py` |
| `logs/` | 环境审计、输入哈希清单、编译与 `ldd` 证据、首次失败日志与修复说明、两次回放容器检查与元数据 |
| `results/` | 汇总表、对账表、协方差审计、重启对比及 `gzip -9 -n` 压缩的逐帧 CSV 与 `SQUARE/0.4` |
| `figures/` | `fig01`–`fig04`（300 dpi PNG 与矢量 PDF） |
| `SHA256SUMS` | 本目录相对路径完整性校验清单 |

> 不提交内容：原始 ROS 1 bag（5.54 GB）、派生 LZ4 过滤包（3.7 GB）、`inputs/` 副本、任务 ZIP、Docker 镜像、编译缓存、Python 虚拟环境、凭据、签名链接及个人主机路径。

## 压缩结果恢复说明

`results/*.gz` 均采用 `gzip -9 -n` 压缩；解压后与原始未压缩文件 SHA-256 的对应关系记录于 `logs/data_sources_and_hashes.json` 的 `compressed_results_manifest` 字段。恢复示例：

```bash
cd exp02b1/results
gzip -dk run1.SQUARE.gz run2.SQUARE.gz \
         run1_telemetry.csv.gz run2_telemetry.csv.gz \
         run1_belief_odom.csv.gz run2_belief_odom.csv.gz \
         run1_scored_base_eval.csv.gz run2_scored_base_eval.csv.gz
```

## 复现流程概览

1. 从公开 Hugging Face 固定版本下载 `1710755015_2024-03-18-09-43-36_0.bag`、`gt-tum.txt` 及 GitHub `sensor.yaml`（网址、版本与 SHA-256 见 `logs/data_sources_and_hashes.json`）。
2. 在 `slam-exp02a:local` 容器（`--network none`）内编译并运行 `scripts/extract_bag.cpp` 提取 `/alphasense_driver_ros/imu` 与 `/hesai/pandar` 为 LZ4 bag。
3. 基于锁定源码（`FAST_LIO 7cc4175`、`ikd-Tree e2e3f4e`、`smfeval d9b3e03`）依次应用 `belief-publisher.patch` 与 `patches/exp02b1_hesai_and_telemetry.patch`，执行 `catkin_make -j2`。
4. 在回放前运行 `python3 -B scripts/make_preregistration.py` 锁定评估窗口。
5. 使用两个全新容器执行 `scripts/replay_fastlio.py --run-id run1/run2 --max-in-flight 3` 并通过锁定版 `bag_to_square.py` 导出 `traj.SQUARE`。
6. 使用含 NumPy/SciPy/Matplotlib 的 Python（不开 `-O`）运行 `python3 -B scripts/evaluate_exp02b1.py` 与 `python3 -B scripts/plot_exp02b1.py`。
7. 在本目录执行 `sha256sum -c SHA256SUMS` 校验完整性。

## 核心数字速览（主口径：`base`、冻结 `[5, 65] s` 对齐、纯三维位置残差）

| 时间协议 | 对齐帧 | 评价帧 | RMSE (mm) | 预测 RMS (mm) | NEES 中位数 | `k` | 90% 命中 | 平均 LogS (nats) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `nn_10ms` | 475 | 1872 | 20.93 | 2.46 | 189.56 | 80.12 | 7/1872 (0.4%) | 93.32 |
| `interp_same_10ms` | 475 | 1872 | 20.73 | 2.46 | 185.15 | 78.25 | 3/1872 (0.2%) | 89.41 |
| `interp_reliable_60ms` | 593 | 2461 | 22.23 | 2.47 | 192.56 | 81.39 | 6/2461 (0.2%) | 100.64 |

说明：官方真值标称精度约 1–2 cm，上述数字不能直接用来将 `k` 解释为纯滤波器噪声倍数或用于调参；两轮独立重启在共同 3,120 帧上逐字节完全一致（`run1 == run2`）。本轮未开展点数量扫参、未修改滤波公式、未启动 `exp03`。
