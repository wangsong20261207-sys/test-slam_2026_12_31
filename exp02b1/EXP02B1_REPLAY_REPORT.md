# exp02b1 实验报告：Oxford Spires `2024-03-18-christ-church-03` 真实默认回放与不确定性基准评价

## 1. 实验范围与状态分列

- **实验目标**：在 `exp02b0` 脱敏补存与参考系核验完成后，于同一条公开真实序列 `2024-03-18-christ-church-03` 上，不修改滤波数学公式、不做点数量扫参，使用锁定版本 `FAST_LIO 7cc4175` + `ikd-Tree e2e3f4e` + `smfeval d9b3e03` 完成**两次独立干净重启的默认回放**，并完成输入语义审计、Hesai QT64 显式适配、协方差导出与雅可比核验、输入输出逐帧对账、三套时间协议评价及重启一致性比对。
- **实验状态**：**已完成并通过全部程序断言**。
- **远端同步状态**：前置分支 `exp02b0` 已推送并经 `git ls-remote` 核验（`7ec7ac7b383832b06e8b1d515058a25ee635db00`，基于 `exp02a` `4473968195891fe69d191c811b6e9448f9a4e4bb`）；本轮 `exp02b1` 远端同步状态单独以最终 `git ls-remote` 回执为准。
- **范围声明**：本轮不修改 FAST-LIO2 滤波更新公式与阈值，不开展点数量扫参，不将 `k` 直接用于调参，不归因点数/地图误差/观测相关性，不声明实时部署能力或二维机器人迁移性，不启动 `exp03`。

---

## 2. 环境、来源与锁定版本

### 2.1 运行环境（实测）

- 宿主机 OS：`Ubuntu 24.04.5 LTS`（内核 `6.18.65`，`x86_64`，4 vCPU，15 GiB 内存；宿主机无原生 `/opt/ros`）。
- 容器环境：Docker `29.10.0`，复用 `exp02a` 构建的本地镜像 `slam-exp02a:local`（`sha256:052104b0d49a9dd8cca46b912530df2598b3821405ed8d71d54d88947aa526af`）；构建与两次回放均在 `--network none` 离线隔离下运行，且使用独立可写 `Log/` 挂载与非 root UID/GID。
- 宿主机评价环境：`Python 3.12` 虚拟环境（NumPy `2.6.0`、SciPy `1.18.1`、Matplotlib `3.11.2`，无 `pandas`，全程未开启 `-O`，保留全部断言）。

### 2.2 数据与上游代码溯源

| 资产 | 版本 / 哈希 | 大小 / 行数 | 说明 |
| --- | --- | --- | --- |
| 原始 ROS 1 bag (`1710755015_2024-03-18-09-43-36_0.bag`) | HF rev `6dd5b6ec...`；SHA-256 `98d089f404470b0bea7cdb1a8138227a2390bacf405bbcea5fce16ad816f9693` | 5,541,766,461 B（BZ2，4,536 chunks） | 与历史索引 `1f919df0...` LFS SHA-256 一致；全程 `:ro` 只读挂载，**不**入库 |
| 派生过滤 bag (`christ_church_03_imu_lidar_lz4.bag`) | SHA-256 `08f45f2f3945d3ae800df99a80c101ea12f889c735af8e6b300cbfa1057d3cf8` | 3.7 GB（LZ4，3,124 chunks） | C++ 单遍无损提取 IMU+LiDAR（`extract_bag.cpp`，`800.03 s`），**不**入库 |
| 官方参考轨迹 `gt-tum.txt` | HF rev `6dd5b6ec...`；SHA-256 `1c3e1883702f158f103f5c4d8c713f2860c0567c6a40ff9d6757b6921c0bb8fe` | 7,969 行 | 与 `exp02b0` 本地核验一致（对应 `base` 系） |
| 官方标定 `sensor.yaml` | SHA-256 `1aaa15c46d4171558e2632eaac399ce75e610787f9d65e895cbed071bea3048f` | 2,028 B | `cam_front` 与 `frames.json` 最大差 `1.11e-16` |
| `FAST_LIO` / `ikd-Tree` / `livox_ros_driver` / `smfeval` | `7cc4175` / `e2e3f4e` / `3d240d5` / `d9b3e03` | — | 来自任务包 `inputs/Gemini_Ubuntu_02A_fixed.zip` |
| 编译产物 `fastlio_mapping` | SHA-256 `3a5362c519ca429eab17d32e4d710872f6755fc3981a7da1bea792edfb7cc1ea` | 78,307,640 B | `ldd` 80 行零缺失库 |

完整网址、未压缩/压缩双向哈希见 `logs/data_sources_and_hashes.json`。

---

## 3. 原始 bag 审计与 Hesai QT64 显式适配

### 3.1 话题与时间语义实测（`logs/bag_inspection.json`）

- 原始 bag 总时长 `311.993 s`（`1710755133.003`–`1710755444.996`），未压缩 `13.0 GB`，含 3 路相机压缩图（共 18,546 帧，本轮未使用）、1 路 IMU 与 1 路激光点云。
- **IMU (`/alphasense_driver_ros/imu`)**：`124,651` 条，`imu_sensor_frame`，`header` 跨度 `312.003 s`（`1710755132.9895`–`1710755444.9922`），有效频率 `399.52 Hz`，`dt` 中位数 `2.503 ms`（最大 `2.534 ms`，无非正或 `>10 ms` 间隔）；`acc_norm` 中位数 `9.602`（单位确认为 **`m/s²`**），`gyr_norm` 中位数 `0.317 rad/s`，四元数范数全 `0.0`（FAST-LIO2 不依赖 IMU 姿态输入）。`recv - header` 中位数 `10.08 ms`、最大 `76.79 ms`。
- **LiDAR (`/hesai/pandar`)**：`3,123` 帧，`pandar`，`header` 跨度 `311.908 s`（`1710755132.9602`–`1710755444.8686`），有效频率 `10.01 Hz`，`dt` 中位数 `99.911 ms`（范围 `98.648`–`100.995 ms`，无非正或 `>150 ms` 间隔）。`recv - header` 中位数 `105.31 ms`（范围 `102.70`–`120.86 ms`），证实帧 `header.stamp` 指向**扫始**。
- **点云字段与点时语义**：`height=1`，`point_step=48`，小端，`is_dense=true`；字段：`x@0 FLOAT32`、`y@4 FLOAT32`、`z@8 FLOAT32`、`intensity@16 FLOAT32`、`timestamp@24 FLOAT64`、`ring@32 UINT16`（实测 64 线 `0..63`）。每帧点数 `73,719`–`76,398`（中位数 `75,488`）。点时间 `timestamp` 为 **绝对 Unix 秒 (`FLOAT64`)**：
  - 全量 `min(ts) - header`：最小 `-7.868 µs`、中位数 `+0.238 µs`、最大 `+0.715 µs`。
  - 全量 `max(ts) - header`：`98.610`–`100.957 ms`（中位数 `99.873 ms`）。
  - **非严格按数组顺序递增**：`1,823` 帧首点非最小、`2,123` 帧末点非最大，相邻非递减比例约 `0.9960`。
- **覆盖检查**：仅第 `0` 帧起始点早于 IMU 起点（被 FAST-LIO2 `SKIP_FIRST_SCAN` 用作时间锚点）；其余 `3,122/3,123` 帧均被 IMU 完全覆盖；**全部 `3,123` 帧**位于官方 GT `[1710755132.8885, 1710755444.9829]` 范围内。

### 3.2 适配与无数学改动遥测补丁（`patches/exp02b1_hesai_and_telemetry.patch`）

拒绝因线数相同而误选 `OUST64`，在锁定代码上依次叠加 `belief-publisher.patch` 与本轮相对路径补丁（经核查 diff，**未改动任何 EKF 预测/更新方程、雅可比、增益或收敛阈值**）：

1. **`src/preprocess.h/.cpp`**：新增显式枚举 `HESAI_QT64 = 5` 与 `hesai_handler()`，校验 `timestamp_unit == SEC (0)`、小端及 6 个字段精确偏移与类型（`memcpy` 按字节解码，规避 PCL 结构体对齐风险）；显式设 `given_offset_time = true` 杜绝方位角估时回退；在 `float64` 精度下执行 `dt_s = ts - header_s`（对微小负抖动 `dt_s < 0` 钳位至 `0.0` 并逐帧计数），按上游口径执行 `i % point_filter_num == 0` 与 `range² > blind²` 后转为 `ms` 级 `float32 curvature`，并执行 `std::stable_sort` 升序排序，确保 `pl_surf.points.back()` 始终为保留点的真实最末时刻（与 `sync_packages` 及 `UndistortPcl` 契约一致）。
2. **`include/IKFoM_toolkit/esekfom/esekfom.hpp`**：仅增加 `UpdateTelemetry` 记录结构体；在循环前清零，**仅**在最终写回出口分支 `if (t > 1 || i == maximum_iter - 1)` 内记录 `final_eff_pts = dof_Measurement`（绝不在 `h_share_model` 内累加），若循环未触发写回则标记 `updated = false, final_eff_pts = -1`。
3. **`src/IMU_Processing.hpp`**：仅添加 1 行只读 getter `imu_need_init()` 用于区分 `SKIP_IMU_INIT` 与 `SKIP_EMPTY_UNDISTORT`。
4. **`src/laserMapping.cpp`**：增加与 `lidar_buffer`/`time_buffer` 对齐的 `telem_buffer`、`sync_end_mode`、回环计数、`telemetry/csv_path` 逐帧落盘（未成功更新时 `final_eff_pts` 与 `post_tr_Ppos_m2` 均留空，严禁沿用上帧）以及 `/fastlio_scan_ack`（仅用于零丢帧背压流控，不影响滤波状态）。

---

## 4. 基线配置与预注册评估窗口（回放前锁定）

- **配置声明**：`config/fast_lio2_spires_qt64_baseline.yaml` 明确标注为**本次 exp02b1 适配后的默认基线配置，而非 Oxford Spires 历史启动 YAML**。
  - 外参：`mapping/extrinsic_est_en: false`，`extrinsic_T` / `extrinsic_R`（按行展开）原样取自经 `exp02b0` 验算的 `frames.json` 的 `T_IL`（未混用旧 `imu_to_lidar.json` / `T_LI`）。
  - 其余参数沿用锁定版上游默认：`point_filter_num=4`、`max_iteration=3`（`esekf` 循环 `i=-1..2` 最多 4 次）、`filter_size_surf=0.5 m`、`filter_size_map=0.5 m`、`cube_side_length=1000.0 m`、`fov_degree=360`、`det_range=100.0 m`、`blind=0.5 m`（适配近距手持背包场景，沿用 `mid360.yaml` 默认）、`acc_cov=gyr_cov=0.1`、`b_acc_cov=b_gyr_cov=0.0001`、`time_sync_en=false`、`time_offset_lidar_to_imu=0.0`、`feature_extract_enable=false`、`pcd_save_en=false`、`scan_publish_en=false`。
- **预注册窗口**（`config/pre_registration.json`，生成于回放前，仅依据 GT 几何，相对于 `t_lidar0 = 1710755132.960197`）：
  - 输入扫描编号：`0..3122`（全量 3,123 帧）。
  - 预热期 `[0.0, 5.0] s`：路径 `4.32 m`（涵盖首帧锚定、IMU 初始化、初始建图与起步加速 `0.54 → 0.97 m/s`）。
  - **冻结对齐窗口 `[5.0, 65.0] s`**：路径 `61.83 m`、净位移 `10.97 m`、`s2/s1 = 0.314`、刚体旋转 Hessian 条件数 `κ_rot = 11.14`、窗内最大 GT 间隔 `100.0 ms`，且严格结束于全局最大 GT 空洞（`144.14 ms`，位于 `+73.905 s`）之前。
  - **样本外评价窗口 `(+65.0 s, end]`**：时长 `247.02 s`，路径 `199.46 m`。
- **评价口径**：主表采用 `base` 原点（`T_WB = T_WI @ T_IB`，`Ad(inv(T_IB))` 全 6×6 协方差传播含交叉项），纯三维位置残差；无尺度刚体 Kabsch 拟合一次后冻结；两轮重启使用完全相同的共同有效时间戳。

---

## 5. 两次独立回放、输入输出对账与协方差审计

### 5.1 两次独立干净重启执行摘要

| 指标 | `run1` | `run2` |
| --- | ---: | ---: |
| Docker `ExitCode` / `OOMKilled` | `0` / `false` | `0` / `false` |
| `fastlio_mapping` 退出码 | `0` | `0` |
| 发送 LiDAR / IMU / `ack` | 3,123 / 124,651 / 3,123 | 3,123 / 124,651 / 3,123 |
| 跳过（`FIRST_SCAN` / `IMU_INIT` / `MAP_INIT`） | 1 / 1 / 1 | 1 / 1 / 1 |
| `SKIP_EMPTY_UNDISTORT` / `SKIP_FEW_DOWNSAMPLED` / `UPDATE_FAILED` | 0 / 0 / 0 | 0 / 0 / 0 |
| 发布 `/Belief`、`/Odometry`、`traj.SQUARE` | 3,120 / 3,120 / 3,120 | 3,120 / 3,120 / 3,120 |
| `sync_end_mode=0`（无回退） | 3,123 / 3,123 | 3,123 / 3,123 |
| 负微抖动钳位帧数 / 点数（最小 `dt`） | 601 / 647 (`-7.868 µs`) | 601 / 647 (`-7.868 µs`) |
| `ring` 越界 / LiDAR 回环 / IMU 回环 | 0 / 0 / 0 | 0 / 0 / 0 |
| `raw_end - pre_last` (ms) 中位 / 最大 | `0.0019` / `0.0150` | `0.0019` / `0.0150` |
| `pre_last - lidar_end` (ms) 最小 / 最大 | `0.0` / `0.0` | `0.0` / `0.0` |
| 有效匹配点数 `final_eff_pts` (min / p50 / p95 / max) | 783 / 1,353 / 2,116 / 2,593 | 783 / 1,353 / 2,116 / 2,593 |
| 迭代次数分布 `{2 / 3 / 4}` | `{1 / 586 / 2533}` | `{1 / 586 / 2533}` |
| 收敛率 (`t > 1`) | 97.15% | 97.15% |
| 回放墙钟耗时 (s) | 101.81 | 102.12 |
| 单帧节点耗时 P50 / P95 / max (ms) | 27.49 / 40.39 / 85.26 | 27.91 / 37.87 / 62.98 |
| 共同帧位姿/姿态/协方差最大差 | **全部 `0.0`（逐字节一致）** | **全部 `0.0`（逐字节一致）** |
| `traj.SQUARE` SHA-256 | `4c046ec1...4f2e2bd` | `4c046ec1...4f2e2bd` |

说明：`outputs.bag` 与 `telemetry.csv` 的 SHA-256 在两轮间不同（独立的墙钟记录与节点耗时），而估计位姿、协方差与 `traj.SQUARE` 逐字节完全一致，证实了排序与单线程归约后的确定性。

### 5.2 协方差与导出器核验（`results/covariance_audit.json`）

两轮全部 3,120 帧及首/中/末帧抽查结果完全一致：
- `/Belief` 与 `/Odometry` 位姿与时间戳最大差：`0.0`。
- `/Belief` 与 `traj.SQUARE` 位置/四元数最大差：`0.0`；时间戳最大差 `2.384e-7 s`（即 Unix 时间 `1.71e9 s` 处 IEEE-754 `float64` 1 ULP = `2⁻²² s`，源自 `rospy.Time.to_sec()` 与 `ns * 1e-9` 的舍入方式）。
- `/Odometry` 滞后验证：第 `0` 帧协方差全 `0.0`，第 `1..3119` 帧与上一帧重排后的 `/Belief`（`[pos, rot] ↔ [rot, pos]`）最大绝对差 `0.0`，且与当帧重排后的 `/Belief` 最小差异 `9.58e-9 > 0`（全部帧均存在一帧滞后）。
- 对称性与正定性：`/Belief` 最大非对称 `9.40e-15`，`SQUARE` 最大非对称 `0.0`；6×6 最小特征值 `6.84e-9 > 0`，3×3 位置块最小特征值 `8.42e-7 > 0`，全帧 Cholesky 通过。
- 单次 `J = diag(R_WI^T, I_3)` 变换核验：重算与 `traj.SQUARE` 最大差 `9.43e-15`（若跳过 `J` 差 `2.81e-6`，若施用两次 `J` 差 `2.67e-6`）。
- 独立世界系雅可比核验（含位置-姿态交叉项，交叉块 Frobenius 范数中位数 `2.79e-7`）：
  - `base (T_IB)`：`Ad(inv(T_IB))` vs `SQUARE` 世界系雅可比最大差 `4.24e-21`；vs `/Belief` 原生雅可比最大差 `6.64e-16`。
  - `lidar (T_IL)`：`Ad(inv(T_IL))` vs `SQUARE` 世界系雅可比最大差 `3.39e-21`；vs `/Belief` 原生雅可比最大差 `7.39e-16`。

### 5.3 GT 覆盖与空洞对账

3,120 个发布帧全部落在官方 GT 时间跨度内（`outside_gt = 0`）；`gt-tum.txt` 共有 30 处 `>60 ms` 间隔、2 处 `>100 ms` 间隔（`+73.905 s: 144.14 ms`，`+199.798 s: 100.25 ms`），无 `>150 ms` 间隔，无外推。

| 窗口 | 发布帧 | `nn_10ms` 配对（未配 / 其中跨 `>60 ms` 间隔） | `interp_reliable_60ms` 配对（未配 `>60 ms`） | `interp_reliable_105ms_sens` 配对（未配 `>105 ms`） |
| --- | ---: | ---: | ---: | ---: |
| `warmup [0, 5] s` | 47 | 46 (1 / 0) | 47 (0) | 47 (0) |
| `align [5, 65] s` | 600 | 475 (125 / 7) | 593 (7) | 600 (0) |
| `eval (> 65 s)` | 2,473 | 1,872 (601 / 10) | 2,461 (12) | 2,472 (1) |
| **合计** | **3,120** | **2,393 (727 / 17)** | **3,101 (19)** | **3,119 (1)** |

> 注：`nn_10ms` 配对帧数 `2,393`（未配 `727`）与 `exp02b0` 中核验的历史长运行样本数完全一致；但审计同时暴露出 `nn_10ms` 在评价窗口内仍悄悄包含了 `10` 帧位于 `>60 ms` GT 间隔内的帧。

---

## 6. 评价结果汇总（`run1`，与 `run2` 逐字节相同）

### 6.1 主表：`base` 原点、冻结 `[5, 65] s` 对齐、纯三维位置残差

| 时间协议 | 对齐帧 | 评价帧 | 覆盖时长 (s) | 括号间隔 p50/p95/max (ms) | RMSE (mm) | 预测 RMS (mm) | NEES 中位数 | `k` | 90% 命中 | 平均 LogS (nats) | 姿态差中位 (°) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `nn_10ms` | 475 | 1,872 | 246.67 | 19.60 / 50.00 / 100.25 | 20.93 | 2.46 | 189.56 | 80.12 | 7/1872 (0.4%) | 93.32 | 0.293 |
| `interp_same_10ms` | 475 | 1,872 | 246.67 | 19.60 / 50.00 / 100.25 | 20.73 | 2.46 | 185.15 | 78.25 | 3/1872 (0.2%) | 89.41 | 0.290 |
| `interp_reliable_60ms` | 593 | 2,461 | 246.97 | 28.22 / 50.00 / 58.92 | **22.23** | **2.47** | **192.56** | **81.39** | **6/2461 (0.2%)** | **100.64** | **0.295** |
| `interp_reliable_105ms_sens` | 600 | 2,472 | 246.97 | 28.54 / 50.00 / 100.25 | 22.19 | 2.47 | 193.40 | 81.74 | 6/2472 (0.2%) | 100.34 | 0.295 |

### 6.2 对齐窗口、物理原点与旧工具残差口径对照（`interp_reliable_60ms`）

| 变体 | 对齐方式 | 对齐帧 | 评价帧 | RMSE / 残差 RMS (mm) | 预测 RMS (mm) | `k` | 90% 命中 | 平均 LogS (nats) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `base`（主口径） | 冻结 `[5, 65] s` | 593 | 2,461 | 22.23 | 2.47 | 81.39 | 6/2461 (0.2%) | 100.64 |
| `base`（对照） | 全段拟合→评同批 `>65 s` | 3,054 | 2,461 | 18.73 | 2.47 | 61.05 | 8/2461 (0.3%) | 67.47 |
| `base`（参考） | 全段拟合→评全段 `>5 s` | 3,054 | 3,054 | 18.34 | 2.42 | 60.30 | 11/3054 (0.4%) | 69.74 |
| `lidar_consistent`（GT 右乘 `T_BL`） | 冻结 `[5, 65] s` | 593 | 2,461 | 22.08 | 2.45 | 82.85 | 5/2461 (0.2%) | 100.91 |
| `legacy_se3_log_base`（`SE(3)` 对数平移） | 冻结 `[5, 65] s` | 593 | 2,461 | 22.23 | 2.47 | 81.49 | 6/2461 (0.2%) | 100.61 |

观察要点：
1. **轨迹精度与报告不确定性的巨大剪刀差**：本轮默认配置在 247 s 样本外步行闭环序列上的三维位置 RMSE 约 `22.23 mm`（与官方真值标称精度 `1–2 cm` 同量级），但 FAST-LIO2 报告的位置误差尺度 RMS 仅 `2.47 mm`，导致 `k ≈ 81.39`（约每轴低估 `9.0×`）、90% 覆盖率仅 `0.2%`。
2. **对齐方式的影响明显但不足以解释全部失准**：将对齐由冻结 `[5, 65] s` 改为全段拟合（评价完全相同的 `2,461` 帧 `>65 s` 数据）会使 RMSE 下降 `3.50 mm`、`k` 由 `81.39` 降至 `61.05`、LogS 骤降 `33.17 nats`；但过度自信（`k ≈ 61`）依然剧烈存在。
3. **原点与残差公式影响很小**：因评价段姿态差中位数仅 `0.295°`，`base` 纯三维位置与 `lidar_consistent`、`legacy_se3_log_base` 之间 RMSE 差异 `< 0.15 mm`、`k` 差异 `< 1.5`。
4. **与历史 `exp02b0` 运行数字的差异**：本轮报告不确定性 RMS 为 `2.46 mm`（`k=80.12`），略高于 `exp02b0` 历史归档运行（`1.62 mm`，`k=159.62`）。因历史启动 YAML 未公开且本轮明确采用了 `blind=0.5 m`、`point_filter_num=4` 等默认基线参数，二者不能视为同配置复现。

---

## 7. 图表清单

- [fig01_trajectory_and_windows.png](figures/fig01_trajectory_and_windows.png)（[PDF](figures/fig01_trajectory_and_windows.pdf)）：俯视轨迹、高程曲线、预注册窗口与 `144.1 ms` 最大 GT 空洞标注。
- [fig02_position_error_and_uncertainty.png](figures/fig02_position_error_and_uncertainty.png)（[PDF](figures/fig02_position_error_and_uncertainty.pdf)）：主口径下逐帧三维误差与 `√tr(Σ_pos)`、NEES（对数轴，含 `χ₃²` 50%/90% 线）与高斯 LogS。
- [fig03_restart_diff_and_telemetry.png](figures/fig03_restart_diff_and_telemetry.png)（[PDF](figures/fig03_restart_diff_and_telemetry.pdf)）：两轮独立重启位置/标准差差值（恒 `0.00 mm`）、`final_eff_pts`、IESKF 迭代次数与节点处理耗时（相对 `100 ms` 周期）。
- [fig04_protocols_and_origin_summary.png](figures/fig04_protocols_and_origin_summary.png)（[PDF](figures/fig04_protocols_and_origin_summary.pdf)）：不同时间协议、对齐方式、物理原点与残差口径对照。

---

## 8. 首次失败与修复记录

详见 `logs/first_failures_and_fixes.md`：
1. `extract_bag.cpp` 首次链接缺少 `-lconsole_bridge`（已保留 `extract_bag_first_attempt.log`，补齐后成功）。
2. `replay_run1` 第 1–3 次启动出现 3 处外层 Python 回放器笔误（缺失 `ROS_IP=127.0.0.1`、`rosbag.Bag.write` 参数顺序颠倒、`o.pose.pose` 嵌套层级缺失；均已保留原始失败日志并修复，随后 `run1`/`run2` 均从干净目录完整零错误跑通）。
3. `evaluate_exp02b1.py` 首次运行因宿主机 `.venv` 未装 `pandas` 及 `to_sec()` 与 `ns * 1e-9` 的 `2.384e-7 s`（IEEE-754 `float64` 1 ULP）舍入差中断，改为纯 stdlib `csv` + NumPy/SciPy 并将时间戳容差说明为 `<= 5e-7 s` 后全部断言通过。

---

## 9. 限制、不可宣称事项与下一步接口

1. **官方真值精度限制**：Oxford Spires 官方文档标称 GT 精度约 `1–2 cm`。本轮样本外 RMSE 仅 `2.07–2.22 cm`，真值误差与估计误差处于同一量级，因此**不得**将 GT 标称值当作单轴独立方差，**不得**据此断定真实误差完全源于 FAST-LIO2，也**不得**将 `k` 直接用于滤波调参。
2. **尚不能证明的内容**：单条默认基线回放无法证明过度自信究竟由点数量、地图误差、观测相关性还是噪声参数 `LASER_POINT_COV` 引起；亦不能证明实时部署性能或二维激光雷达机器人上的迁移结论。
3. **本轮未做的事**：未修改滤波更新公式、未做点数量扫参、未下载其他序列、未启动 `exp03`。后续待复核后再决定是否进入受控实验阶段。
