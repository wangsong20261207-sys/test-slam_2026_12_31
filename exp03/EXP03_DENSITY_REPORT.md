# exp03 实验报告：同一条真实序列的三档扫描体素闭环实验

> **状态声明（分开记录）**  
> - **实验状态**：✅ 全部完成（前置补丁审计、单次新构建、缓存校验、三档独立空地图回放、`v050` 基线比对、共同帧多协议评分、10 s 区块配对、时延与协方差审计、4 张图表目视复核全部退出码 0）。  
> - **GitHub 远端同步状态**：本报告随 `exp03` 分支提交；最终远端是否“已同步”以推送后 `git ls-remote --exit-code --heads origin refs/heads/exp03` 的核验回执为准（详见最终回复）。

---

## 1. 任务范围与科研纪律

本轮仅执行 `exp03`（`TASK_03.md` 与 `GITHUB.md`）：
- 在同一份新编译的 FAST-LIO2 二进制下，使用 Oxford Spires `2024-03-18-christ-church-03` 公开记录，按独立容器、独立 ROS master、空地图重启运行三档扫描体素实验：`v050`（`0.50 m` 新基线）、`v025`（`0.25 m` 更密）、`v100`（`1.00 m` 更疏）。
- 禁止使用归档 `exp02b1` 输出替代 `v050`；禁止修改滤波公式、阈值、外参、最大迭代次数或点云抽稀步长（`point_filter_num=4`）。
- 不开展 H2–H4 对照、不进行二维机器人适配、不开发新滤波算法、不改动 `main` / `exp01` / `exp02a` / `exp02b0` / `exp02b1` 历史分支。
- 所有 Python 检查和评分脚本均以 `-B` 运行（保持断言开启，严禁 `-O`）。

---

## 2. 前置核验：`exp02b1` 补丁哈希差异审计

按 `TASK_03.md` §1 要求，首先从固定提交 `d84aeaf31d39ae63c43958d10d3bfe9cf37fa5e4` 只读导出补丁与 `SHA256SUMS`，并与本机留存的脱敏前原件及线上源码比对（完整证据见 [logs/patch_hash_audit.json](logs/patch_hash_audit.json)）：

| 对象 | SHA-256 | 说明 |
|---|---|---|
| Git `exp02b1/SHA256SUMS` 与 `exp02b1/patches/exp02b1_hesai_and_telemetry.patch` | `0a9e60da6a686c22ba8583407343e3f1fa5acc7a09728d3526efa6adf7045459` | 相对路径 `a/`、`b/` 脱敏版 |
| `exp03` 实验包 `inputs/exp02b1_hesai_and_telemetry.patch` | `0a9e60da6a686c22ba8583407343e3f1fa5acc7a09728d3526efa6adf7045459` | 与 Git 完全一致 |
| 本机 `exp02b1_work/exp02b1_hesai_and_telemetry_rel.patch` | `0a9e60da6a686c22ba8583407343e3f1fa5acc7a09728d3526efa6adf7045459` | 与 Git 完全一致 |
| 本机脱敏前原件 `exp02b1_work/exp02b1_hesai_and_telemetry.patch` | `52f55631f2ec79d609b922cbfac31bc1c2c27f306752352e6e9050ea737894fb` | 与 `exp02b1/logs/build_info.json` 记录完全一致 |
| 剥离 `diff`/`---`/`+++` 行后的 hunk SHA-256（raw / git / bundle） | `09519f4709226d54ee5a38253e54ec5bba7581aa12e53e513d0674bf684d06cf` | **三者逐字节一致** |

- 全部 `679` 行中仅有 **`15` 行差异**，全部是 5 个文件各自的 `diff` / `---` / `+++` 文件路径头（将旧构建绝对路径脱敏为 `a/` 与 `b/`）。
- 旧构建工作区 5 个打补丁后源码文件（`src/preprocess.cpp`、`src/preprocess.h`、`src/laserMapping.cpp`、`src/IMU_Processing.hpp`、`include/IKFoM_toolkit/esekfom/esekfom.hpp`）的 SHA-256 与 `inputs/post_patch.sha256` **5/5 逐字节吻合**。
- 结论：历史构建与 Git 归档补丁的代码改动完全同一；`exp03` 仍严格遵循任务书从 `prepared/catkin_ws` 重新编译一次并重跑 `v050`。打包时已更新 [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json) 中本轮构建的补丁哈希为 `0a9e60da...`，避免把旧路径头哈希 `52f55631...` 误标为归档补丁。

---

## 3. 实验环境、单次新构建与输入校验

### 3.1 环境审计（[logs/environment_audit.json](logs/environment_audit.json)）
- 宿主机：`Ubuntu 24.04.5 LTS`（内核 `6.18.65`，`x86_64`），`4 vCPU`，`15 GiB` 内存（可用 `14 GiB`），磁盘可用 `64.88 GiB` / `97.87 GiB`，无原生 `/opt/ros`。
- 容器：`Docker 29.10.0`，复用本地镜像 `slam-exp02a:local`（`sha256:052104b0d49a9dd8cca46b912530df2598b3821405ed8d71d54d88947aa526af`），容器内 `ROS Noetic`、`g++ 9.4.0`、`cmake 3.16.3`、`Python 3.8.10`。
- 分析环境：宿主机 Python venv（`Python 3.12.16`、`NumPy 2.6.0`、`SciPy 1.18.1`、`Matplotlib 3.11.2`，无 `pandas`，断言开启）。
- 线程说明：宿主机未设 `OMP_NUM_THREADS`，FAST-LIO2 `CMakeLists.txt` 对 4 vCPU 自动设置 `MP_EN` / `MP_PROC_NUM=2`。

### 3.2 源码准备、单次新构建与自测
- 实验包 `SHA256SUMS`：`21/21` 通过。
- `python3 -B prepare_exp03.py`：`SOURCE_AND_CONFIG_CHECK_OK`（[logs/prepare_exp03.log](logs/prepare_exp03.log)）。
- `compare_exp03.py --self-test`：`SELF_TEST_OK`（仅校验历史归档 `v050`，[logs/self_test.log](logs/self_test.log)）。
- 离线新构建（`--network none`，工作区挂载路径 `/ws` 与运行期完全一致，`catkin_make -j2`，[logs/catkin_build.log](logs/catkin_build.log)、[logs/build_info.json](logs/build_info.json)）：
  - 编译参数：`-std=c++14 -O3 -pthread -fexceptions` + OpenMP（`CMakeLists.txt` 硬编码覆盖 `Debug`）。
  - 产出二进制：`prepared/catkin_ws/devel/lib/fast_lio/fastlio_mapping`，`78,307,640 B`，SHA-256 **`3a5362c519ca429eab17d32e4d710872f6755fc3981a7da1bea792edfb7cc1ea`**（与 `exp02b1` 二进制逐字节相同）。
  - `ldd` 检查：`80` 行，缺失库 `0` 个（[logs/ldd_fastlio_mapping.txt](logs/ldd_fastlio_mapping.txt)）。
  - 补丁 SHA-256：`belief-publisher.patch` = `0649e43a74fba4ce6d08a480f63c24ae7891d8bf5625fd518df0fd04f0cd1375`；`exp02b1_hesai_and_telemetry.patch` = `0a9e60da6a686c22ba8583407343e3f1fa5acc7a09728d3526efa6adf7045459`。

### 3.3 输入数据缓存校验（[logs/cache_verify.json](logs/cache_verify.json)）
- 原始 ROS 1 bag（`1710755015_2024-03-18-09-43-36_0.bag`）：缓存命中，`5,541,766,461 B`，SHA-256 `98d089f404470b0bea7cdb1a8138227a2390bacf405bbcea5fce16ad816f9693`，与清单一致。
- 派生 LZ4 bag（`christ_church_03_imu_lidar_lz4.bag`）：缓存命中，`4,017,514,678 B`，SHA-256 `08f45f2f3945d3ae800df99a80c101ea12f889c735af8e6b300cbfa1057d3cf8`，共 `127,774` 条消息（`/alphasense_driver_ros/imu`: `124,651`，`/hesai/pandar`: `3,123`），起止时刻 `1710755133.00` 至 `1710755445.00`。
- 三份配置 SHA-256（仅 `filter_size_surf` 不同，详见 `config/` 与 `config/prepared.json`）：
  - `v050.yaml` (`0.50 m`): `041a654cc979838f5eeffe839e9fec0a6c6ab041b30d096bfaeabf3d49fad97f`
  - `v025.yaml` (`0.25 m`): `e8fa2c842650ac761030824c112e6e8e1b04d5990d489a7d72b9514a5434223f`
  - `v100.yaml` (`1.00 m`): `0303c9a8ee4e13249520a6d8acd505ab290c44dbc1784a82cc534b553bccbcaa`

---

## 4. 受控回放与 `v050` 新基线复现验证

三档均在独立容器（`--rm --network none`）、独立 ROS master、空地图状态下通过 `tools/replay_fastlio.py --max-in-flight 3`、`ROS_IP=127.0.0.1`、`ROS_HOSTNAME=localhost` 运行：
- `v050`、`v025`、`v100` 全部 `docker_rc=0`、`ExitCode=0`、`OOMKilled=false`、`fastlio_exit_code=0`、`bag_to_square_rc=0`（见 `logs/*_docker_inspect.txt`、`logs/*_replay.log` 与 `logs/*_replay_meta.json`）。
- 遥测一致性：`compare_exp03.py` 断言三档在 `scan_seq`、`raw_header_stamp_s`、`raw_pts`、`valid_finite_pts`、`pre_surf_pts`、`raw_scan_end_s`、`pre_last_pt_t_s`、`lidar_end_time_s`、`imu_count_in_meas` 上逐帧完全相等，且 `binary_sha256`、`max_in_flight`、生效参数完全按预期锁死。

### `v050`（本轮独立运行） vs `reference/`（`exp02b1` 归档）
完整 JSON 见 [results/v050_vs_reference.json](results/v050_vs_reference.json)：
- 公共帧数：`3,120 / 3,120`（`v050_only = 0`, `ref_only = 0`，时间戳精确相等）。
- 二进制 SHA-256：相等（`3a5362c5...`）；配置 SHA-256：相等（`041a654c...`）。
- `traj.SQUARE` SHA-256：**相等**（`4c046ec11a4ce88e2dba155090cf7592d42afb8e612cfde07ef9b02464f2e2bd`）。
- `belief_odom.csv` SHA-256：**相等**（`cfa959a33ef3c8e798aa1072eabc33fbabe396ccf8892aa73d20c242b5b2f776`）。
- 逐帧位置差 / 姿态差 / 6×6 协方差 Frobenius 差 / `final_eff_pts` 差最大值：**全部为 `0.0`**。
- 墙钟与主循环耗时略有运行间抖动：`v050` 墙钟 `108.62 s`（`ref`: `101.81 s`），`node_ms` P50/P95 为 `28.43 / 41.74 ms`（`ref`: `27.49 / 40.39 ms`），故含耗时列的 `telemetry.csv` 哈希不同（`5bcae6c5...` vs `b5a53a6a...`），属预期。

---

## 5. 全链路对账、协方差审计与单帧耗时

完整数据见 [results/latency_and_reconciliation.json](results/latency_and_reconciliation.json) 与 [results/latency_and_reconciliation.csv](results/latency_and_reconciliation.csv)。

### 5.1 计数对账与 `final_eff_pts` 分布

| 指标 | `v025` (0.25 m) | `v050` (0.50 m) | `v100` (1.00 m) |
|---|---:|---:|---:|
| 发送扫描帧 / IMU 条数 / ACK | 3123 / 124651 / 3123 | 3123 / 124651 / 3123 | 3123 / 124651 / 3123 |
| 初始化跳过（首帧 / IMU / 建图） | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 |
| 发布 / 有效更新 / 更新失败不回写 | 3120 / 3120 / 0 | 3120 / 3120 / 0 | 3120 / 3120 / 0 |
| 达迭代上限（`iter=4` 未早停） | 72 (2.31%) | 89 (2.85%) | 102 (3.27%) |
| `sync_end_mode=0` / 负 `dt` 钳位帧(点) | 3123 / 601 (647) | 3123 / 601 (647) | 3123 / 601 (647) |
| LiDAR / IMU 回退计数 / `ring_oob` | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| GT 范围内 / 范围外 | 3120 / 0 | 3120 / 0 | 3120 / 0 |
| `bracket60` 匹配 / 缺口排除 | 3101 / 19 | 3101 / 19 | 3101 / 19 |
| `nearest10` 匹配 / 未配对 | 2393 / 727 | 2393 / 727 | 2393 / 727 |
| 共同有效帧 / `bracket60` 评价帧 (`>65 s`) | 3120 / 2461 | 3120 / 2461 | 3120 / 2461 |
| 降采样点数 P50（`[min, max]`） | 5384 (`[3179, 8069]`) | 3126.5 (`[1661, 4982]`) | 1456.5 (`[688, 2081]`) |
| `final_eff_pts` P50（全部 3120 有效帧） | 2316 (`[1203, 4110]`) | 1353 (`[783, 2593]`) | 493.5 (`[235, 1063]`) |
| `final_eff_pts` P50（评价 2461 帧，P5–P95） | **2232** (`1546–2814`) | **1272** (`947–1597`) | **464** (`345–603`) |
| `ikdtree.size()` 均值 / P50（**不可替代有效点**） | 34944 / 34154.5 | 33513 / 32761 | 32413 / 31925 |

> **说明**：`ikdtree_map_size_after` 包含尚未清除的无效节点（三档均值均在 `32k–35k`，差异仅 ~7%），**绝不能替代**实际参与最后一次成功更新的 `final_eff_pts`。本轮 `final_eff_pts` 三档区间清晰拉开、无重叠（P5–P95：`345–603` vs `947–1597` vs `1546–2814`），操纵非常充分。

### 5.2 `/Belief` → `/Odometry` 协方差与雅可比审计
- 三档全部 `3,120` 帧均通过 Cholesky 正定检查：
  - `/Belief` 与 `/Odometry` 位姿最大绝对差：`0.0`（三档全部）。
  - `/Odometry` 首帧协方差最大绝对值：`0.0`；第 `k` 帧 `/Odometry` 与第 `k-1` 帧重排后 `/Belief` 协方差最大绝对差：`0.0`（证实原版 `/Odometry` 固有 1 帧滞后在三档中一致存在，本评分全部使用无滞后的 `/Belief` → `traj.SQUARE`）。
  - 6×6 协方差对称误差：`/Belief` 最大 `9.40e-15`，`traj.SQUARE` 为 `0.0`。
  - 6×6 最小特征值：`v025` `5.82e-9`、`v050` `6.84e-9`、`v100` `1.07e-8`（全部严格正定）。
  - `J` 单次变换独立重算最大绝对差：≤ `9.43e-15`。

### 5.3 单帧处理耗时（离线回放，不构成实机实时保证）

| 档位 | 墙钟总耗时 [s] | `preprocess` P50/P95 [ms] | `node` P50/P95 [ms] | `pre+node` P50/P95/max [ms] | `node > 100 ms` 帧数 | `pre+node > 100 ms` 帧数 |
|---|---:|---:|---:|---:|---:|---:|
| `v100` (1.00 m) | 73.72 | 1.98 / 3.07 | 17.12 / 23.79 | 19.20 / 26.19 / 53.99 | 0 / 3120 | **0 / 3120 (0.00%)** |
| `v050` (0.50 m) | 108.62 | 1.99 / 3.10 | 28.43 / 41.74 | 30.59 / 44.12 / 86.35 | 0 / 3120 | **0 / 3120 (0.00%)** |
| `v025` (0.25 m) | 158.63 | 1.99 / 3.12 | 43.74 / 69.75 | 45.84 / 72.09 / 134.84 | 16 / 3120 | **17 / 3120 (0.545%)** |

如图 4 所示，`v025` 在 `t_rel ≈ 145–155 s` 附近出现连续耗时尖峰，`pre+node` 超过 `100 ms`（10 Hz 扫描周期）达 `17` 帧（最高 `134.84 ms`）。离线回放受限于虚拟机调度与 `--max-in-flight 3` 流控，不可视作实机实时性保证。

![图 4：三档逐帧耗时与 P50/P95 分位数](figures/fig04_latency_and_v050_check.png)

---

## 6. 共同帧多协议评分与配对 H1 检验

所有评分均在 **base 原点**（`T_WB = T_WI @ T_IB`，位置协方差经完整 `Ad(inv(T_IB))` 右扰动转换，仅取纯 3D 位置残差）下计算；采用 `inputs/pre_registration.json` 预注册的固定时间原点 `T0 = 1710755132.960197 s`，在共同时间戳 `(5, 65] s` 拟合无尺度刚体变换后冻结评价 `> 65 s`（`bracket60` 中 `n_fit = 593, n_eval = 2,461`，排除了 `12` 个落入 GT 缺口 `> 60 ms` 的帧）。独立脚本 `analyze_exp03.py` 复算结果与 `compare_exp03.py` 在 `rtol=1e-9, atol=1e-9` 下完全一致（`independent_recomputation_verified = true`）。

### 6.1 三种时间协议完整结果（[results/comparison.csv](results/comparison.csv)）

| 协议 | 档位 | `n_fit` / `n_eval` | `eff_p50` | RMSE [mm] | pred RMS [mm] | $R=\text{RMSE}/\text{pred}$ | $k$ | 90% 命中 | 均值 LogS [nats] |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`bracket60`（主）** | `v100` | 593 / 2461 | 464 | 20.79 | 3.85 | 5.40 | 26.52 | 58 / 2461 (2.36%) | 28.56 |
| **`bracket60`（主）** | `v050` | 593 / 2461 | 1272 | 22.23 | 2.47 | 9.00 | 81.39 | 6 / 2461 (0.24%) | 100.64 |
| **`bracket60`（主）** | `v025` | 593 / 2461 | 2232 | 22.60 | 1.91 | 11.83 | 175.04 | 1 / 2461 (0.04%) | 210.22 |
| `nearest10` | `v100` | 475 / 1872 | 456 | 20.07 | 3.84 | 5.23 | 26.87 | 20 / 1872 (1.07%) | 27.40 |
| `nearest10` | `v050` | 475 / 1872 | 1242 | 20.93 | 2.46 | 8.50 | 80.12 | 7 / 1872 (0.37%) | 93.32 |
| `nearest10` | `v025` | 475 / 1872 | 2201 | 22.13 | 1.91 | 11.61 | 169.17 | 2 / 1872 (0.11%) | 213.46 |
| `linear_same10` | `v100` | 475 / 1872 | 456 | 20.16 | 3.84 | 5.25 | 25.36 | 29 / 1872 (1.55%) | 27.14 |
| `linear_same10` | `v050` | 475 / 1872 | 1242 | 20.73 | 2.46 | 8.42 | 78.25 | 3 / 1872 (0.16%) | 89.41 |
| `linear_same10` | `v025` | 475 / 1872 | 2201 | 21.73 | 1.91 | 11.40 | 162.03 | 0 / 1872 (0.00%) | 200.38 |

### 6.2 配对 H1 检验（密减疏，`bracket60` 主协议，[results/summary_exp03.json](results/summary_exp03.json)）

| 配对（密 vs 疏） | `eff_p50` 倍数 | $\Delta\text{RMSE}$ [mm] (倍数) | $\Delta\text{pred}$ [mm] (倍数) | $1/\sqrt{N\text{倍}}$ | $\Delta R$ (倍数) | $k$ 倍数 | $\Delta\text{LogS}$ [nats] | `pred↓ & R↑` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `v025 vs v050` | 1.755× | +0.37 (1.017×) | −0.56 (0.774×) | 0.755× | +2.83 (1.314×) | 2.151× | +109.59 | **True** |
| `v050 vs v100` | 2.741× | +1.43 (1.069×) | −1.38 (0.642×) | 0.604× | +3.60 (1.666×) | 3.069× | +72.08 | **True** |
| `v025 vs v100` | 4.810× | +1.80 (1.087×) | −1.94 (0.496×) | 0.456× | +6.43 (2.189×) | 6.600× | +181.67 | **True** |

观察要点：
1. **预测尺度接近 $1/\sqrt{N}$ 规律收缩**：从 `v100` 到 `v025`，`final_eff_pts` 中位数增加 `4.81×`，`pred` 缩小至 `0.496×`（接近理论独立观测的 `1/√4.81 = 0.456×`）；两相邻档同样贴近 `1/√N`（`0.642 vs 0.604`、`0.774 vs 0.755`）。
2. **实测误差并未同步下降，反而小幅上升**：在全部三种时间协议下，密档 `RMSE` 均略高于疏档（如 `bracket60`：`20.79 → 22.23 → 22.60 mm`），处于官方参考约 `10–20 mm` 标称精度带附近或略高于该带。
3. **三档过自信程度随点数单调加剧**：`R` 从 `5.40` 升至 `9.00` 再升至 `11.83`；`k` 从 `26.52` 飙升至 `81.39` 再至 `175.04`；90% 覆盖率从 `2.36%` 跌至 `0.24%`、`0.04%`；均值 LogS 从 `28.56` 增至 `210.22 nats`。`nearest10` 与 `linear_same10` 均复现相同方向，排除了“时间插值规则造成假象”的可能。

![图 1：三档共同时间轴上的有效匹配点、3D 位置误差、预测位置尺度与 NEES](figures/fig01_common_timeline_three_tiers.png)

![图 2：按实际有效匹配点中位数排序的三档指标与三种时间协议对比](figures/fig02_sorted_by_effective_pts.png)

---

## 7. 连续 10 s 区块配对一致性（`t > 65 s`）

按相对 65 s 起算切分（完整表格见 [results/block_10s_analysis.csv](results/block_10s_analysis.csv) 与 [results/block_10s_summary.json](results/block_10s_summary.json)）：
- **`24` 个完整 10 s 块**（`[65, 305) s`），其中 **`13` 块为低覆盖标记块**（覆盖至少 1 个 `>60 ms` GT 缺口；所有完整块帧数均在 `98–101`），**`11` 块为无缺口干净完整块**。
- **`1` 个末尾不满 10 s 块**：区块 24 `[305.0, 312.008] s`，时长 `7.008 s`，`71` 帧，无 GT 缺口（图 3 中紫阴影）：`v025/v050/v100` 的 `R` 分别为 `8.37 / 4.99 / 3.49`，方向一致。

| 配对 | 统计范围 | `eff↑` | `pred↓` | `RMSE↓` | `R↑` | `k↑` | `LogS↑` | `pred↓ & R↑` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `v025 vs v050` | 全部 24 完整块 | 24/24 | 24/24 | 13/24 | 23/24 | 22/24 | 23/24 | **23/24** |
| `v025 vs v050` | 干净 11 完整块 | 11/11 | 11/11 | 8/11 | 10/11 | 9/11 | 10/11 | **10/11** |
| `v050 vs v100` | 全部 24 完整块 | 24/24 | 24/24 | 15/24 | 22/24 | 23/24 | 23/24 | **22/24** |
| `v050 vs v100` | 干净 11 完整块 | 11/11 | 11/11 | 6/11 | 10/11 | 11/11 | 10/11 | **10/11** |
| `v025 vs v100` | 全部 24 完整块 | 24/24 | 24/24 | 12/24 | 24/24 | 22/24 | 23/24 | **24/24** |
| `v025 vs v100` | 干净 11 完整块 | 11/11 | 11/11 | 7/11 | 11/11 | 9/11 | 10/11 | **11/11** |

**如实保留的反例**：
- 区块 4（`[105, 115] s`，干净块）：`v025` RMSE `10.32 mm` 低于 `v050` 的 `14.15 mm`，致 `dR(v025 - v050) = -0.602`。
- 区块 11（`[175, 185] s`，干净块）：`v050` 与 `v100` 的 `R` 几乎相等（`8.830` vs `8.853`，`dR = -0.023`）。
- 区块 13（`[195, 205] s`，低覆盖块）：`v050` RMSE `13.70 mm` 低于 `v100` 的 `22.97 mm`，致 `dR(v050 - v100) = -0.609`。
- 区块 14–18（`205–255 s`）：从图 1 与图 3 可清晰看到 `v100` 误差骤降至 `~10–13 mm`，而 `v050` 与 `v025` 停留在 `~25–30 mm`，直观体现了不同扫描体素在闭环建图后的轨迹分化。

![图 3：自 65 s 起算的连续 10 s 区块配对比较（橙色为低覆盖/含 GT 缺口 >60 ms，紫色为末尾 7.008 s 残余块）](figures/fig03_10s_block_pairing.png)

---

## 8. 科学边界与尚无法证实的结论

1. **闭环耦合限制**：修改 `filter_size_surf` 同步改变 ikd-Tree 地图结构与后续点面匹配（如 `205–255 s` 段的误差分化）。本实验**仅观察并验证了 H1 的闭环现象**——有效匹配点大幅增多时，预测位置尺度接近 $1/\sqrt{N}$ 下降而实际误差未同步下降，导致 $R$、$k$、LogS 显著恶化。
2. **不能直接归因为重复观测或相关性**：因为点集、建图误差、地图漂移与运动残差同时发生变化，本轮实验**不能证明**“观测相关性/信息重复计数”是过自信的唯一根因，需要后续独立解耦实验检验。
3. **参考精度限制**：Oxford Spires 官方参考轨迹标称精度约 `1–2 cm`，不能将 `k`（`26.5–175.0`）当作滤波器方差缩放目标或真值误差的精确单轴噪声。
4. **统计独立性限制**：逐帧结果及相邻 10 s 区块共享同一地图与轨迹历史，并非统计独立试验；单条序列也不能外推至其他传感器、场景或二维激光机器人。
5. **实时性限制**：容器离线回放速度及单帧耗时不是实机部署保证；`v025` 已有 `17/3120` 帧 `pre+node > 100 ms`。
6. **未开展工作**：未修改滤波器数学公式、未进行 H2–H4 对照、未进行二维适配或提出新校准算法。

---

## 9. 复现清单与产物哈希

- 核心配置文件：`config/{v050,v025,v100}.yaml`、`config/prepared.json`、`config/pre_registration.json`、`config/frames.json`
- 补丁与后状态清单：`patches/exp02b1_hesai_and_telemetry.patch`（`0a9e60da...`）、`patches/belief-publisher.patch`（`0649e43a...`）、`patches/post_patch.sha256`
- 数据来源、压缩包清单及哈希：`logs/data_sources_and_hashes.json`
- 完整命令与退出状态：`logs/commands_and_exit_codes.json`
- 首次问题与修复记录：`logs/first_failures_and_fixes.md`
- 相对路径完整性清单：`SHA256SUMS`（打包后校验通过，且对纯文本与 `.gz` 内容均已完成脱敏与隐私扫描）
