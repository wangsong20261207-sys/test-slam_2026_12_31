# exp05a 实验报告：地图点历史扫描来源追溯与分层置乱残差关联筛查

> **实验定位与纪律声明**：本报告接续 `exp04c` 固定提交 [`f1739ec5038fb4dc896d356e6764f30edf226344`](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/commit/f1739ec5038fb4dc896d356e6764f30edf226344)，在锁定源码、容器镜像 `slam-exp02a:local` 与已核验的 Christ Church 03 派生 bag 上，仅新增只读 C++ 历史追踪器（[`patches/history05.hpp`](patches/history05.hpp)）完成重新构建与完整回放。**未调整滤波公式、权重、地图管理、门限或任何参数；未仅凭旧 `H` 猜测来源。** 本轮为针对 H2 的**探索性筛查**，不构成地图漂移的因果证明。

---

## 1. 环境、构建、开关对照与主链验收

### 1.1 环境与锁定输入

| 项目 | 实测值 / 哈希 |
| --- | --- |
| 操作系统 / 内核 / 宿主机编译器 | `Ubuntu 24.04.5 LTS` / `6.18.65` / `g++ 13.3.0` |
| CPU / 内存 / 可用磁盘 | `4` vCPU / `15 GiB`（可用 `14 GiB`） / `64 GiB` |
| Docker 镜像（`--network none`） | `slam-exp02a:local`（`sha256:052104b0d49a9dd8cca46b912530df2598b3821405ed8d71d54d88947aa526af`） |
| Python 分析栈（`-B`，禁用 `-O`，单线程 BLAS/OMP） | Python `3.12.16`、`NumPy 2.6.0`、`SciPy 1.18.1`、`Matplotlib 3.11.2`（无 `pandas`） |
| 输入任务包 `Gemini_Ubuntu_05A_history.zip` | `3,937,288 B`，SHA-256 `2989b3426231bbd44cefcd5bb9779d7326c9a68e0ed51a899df641681f57b406`（`20/20` 通过） |
| 派生 bag `christ_church_03_imu_lidar_lz4.bag` | `4,017,514,678 B`，SHA-256 `08f45f2f3945d3ae800df99a80c101ea12f889c735af8e6b300cbfa1057d3cf8`（CC BY-NC-SA 4.0） |
| 锁定配置 `config/v050.yaml` | SHA-256 `041a654cc979838f5eeffe839e9fec0a6c6ab041b30d096bfaeabf3d49fad97f` |
| 追踪补丁 `patches/exp05a_trace.patch` | SHA-256 `56edf5c69db30334470f53372466070ae02a3674d10aed6e4bcc4327a5d7f837` |
| 构建二进制 `fastlio_mapping`（排除入库） | `78,827,128 B`，SHA-256 `5708bf852b08e413f6210c4229029257ee786acdc5397abea09d40eb728334d4`，`ldd_missing_count = 0` |

### 1.2 验收结果（[`results/main_chain_acceptance.json`](results/main_chain_acceptance.json)）

| 验收项 | 结果 |
| --- | --- |
| 宿主机单测 `test05.py --cpp` | `PASS`（`C++ writer tested = True`） |
| 150 扫描开关对照（`smoke/off` vs `smoke/on`） | `traj.SQUARE` 与 `belief_odom.csv` **逐字节完全一致**；`147` 帧快照可读；`ExitCode=0, OOMKilled=false` |
| 3,123 扫描全量回放（`124,651` IMU） | `FULL_CHAIN_OK`：`ack=3123, last_ack_seq=3122, belief=odom=square=3120, rc=0` |
| `traj.SQUARE` vs `exp04a` | SHA-256 `4c046ec11a4ce88e2dba155090cf7592d42afb8e612cfde07ef9b02464f2e2bd`（**逐字节一致**） |
| `belief_odom.csv` vs `exp04a` | SHA-256 `cfa959a33ef3c8e798aa1072eabc33fbabe396ccf8892aa73d20c242b5b2f776`（**逐字节一致**） |
| `first_lin_snapshots.bin` vs `exp04a` | `470,999,064 B`，SHA-256 `401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d`（**逐字节一致**） |
| `.lineage` 伴随文件（仅记录哈希，不入库） | `332,314,204 B`，SHA-256 `30cab8a5fc1cf2ec7a017d2d6ee8f958b19673a9f3e54231ba2082ec1e3d02f5` |
| 27 个非计时遥测列逐行比对（`3,123` 行） | **`0` 差异**（`non_timing_telemetry_diffs = {}`） |
| `map_size_before` / `after`（单列） | `3,115 / 3,116` 行存在差异（首差 `seq 7/6`：`4163` vs `4167`，与 `inputs/main_chain_diff.json` 既有现象一致） |
| 离线回放耗时（单列，**非实时部署延迟**） | `wall_replay_s = 124.77 s`（`exp04a`: `112.02 s`）；`node_ms` p50/p95 `32.59 / 52.01 ms`（`29.48 / 44.52 ms`）；`pre+node_ms` `34.92 / 54.28 ms`（`31.71 / 46.87 ms`） |
| `probe_recheck` 独立复算 | `probe_frames.csv` 与 `probe_blocks.csv` 均逐字节 `cmp` 一致 |

### 1.3 容器内精确 `float32` 列主元 QR `esti_plane` 重算核验（[`results/esti_plane_verify.json`](results/esti_plane_verify.json)）

在 `slam-exp02a:local` 容器内编译运行 [`scripts/verify_esti_plane.cpp`](scripts/verify_esti_plane.cpp)，严格按 `FAST_LIO/include/common_lib.h` 的 `float` 型 `Eigen::colPivHouseholderQr().solve(-1)`、原 5 点顺序和 `0.1f` 门限逐行重算：

| 子集 | 帧数 | 行数 | 通过 / 失败 | `rank < 3` | `\|R22/R00\| < 1e-4` / `< 1e-3` | 法向翻转 | `h` 零误差行数 | `max \|Δh\| (mm)` | `max \|Δn\|` | `max_plane_res (m)` |
| --- | ---: | ---: | :---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| 全段 `all_3120` | `3,120` | `4,335,449` | `4,335,449 / 0` | `0` | `246 / 62,588` | `0` | **`4,335,449`** | **`0.0`** | **`0.0`** | `0.0999999` |
| 预设 `probe_240` | `240` | `305,744` | `305,744 / 0` | `0` | `13 / 3,074` | `0` | **`305,744`** | **`0.0`** | **`0.0`** | `0.0999999` |
| 初始后 `seq 3..7` | `5` | `7,691` | `7,691 / 0` | `0` | `24 / 61` | `0` | **`7,691`** | **`0.0`** | **`0.0`** | `0.0999660` |

*注：`max_normal_angle_deg = 1.21e-6°` 来自 `dot = 1.0` 时双精度 `acos(1.0 - eps)` 的浮点舍入极限，法向向量与有符号新息 `h` 在全部 4,335,449 行上均为零差异。近奇异 QR 行数已单列保留。*

---

## 2. 地图点历史来源可追溯性与排除集合分解

按 `float32` `xyz` 逐字节回溯**查询时刻之前**的初建和候选记录（全局 `keys = 225,645`，哈希冲突 `collisions = 0`）。候选点数：`offered_1`（初建 `seq=2`）= **`2,254`**，`offered_2`（`PointToAdd`）= **`210,637`**，`offered_3`（`PointNoNeedDownsample`）= **`12,754`**。**重要口径：上述计数仅为送往 `ikd-Tree` 前的候选点数，不等同于真正被树接纳插入的点数。**

### 2.1 三集合排除维恩分解（[`results/lineage_exclusion_venn.json`](results/lineage_exclusion_venn.json)）

概念上三类排除条件**可以相交**：`A = not_unique`（至少 1 个邻点为 `unknown=-1` 或 `ambiguous=-2`）、`B = has_initial`（至少 1 个邻点来自初建 `seq=2`）、`C = duplicate_point`（同面元 5 个邻点内存在相同 `float32 xyz` 重复引用）。本序列实测 `A = 0`、`C = 0`，因此 7 个非空子集中仅 `B_only` 非零：

| 统计子集 | 帧数 | 总行数 | 邻点引用数 | `unknown / ambig / dup` (`A / C`) | `initial_refs` | 排除 `B_only`（占比） | 合格行（覆盖率） | 不同来源数 `1 / 2 / 3 / 4 / 5`（合格行内） | 均值 / 中位数 |
| --- | ---: | ---: | ---: | :---: | ---: | :---: | :---: | :---: | :---: |
| `all_3120` | `3,120` | `4,335,449` | `21,677,245` | `0 / 0 / 0` (`0 / 0`) | `127,274` | `89,646` (`2.07%`) | **`4,245,803` (`97.93%`)** | `504 / 5,045 / 25,991 / 273,299 / 3,940,964` (`92.82%` 为 5 源) | `4.919 / 5` |
| `after65_2473` | `2,473` | `3,154,590` | `15,772,950` | `0 / 0 / 0` (`0 / 0`) | `58,152` | `49,645` (`1.57%`) | **`3,104,945` (`98.43%`)** | `170 / 1,855 / 10,815 / 153,256 / 2,938,849` (`94.65%` 为 5 源) | `4.942 / 5` |
| `probe_240` | `240` | `305,744` | `1,528,720` | `0 / 0 / 0` (`0 / 0`) | `4,991` | `4,991` (`1.63%`) | **`300,753` (`98.37%`)** | `19 / 202 / 1,114 / 15,175 / 284,243` (`94.51%` 为 5 源) | `4.940 / 5` |

![来源可追溯性与不同历史扫描数分布](figures/fig01_lineage_traceability_and_sources.png)

---

## 3. 预设 240 帧空间/历史年龄分层置乱对照

固定 `[65, 305) s` 每秒首帧共 `240` 帧。查询点间距 `0.5–2 m`、法向夹角（忽略正负号）`≤ 10°`、五近邻坐标完全不重合；若两行 5 个来源有交集记 $S = 1$，否则 $0$。主观察量为首次更新前有符号新息 $h$ 的去符号乘积 $Y = \mathrm{sign}(n_i \cdot n_j) h_i h_j$（$\mathrm{mm}^2$），逐帧统计 $\mathrm{mean}[S(Y - \bar{Y})]$；另以 $h - H \delta x$ 作敏感性检查。每帧按 `2 m` 世界格子 × 扫描年龄档（`1–10`, `11–50`, `51–200`, `>200`）对唯一地图点的来源标签独立置乱 `64` 次（种子 `[5105, seq]`）。

### 3.1 置乱支持度诊断（[`results/probe_audit_summary.json`](results/probe_audit_summary.json)）

- `240/240` 帧均含合格点对（缺失 `0` 帧，无比较组 `0` 帧，`switch = 0` 为 `0` 帧）。
- `pairs`：均值 `3,041.9`，中位数 `2,590`，P5–P95 `[1,059.7, 5,295.2]`，最大 `6,380`。
- `shared`（$S=1$）：均值 `7.74%`，中位数 `5.54%`，P5–P95 `[2.26%, 21.02%]`，最大 `44.70%`（置乱后均值 `7.76%`）。
- `moved`（唯一点标签移动比例）：均值 **`75.99%`**，P5–P95 `[71.52%, 82.09%]`，最小 `67.7%`。
- `switch`（点对共享状态切换比例）：均值 **`10.45%`**，中位数 `8.80%`，P5–P95 `[3.93%, 23.17%]`，最大 `32.84%`，最小 `2.54%`。

![置乱支持度诊断](figures/fig04_shuffle_support_and_diagnostics.png)

### 3.2 `early` / `late` / `all` 汇总与 24 个连续 10 s 块结果（[`results/probe_blocks.csv`](results/probe_blocks.csv)）

| 残差口径 | 时段 | 帧数 | `observed (mm²)` | `null mean (mm²)` | 描述性 `[P5, P95]` | `excess = obs − null` | `null ≥ obs` 次数 | 10 s 块正 / 负（负块列表） |
| --- | --- | ---: | ---: | ---: | :---: | ---: | :---: | :---: |
| **`pre`（主 `h`）** | `early (b0–b11)` | `120` | `+3.4825` | `+0.7376` | `[-0.6499, +2.1554]` | **`+2.7449`** | `1/64` | `9 / 3`（`b0, b6, b10`） |
| **`pre`（主 `h`）** | `late (b12–b23)` | `120` | `+5.5262` | `+0.8927` | `[+0.1099, +1.6471]` | **`+4.6334`** | `0/64` | `12 / 0`（无） |
| **`pre`（主 `h`）** | `all (b0–b23)` | `240` | `+4.5043` | `+0.8152` | `[-0.0461, +1.7411]` | **`+3.6892`** | `0/64` | **`21 / 3`**（`b0, b6, b10`） |
| `post`（`h−Hδx`） | `early (b0–b11)` | `120` | `+3.5512` | `+0.8629` | `[-0.4156, +2.4294]` | `+2.6883` | `1/64` | `10 / 2`（`b6, b10`） |
| `post`（`h−Hδx`） | `late (b12–b23)` | `120` | `+5.4368` | `+1.0180` | `[+0.3323, +1.8492]` | `+4.4188` | `0/64` | `12 / 0`（无） |
| `post`（`h−Hδx`） | `all (b0–b23)` | `240` | `+4.4940` | `+0.9404` | `[+0.1080, +1.8321]` | `+3.5536` | `0/64` | **`22 / 2`**（`b6, b10`） |

**反方向块完整保留**：
- `pre` 中 `b0 [65–75 s]`：`obs=+2.35, null=+2.38, excess=-0.03`；`b6 [125–135 s]`：`obs=-2.67, null=-1.69, excess=-0.97`；`b10 [165–175 s]`：`obs=-1.74, null=+0.62, excess=-2.36`（三块均落入各自描述性 `[P5, P95]` 内）。
- `post` 中 `b6`：`excess=-0.80`；`b10`：`excess=-2.30`（`b0` 转为 `+0.41`）。
- 另注意 `b16 [225–235 s]` 出现峰值（`pre obs=+13.41, null=+5.51, excess=+7.89`），且全局置乱基线本身为正（`+0.8152 / +0.9404 mm²`），说明空间格与粗略年龄层之外仍可能存在局部几何、运动或时间聚集混杂。

![24 个 10 秒块残差共享协方差对比](figures/fig02_probe_24blocks_pre_post.png)

![early / late / all 64 次分层置乱描述性分布](figures/fig03_early_late_all_permutation_dist.png)

---

## 4. 决策建议与严格科学边界

1. **决策判断（按 `TASK_05A.md` §4）**：
   - 来源恢复充分：`>65 s` 合格率 `98.43%`，零 `unknown`/零 `ambiguous`/零 `duplicate_point`，精确 C++ `esti_plane` 零误差复现。
   - 置乱变化充分：`240/240` 帧有合格点对，`moved = 75.99%`、`switch = 10.45%`（最小 `2.54%`）。
   - 前后半段方向一致：`pre` 与 `post` 在 `early` 和 `late` 均呈正向 `excess`（`+2.74/+4.63 mm²` 与 `+2.69/+4.42 mm²`），`21/24`（`pre`）与 `22/24`（`post`）个 10 s 块为正。
   - **建议下一步**：
     1. 冻结每行实际五近邻，设计**按历史来源扰动的平面重拟合**对照实验（`exp05b`），直接量化历史位姿误差传播对观测协方差及行间交叉项的贡献；
     2. 在**另一条独立开发序列/新地点**复验上述追溯与分层置乱关联；
     3. 结合**外部参考轨迹**检验最终位置概率评分（NEES / Log-Score / 覆盖率）。
2. **严格科学边界（不得过度外推）**：
   - 本轮结果属于针对 H2 的**探索性筛查信号**，**严禁宣称地图漂移已经得到因果证明**。
   - 时间相邻帧、帧内点对和 64 次置乱都不是独立地点；`[P5, P95]` 仅作描述性参考区间，**不能写成独立性显著性 `p` 值**。
   - 粗略分层（`2 m` 格子 + 4 个年龄档）不足以消除全部局部表面朝向、当前帧运动或细粒度年龄混杂。
   - 二值交集代理量 `S` 不代表实际平面拟合灵敏度；无增益权重的 `Y` 也不同于 `exp04b` 中带增益权重的交叉项；`post` 口径（$h - H \delta x$）会因全行联合拟合引入新的残差耦合。
   - **禁止**根据五近邻的不同历史帧数直接定权或改写 FAST-LIO2；二维移动机器人仅在能取得地图线段、栅格或子图的更新来源时才考虑对应设计。

---

## 5. 脱敏复算包与归档校验

- 脱敏复算包 [`results/probe_inputs.zip`](results/probe_inputs.zip)：`13,615,297 B`（`12.98 MiB`），SHA-256 `3e90bf497336a3ff036bcafa5963c1037be9173dab362f194ead94fc7ff75da0`，包含 `240` 个 `.npz` 文件，经自动化审计确认每个文件键名严格为 `{'group', 'i', 'j', 'pidx', 'products', 'seq', 'src'}`，**不含任何原始三维坐标**，可直接运行 `probe05.py` 逐字节复现 `probe_frames.csv` 与 `probe_blocks.csv`。
- 全部相对路径校验：[`SHA256SUMS`](SHA256SUMS) · 外部大文件与排除项哈希：[`logs/data_sources_and_hashes.json`](logs/data_sources_and_hashes.json) · 命令与退出状态：[`logs/commands_and_exit_codes.json`](logs/commands_and_exit_codes.json) · 数据许可与归属：[`DATA_LICENSE.md`](DATA_LICENSE.md)（Oxford Spires Dataset, **CC BY-NC-SA 4.0**）。
