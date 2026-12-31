# 第一阶段实验报告：原论文评价流程复现与对齐窗口敏感性分析

> **实验边界声明**：本阶段**未重新运行 FAST-LIO2**，**未读取原始激光点云或 IMU 数据**，**未修改任何滤波器代码**，也**未提出新算法或 V5 论文规划**。全部计算基于归档包 `Gemini_Ubuntu_01.zip` 中已保存的 FAST-LIO2 位姿与协方差输出（`03_baselines/real_fast_lio2/est.smfeval`）及参考轨迹节选（`ref.tum`），属于**离线评价流程复现与对齐敏感性分析**。该片段（Oxford Spires `2024-03-18-christ-church-03`）仅作为**开发资料**使用，不得用于最终测试选路或归因于地图误差/观测相关性/点数。

---

## 1. 云端实验环境审计

原始结构化记录见 [`07_results/environment_audit.json`](07_results/environment_audit.json) 与 [`07_results/logs/environment_audit.log`](07_results/logs/environment_audit.log)（未打印环境变量全集、账户或令牌信息）。

### 1.1 环境检测汇总表

| 检查项 | 实际检测结果 | 状态 |
|---|---|---|
| 操作系统与内核 | Ubuntu 24.04.5 LTS (Noble Numbat)，`x86_64`，内核 `6.18.65` | 已确认 |
| CPU | `Intel(R) Xeon(R) CPU @ 2.30GHz`，4 vCPU，支持 `AVX2` | 已确认 |
| 内存 / 交换空间 | 15 GiB RAM（检查时约 15 GiB 可用），8.0 GiB Swap | 已确认 |
| cgroup 限制 | 文件系统类型为 `cgroup2fs`；`/sys/fs/cgroup/memory.max` 与 `cpu.max` 在当前容器命名空间路径下不存在 | 受限可见（持续压力未测） |
| 磁盘空间 | 根分区与工作目录所在 overlay 分区：总 97.87 GiB，已用 8.02 GiB，可用 84.84 GiB | 已确认 |
| GPU / GUI | 无 `nvidia-smi`；容器环境变量 `DISPLAY` 已设置（非空），`WAYLAND_DISPLAY` 未设置 | 无 GPU；实际 X11/RViz 不可假定 |
| 初始 Python（建 `.venv` 前） | 默认 `python3` 为 `/opt/pyenv/versions/3.12.16/bin/python3`（3.12.16），系统 `/usr/bin/python3` 为 3.12.3；二者均**未预装** `numpy`、`scipy`、`matplotlib` | 已确认 |
| 隔离虚拟环境（新建） | `.venv/`（Python 3.12.16）：`numpy==2.6.0`、`scipy==1.18.1`、`matplotlib==3.11.2`（完整清单见 [`07_results/requirements_frozen.txt`](07_results/requirements_frozen.txt)） | 已确认 |
| 编译与版本工具 | `gcc` 13.3.0、`g++` 13.3.0、`cmake` 3.28.3、`make` 4.3、`git` 2.56.1、`pkg-config` 1.8.1 | 已确认 |
| ROS 1 / ROS Noetic / catkin | `/opt/ros` 不存在；`roscore`、`rostopic`、`rosbag`、`catkin_make`、`catkin`、`colcon` 均不在 `PATH` 中 | 本地未安装 |
| 容器环境 | `docker` CLI 与 Server `29.10.0` 可通信（含 `buildx v0.39.0`、`compose v5.8.0`），本地镜像列表为空；无 `podman`、`singularity`、`apptainer` | 守护进程可用；镜像拉取未测 |
| 网络连通（HTTP HEAD） | `pypi.org/simple/` → 200；`github.com` → 200；`registry-1.docker.io/v2/` → 401（端点可达）；`oxford-spires` 网页 → 200；`http://packages.ros.org/ros/ubuntu/` → 200；`https://packages.ros.org/ros/ubuntu/` → `curl exit 60`（SSL 证书主机名不匹配） | 已确认 |
| 保存与导出工具 | `zip`、`unzip`、`tar`、`curl`、`git`、`gh`、`pip`、`pip3` 均存在；免密 `sudo` 可用 | 已确认 |

### 1.2 已确认能力与未经确认能力区分

- **已确认具备的能力**：完整执行 Python 数值计算、离线评分脚本、静态高清图表导出（PNG/PDF）、SHA-256 完整性校验、ZIP 成果打包、Git 提交与 GitHub `exp01` 分支推送；本地 C/C++ 工具链与 Docker 守护进程均可用。
- **未经确认（本阶段未实测）的能力**：
  1. 在 Docker 内拉取 `ros:noetic` 镜像并完整编译运行 FAST-LIO2（依赖 Eigen、PCL、Livox SDK、catkin）尚未实测；
  2. `https://packages.ros.org/ros/ubuntu/` 存在 TLS 证书 SAN 不匹配（`curl rc=60`），而 `http://` 返回 200，容器内 apt 源配置需实测；
  3. 下载数 GB 级 Oxford Spires / NTU VIRAL 原始 rosbag 的带宽、超时、稳定性与持久存储配额尚未实测；
  4. 持续高负载编译或回放时是否触发底层 CPU/内存节流尚未压测；
  5. 远程交互会话不支持用户接管 GUI/RViz 窗口（仅支持离线渲染保存图像）；
  6. 真实二维移动机器人的雷达驱动、定位后端、协方差导出及真值系统尚未核实。

---

## 2. 已有基线实验复现（`run01.py`）

### 2.1 数据来源、许可与外参核查

- **数据来源与许可**（详见 `03_baselines/DATA_LICENSE.md`、`PROVENANCE`）：来源于 **Oxford Spires Dataset**（序列 `2024-03-18-christ-church-03`），许可协议为 **CC BY-NC-SA 4.0**（不同于 `smfeval` 源代码的 Apache-2.0）。
- **截取规则**：原运行 `fast_lio2_belief_spires_2024-03-18-christ-church-03_1710755015_2024-03-18-09-43-36_0_20260608_175631` 的 `traj.SQUARE` 第 `[50, 360)` 行（跳过静止起始段，共 310 行估计位姿；参考 `ref.tum` 共 839 行，时间外延 ±0.5 s）。
- **协方差与扰动约定**（`est.smfeval` 文件头）：`SQUARE/0.4`、`gaussian`、`right_perturbation`、`BODY_FRAME=imu`、`TANGENT_ORDER=translation_rotation`、`TIMESTAMP_UNIT=seconds`、`GAUGE_FREEDOM=position_orientation`。`PROVENANCE` 注明位置协方差块已于 2026-12-23 旋至机体系。
- **外参**（`args.json`、`imu_to_lidar.json`）：`ref_body_frame = "lidar"`，IMU 至雷达旋转矩阵 `R`（10 位小数存储，实测 $\max\|RR^\top - I\|_\infty = 8.198\times 10^{-11}$，$\det R = 0.999999999986$）与杆臂 `t = [0.015798, -0.001060, -0.084575] m`（范数 `0.086045 m`）。
- **输入完整性**：`sha256sum -c SHA256SUMS` 校验 **10/10 全部 `OK`**（实验完成后再次复核 10/10 `OK`）。

### 2.2 首次失败日志与环境修复

严格按 `TASK_01.md` 在解压根目录直接执行裸 Python：

```bash
python3 -B run01.py > 07_results/logs/run01_first_attempt.log 2>&1
```

首次退出状态为 **`EXIT_CODE=1`**，报错输出为：
`Need NumPy and SciPy. See TASK_01.md. No scores computed.`（`numpy`、`scipy`、`matplotlib` 均为 `ModuleNotFoundError`）。原始快照已留存于 [`07_results/logs/environment_bare_python.json`](07_results/logs/environment_bare_python.json) 与 [`07_results/logs/run01_first_attempt.log`](07_results/logs/run01_first_attempt.log)。

随后按 `TASK_01.md` 指示在当前目录建立隔离虚拟环境 `.venv`，安装 `numpy==2.6.0`、`scipy==1.18.1`、`matplotlib==3.11.2`，重新执行：

```bash
.venv/bin/python -B run01.py > 07_results/logs/run01_success.log 2>&1
```

退出状态为 **`EXIT_CODE=0`**，日志末行输出：`01_BASELINE_OK 309 matched; 209 paired`。全程未删除断言、未修改原始数据或脚本。

### 2.3 `trajectory_check.json` 回归与敏感性复算结果

310 行估计中，第 4 行（1 起始，时间戳 `1710755138.6552863 s`）因最近邻时间差 `16.904 ms > 10 ms` 被剔除，剩余 **309 个有效帧**（总时长 `30.873 s`，参考系总轨迹长度 `31.978 m`；全段 309 帧时间差中位数 `0.039 ms`、P95 `7.568 ms`、最大 `9.150 ms`）。

与 `expected_report.json`（先完成全部计算再读取比对）的最大绝对偏差：
- `timestamp`：`4.982e-03 s`（因 `expected_report.json` 仅按 `.12g` 存至两位小数，而匹配使用全精度时间戳）
- `position_error_m`：`5.449e-14 m`
- `nees`：`5.510e-09`
- `log_score_translation`：`3.135e-09 nats`

全部断言（含对齐旋转 `R`、平移 `b`、90% 覆盖率、$k$ 与平均 LogS）均通过：

| 工况（`score_fixture.py`） | 样本数 `n` | 对齐帧数 | RMSE (cm) | 中位误差 (cm) | NEES 均值 | NEES 中位数 | 膨胀因子 $k$ | 90% 命中 (覆盖率) | 平均 LogS (nats) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `official_settings`（全段对齐 + 位姿对数） | 309 | 309 | 1.516 | 1.263 | 371.781 | 248.816 | 105.164 | 2 (0.65%) | 167.188 |
| `covariance_x4`（协方差离线 ×4） | 309 | 309 | 1.516 | 1.263 | 92.945 | 62.204 | 26.291 | 15 (4.85%) | 29.849 |
| `direct_position`（全段对齐 + 纯位置） | 309 | 309 | 1.516 | 1.263 | 371.169 | 248.604 | 105.075 | 2 (0.65%) | 166.882 |
| `linear_same_pairs`（参考线性插值+Slerp） | 309 | 309 | 1.467 | 1.220 | 342.516 | 238.245 | 100.696 | 4 (1.29%) | 152.555 |
| `inverse_extrinsic_sensitivity`（误用逆外参） | 309 | 309 | 1.501 | 1.267 | 781.847 | 437.264 | 184.813 | 0 (0.00%) | 372.194 |
| `fit_first_100_test_rest`（前100帧冻结 + 位姿对数） | 209 | 100 | 4.034 | 3.263 | 1488.934 | 1108.777 | 468.635 | 0 (0.00%) | 725.829 |

> **关键读数提示**：参考 `expected_report.json` 中同时报告 `sync_risk` 警告：32.7%（101/309）的配对帧在时间差内的运动位移超过 0.3 倍报告 σ，说明最近邻时间匹配误差确实混入了部分残差；但在 `linear_same_pairs` 线性插值后，$k$ 仍为 `100.696`（覆盖率仅 `1.29%`），因此时间差本身**不足以解释全部过度自信**。

### 2.4 `paired.json` 同时间戳配对对照（第 101–309 有效帧，`n=209`）

在完全相同的第 101–309 有效帧（时间 `1710755148.447` 至 `1710755169.229 s`，预测 RMS 尺度 $\sqrt{\operatorname{mean}[\operatorname{tr}(P)]} = 0.1462\text{ cm}$）下：

| 方法（`paired.json`） | `fit_count` | `n` | RMSE (cm) | NEES 中位数 | 膨胀因子 $k$ | 90% 命中 (覆盖率) | 平均 LogS (nats) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `position_all`（纯位置，全段 309 帧拟合） | 309 | 209 | 1.655 | 283.823 | 119.960 | 0 (0.00%) | 203.987 |
| `position_prefix100`（纯位置，前 100 帧冻结） | 100 | 209 | 4.034 | 1107.158 | 467.950 | 0 (0.00%) | 724.022 |
| `pose_log_all`（位姿对数，全段 309 帧拟合） | 309 | 209 | 1.655 | 284.472 | 120.235 | 0 (0.00%) | 204.332 |
| `pose_log_prefix100`（位姿对数，前 100 帧冻结） | 100 | 209 | 4.034 | 1108.777 | 468.635 | 0 (0.00%) | 725.829 |

---

## 3. 新增实验：对齐窗口敏感性分析（`alignment_windows.py`）

源代码见 [`alignment_windows.py`](alignment_windows.py)，原始输出见 [`07_results/alignment_windows_summary.json`](07_results/alignment_windows_summary.json)、[`07_results/alignment_windows_summary.csv`](07_results/alignment_windows_summary.csv)、[`07_results/alignment_windows_per_frame.csv`](07_results/alignment_windows_per_frame.csv)，运行日志见 [`07_results/logs/alignment_windows.log`](07_results/logs/alignment_windows.log)（`EXIT_CODE=0`，零警告）。

> **实现调试记录（保留透明度）**：首次运行（[`alignment_windows_first_attempt.log`](07_results/logs/alignment_windows_first_attempt.log)）触发了脚本自带的世界系/机体系 NEES 不变性断言（最大相对差 `1.289e-10 > 1e-10`）。排查确认原因为 `imu_to_lidar.json` 中 `R` 仅保留 10 位小数（$\max\|RR^\top - I\|_\infty = 8.198\times 10^{-11}$）；改为与 `score_fixture.py` 一致的 `Rotation.from_matrix(rot_val @ r).as_matrix()` 重新正交化至 $\mathrm{SO}(3)$ 后，所有不变性断言及交叉验证均达机器精度（偏差 `0.0`）。

### 3.1 为何必须统一评价第 151–309 有效帧（不能比较各自剩余全部帧）

三种拟合窗口分别消耗前 50、100、150 个有效帧。若直接让它们各自评价“剩余全部帧”，则三组评价集合分别是：
- W50：`51..309`（`n=259`，包含较低累计漂移的前中期 `51..150`）
- W100：`101..309`（`n=209`）
- W150：`151..309`（`n=159`，全部位于轨迹后半段、距对齐起始点最远）

三者的时间段、运动轨迹、累计漂移长度、传感器配对时间差及滤波协方差 $P_i$ 均不相同。**此时指标差异将同时混杂“对齐变换差异”与“样本集合差异”**，无法归因于对齐窗口本身。因此本实验强制冻结三套刚体变换（无尺度 Kabsch）后，统一只在第 151–309 有效帧（`n=159`，时间 `1710755153.443` 至 `1710755169.229 s`，跨度 `15.786 s`，参考系路径长度 `16.174 m`，时间差中位数 `2.388 ms`、P95 `8.204 ms`、最大 `9.150 ms`）上评价，并逐项断言 `timestamp_s` 与 `sqrt_trace_P_m` 完全一致。

### 3.2 拟合窗口运动范围、SVD 奇异值与旋转可辨识性诊断

对去中心估计雷达位置矩阵 $X_c \in \mathbb{R}^{M\times 3}$（$M \in \{50,100,150\}$）做奇异值分解 $X_c = U \operatorname{diag}(\sigma_1,\sigma_2,\sigma_3) V^\top$。以 $R_0$ 处小扰动 $\delta R \approx [\phi]_\times$ 线性化 Kabsch 旋转目标函数，旋转 Gauss-Newton Hessian 为：

$$H_{\text{rot}} = \sum_{i=1}^{M} [x_{c,i}]_\times^\top [x_{c,i}]_\times = \operatorname{tr}(X_c^\top X_c) I_3 - X_c^\top X_c$$

其在主轴基 $(v_1, v_2, v_3)$ 下的特征值恰为 $(\sigma_2^2+\sigma_3^2,\ \sigma_1^2+\sigma_3^2,\ \sigma_1^2+\sigma_2^2)$（代码已用 `assert_allclose(..., rtol=1e-11)` 直接校验）：

| 窗口 | 拟合帧范围 | 时间跨度 (s) | 路径长度 / 净位移 (m) | 直线度 | 估计系 XYZ 跨度 (m) | 奇异值 $\sigma_1,\sigma_2,\sigma_3$ (m) | $\sigma_2/\sigma_1$ | $\sigma_3/\sigma_1$ | 绕 $v_1$ Hessian ($\text{m}^2$) | 绕 $v_2 / v_3$ Hessian ($\text{m}^2$) | $\kappa_{\text{rot}}$ |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| **W50** | 1–50 | 4.995 | 5.100 / 4.978 | 0.9760 | [1.513, 4.641, 0.976] | [10.209, 0.753, 0.076] | **0.0738** | 0.0074 | **0.573** | 104.24 / 104.80 | **13.52** |
| **W100** | 1–100 | 9.991 | 10.381 / 10.165 | 0.9792 | [2.282, 9.683, 2.086] | [29.559, 1.525, 0.129] | **0.0516** | 0.0044 | **2.343** | 873.77 / 876.08 | **19.34** |
| **W150** | 1–150 | 14.987 | 15.734 / 15.446 | 0.9817 | [3.144, 14.780, 3.204] | [54.959, 1.828, 0.160] | **0.0333** | 0.0029 | **3.366** | 3020.55 / 3023.87 | **29.97** |

其中 $\kappa_{\text{rot}} = \sqrt{(\sigma_1^2+\sigma_2^2)/(\sigma_2^2+\sigma_3^2)}$（旋转信息矩阵平方根条件数）。

- **关键几何判断（勿仅凭 $\sigma_3$ 小推断退化）**：即使在理想二维平面轨迹上（$\sigma_3 = 0$），只要存在足够横向弯曲（$\sigma_2$ 与 $\sigma_1$ 同量级），绕 $v_1$ 的 Hessian 为 $\sigma_2^2 \gg 0$，绕 $v_2$ 为 $\sigma_1^2 \gg 0$，绕法向 $v_3$ 为 $\sigma_1^2+\sigma_2^2 \gg 0$，**三维无尺度刚体旋转 $\mathrm{SO}(3)$ 依然完全可辨识**（仅靠一个非共线平面即可确定全部 3 个旋转自由度）。真正削弱绕主方向 $v_1$ 旋转（roll/twist）可辨识性的条件是**近共线**：$\sigma_2/\sigma_1 \ll 1$ **且** $\sigma_3/\sigma_1 \ll 1$。
- **本实验窗口差异的直接实证**（见 JSON `pairwise_transform_differences`）：比较三套拟合旋转 $R_{\text{rel}} = Q_a^\top Q_b$ 并投影到前一个窗口的主轴 $v_1$：

| 窗口对比 | 总旋转差 (°) | 绕 $v_1$ 分量 (°) | 绕 $v_2$ 分量 (°) | 绕 $v_3$ 分量 (°) | $v_1$ 旋转能量占比 | 平移差范数 (mm) | 评价段质心位移差 (mm) | 评价段最大点位差 (mm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `W50 vs W100` | 0.0362 | -0.0295 | 0.0035 | 0.0207 | **66.34%** | 4.166 | 8.323 | 10.791 |
| `W50 vs W150` | 0.2371 | -0.2356 | -0.0014 | 0.0262 | **98.78%** | 7.434 | 11.147 | 14.475 |
| `W100 vs W150` | 0.2063 | -0.2054 | 0.0185 | 0.0050 | **99.13%** | 3.545 | 3.318 | 6.090 |

> 虽然随着窗口从 50 增至 150 帧，绝对 Hessian $\sigma_2^2+\sigma_3^2$ 从 `0.573` 增至 `3.366 m²`（增加了 5.87 倍），但因为该段轨迹高度近直线（直线度 `0.976` → `0.982`），$\sigma_1$ 增长更快，$\sigma_2/\sigma_1$ 反而从 `0.0738` 降至 `0.0333`，$\kappa_{\text{rot}}$ 从 `13.52` 升至 `29.97`。实测 `W50/W100` 与 `W150` 之间 **98.8%–99.1% 的旋转差异都集中在绕主运动轴 $v_1$ 的微弱扭转（约 `0.21°–0.24°`）上**。在当前评价段约 16 m 距离的杠杆效应下，仅 `0.2°` 的扭转即可造成厘米级侧向/垂向位移差（评价段最大点位差达 `14.5 mm`），相对于报告尺度 `1.5 mm` 已高达 ~10σ！

![图 1 对齐拟合窗口的轨迹几何分布与旋转可辨识性诊断](07_results/figures/fig01_trajectory_and_geometry.png)

### 3.3 统一评价段汇总指标（第 151–309 有效帧，`n=159`，雷达原点纯三维位置）

保持 IMU 至雷达杆臂 `t_IL`、右扰动约定及平移-姿态交叉项 $G = [R_{IL}^\top,\ [-R_{IL}^\top t_{IL}]_\times R_{IL}^\top]$，并已通过断言验证世界系与雷达机体系评分完全一致（$\le 10^{-10}$）。**不根据评价分数挑选“最好”的窗口**：

| 窗口 | 协方差倍数 | `n` | RMSE (cm) | 中位 / 最大误差 (cm) | 预测 RMS 尺度 $\sqrt{\operatorname{mean}[\operatorname{tr}(P)]}$ (cm) | NEES 均值 | NEES 中位数 | 膨胀因子 $k$ | 90% 命中 (覆盖率) | 平均 LogS (nats) | 拟合段内 RMSE (cm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **W50** | ×1 | 159 | 4.474 | 3.857 / 9.037 | 0.152 | 1843.26 | 1440.743 | 608.943 | 0/159 (0.00%) | 903.102 | 0.375 |
| **W100** | ×1 | 159 | 4.584 | 4.035 / 9.364 | 0.152 | 1875.02 | 1497.808 | 633.062 | 0/159 (0.00%) | 918.982 | 0.520 |
| **W150** | ×1 | 159 | 4.565 | 4.045 / 9.170 | 0.152 | 1828.30 | 1542.971 | 652.150 | 0/159 (0.00%) | 895.624 | 0.658 |
| **W50** | ×4 | 159 | 4.474 | 3.857 / 9.037 | 0.304 | 460.81 | 360.186 | 152.236 | 0/159 (0.00%) | 213.960 | 0.375 |
| **W100** | ×4 | 159 | 4.584 | 4.035 / 9.364 | 0.304 | 468.75 | 374.452 | 158.266 | 0/159 (0.00%) | 217.930 | 0.520 |
| **W150** | ×4 | 159 | 4.565 | 4.045 / 9.170 | 0.304 | 457.08 | 385.743 | 163.038 | 0/159 (0.00%) | 212.091 | 0.658 |

（注：三窗口评价段逐帧预测尺度 $\sqrt{\operatorname{tr}(P_i)}$ 中位数均为 `0.151 cm`，×4 后为 `0.301 cm`。三个冻结窗口下，**定性结论高度一致**：报告协方差均严重低估实际误差，$k \approx 609\text{–}652$，90% 覆盖率为 `0/159`；但**定量数值仍随窗口产生可见偏移**：NEES 中位数与 $k$ 相对变动约 `7.1%`，RMSE 变动约 `2.5%`，平均 LogS 在 W150 最低、W100 最高（差 `23.36 nats`）。有趣的现象是 W150 的中位 NEES 反而**高于** W50（`1542.97` vs `1440.74`），但其**平均 LogS 反而更低**（`895.62` vs `903.10 nats`），原因在于 W150 在 `t ≈ 2–4 s` 峰区（见图 2c）的极端误差更小、而均值型二次评分 LogS 对尾部大值敏感。）

![图 2 不同冻结对齐窗口在相同评价时间戳下的逐帧表现](07_results/figures/fig02_per_frame_error_nees_logs.png)

### 3.4 额外核查结果（`TASK_01.md` 第 4 条）

1. **离线协方差 ×4 缩放核查**（统一在 W50/W100/W150 的第 151–309 帧执行）：
   - 位置 RMSE 最大绝对变化：`0.0 m`（严格不变）
   - 预测 RMS 尺度 $\sqrt{\operatorname{mean}[\operatorname{tr}(P)]}$ 比值：`2.0`（严格 2 倍）
   - 逐帧 NEES 相对 $d/4$ 的最大绝对偏差：`0.0`（严格 1/4）
   - NEES 中位数比值与 $k$ 比值：`0.25`（严格 1/4）
   - 高斯 LogS 恒等式 $\mathrm{LogS}(4P)-\mathrm{LogS}(P) = \frac{1}{2}(-0.75 d + 3\ln 4)$ 最大绝对偏差：`4.547e-13 nats`
   - （平均 LogS 下降幅值：`W50: -689.142`，`W100: -701.052`，`W150: -683.533 nats`；由于原 $k > 600$，放大 4 倍后仍严重欠覆盖，90% 覆盖率仍为 `0.00%`。）
2. **与 `07_results/paired.json` 及 `paired.csv` 交叉验证**（独立函数运行 `fit_count=100, eval_start=100`，`n=209`）：
   - 全部标量指标（`rmse_m`、`predicted_rms_m`、`nees_median`、`k`、`coverage90`、`mean_LogS_nats`）、对齐矩阵 `R`、平移 `t_m` 最大绝对偏差均为 **`0.0`**。
   - 逐帧 CSV 数组（`stamp_s`、`sqrt_trace_P_m`、`err_m`、`nees`、`logS_nats`）最大绝对偏差均为 **`0.0`**。

![图 3 汇总指标对比、离线协方差 ×4 缩放核查与基线对齐口径对照](07_results/figures/fig03_summary_metrics_and_sensitivity.png)

---

## 4. 面向研究生的数学原理、代码实现与结果解释

### 4.1 每个评价指标的物理与统计意义

| 指标 | 数学公式（三维位置 $d=3$） | 代码实现位置 | 物理/统计意义与实测读数 |
|---|---|---|---|
| 位置 RMSE | $\sqrt{\frac{1}{n}\sum_{i=1}^n \|e_i\|_2^2}$ | [`score_fixture.py`](06_experiments/score_fixture.py) `metrics()` / `score()` | 实际三维欧氏位置误差的均方根，单位 `m`，只看均值精度、**完全不看协方差**。第 151–309 帧约 `4.474–4.584 cm`。 |
| 预测位置误差尺度 | 单帧 $\sqrt{\operatorname{tr}(P_i)}$；汇总 $\sqrt{\frac{1}{n}\sum_{i=1}^n \operatorname{tr}(P_i)}$ | [`alignment_windows.py`](alignment_windows.py) `evaluate_frozen_window()` | 三轴方差之和的平方根，等价于“预计三维欧氏误差的 RMS 尺度”。**切勿称为 90% 置信半径**（若协方差各向同性 $P=\sigma^2 I_3$，则 $\sqrt{\operatorname{tr}(P)}=\sqrt{3}\sigma$，而 90% 置信球半径为 $\sqrt{\chi_3^2(0.90)}\sigma = 2.500\sigma$，约为 $\sqrt{\operatorname{tr}(P)}$ 的 `1.44` 倍；各向异性时更是椭球而非球）。实测仅 `0.152 cm`，约比实际 RMSE 小 `30 倍`。 |
| NEES | $d_i = e_i^\top P_i^{-1} e_i$ | `sc.metrics()` | 按预测协方差各方向方差和相关性加权后的“无量纲平方误差”。若模型真值为 $e_i \sim \mathcal{N}(0, P_i)$，则 $d_i \sim \chi_3^2$，期望 `3.0`、中位数 $\chi_3^2(0.50)=2.366$。实测中位数 `1440.7–1543.0`，远高于 `2.366`。 |
| 协方差膨胀因子 $k$ | $k = \dfrac{\operatorname{median}(d_i)}{\chi_3^2(0.50)}$ | `sc.metrics()` | 诊断性标量：如果把所有帧的协方差同乘 $k$（即 $P_i \leftarrow k P_i$），则新的 NEES 中位数恰好等于理论值 `2.366`。它反映整体缩放失配量级，但**不代表误差一定服从高斯分布**。实测 $k \approx 609\text{–}652$（与全段对齐 `105` 差异显著）。 |
| 90% 覆盖率 | $\frac{1}{n}\sum_{i=1}^n \mathbb{I}[d_i \le \chi_3^2(0.90)]$ | `sc.metrics()` | 真实参考位置落入预测 90% 置信椭球（阈值 `6.251`）内的比例；校准理想值应接近 `90%`（注意时序自相关会降低有效独立样本数 $n_{\text{eff}}$，参考 `expected_report.json` 估计 309 帧的 $n_{\text{eff}}\approx 14.5$）。实测第 151–309 帧为 `0/159 (0.00%)`。 |
| 高斯负对数评分 LogS | $\frac{1}{2}\big(d_i + \ln\det P_i + 3\ln 2\pi\big)$ | `sc.metrics()` | 严格适当评分规则（strictly proper scoring rule，单位 `nats`，**越低越好**）。它同时惩罚“过度自信”（$d_i$ 爆炸）和“无脑吹大协方差”（$\ln\det P_i$ 增大），因此只有报告真实预测分布才能在期望上取最小值。实测 `895.6–919.0 nats`；协方差 ×4 后，$d_i$ 骤降远胜过 $\frac{3}{2}\ln 4 \approx 2.08\text{ nats}$ 的体积惩罚，故 LogS 暴跌约 `684–701 nats`。 |

> **右扰动协方差传播补充说明**：`est.smfeval` 记录 IMU 机体系右扰动 6×6 协方差 $P_{\text{IMU}}$，而参考轨迹 `ref.tum` 位于雷达原点。由 $p_{WL} = p_{WI} + R_{WI} t_{IL}$ 及小右扰动推得雷达机体系平移误差线性映射为 $G = [R_{IL}^\top,\ [-R_{IL}^\top t_{IL}]_\times R_{IL}^\top]$（即 $\operatorname{Ad}(T_{IL}^{-1})$ 的平移前三行），保留了杆臂（`8.6 cm`）及位置-姿态交叉协方差项，避免仅截取左上 3×3 块或忽略旋转杠杆误差。

### 4.2 为什么相同轨迹和相同协方差能得到不同评分？

本实验在同一条 `est.smfeval` 和同一组协方差 $P_i$ 上，仅仅改变**评价规则**，数值就剧烈变化：

1. **对齐窗口与是否使用未来帧（影响最大）**：在 `paired.json` 的完全相同 209 帧（101–309）上，前 100 帧冻结的 RMSE 为 `4.034 cm`、$k = 467.950$、`LogS = 724.022 nats`；而全段 309 帧对齐的 RMSE 骤降至 `1.655 cm`、$k = 119.960$、`LogS = 203.987 nats`（$k$ 相差 **3.9 倍**，LogS 相差 **520 nats**！）。
2. **冻结窗口几何长度（同一评价段 151–309 帧）**：W50/W100/W150 三组由于近直线运动绕主轴 $v_1$ 扭转了约 `0.04°–0.24°`，导致 $k$ 在 `608.9–652.2`、LogS 在 `895.6–919.0 nats` 之间变动。
3. **残差定义（纯位置 vs `SE(3)` 位姿对数平移分量）**：本片段估计姿态与参考姿态偏差较小，因此 `paired.json` 中纯位置与位姿对数仅相差 ~`0.3–1.8 nats`（$k$ 差 `0.27–0.68`）；但若大姿态偏差或使用无姿态真值平台（如占位四元数），位姿对数中的左雅可比逆 $J_l^{-1}(\delta\theta)$ 会污染平移评分。
4. **时间匹配方式**：`trajectory_check.json` 中线性插值（`linear_same_pairs`）比最近邻（`official_settings`）使 RMSE 从 `1.516` 降至 `1.467 cm`、`LogS` 从 `167.19` 降至 `152.56 nats`。
5. **外参方向**：误用逆外参（`inverse_extrinsic_sensitivity`）虽然 RMSE 几乎不变（`1.501` vs `1.516 cm`），却让 $k$ 从 `105.16` 飙升至 `184.81`、`LogS` 从 `167.19` 飙升至 `372.19 nats`（因为位置误差方向被错旋，撞进了原本更小的协方差主轴方向！）。
6. **协方差本身缩放**：`cov × 4` 不改变任何轨迹 RMSE（`4.474 cm`），却使 NEES/$k$ 精确缩小 4 倍、LogS 大幅降低约 `690 nats`。

### 4.3 为什么全轨迹对齐可能影响（系统性低估）不确定性评价？

全段对齐用包含评价段在内的全部 309 帧真值去最小化 $\sum \|y_i - (Q x_i + b)\|^2$，这等价于**用“未来答案”拟合了 6 个全局自由度**：
- 任何低频漂移、常数偏置、初始航向/横滚误差或线性趋势，在刚体拟合中都会被 $Q$ 和 $b$ 部分“吸收”并摊薄；
- 评价残差 $e_i$ 不再是样本外预测误差，而是样本内拟合残差——因此 `paired.json` 中全段对齐（309 帧）比前 100 帧冻结对齐（100 帧）在同一批 209 帧上把 RMSE 压低了 **59%**（`4.034 → 1.655 cm`），把 $k$ 压低了 **74%**（`467.95 → 119.96`）；
- **更隐蔽的风险**：这种“压低效应”对不同算法、不同点数配置并非等比例。漂移更平滑/线性的轨迹更容易被全段 6-DoF 对齐吸收，从而在不确定性排行榜上显得“更校准”。这与原论文 `arXiv:2609.25900` 强调的 `alignment_uncertain` 风险以及先验隔离对齐的动机一致。

### 4.4 为后续“激光点数量对照实验”制定公平的预注册评价规则

为避免后续比较不同点数量（如体素降采样 `0.5v / v / 2v` 或随机子采样 `25% / 50% / 100%`）时被评价口径污染，必须**预先固定（pre-register）**以下规则：

1. **开发集与测试集严格分离**：当前查看过的 Oxford Spires `2024-03-18-christ-church-03` 片段**永久视为开发/调试资料**；最终论文结论必须在预先指定、未调参的独立序列上报告。测试地点与评价窗口绝不能根据本片段结果“挑最好的”。
2. **统一物理参考点与协方差传播**：所有点数配置统一评到同一个物理点（如雷达原点 `lidar` 或全站仪棱镜 `prism`），使用完整右扰动伴随矩阵（含杆臂与位置-姿态交叉项），主表使用**纯三维欧氏位置残差（2D 实机为二维）**，避免引入 `SE(3)` 位姿对数耦合；原工具位姿对数仅作辅助对照。
3. **预先固定对齐时段与几何准入条件**：
   - 在运行实验前，根据真实轨迹几何（而非得分）固定一段**具足够转弯与横向激励**的起始对齐窗口（检查 $\sigma_2/\sigma_1$ 与 $\kappa_{\text{rot}}$，避免近直线弱可辨识段主导扭转）；
   - 一旦选定对齐时间戳区间，所有点数对照实验必须使用**完全相同的起止时间戳**拟合无尺度刚体变换并冻结；若比较不同算法各自对齐，仍须报告统一基准时段下的灵敏度检查。
4. **统一时间匹配与容差**：预先锁定同一匹配模式（如 `10 ms` 最近邻，并辅以 `interpolate_ref` / `5 ms` 敏感性核查）；针对**共同有效时间戳交集**评价所有对照配置，逐帧断言时间戳数组完全相等，丢弃帧数与 P95 时间差全量公开。
5. **统一冻结评价窗口与防挑参**：在对齐窗之后留出足够长度的样本外评价段，对各配置报告完全相同的指标集（RMSE、预测 RMS 尺度 $\sqrt{\operatorname{mean}[\operatorname{tr}(P)]}$、NEES 中位数、$k$、90% 覆盖率、平均 LogS 及考虑自相关的区间估计），严禁事后挑选对某个点数量配置有利的对齐窗口。
6. **校准比较必须分离“离线缩放”与“动态预测”**：若要比较不同校准方法，全局缩放因子 $k_{\text{dev}}$ 必须在开发段或交叉验证折上冻结，再到评价段测试。

### 4.5 当前实验能够证明什么，还有哪些问题无法证明？

| 分类 | 内容 |
|---|---|
| **本实验已证明（实测事实）** | 1. 在当前云端 Ubuntu 24.04 + `.venv`（Python 3.12.16, NumPy 2.6.0, SciPy 1.18.1）环境下，完整复现了 `run01.py` 与 `score_fixture.py` 回归基线（`01_BASELINE_OK`，误差 ≤ `5.5e-09`）。<br>2. 在同一条 30.873 s / 31.978 m 轨迹和完全相同的协方差下，对齐策略（全段 vs 前 100 帧冻结）使 `k` 相差 3.9 倍、`LogS` 相差 520 nats；W50/W100/W150 三个冻结窗口均在近直线段上出现绕主轴 $v_1$ 扭转差异（`W50/W100 vs W150` 中 98.8%–99.1% 的旋转差异绕 $v_1$），使评价段指标仍有约 7.1%（$k$）波动。<br>3. 无论采用哪种窗口、纯位置还是位姿对数、最近邻还是线性插值、乃至协方差离线 ×4，该保存片段均表现出严重过度自信（第 151–309 帧 $k\approx 609\text{–}652$，覆盖率 0%）。<br>4. 新增脚本 `alignment_windows.py` 通过了协方差 ×4 数学不变性检验及与 `paired.json`/`paired.csv` 的零误差（`0.0`）交叉验证。 |
| **本实验无法证明（禁止越界推断）** | 1. **无法证明过度自信的物理成因**：本包不含原始点云、地图或 IMU，不能将误差归因于“地图误差”、“观测相关性”、“激光点数过多”或滤波器某一行代码。<br>2. **无法代表重跑 FAST-LIO2**：本实验是已有输出文件的离线评分，不是传感器回放或算法复现实验。<br>3. **无法推广至全序列、其他数据集或二维实机**：样本仅 309 个有效帧（约 31 秒，且参考报告估计有效独立样本数 $n_{\text{eff}} \approx 14.5$），覆盖范围极短且呈近直线运动。<br>4. **无法评估绝对姿态不确定性与闭环/长航时漂移**，也无法检验协方差校准方法有效性。 |

---

## 5. 下一阶段运行 FAST-LIO2 尚缺少的条件

根据本轮环境审计与科研目标，若进入第二阶段（在云端实际编译运行 FAST-LIO2 并开展点数量对照与来源记录实验），仍缺少以下最低条件：

1. **ROS 1 / ROS Noetic 运行环境（本地未安装）**：需通过 Docker 拉取/构建包含 ROS Noetic、catkin、Eigen3、PCL、yaml-cpp、Livox SDK（如需要）及 `cv_bridge` 等依赖的镜像；同时需实测解决或绕开 `https://packages.ros.org/ros/ubuntu/` 的 TLS 证书不匹配问题（`curl rc=60`，或改用可验证的镜像/HTTP）。
2. **锁定版本的 FAST-LIO2 源码与 `/Belief` 协方差导出补丁**：如 V4 规划所列的锁定 commit（`FAST_LIO` + 机体系右扰动 6×6 协方差发布与 `bag_to_square` 转换脚本，确保与本轮 `SQUARE/0.4` 约定一致）。
3. **原始传感器数据包（rosbag）、标定与完整真值**：需明确可下载或挂载的至少 1 条开发序列与后续未见测试序列（含 LiDAR 点云与 IMU 话题、逐点时间戳约定核查、IMU-LiDAR 与 LiDAR-GT 外参、高精度参考真值），并先验证云端下载带宽、稳定性与 84.84 GiB 可用磁盘是否满足（单个原始包可能达数 GB 至十余 GB）。
4. **无头确定性离线回放与资源压测方案**：当前环境 4 vCPU、15 GiB RAM、无 GPU、无用户交互 RViz。需确认以关闭 RViz 的无头模式回放，并用实测记录单帧耗时与 CPU/内存峰值，确认 `rosbag play` 不会因实时丢帧破坏可复现性（必要时采用离线读包或降速回放）。
5. **二维真实移动机器人条件清单（后续阶段）**：传感器型号/话题、定位后端、是否输出有效 `pose.covariance` 及真值来源仍待核实。

---

## 6. 本阶段交付文件索引

- 新增源代码：[`alignment_windows.py`](alignment_windows.py)
- 依赖冻结文件：[`07_results/requirements_frozen.txt`](07_results/requirements_frozen.txt)
- 环境与执行日志：[`07_results/environment_audit.json`](07_results/environment_audit.json)、[`07_results/logs/environment_audit.log`](07_results/logs/environment_audit.log)、[`07_results/logs/environment_bare_python.json`](07_results/logs/environment_bare_python.json)、[`07_results/logs/run01_first_attempt.log`](07_results/logs/run01_first_attempt.log)、[`07_results/logs/pip_install.log`](07_results/logs/pip_install.log)、[`07_results/logs/run01_success.log`](07_results/logs/run01_success.log)、[`07_results/logs/alignment_windows_first_attempt.log`](07_results/logs/alignment_windows_first_attempt.log)、[`07_results/logs/alignment_windows.log`](07_results/logs/alignment_windows.log)、[`07_results/logs/commands_executed.txt`](07_results/logs/commands_executed.txt)
- 原始实验数据（JSON/CSV）：[`07_results/environment.json`](07_results/environment.json)、[`07_results/trajectory_check.json`](07_results/trajectory_check.json)、[`07_results/trajectory_poses.csv`](07_results/trajectory_poses.csv)、[`07_results/paired.json`](07_results/paired.json)、[`07_results/paired.csv`](07_results/paired.csv)、[`07_results/alignment_windows_summary.json`](07_results/alignment_windows_summary.json)、[`07_results/alignment_windows_summary.csv`](07_results/alignment_windows_summary.csv)、[`07_results/alignment_windows_per_frame.csv`](07_results/alignment_windows_per_frame.csv)
- 实验图表（PNG 300 DPI + 矢量 PDF）：
  - `07_results/figures/fig01_trajectory_and_geometry.{png,pdf}`
  - `07_results/figures/fig02_per_frame_error_nees_logs.{png,pdf}`
  - `07_results/figures/fig03_summary_metrics_and_sensitivity.{png,pdf}`
- 报告与摘要：[`STAGE01_EXPERIMENT_REPORT.md`](STAGE01_EXPERIMENT_REPORT.md)（本文）、[`STAGE01_ONE_PAGE_SUMMARY.md`](STAGE01_ONE_PAGE_SUMMARY.md)
- 交付压缩包：`dist/stage01_alignment_deliverables.zip`（仅含本轮新增脚本、说明、日志、结果与图表，不含 `.venv/`、缓存或原始输入目录）
