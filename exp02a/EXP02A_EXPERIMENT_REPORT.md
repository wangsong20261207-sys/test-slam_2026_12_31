# exp02a 实验报告：FAST-LIO2 Docker 编译、合成点云运行与协方差导出审核

> **阶段完成状态严格区分表（禁止混淆）**
>
> | 验证层级 | 状态 | 证据说明 |
> |---|---|---|
> | **宿主机与 Docker 环境检测** | **已完成** | Ubuntu 24.04.5 LTS，4 vCPU，15 GiB RAM，无原生 `/opt/ros`，Docker `29.10.0` 可用（[`results/environment_audit.json`](results/environment_audit.json)） |
> | **锁定版 FAST-LIO2 真实编译** | **已完成** | 在隔离 Docker 镜像 `slam-exp02a:local` 内应用 `belief-publisher.patch` 并完成 `catkin_make -j1` 编译（`REPLAY_BUILD_OK`，`ldd` 零缺失库） |
> | **合成点云真实节点运行（48 帧）** | **已完成** | 在 `--network none` 隔离容器内以本机回环 ROS Master 实际运行 `fastlio_mapping`，输出 45 帧连续位姿与 `/Belief`、`/Odometry` 协方差（`02_SYNTHETIC_SMOKE_OK`、`EXP02A_OK smoke`） |
> | **Python 纯矩阵坐标转换单元测试** | **已完成** | 宿主机（NumPy 2.6.0）与容器（NumPy 1.17.4）均通过 `check_basis.py`（`BASIS_CHECK_OK`，最大误差 `4.337e-19`） |
> | **真实数据集（Oxford Spires rosbag）回放** | **未执行** | 本轮严禁下载完整数据集；仅提供下阶段准备清单（见 §5） |
> | **滤波器修改 / 点数扫参 / 两级 GLS / SKF** | **未执行** | 按任务约束本轮不改滤波核心公式、不做点数扫参、不写 V5 规划 |

---

## 1. 任务一：环境复核、Docker 构建与首次失败修复

### 1.1 宿主机与文件校验

- **工作目录**：`/home/antigravity/exp02a_work`（独立于 Git 仓库、无空格路径）
- **输入完整性**：`sha256sum -c --quiet SHA256SUMS` 校验 **64/64 全部 `OK`**（实验完成后再次复核 64/64 未改）。
- **宿主机复核**（[`results/environment_audit.json`](results/environment_audit.json)）：
  - OS：Ubuntu 24.04.5 LTS（内核 `6.18.65`，`x86_64`）
  - CPU / 内存 / 磁盘：4 vCPU，15 GiB RAM（8.0 GiB Swap），`84.43 GiB / 97.87 GiB` 可用磁盘
  - 原生 ROS：`/opt/ros` 不存在，无 ROS Noetic / catkin
  - Docker：CLI 与 Server 均为 `29.10.0`，存储驱动 `overlayfs`，`cgroup` 为 `systemd v2`，初始本地镜像为 0

### 1.2 Docker 镜像拉取、首次 `probe` 失败与依赖补全

- **首次 `probe`**（保留于 [`logs/probe_first_failure/`](logs/probe_first_failure/)）：
  - 命令：`bash run02a.sh probe`
  - 自动拉取官方镜像：`osrf/ros:noetic-desktop-full-focal`（Digest: `sha256:f138c82f326f179e8510eb03f40ee7ccaf16538e5577ab8550af74c4e12616de`）
  - 结果：**`ExitCode=21`**（`OOMKilled=false`），报错：`MISSING_TOOL git`（`run02.sh` 的 `for cmd in git catkin_make cmake g++ rospack` 检测失败）。
- **构建隔离镜像**（严格按 `TASK_02A.md` 第 3 步使用空上下文与原始 [`patches/Dockerfile.more`](patches/Dockerfile.more)，**未关闭 TLS 或 GPG 签名验证**）：
  - 命令：`docker build -t slam-exp02a:local - < Dockerfile.more`（完整日志见 [`logs/docker_build_attempt1.log`](logs/docker_build_attempt1.log)）
  - 实际变动：所有 `ros-noetic-*` 与 C++ 开发依赖在基础镜像中均已是最新，apt 仅通过官方签名源新装了 `git`（`1:2.25.1-1ubuntu3.14`）、`git-man` 与 `liberror-perl`（共 5.5 MB），构建 **`EXIT_CODE=0`**。
  - **最终镜像标识**：`slam-exp02a:local`（`sha256:052104b0d49a9dd8cca46b912530df2598b3821405ed8d71d54d88947aa526af`，`linux/amd64`）。
- **二次 `probe`**（[`logs/probe_success/`](logs/probe_success/)）：
  - 命令：`EXP02_IMAGE=slam-exp02a:local bash run02a.sh probe`
  - 结果：**`ExitCode=0`**、`OOMKilled=false`，输出 `ROS_PROBE_OK`、`BASIS_CHECK_OK`（容器内 NumPy `1.17.4`）、`EXP02A_OK probe`。

### 1.3 首次 `smoke` 失败定位与最小非侵入修复

- **首次 `smoke`**（保留于 [`logs/smoke_first_failure/`](logs/smoke_first_failure/)）：
  - 编译阶段**一次通过**：成功应用 `belief-publisher.patch`，串行 `catkin_make -j1` 编译 `livox_ros_driver` 消息与 `FAST_LIO` 可执行文件，`replay_ldd.txt` 零 `not found`，输出 `REPLAY_BUILD_OK`。
  - 运行测试阶段在 `06_experiments/ros_static.py` 第 54 行触发 `AssertionError`（`assert code == 1 and pid == os.getpid()`），容器 **`ExitCode=1`**。
- **根因诊断**（在 `slam-exp02a:local` 内执行 `--network none` 只读排查）：
  - `rospy.msproxy.MasterProxy` 在发起 XML-RPC 调用时会自动前置 `caller_id`。
  - 原 `ros_static.py:53` 调用 `rospy.get_master().getPid(rospy.get_name())` 重复传入了 `caller_id`（参数个数变为 2），导致 `rosmaster` 返回 `[-1, 'Error: bad call arity', -1]`。
  - 改为 `rospy.get_master().getPid()` 后，实测返回 `[1, '', <pid>]`，与 `os.getpid()` 完全一致。
- **最小修复方式**（不修改任何原始校验文件、不削弱断言）：
  - 补丁 [`patches/ros_static.py.patch`](patches/ros_static.py.patch)（仅改 1 行）。
  - 暂存运行器 [`patches/run02a_patched.sh`](patches/run02a_patched.sh) 与差异 [`patches/run02a.sh.patch`](patches/run02a.sh.patch)：仅在 `$stage` 副本上通过 `git apply` 应用该补丁，只更新 `$stage/SHA256SUMS` 中 `ros_static.py` 这一行的哈希（旧：`caf4396e...`，新：`c94bc584...`），并重新执行 `sha256sum --check`。
- **二次 `smoke`**（[`logs/smoke_success/`](logs/smoke_success/)）：
  - 命令：`EXP02_IMAGE=slam-exp02a:local bash run02a_patched.sh smoke`
  - 结果：**`ExitCode=0`**、`OOMKilled=false`，日志同时含 `ROS_PROBE_OK`、`BASIS_CHECK_OK`、`REPLAY_BUILD_OK`、`02_SYNTHETIC_SMOKE_OK`、`EXP02A_OK smoke`。
  - **关键构建产物 SHA-256**：
    - `fastlio_mapping`：`c318cabed090c574f6b4f9f15349c94ae2d1053deb9fb67335ae268bdd266852`
    - `belief-publisher.patch`：`0649e43a74fba4ce6d08a480f63c24ae7891d8bf5625fd518df0fd04f0cd1375`
    - 应用补丁后的 `src/FAST_LIO/src/laserMapping.cpp`：`c9721acc50c0dd7d5586f318f8e53b20f4e1dfcb6b37c38bf29e26fc482f6d05`
  - 编译警告：仅见 PCL 1.10 对 `uint16_t` 的弃用提示（`-Wdeprecated-declarations`），零错误，零缺失动态库（[`logs/smoke_success/replay_ldd.txt`](logs/smoke_success/replay_ldd.txt)）。

---

## 2. 任务二：真实 FAST-LIO2 合成三平面运行验证

使用固定参数（种子 `301`、抽样步长 `stride=4`、名义输入 `300` 点/帧、共享噪声 `tau=0 mm`、独立高斯噪声 `σ = √0.001 ≈ 31.623 mm`、静止三平面 `x=4, y=-4, z=3 m`、外参单位阵、`extrinsic_est_en=false`），逐帧数据见 [`results/static/s301_stride4_common0.csv`](results/static/s301_stride4_common0.csv)，独立审计汇总见 [`results/exp02a_audit_summary.json`](results/exp02a_audit_summary.json)：

| 检查项 | 实测结果 | 结论 |
|---|---|---|
| 1. 初始化是否成功 | 节点日志 [`s301_stride4_common0.log`](results/static/s301_stride4_common0.log) 明确记录 `IMU Initial Done` | **通过** |
| 2. 建图与状态更新是否正常 | `ikdtree.Build` 成功建图；全过程 `No Effective Points` 出现 **0 次**，更新连续运行 | **通过** |
| 3. 连续输出与丢帧情况 | 发送 **48 帧**，输出 **45 帧**；前 3 帧按初始化机制跳过（见下），**中段丢帧 0，尾部缺失 0** | **通过** |
| 4. 位姿与协方差时间戳一致 | `/Belief` 与 `/Odometry` 时间戳集合**逐纳秒完全一致**（`1000395000000 ns` → `1004795000000 ns`） | **通过** |
| 5. 协方差有限性、对称性、正定性 | 全 45 帧均有限；**未 symmetrize 的原始 6×6 与 3×3 位置块均通过 Cholesky 正定分解**；6×6 最大非对称度 `1.110e-16`（特征值 `[2.109e-06, 1.284e-05]`），3×3 位置块最大非对称度 `5.935e-18`（特征值 `[4.505e-06, 1.270e-05]`） | **通过** |
| 6. 48 帧输入产出帧数与跳过原因 | 45 帧有效；跳过前 3 帧对应源码逻辑：<br>① 帧 0（`1000.095 s`）：`flg_first_scan` 记录 `first_lidar_time` 并 `continue`（`laserMapping.cpp:871–877`）；<br>② 帧 1（`1000.195 s`）：`IMU_init` 累计 20 条 IMU 达到 `> MAX_INI_COUNT (10)` 后输出 `IMU Initial Done` 并提前返回，致 `feats_undistort` 为空并打印 1 次 `No point, skip this scan!`（`IMU_Processing.hpp:366–379`、`laserMapping.cpp:892–896`）；<br>③ 帧 2（`1000.295 s`）：`ikdtree.Root_Node == nullptr` 建初始地图后 `continue`（`laserMapping.cpp:909–922`） | **符合设计**（未伪造 48 条） |
| 7. 异常退出 / 时间戳倒退 | 帧间 `dt` 最小/最大/均值**全部严格等于 `100,000,000 ns`（`100 ms`，误差 `0 ns`）**，严格递增无倒退；节点在测试结束收到 `ros_static.py` 发送的 `SIGINT`（日志 `catch sig 2`），正常结束重建线程（`Rebuild thread terminated normally`），返回 **`exit_code=0`**（**非自发崩溃**） | **通过** |

**静止原点位置误差与报告尺度观察（仅限合成基线）**：
- 全 45 帧：位置 RMSE `14.046 mm`，最大误差 `17.981 mm`，预测 RMS $\sqrt{\operatorname{mean}[\operatorname{tr}(P_{\text{pos}})]} = 4.159\text{ mm}$；单帧 $\sqrt{\operatorname{tr}(P_{\text{pos}})}$ 范围 `3.933–5.613 mm`（首帧 `5.553 mm`，末帧 `3.945 mm`）。
- 末 30 帧：位置 RMSE `14.391 mm` vs 预测 RMS `3.982 mm`（比值 `3.614×`）。注意这是**无共享噪声（`tau=0`）合成静止测试**下的观测现象（可能受初始点云地图离散误差/初始化偏差影响），本轮**不将其外推或归因于真实数据过度自信的唯一原因**。

---

## 3. 任务三：协方差导出与坐标系转换深度审核

### 3.1 `laserMapping.cpp` 原版 `/Odometry` 一帧滞后与块交换实证

审查上游 `upstream/src/FAST_LIO/src/laserMapping.cpp` 与补丁 `belief-publisher.patch`：

- `publish_odometry()`（上游 L589–606 / 补丁后 L590–618）：
  1. 先调用 `set_posestamp(odomAftMapped.pose)` 写入当前帧位姿；
  2. **紧接着在 L595（补丁后 L596）就执行 `pubOdomAftMapped.publish(odomAftMapped)`**——此时 `odomAftMapped.pose.covariance` **尚未填入当前帧协方差**，仍是上一帧的残留值（第 1 次发布时为全零！）；
  3. 之后才在 L596（补丁后 L597）调用 `auto P = kf.get_P()`，并用 `k = i < 3 ? i + 3 : i - 3` 将 `[pos, rot]`（索引 `0..2, 3..5`）交换为 ROS `nav_msgs/Odometry` 的 `[rot, pos]` 顺序写入 `odomAftMapped.pose.covariance`（为下一帧留下了滞后数据）；
  4. 补丁新增的 `/Belief`（补丁后 L611–618）在 `kf.get_P()` **之后**直接按原 `[pos, rot]` 顺序拷贝 `P(i, j)` 并立即发布，因此**无一帧滞后**。

**45 帧实测逐元素验证结果**（见 [`results/exp02a_audit_summary.json`](results/exp02a_audit_summary.json)）：
- **第 0 帧（首帧）**：`max|odom[0]| = 0.0`（全 36 个元素严格为 0），而同期 `trace(belief[0].P_pos) = 3.083e-05 m²`（`5.553 mm`）。
- **第 1–44 帧（全部 44 对）**：设 `perm = [3, 4, 5, 0, 1, 2]`（即 `rot` ↔ `pos` 块交换），实测
  $$\max_{t=1\dots 44}\ \big\|\text{odom}[t] - \text{belief}[t-1]_{\text{perm},\text{perm}}\big\|_\infty = \mathbf{0.0}$$
  **逐位完全相等（44/44 帧，含全部非对角交叉块）**；同时验证了四个 `3×3` 子块交换关系（`odom[:3,:3]==prev_belief[3:,3:]`、`odom[3:,3:]==prev_belief[:3,:3]`、`odom[:3,3:]==prev_belief[3:,:3]`、`odom[3:,:3]==prev_belief[:3,3:]`）。
- **与当前帧对比**：全部 44/44 帧均有 $\text{odom}[t] \neq \text{belief}[t]_{\text{perm},\text{perm}}$（单帧最大差异范围 `2.565e-07` 至 `4.029e-06`，中位数 `5.664e-07`）。

> **重要归因边界**：`/Odometry` 的一帧滞后 Bug **仅存在于原版 `/Odometry` 话题**；而 `exp01` 使用的 `est.smfeval` 来自 `/Belief` → `bag_to_square.py` 链路（无此滞后）。因此**绝不能用原版 `/Odometry` 滞后 Bug 来解释 `exp01` 中发现的过度自信现象**。

### 3.2 `/Belief` 原生协方差到 `SQUARE/0.4` 机体系右扰动的转换审核

- **原生约定**（`use-ikfom.hpp` L12–21 与 `Belief.msg`）：状态前两块为 `pos`（索引 `0..2`，世界系加性误差 $\delta p^W = p^W - \hat{p}^W$）与 `rot`（索引 `3..5`，右扰动 $\delta\theta^I$，满足 $R_{WI} = \hat{R}_{WI}\exp([\delta\theta^I]_\times)$）。
- **转换矩阵推导**（`bag_to_square.py::native_to_right_perturbation`）：要将位置误差表达到 IMU 机体系，有 $\delta p^I = \hat{R}_{WI}^\top \delta p^W$，而旋转扰动已为右扰动不变。因此整体 6×6 切空间雅可比为：
  $$J = \begin{bmatrix} \hat{R}_{WI}^\top & 0 \\ 0 & I_3 \end{bmatrix}, \qquad P_{\text{SQUARE}} = J P_{\text{native}} J^\top = \begin{bmatrix} \hat{R}_{WI}^\top P_{pp} \hat{R}_{WI} & \hat{R}_{WI}^\top P_{pr} \\ P_{rp} \hat{R}_{WI} & P_{rr} \end{bmatrix}$$
- **交叉协方差处理**：注意位置-旋转交叉块 $P_{pr}$ **必须左乘 $\hat{R}_{WI}^\top$**（对称块 $P_{rp}$ 右乘 $\hat{R}_{WI}$），不能原样拷贝；旋转块 $P_{rr}$ 保持不变。
- **`check_basis.py` 与真实 smoke 帧数值核查**（`converter_sha256 = 35243146...`，yaw `+90°` 即机体系 x 对齐世界系 y、机体系 y 对齐世界系 -x）：
  - **合成带交叉项矩阵**（容器 NumPy `1.17.4` 与宿主机 `2.6.0`）：与显式 $J P J^\top$ 最大误差均为 **`4.337e-19`**，逆转换误差 **`8.674e-19`**；位置块最大变化 **`9.440e-04`**，**交叉块 $P_{pr}$ 最大变化 `4.500e-04`**（确实按位置侧旋转！例如原 `P_pr[1,0]=+4.5e-4` 变为 `P'_pr[0,0]=+4.5e-4`，原 `P_pr[0,1]=-6e-5` 变为 `P'_pr[1,1]=+6e-5`），旋转块变化 **`0.0`**。
  - **真实 smoke `/Belief` 首帧与末帧**（测试 yaw `+90°`）：迹严格守恒（`3.083e-05` / `1.557e-05 m²`），位置块最大变化 `5.380e-07` / `9.379e-08`，交叉块最大变化 `1.546e-06` / `5.421e-07`，旋转块变化 `0.0`，Cholesky 均正定，逆转换误差 `6.776e-21` / `3.388e-21`。
- **无重复旋转确认**：`bag_to_square.py` 仅将世界系位置协方差旋至 IMU 机体系**一次**（写入 `SQUARE/0.4`）；下游 `exp01` 的 `score_fixture.py` / `alignment_windows.py` 仅左乘静态外参伴随矩阵 $G = [R_{IL}^\top,\ [-R_{IL}^\top t_{IL}]_\times R_{IL}^\top]$ 将 IMU 机体系传播至雷达原点（含杆臂与位置-姿态交叉项），**未再次乘以 $R_{WI}^\top$**。真实数据（如 Oxford Spires）评估雷达原点真值时，必须保持这一杆臂传播。

---

## 4. 任务四：下阶段非侵入遥测记录点设计（本轮未修改滤波算法）

行号同时标注**上游原始版**与**应用 `belief-publisher.patch` 后版**（`laserMapping.cpp` 偏移 `+1` / `+15`）：

| 编号 | 需记录统计量 | 源码文件、位置与变量名 | 最小修改方案与防重复计数规则 |
|---:|---|---|---|
| 1 | 原始扫描点数 | `preprocess.cpp`：`avia_handler` L98 (`plsize = msg->point_num`)、`oust64_handler` L196 / `velodyne_handler` L292 (`plsize = pl_orig.size()`)；或在 `laserMapping.cpp` `livox_pcl_cbk` L302 / `standard_pcl_cbk` L279 | 随点云进入回调时记录 `raw_scan_points = msg->point_num`（CustomMsg）或 `msg->width * msg->height`（PointCloud2），并与 `time_buffer` 同步入队，避免异步回调覆盖导致错帧 |
| 2 | 降采样后的扫描点数 | `laserMapping.cpp` L905–907（补丁后 L920–922）：`feats_down_size = feats_down_body->points.size()` | 在 `downSizeFilterSurf.filter(*feats_down_body)` 之后立即读取 `feats_down_size`；同时可附记预处理后去畸变点数 `feats_undistort->points.size()` |
| 3 | **最终有效匹配点数** | `esekfom.hpp::update_iterated_dyn_share_modified` L1650：`dof_Measurement = h_x_.rows()`（与 `laserMapping.cpp` `h_share_model` L695–705 中的 `effct_feat_num` 一致） | **严禁在 `h_share_model()` 中累加 `effct_feat_num`！**因 IESKF 在 `for (int i=-1; i<maximum_iter; i++)`（L1633）内会多次调用 `h_dyn_share`。应在 **L1834（`if(t > 1 || i == maximum_iter - 1)` 最终返回前）** 覆写记录当次最后一次成功更新的 `final_eff_pts = dof_Measurement`（与 `final_res_mean = res_mean_last`），且在每次 `update` 开始前清零 |
| 4 | IESKF 实际迭代次数与退出原因 | `esekfom.hpp` L1633（循环变量 `i` 从 `-1` 到 `maximum_iter-1`）、L1638–1641（`!dyn_share.valid` 跳过）、L1827–1834（收敛计数 `t > 1` 或达到 `maximum_iter - 1`） | 通过新增输出结构体/引用参数返回：`total_loop_calls = i + 2`（含 `-1`）、`valid_update_steps`（实际执行更新的次数）、`converged = (t > 1)`；若循环结束仍未进入 L1834 分支，则标记 `update_failed = true` |
| 5 | 更新前后位置协方差 | 更新前：`esekfom.hpp` L1626 `P_propagated.block<3,3>(0,0)`（或在 `laserMapping.cpp` L959 调用前读 `kf.get_P().block<3,3>(0,0)`）；更新后：`laserMapping.cpp` L975 之后（`publish_odometry` 内 `kf.get_P().block<3,3>(0,0)`） | 每帧各保存 1 份上/下三角或全 3×3（`double`），同时检查 `allFinite()` 与最小特征值；切勿与迭代内部临时被 `A_matrix` 变换过的 `P_` 混淆 |
| 6 | 单帧处理耗时 | `laserMapping.cpp` L886 `t0`、L906 `t1`（IMU+FOV+降采样）、L958 `t_update_start`、L969 `t_update_end`（补丁后 L973/L984，IESKF 耗时）、L977 `t5`（补丁后 L992，含 `map_incremental`） | 按帧独立记录 `dt_total_ms = (t5 - t0)*1e3`、`dt_icp_ms = (t_update_end - t_update_start)*1e3`、`dt_solve_H_ms = solve_H_time*1e3`、`dt_map_inc_ms = (t5 - t3)*1e3`（不依赖默认关闭的 `runtime_pos_log`） |
| 7 | 扫描结束时间戳 | `laserMapping.cpp` `sync_packages()` L383/388/393/397/399：`Measures.lidar_end_time` / 全局 `lidar_end_time` | 与 `/Belief` 的 `header.stamp` 同源，直接记录为 `int64` 纳秒或 `%.9f` 秒，并同时记录 `Measures.lidar_beg_time` 以便排查点云时间戳偏移 |
| 8 | 丢帧与更新失败状态 | `laserMapping.cpp`：① 回调回退清空 `standard_pcl_cbk` L284–288 / `livox_pcl_cbk` L307–311 / `imu_cbk` L353–357；② `flg_first_scan` L871；③ `feats_undistort->empty()` L892；④ `ikdtree.Root_Node==nullptr` L909；⑤ `feats_down_size < 5` L929；⑥ `h_share_model` `effct_feat_num < 1` L708（补丁后 L719）；⑦ `esekfom.hpp` 全程 `!dyn_share.valid` 未更新退出 L1930 | 枚举状态码 `frame_status`（如 `OK`, `INIT_FIRST_SCAN`, `INIT_IMU`, `INIT_MAP`, `SKIP_EMPTY_UNDISTORT`, `SKIP_FEW_DOWNSAMPLED`, `FAIL_NO_EFFECTIVE_PTS`, `FAIL_NO_VALID_ITER`）并累计回调回退计数 `lidar_loopback_cnt` / `imu_loopback_cnt`；所有非 `OK` 帧均写一行 CSV，杜绝静默丢帧 |

---

## 5. 任务五：下一阶段使用 Oxford Spires 原始数据准备清单

在启动预实验一（真实数据默认回放）前，必须逐项核实：

1. **序列选择与开发/测试隔离**：先选 1 条已标记为开发资料的序列（如 `2024-03-18-christ-church-03`）跑通全链路与遥测校验；最终论文结论与点数对照必须预注册并留出未见测试序列，不得按得分选路。
2. **话题名、消息格式与逐点时间戳核查**：核实 LiDAR 话题（`PointCloud2`，Ouster/Hesai 类型）、IMU 话题及频率；检查点云逐点时间字段是相对**扫描始**还是**扫描末**（避免整帧时间偏移约 100 ms）；检查 `preprocess/lidar_type`、`scan_line`、`blind`、`timestamp_unit`。
3. **外参方向强制核对**（源自 `upstream/smfeval/exporters/fast_lio2/VALIDATION.md` 警示）：FAST-LIO 配置中的 `extrinsic_R/T` 实际将**IMU 坐标转为 LiDAR 坐标**，而 `smfeval` `--body-frame-transform` 需要 **LiDAR 在 IMU 系下的位姿（即其逆）**；回放前必须做已知点单向投影校验。
4. **遥测与导出验证**：在隔离分支应用 §4 的非侵入遥测补丁与 `belief-publisher.patch`，确认 `/Belief` 写出的 `SQUARE/0.4`（`bag_to_square.py`）与遥测 CSV 逐时间戳 1-to-1 对齐，并再次确认无重复旋转、无 1 帧滞后。
5. **确定性无头回放与资源预估**：当前云端为 4 vCPU、15 GiB RAM、`84.43 GiB` 可用磁盘、无交互 RViz。需提前测算单条 Oxford Spires rosbag 体积与下载带宽/稳定性，关闭 RViz，采用低速或离线读包保证无实时丢帧。
6. **预注册评价规则（继承 `exp01` 结论）**：预先固定具备足够转弯激励的对齐窗口（检查 `σ₂/σ₁` 与 `κ_rot`）、统一物理参考点（LiDAR 原点）、统一时间匹配容差（如 `10 ms` 与 `5 ms`/`interpolate_ref` 对照）及共同有效时间戳交集上的冻结样本外评价段。

---

## 6. 交付文件索引（`exp02a` 分支，独立于 `exp01`）

- 审计脚本：[`audit_exp02a_outputs.py`](audit_exp02a_outputs.py)
- 补丁与构建脚本：[`patches/Dockerfile.more`](patches/Dockerfile.more)、[`patches/ros_static.py.patch`](patches/ros_static.py.patch)、[`patches/run02a.sh.patch`](patches/run02a.sh.patch)、[`patches/run02a_patched.sh`](patches/run02a_patched.sh)
- 结果数据（JSON/CSV）：[`results/environment_audit.json`](results/environment_audit.json)、[`results/basis_check.json`](results/basis_check.json)、[`results/exp02a_audit_summary.json`](results/exp02a_audit_summary.json)、[`results/static/s301_stride4_common0.csv`](results/static/s301_stride4_common0.csv)、[`results/static/s301_stride4_common0.json`](results/static/s301_stride4_common0.json)、[`results/static/s301_stride4_common0.log`](results/static/s301_stride4_common0.log)
- 完整日志（含首次失败与成功证据）：`logs/commands_executed.txt`、`logs/environment_audit.log`、`logs/host_check_basis.log`、`logs/docker_build_attempt1.log`、`logs/probe_first_failure/`、`logs/probe_success/`、`logs/smoke_first_failure/`、`logs/smoke_success/`（含 `replay_ldd.txt`）
- 报告与一页摘要：[`EXP02A_EXPERIMENT_REPORT.md`](EXP02A_EXPERIMENT_REPORT.md)、[`EXP02A_ONE_PAGE_SUMMARY.md`](EXP02A_ONE_PAGE_SUMMARY.md)
- 可下载压缩包：`dist/exp02a_deliverables.zip`（排除 `input/`、`replay_ws/`、`.venv/`、编译缓存、凭据与大型数据集）
