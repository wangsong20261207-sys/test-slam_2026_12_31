# exp02a 一页中文说明：FAST-LIO2 Docker 编译、合成运行与协方差导出审核

> **状态区分**：环境检测 ✓ ｜ 锁定版编译 ✓ ｜ 48 帧合成三平面真实节点运行 ✓ ｜ Python 坐标转换单测 ✓ ｜ 真实数据集回放 **未执行**（未改滤波公式、未做点数扫参、未写 V5）。

## 1. Docker 构建与首次失败修复

- **宿主机**：Ubuntu 24.04.5 LTS，4 vCPU，15 GiB RAM，84.43 GiB 可用磁盘，无原生 `/opt/ros`，Docker `29.10.0` 可用。64/64 输入文件 SHA-256 校验通过（结束时复核仍为 64/64 `OK`）。
- **首次 `probe` 失败**（`results_docker/probe.VboQBe`）：拉取 `osrf/ros:noetic-desktop-full-focal`（`sha256:f138c82f...`）后报 `MISSING_TOOL git`（`ExitCode=21`）。
- **修复镜像**：空上下文执行 `docker build -t slam-exp02a:local - < Dockerfile.more`（保留完整 TLS/GPG 验证），仅补装 `git` 依赖即 `EXIT_CODE=0`。最终镜像：`sha256:052104b0d49a9dd8cca46b912530df2598b3821405ed8d71d54d88947aa526af`。二次 `probe` 通过（`ROS_PROBE_OK`、`BASIS_CHECK_OK` NumPy `1.17.4`、`EXP02A_OK probe`）。
- **首次 `smoke` 失败**（`results_docker/smoke.fQsQVD`）：编译成功（`REPLAY_BUILD_OK`、`ldd` 零缺失库），但 `ros_static.py:54` 报 `AssertionError`。容器内排查确认系 `MasterProxy.getPid(rospy.get_name())` 重复传 `caller_id` 致 `[-1, 'Error: bad call arity', -1]`。通过暂存补丁 `patches/ros_static.py.patch`（改为 `getPid()`，未改原文件、未削弱断言）重跑 `run02a_patched.sh smoke` 全部通过（`02_SYNTHETIC_SMOKE_OK`、`EXP02A_OK smoke`、`ExitCode=0 OOMKilled=false`）。二进制 SHA-256：`c318cabed090c574f6b4f9f15349c94ae2d1053deb9fb67335ae268bdd266852`。

## 2. 真实 FAST-LIO2 合成运行核查（48 帧静止三平面）

- 节点正常初始化（日志含 `IMU Initial Done`）、正常建图与更新（`No Effective Points` 为 `0`）；收到 `SIGINT`（`catch sig 2`）后正常退出（`exit_code=0`）。
- 48 帧输入输出 **45 帧有效结果**（跳过前 3 帧：`flg_first_scan`、IMU 初始化后空点云、`ikdtree.Build`），中段丢帧 0，时间戳逐纳秒对齐，帧间 `dt` 严格恒为 `100 ms`（误差 `0 ns`）。
- 全部 45 帧 `/Belief` 原始 6×6 与 3×3 位置块均有限、对称（最大非对称 `1.110e-16` / `5.935e-18`）、未 symmetrize 即 Cholesky 正定（位置块特征值 `[4.505e-06, 1.270e-05]`）。末 30 帧静止 RMSE `14.391 mm` vs 预测 RMS `3.982 mm`。

## 3. 三个必答问题核心结论

1. **`/Odometry` 一帧滞后与块交换**：`laserMapping.cpp` 在 `publish_odometry()` 中先发布消息、后读 `kf.get_P()` 并交换 `[pos, rot] ↔ [rot, pos]`。实测第 0 帧 `odom[0]` 全零（而 `belief[0]` 迹 `3.083e-05 m²`）；第 1–44 帧全部 **44/44** 严格满足 `odom[t] == perm(belief[t-1])`（最大差 **`0.0`**）且与当前帧不同。此旧版 Bug **不能**解释 `exp01` 误差（`exp01` 来自无滞后的 `/Belief`）。
2. **坐标基转换**：`/Belief` 原生位置为世界系、旋转为右扰动，`bag_to_square.py` 用 $J = \operatorname{diag}(R_{WI}^\top, I_3)$ 计算 $J P J^\top$。yaw `+90°` 下合成矩阵与显式 $JPJ^\top$ 误差 `4.337e-19`，交叉项 $P_{pr}$ 最大变化 `4.500e-04`（位置侧已旋转），旋转块变化 `0.0`；真实 smoke 首末帧迹守恒且正定。下游 `score_fixture.py` 仅乘静态杆臂矩阵 $G$，无重复旋转。
3. **下阶段统计量记录点（本轮未改代码）**：原始点数（`preprocess.cpp` L98/196/292 或回调入队）、降采样点数（`laserMapping.cpp` L907）、**最终有效匹配点数**（`esekfom.hpp` L1834 最终退出分支覆写 `dof_Measurement`，严禁在 `h_share_model` 内累加）、迭代次数与失败码（L1633/1827–1834/1930）、更新前后协方差（`P_propagated` L1626 与 `kf.get_P()`）、单帧耗时（`t0/t1/t_update_start/t_update_end/t5`）、扫描结束时间（`Measures.lidar_end_time`）。

## 4. 下阶段最低准备与分支保存

- 下一阶段（Oxford Spires 真实回放）前需确认：话题与逐点时间基准（扫始/扫末）、`extrinsic_R/T` 求逆校验（`VALIDATION.md`）、开发/测试序列隔离、离线低速回放带宽与磁盘测试、预注册转弯对齐窗口。
- 成果已单独提交至 GitHub **`exp02a`** 分支（`exp01` 保持不变），并提供无构建缓存/无 `input/` 的 `dist/exp02a_deliverables.zip`。
