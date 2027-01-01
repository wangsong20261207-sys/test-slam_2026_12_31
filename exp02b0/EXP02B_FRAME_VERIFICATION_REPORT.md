# exp02b 实验报告：Oxford Spires 参考系、外参方向与官方真值核验

> **任务边界声明**：本轮仅使用 Python（NumPy、SciPy）与小型公开文本完成坐标系及真值文件核验；**未下载点云 rosbag**，**未修改滤波器或调整阈值**，**未开展点密度实验**，**未修改或覆盖仓库 `exp01` / `exp02a` 分支，也未向 GitHub 推送**。原始许可 [`DATA_LICENSE.md`](DATA_LICENSE.md)（CC BY-NC-SA 4.0）与 [`fixture/PROVENANCE`](fixture/PROVENANCE) 原样保留。

---

## 0. 核心结论速览

1. **旧参考文件 `fixture/ref.tum` 的字节级身份已确认**：其全部 **839 行**与 HuggingFace 官方 `2024-03-18-christ-church-03/processed/trajectory/gt-tum.txt`（仓库 commit `6dd5b6ec...`）第 **148–986 行**（1 起始闭区间；0 起始 `[147, 986)`）**逐字节完全一致**（`within_1us = 839/839`，最大位置差 **`0.0 m`**，最大姿态角差 **`0.0°`**，右乘相对变换 $T_{\text{gt}}^{-1} T_{\text{ref}} = I_4$）。按官方 Wiki 定义，该参考轨迹对应 **`base` 坐标系**。
2. **旧外参文件 `fixture/imu_to_lidar.json` 方向已证实为 $T_{LI} = T_{IL}^{-1}$**：在统一约定 “$T_{AB}$ 将 $B$ 系点转到 $A$ 系” 下，由官方 `configs/sensor.yaml`（`cam_front`）独立算得 $T_{IL} = T_{CI}^{-1} T_{CL}$、$T_{IB} = T_{IL} T_{BL}^{-1}$。实测 $T_{IL}\cdot T_{\text{old}} = I_4$（最大偏差 `4.796e-11`），旋转角差 `angle(R_LI, R_old) = 2.476e-09°`（而 `angle(R_IL, R_old) = 178.093°`）。
3. **为何旧 `exp01` 看似“姿态差距不大”**：因为官方 $T_{BL}$ 含绕 Z 轴 `180°` 旋转，而 $R_{IL}$ 约为绕 Z 轴 `+90.95°`，因此 $R_{IB} = R_{IL} R_z(180^\circ) \approx -89.05^\circ$ 与 $R_{LI} = R_{IL}^\top \approx -90.95^\circ$ **恰好只差 `1.933°`**（但平移向量仍差 **`5.043 cm`**）。这解释了旧 `exp01_file` 口径下姿态差中位数为 `2.122°`（而真实 `base` / 一致 `lidar` 口径仅为 **`0.525°`**，误把 `base` 参考当 `lidar` 则高达 **`179.838°`**）。
4. **修正坐标系与外参方向后，严重过度自信现象依然成立**（纯位置口径，全段 309 帧及冻结窗口 159/209 帧）：
   - `base` 原点（`T_WB = T_WI @ T_IB` + `Ad(inv(T_IB))`）：全段 `RMSE = 12.554 mm`、`pred = 1.418 mm`、`k = 77.19`、`0/309`；前 100 帧冻结评 151–309 帧 `RMSE = 46.960 mm`、`k = 767.71`、`0/159`。
   - 一致 `lidar` 原点（`T_WL = T_WI @ T_IL` + `Ad(inv(T_IL))` 对 `T_WB @ T_BL`）：全段 `RMSE = 12.553 mm`、`pred = 1.410 mm`、`k = 79.38`、`0/309`；前 100 帧冻结评 151–309 帧 `RMSE = 46.798 mm`、`k = 762.06`、`0/159`。

> **不越界声明**：上述结果仅核验了**坐标系、外参方向、旧文件身份及已有保存切片上的重算数值**；**未证实**历史 `slam_benchmark` 回放时内部实际填入的 `extrinsic_R/T`、真实数据精度上限成因、点数根因、实时性或二维机器人迁移性。

---

## 1. 环境、输入与官方来源哈希记录

### 1.1 运行环境与输入校验

- 工作目录：`.`（全新空目录，保留全部断言 `__debug__ == True`）
- 系统：Ubuntu 24.04.5 LTS（内核 `6.18.65`，`x86_64`），4 vCPU，`74.08 GiB` 可用磁盘；`curl 8.5.0`、`sha256sum (GNU coreutils) 9.4`
- 裸 Python `3.12.16` 缺少 NumPy/SciPy（首跑留存 [`logs/cmd01_bare_python_attempt.log`](logs/cmd01_bare_python_attempt.log)，`EXIT_CODE=1`）；复用已有隔离 `.venv`（Python `3.12.16`、`numpy 2.6.0`、`scipy 1.18.1`）运行全部脚本（`EXIT_CODE=0`）。
- 输入文件 `sha256sum -c SHA256SUMS`：解压后与完成后均 **7/7 全部 `OK`**（见 [`logs/cmd00_sha256sums.log`](logs/cmd00_sha256sums.log)）。

### 1.2 官方公开文件版本、大小与 SHA-256

完整 JSON 元数据见 [`results/official_sources.json`](results/official_sources.json)。

| 文件 | 官方来源与版本 | 字节数 / 行数 | SHA-256 |
|---|---|---:|---|
| `gt-tum.txt` | HF `ori-drs/oxford_spires_dataset` @ `6dd5b6ec224e098b1dc1a795668392fc3d3e8d81`（2026-12-02），`sequences/2024-03-18-christ-church-03/processed/trajectory/gt-tum.txt`（git oid `5f909822c3aec0957e22db21ae2a09f4fd31fdb9`） | 1,236,394 B / 7,969 行 | `1c3e1883702f158f103f5c4d8c713f2860c0567c6a40ff9d6757b6921c0bb8fe` |
| `sensor.yaml` | GitHub `ori-drs/oxford_spires_dataset` @ `b456e1e2f263a79c19b6ed4052390eba609011d4`（2026-06-19），`configs/sensor.yaml` | 2,028 B / 37 行 | `1aaa15c46d4171558e2632eaac399ce75e610787f9d65e895cbed071bea3048f` |
| `FAST_LIO/src/laserMapping.cpp` | GitHub `hku-mars/FAST_LIO` @ `7cc4175de6f8ba2edf34bab02a42195b141027e9`（与 `exp02a` 上游源码一致） | 43,217 B / 1,055 行 | `edba2d22e98507c86c61126dcca6c2c3ad369e418d0b82f2be9e19f3ee757ac8` |
| Wiki `Ground-Truth` | `github.com/ori-drs/oxford_spires_dataset/wiki/Ground-Truth`（快照 `downloads/wiki_ground_truth.txt`） | 4,588 B | `9b63f3a416a1cc61d3a700d3f2978dd0e390eae39f3161ff66a0ae4d3e7ea35b` |
| Wiki `Sensors` | `github.com/ori-drs/oxford_spires_dataset/wiki/Sensors`（快照 `downloads/wiki_sensors.txt`） | 3,266 B | `f5c8226a8acdcfce4685fe311ea8972b4da76a4d78cf0441e412ca46d1f1e344` |

**Wiki 核心定义摘录（已核查快照）**：
- `Ground-Truth`：真值轨迹由离线 VILENS-ICP 将去畸变激光点云配准至 Leica RTC360 TLS 合并地图（1 cm 分辨率，站间配准误差 3–7 mm）生成；**每位姿定义为 `base` 坐标系**（相对 LiDAR 坐标系定义）；时间戳为 Unix 秒（纳秒精度）；**官方标称轨迹精度约为 1–2 cm**（误差源含激光测距噪声与 ICP 配准）。
- `Sensors`：Hesai QT64（10 Hz，`/hesai/pandar`，±3 cm 标称精度），Alphasense IMU（400 Hz，`/alphasense_driver_ros/imu`，与相机 FPGA 硬同步、与主机/LiDAR PTP 亚微秒同步）；主标定日期 `2024-03-19`（对应 2024 年 3 月采集序列，含 `2024-03-18-christ-church-03`）；`T_base_lidar_t_xyz_q_xyzw = [0, 0, 0.124, 0, 0, 1, 0]` 为人工定义在设备底部、x 轴向前的可视化基座系。

---

## 2. 基线敏感性分析与官方 `gt-tum.txt` 逐行比对

### 2.1 `check_spires_frames.py fixture --out results/sensitivity.json`

该步骤仅使用归档包内 309 对样本做三种外参假设的条件敏感性分析（**本身不能判定 `ref.tum` 的物理原点**），完整输出见 [`results/sensitivity.json`](results/sensitivity.json)（关键数值并入 §4 汇总表）。

### 2.2 官方 `gt-tum.txt` vs `fixture/ref.tum`（无空间对齐、无插值）

执行 `check_spires_frames.py fixture --gt downloads/gt-tum.txt --out results/comparison.json` 得到：

```json
{
  "gt_sha256": "1c3e1883702f158f103f5c4d8c713f2860c0567c6a40ff9d6757b6921c0bb8fe",
  "reference_rows": 839,
  "within_1us": 839,
  "max_position_diff_m": 0.0,
  "max_orientation_diff_deg": 0.0
}
```

经 [`verify_spires_frames.py`](verify_spires_frames.py) 深度复核（见 [`results/exp02b_verification.json`](results/exp02b_verification.json) Part A）：

| 核验项 | 实测结果 |
|---|---|
| 文件 SHA-256 区分（禁止自比） | `ref.tum` (`abd75bd5...`) ≠ `gt-tum.txt` (`1c3e1883...`) |
| 原始行数与时间范围 | `ref.tum`：839 行（`1710755137.855901000`–`1710755169.687809125 s`，均 9 位小数，中位步长 `49.999 ms`）；`gt-tum.txt`：7,969 行（`1710755132.888474597`–`1710755444.982858155 s`，均 9 位小数，中位步长 `49.999 ms`） |
| 相对 `est.smfeval` 的裁剪范围 | `ref_start - est_start = -0.499730 s`，`ref_end - est_end = +0.459142 s`（与 `PROVENANCE` 所述 `GT span +-0.5 s` 一致） |
| **原始文本逐字节匹配** | **`839 / 839` 行完全一致**，且为 `gt-tum.txt` 第 **148–986 行**（1 起始闭区间；0 起始 `[147, 986)`）的**连续子片段**（`byte_identical_slice = true`） |
| 1 微秒内一一配对数 | **`839 / 839`**（`dt_us` 全为 `0.0`） |
| 最大位置差 / 姿态夹角（无对齐） | **`0.0 m`** / **`0.0°`** |
| 四元数格式与正负号等价（`xyzw`） | 单位范数最大误差：`4.441e-16`（双方）；`dot(q_gt, q_ref) < 0` 为 **`0 / 839`**；原始与反号最大差均为 **`0.0`** |
| 右乘相对变换 $T_{\text{rel}} = T_{\text{gt}}^{-1} T_{\text{ref}}$ 对比 | vs **`I_4`**：位置差 **`0.0 m`**、姿态差 **`0.0°`**；<br>vs `T_BL`：位置差 `0.124 m`、姿态差 `180.0°`；<br>vs `inv(T_BL)`：位置差 `0.124 m`、姿态差 `180.0°` |

**判定结论**：`fixture/ref.tum` 已确认是官方 `gt-tum.txt` 的未修改连续子片段，故在官方定义下对应 **`base` 坐标系**。无需再查 `vilens-slam-tum.txt` / `hba-tum.txt` / `colmap-tum.txt`（因为已达 839/839 字节级一致）。

---

## 3. 官方标定矩阵独立重算与外参方向验证

统一约定：**$T_{AB}$ 将 $B$ 系点坐标变换到 $A$ 系**（$p_A = T_{AB} p_B$）。直接解析 `downloads/sensor.yaml`（`cam_front`），与 `check_spires_frames.py` 顶部快照逐位一致（最大差 **`0.0`**）。

### 3.1 独立推导公式与关键矩阵

- $T_{IL} = T_{CI}^{-1} T_{CL}$（将 `lidar` 点转到 `imu` 系，杆臂范数 `0.086045 m`）
- $T_{IB} = T_{IL} T_{BL}^{-1}$（将 `base` 点转到 `imu` 系，杆臂范数 `0.042485 m`）
- 与 `sensitivity.json` 快照最大绝对偏差：`0.0`（断言 `atol=1e-15` 通过）。

**$T_{IL}$（官方推荐用于 FAST-LIO2 `extrinsic_R/T`）**：
- `t_IL (m)`：`[-0.000651709, -0.015510343, 0.084632658]`
- `R_IL`（欧拉角 XYZ：`[0.1017°, 0.2037°, 90.9533°]`，`det = 1.000000000000`）：
  ```
  [[-0.016638046, -0.999860106,  0.001715981],
   [ 0.999855257, -0.016631814,  0.003584314],
   [-0.003555273,  0.001775369,  0.999992104]]
  ```

**$T_{IB}$（将估计位姿从 `imu` 迁至 `base` 原点：$T_{WB} = T_{WI} T_{IB}$）**：
- `t_IB (m)`：`[-0.000864490, -0.015954798, -0.039366363]`
- `R_IB`（欧拉角 XYZ：`[-0.1017°, -0.2037°, -89.0467°]`，`det = 1.000000000000`）：
  ```
  [[ 0.016638046,  0.999860106,  0.001715981],
   [-0.999855257,  0.016631814,  0.003584314],
   [ 0.003555273, -0.001775369,  0.999992104]]
  ```

**$T_{LI} = T_{IL}^{-1}$ vs 旧 `fixture/imu_to_lidar.json`**：
- `T_LI` 平移：`[0.015798147, -0.001059837, -0.084575277] m`
- 实测 `max|T_IL @ T_old - I_4| = 4.796e-11`、`max|T_LI - T_old| = 4.866e-11`、`angle(R_LI, R_old) = 2.476e-09°`（误差完全来自旧 JSON 将 `R` 截断至 10 位小数，`max|RR^T-I| = 8.198e-11`）；而 `max|T_IL - T_old| = 1.9997`、`angle(R_IL, R_old) = 178.093°`。
- **结论**：旧 `fixture/imu_to_lidar.json` 实际上是 **$T_{LI} = T_{IL}^{-1}$**，**切勿照搬或凭文件名判断方向**。
- 与 `T_IB` 对比：`angle(R_IB, R_old) = 1.9333°`，`t_old - t_IB = [0.016663, 0.014895, -0.045209] m`（范数 **`5.043 cm`**）。

### 3.2 点链校验与 FAST-LIO2 源码方向确认

1. **点坐标变换链验证**（断言误差 `< 1e-14 m`）：
   - 非零激光点 `p_L = [1.23, -4.56, 0.78] m`：
     - `T_CI @ T_IL @ p_L = [-4.544623405492817, -0.8659242874299938, -1.3343589659210378]` vs `T_CL @ p_L` 最大差 **`8.882e-16 m`**；
     - `inv(T_IB) @ T_IL @ p_L = [-1.23, 4.56, 0.904]` vs `T_BL @ p_L` 最大差 **`8.882e-16 m`**。
   - 雷达原点 `p_L = [0.0, 0.0, 0.0] m`：
     - `T_CI @ T_IL @ p_L` vs `T_CL @ p_L` 最大差 **`1.388e-17 m`**；
     - `inv(T_IB) @ T_IL @ p_L` vs `T_BL @ p_L` 最大差 **`2.776e-17 m`**。
2. **FAST-LIO2 源码确认**（快照见 [`downloads/fast_lio_laserMapping_excerpt.cpp`](downloads/fast_lio_laserMapping_excerpt.cpp)）：
   - `laserMapping.cpp:203`：`V3D p_global(state_point.rot * (state_point.offset_R_L_I*p_body + state_point.offset_T_L_I) + state_point.pos);`
   - `laserMapping.cpp:214`：`V3D p_body_imu(state_point.offset_R_L_I*p_body_lidar + state_point.offset_T_L_I);`
   - `laserMapping.cpp:792–793, 818–820`：`mapping/extrinsic_T/R` 直接赋值给 `Lidar_T_wrt_IMU / Lidar_R_wrt_IMU` 并传入 `p_imu->set_extrinsic(...)`。
   - **确凿无疑**：FAST-LIO2 接收的就是将**雷达点转到 IMU 系**的 **`T_IL`**。

---

## 4. 纯位置物理原点评价表（完整右扰动伴随协方差传播）

在机体系 `translation_rotation` 右扰动顺序下，将 6×6 协方差从 IMU 机体系传播至目标物理点 $X \in \{\text{base}, \text{lidar}\}$ 的完整伴随变换为：

$$\operatorname{Ad}(T_{IX}^{-1}) = \begin{bmatrix} R_{IX}^\top & [-R_{IX}^\top t_{IX}]_\times R_{IX}^\top \\ 0 & R_{IX}^\top \end{bmatrix}, \qquad P_X^{\text{body}} = \operatorname{Ad}(T_{IX}^{-1}) P_I \operatorname{Ad}(T_{IX}^{-1})^\top$$

代码中已通过断言验证与世界系雅可比 $A = [R_{WI}, -R_{WI}[t_{IX}]_\times]$ 的等价性（`base` 最大偏差 `1.694e-21`，`lidar` 最大偏差 `1.165e-21`），以及 $X$ 机体系与对齐世界系下 NEES / LogS 的完全不变性。**仅评纯三维平移误差，不混入 `SE(3)` 对数平移。** 全部 6 个窗口的完整数据见 [`results/origin_tables.csv`](results/origin_tables.csv)（已核对 `base_origin_vs_official_gt` 与 `base_origin_vs_ref_tum` 偏差为 `0.0`，且与 `sensitivity.json` 完全吻合）。

| 口径说明 | `fit_n` | 评价段 (1起始) | `n` | RMSE (mm) | 预测 RMS (mm) | $k$ | 90% 命中 | LogS (nats) | 姿态差中位 (°) |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| **旧复现表**（`imu_to_lidar.json` = `T_LI` vs `ref.tum`） | 309 | 1–309 | 309 | 15.163 | 1.420 | 105.07 | 2/309 | 166.88 | 2.122 |
| **旧复现表** | 309 | 101–309 | 209 | 16.548 | 1.462 | 119.96 | 0/209 | 203.99 | 2.128 |
| **旧复现表** | 100 | 101–309 | 209 | 40.338 | 1.462 | 467.95 | 0/209 | 724.02 | 2.247 |
| **旧复现表** | 100 | 151–309 | 159 | 45.840 | 1.521 | 633.06 | 0/159 | 918.98 | 2.249 |
| **旧复现表** | 50 | 151–309 | 159 | 44.737 | 1.521 | 608.94 | 0/159 | 903.10 | 2.234 |
| **旧复现表** | 150 | 151–309 | 159 | 45.648 | 1.521 | 652.15 | 0/159 | 895.62 | 2.238 |
| **`base` 原点表**（`T_WI @ T_IB` vs 官方 `gt-tum.txt`） | 309 | 1–309 | 309 | **12.554** | 1.418 | **77.19** | 0/309 | 97.88 | **0.525** |
| **`base` 原点表** | 309 | 101–309 | 209 | 13.119 | 1.460 | 95.52 | 0/209 | 106.86 | 0.541 |
| **`base` 原点表** | 100 | 101–309 | 209 | 41.330 | 1.460 | 608.87 | 0/209 | 751.45 | 0.704 |
| **`base` 原点表** | 100 | 151–309 | 159 | 46.960 | 1.520 | 767.71 | 0/159 | 953.58 | 0.707 |
| **`base` 原点表** | 50 | 151–309 | 159 | 55.888 | 1.520 | 1371.49 | 0/159 | 1592.33 | 0.718 |
| **`base` 原点表** | 150 | 151–309 | 159 | 43.556 | 1.520 | 636.82 | 0/159 | 775.67 | 0.672 |
| **一致 `lidar` 原点表**（`T_WI @ T_IL` vs `gt @ T_BL`） | 309 | 1–309 | 309 | **12.553** | 1.410 | **79.38** | 0/309 | 99.27 | **0.525** |
| **一致 `lidar` 原点表** | 309 | 101–309 | 209 | 13.116 | 1.452 | 97.57 | 0/209 | 108.11 | 0.541 |
| **一致 `lidar` 原点表** | 100 | 101–309 | 209 | 41.182 | 1.452 | 620.28 | 0/209 | 753.54 | 0.704 |
| **一致 `lidar` 原点表** | 100 | 151–309 | 159 | 46.798 | 1.511 | 762.06 | 0/159 | 956.62 | 0.707 |
| **一致 `lidar` 原点表** | 50 | 151–309 | 159 | 54.921 | 1.511 | 1332.81 | 0/159 | 1547.84 | 0.716 |
| **一致 `lidar` 原点表** | 150 | 151–309 | 159 | 43.548 | 1.511 | 649.47 | 0/159 | 783.62 | 0.672 |
| *(错配对照)* `lidar` 未移参考（`T_WI @ T_IL` vs 原 `ref.tum`） | 309 | 1–309 | 309 | 15.006 | 1.410 | 104.39 | 0/309 | 170.49 | **179.838** |
| *(错配对照)* `lidar` 未移参考 | 100 | 151–309 | 159 | 49.449 | 1.511 | 995.98 | 0/159 | 1244.68 | **179.739** |

**物理原点差异分析（`consistent_lidar` 减 `base`，`12.4 cm` 杆臂 `T_BL`）**：
- 在全段与 `100/150` 帧冻结窗口下，`RMSE` 差仅 `-0.0007` 至 `-0.163 mm`，预测 RMS 差约 `-0.008 mm`（因为 $t_{IL}$ 范数 `8.60 cm` 大于 $t_{IB}$ 范数 `4.25 cm`，姿态不确定性耦合方向不同导致投影方差微差），$k$ 差约 `-5.6` 至 `+12.6`，`LogS` 差约 `+1.3` 至 `+7.9 nats`；在短窗口 `fit=50` 下因近直线扭转放大，`RMSE` 差 `-0.967 mm`、`LogS` 差 `-44.49 nats`。
- **严禁按得分挑外参**：`base` 表与一致 `lidar` 表在物理上对应同一个刚体装置的两个固定点，**差异来源于姿态误差与 `12.4 cm` 杆臂 $(Q R_{WB}^{\text{est}} - R_{WB}^{\text{gt}}) t_{BL}$ 及不同杆臂协方差耦合**，而不是“谁得分低谁正确”。

**官方真值 ~1–2 cm 精度限制说明**：
- Oxford Spires 官方 Wiki 明确注明 `gt-tum.txt` 轨迹精度约 **1–2 cm**（源于 Hesai QT64 点云噪声与对 TLS 地图的 ICP 配准误差）。
- **必须注意**：`1–2 cm` 是**参考轨迹整体不确定度/误差量级说明**，**绝不能**直接当成每一帧、每一轴独立同分布高斯噪声标准差（例如不能随便往预测协方差加 $(0.015)^2 I_3$），因为它可能包含空间相关或系统性 ICP 偏差。本片段的预测 RMS 仅约 **`1.4–1.5 mm`**，比官方真值标称精度还要小一个数量级——因此在解读真实回放的过度自信度时，必须同时意识到**参考真值本身也存在厘米级误差底噪**，不能把全段对齐 `RMSE = 12.6 mm` 全部归结为估计器错误。

---

## 5. 新一轮真实 Oxford Spires 回放规范与无法确认项

### 5.1 新真实回放应采用的配置、原点与公式

1. **传感器话题与配置**：
   - LiDAR：`/hesai/pandar`（10 Hz，64 线 Hesai QT64，回放前须核实逐点时间相对扫始/扫末及单位！）
   - IMU：`/alphasense_driver_ros/imu`（400 Hz）
   - FAST-LIO2 `mapping/extrinsic_T` 与 `mapping/extrinsic_R`：**使用由 `configs/sensor.yaml`（`cam_front`）独立算得的 $T_{IL}$**（即本文 §3.1 `t_IL` 与 `R_IL`），**严禁沿用旧 `imu_to_lidar.json`（$T_{LI}$）**。
2. **评价真值与物理原点**：
   - 直接使用官方未修改 `gt-tum.txt`（注明版本与 SHA-256），推荐以 **`base` 原点**作为主表（无需额外移动真值），公式：
     $$T_{WB}^{\text{est}} = T_{WI}^{\text{est}} T_{IB}, \qquad P_B^{\text{body}} = \operatorname{Ad}(T_{IB}^{-1}) P_I \operatorname{Ad}(T_{IB}^{-1})^\top, \qquad e_p = p_{WB}^{\text{gt}} - (Q p_{WB}^{\text{est}} + b)$$
   - 如需与雷达中心对照，同时计算 $T_{WL}^{\text{est}} = T_{WI}^{\text{est}} T_{IL}$ 与 $T_{WL}^{\text{gt}} = T_{WB}^{\text{gt}} T_{BL}$（`Ad(inv(T_IL))`）。
   - **旧 `exp01` 复现表仅保留作工具回归参考**，新实验不再沿用 `T_LI` 口径。
   - **评价仅用纯三维平移残差**，不混入 `SE(3)` 位姿对数平移，且须预先固定具转弯激励的冻结对齐窗口与共同有效时间戳。

### 5.2 无法确认项（保持科研诚实）

1. **历史 `slam_benchmark` 运行 `est.smfeval` 内部实际使用的 `extrinsic_R/T`**：虽从姿态差 `0.525°` 高度符合 $T_{IB}$、且 `ref.tum` 与官方 `gt-tum.txt` 字节级一致，但本归档不包含当时 FAST-LIO2 的原始启动 YAML，无法直接核实历史回放内部是否确实用了 $T_{IL}$；必须在下一轮自己控制的新回放中完全锁定并记录配置。
2. **`gt-tum.txt` 的 1–2 cm 误差具体分解**：官方 Wiki 仅给量级范围，未给每帧每轴误差协方差与空间相关性结构。
3. **本归档仍无法证实**：真实数据精度归因、过度自信成因（点数/相关性/地图误差/真值底噪各自占比）、实时性及二维移动机器人迁移性。

---

## 6. 交付文件清单（本地结果包，未推送 GitHub）

- 打包文件：`dist/exp02b_frames_deliverables.zip`（含 `DATA_LICENSE.md`、`fixture/PROVENANCE`、`SHA256SUMS`、原始与新增脚本、小型官方文本快照、全部 JSON/CSV/日志与报告；未重复打包 1.24 MB 原始 `gt-tum.txt`，其完整 URL、commit SHA、大小与 SHA-256 已记录于 `results/official_sources.json`）。
- 校验清单：`results/OUTPUT_SHA256SUMS.txt`
- 关键文件：`check_spires_frames.py`、`verify_spires_frames.py`、`results/sensitivity.json`、`results/comparison.json`、`results/exp02b_verification.json`、`results/origin_tables.csv`、`results/official_sources.json`、`results/environment_audit.json`、`logs/commands_executed.txt`、`EXP02B_FRAME_VERIFICATION_REPORT.md`、`EXP02B_ONE_PAGE_SUMMARY.md`。
