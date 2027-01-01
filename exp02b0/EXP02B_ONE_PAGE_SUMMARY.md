# exp02b 一页中文说明：Oxford Spires 参考系、外参方向与真值核验

> **执行范围**：仅在独立空目录 `.` 使用 Python（NumPy 2.6.0、SciPy 1.18.1）及小型公开文本完成核验。**未下载点云包、未改滤波器、未做点数实验、未修改 `exp01`/`exp02a`、未推送 GitHub**。

## 1. 核心核验结果

1. **`fixture/ref.tum` 身份确认（字节级一致，无对齐无插值）**：
   - 官方 `gt-tum.txt`（HF `ori-drs/oxford_spires_dataset` @ `6dd5b6ec...`，7,969 行，`sha256: 1c3e1883...`）与旧 `ref.tum`（839 行，`sha256: abd75bd5...`）在 **1 微秒内一一配对 839/839 行**，最大位置差 **`0.0 m`**，最大姿态角差 **`0.0°`**，四元数 `xyzw` 零反号（`0/839`）。
   - `ref.tum` 与官方 `gt-tum.txt` 第 **148–986 行**（1 起始闭区间）**逐字节完全一致**；右乘相对变换 $T_{\text{gt}}^{-1} T_{\text{ref}} = I_4$（vs `T_BL` 及逆均差 `0.124 m / 180.0°`）。依官方 Wiki，该参考轨迹对应 **`base` 系**。
2. **外参方向独立重算与旧文件判定**：
   - 统一 $T_{AB}$ 将 $B$ 系点转到 $A$ 系，由官方 `sensor.yaml`（GitHub @ `b456e1e2...`，`cam_front`）独立算得 $T_{IL} = T_{CI}^{-1} T_{CL}$、$T_{IB} = T_{IL} T_{BL}^{-1}$，与脚本快照最大差 `0.0`；非零点 `[1.23, -4.56, 0.78]` 与原点验证 $T_{CI} T_{IL} p_L = T_{CL} p_L$ 误差 ≤ `8.882e-16 m`。
   - `FAST_LIO @ 7cc4175`（`laserMapping.cpp:203, 214, 818–820`）证实接收 **`T_IL`**。
   - 旧 `fixture/imu_to_lidar.json` 实测满足 `max|T_IL @ T_old - I_4| = 4.796e-11`、`angle(R_LI, R_old) = 2.476e-09°`——证实它是 **`inv(T_IL) = T_LI`**；其与 `R_IB` 恰好只差 `1.933°`（平移差 `5.043 cm`），故旧 `exp01` 看似合理的 `2.12°` 掩盖了方向错配。

## 2. 纯位置重算对比（完整 `Ad(inv(T_IX))` 传播，不按得分挑外参）

| 口径 | `fit_n=309`, 1–309 (`n=309`) | `fit_n=100`, 151–309 (`n=159`) | 姿态差中位 |
|---|---|---|---|
| 旧复现表（`T_LI` vs `ref.tum`） | RMSE `15.163 mm`, $k=105.07$, 2/309 | RMSE `45.840 mm`, $k=633.06$, 0/159 | `2.12°–2.25°` |
| **`base` 原点表（`T_IB` vs 官方 `gt`）** | RMSE `12.554 mm`, $k=77.19$, 0/309 | RMSE `46.960 mm`, $k=767.71$, 0/159 | **`0.525°–0.707°`** |
| **一致 `lidar` 表（`T_IL` vs `gt @ T_BL`）** | RMSE `12.553 mm`, $k=79.38$, 0/309 | RMSE `46.798 mm`, $k=762.06$, 0/159 | **`0.525°–0.707°`** |
| 错配对照（`T_IL` vs 原 `base` 参考） | RMSE `15.006 mm`, $k=104.39$, 0/309 | RMSE `49.449 mm`, $k=995.98$, 0/159 | **`179.84°`** |

- 官方 Wiki 注明 `gt-tum.txt` 精度约 **1–2 cm**（不可当作单轴独立噪声标准差）；当前预测 RMS 仅 `1.4–1.5 mm`，解读真实误差时需兼顾真值底噪。

## 3. 新真实回放规范与未确认项

- **配置与公式**：使用 `/hesai/pandar`（10 Hz）+ `/alphasense_driver_ros/imu`（400 Hz）及官方 **`T_IL`**；主表直接对官方 `gt-tum.txt` 评 **`base` 原点**（$T_{WB}=T_{WI} T_{IB}$ + $\operatorname{Ad}(T_{IB}^{-1})$），纯三维平移残差，旧复现表仅作回归参考。
- **无法确认项**：历史 `slam_benchmark` 启动时实际填入 FAST-LIO2 的 YAML 外参、真值 1–2 cm 误差分解结构、过度自信根因、实时性与二维机器人迁移性。
- **交付**：本地包 `dist/exp02b_frames_deliverables.zip`（含 `DATA_LICENSE.md`、`fixture/PROVENANCE` 与 `OUTPUT_SHA256SUMS.txt`）。
