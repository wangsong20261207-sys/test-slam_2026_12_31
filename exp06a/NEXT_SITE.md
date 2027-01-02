# NEXT_SITE：`2024-03-12-keble-college-02` 元数据核查

> **声明**：本文件仅通过 Hugging Face 与 GitHub 公开 API 读取元数据，**未下载大体积数据包，未运行第二条路线**。本轮 `exp06a` 的完成判定不依赖此项。

## 1. 数据集与固定版本来源

- **Hugging Face 数据集**：`ori-drs/oxford_spires_dataset`（`gated: false`，公开免登录）
  - 数据集固定提交（`sha`）：`6dd5b6ec224e098b1dc1a795668392fc3d3e8d81`（`lastModified`: `2026-12-02T19:26:13.000Z`）
  - 许可：**CC BY-NC-SA 4.0**（见 [DATA_LICENSE.md](DATA_LICENSE.md)）
- **GitHub 标定与说明仓库**：`ori-drs/oxford_spires_dataset`
  - 核查时默认分支 `main` 固定提交：`b456e1e2f263a79c19b6ed4052390eba609011d4`（`2026-06-19T15:40:11Z`）
  - 关键配置文件 `configs/sensor.yaml`：`2,028` 字节，Git blob `08ba0ba7538db15ac958ad82a6ccd919403cf125`（另有 `configs/sensor_rect.yaml` `1,728` 字节、`configs/loc_benchmark.yaml` `1,206` 字节）

## 2. `2024-03-12-keble-college-02` 已确认文件清单

| 路径（相对数据集根目录） | 大小（字节） | Git OID / LFS SHA-256 | 用途 |
|---|---:|---|---|
| `sequences/2024-03-12-keble-college-02/processed/trajectory/gt-tum.txt` | `1,199,863` | Git OID `2c044025e693d9e0a05f09c5a22a6b57650c2c3b` | 官方底座参考轨迹（TUM 格式） |
| `sequences/2024-03-12-keble-college-02/processed/trajectory/vilens-slam-tum.txt` | `103,424` | Git OID `5d623fe896e64d455ab030d329f47b59dcb487c5` | 数据集附带对照轨迹（非 FAST-LIO2） |
| `sequences/2024-03-12-keble-college-02/processed/trajectory/hba-tum.txt` | `102,714` | Git OID `fedd429ce23a43b1f8dbabb5f31a72b01e0edee6` | 辅助优化轨迹 |
| `sequences/2024-03-12-keble-college-02/processed/trajectory/colmap-tum.txt` | `119,602` | Git OID `ca6f04d340864f6098306f6ec14027575f5b1cea` | 视觉参考轨迹 |
| `sequences/2024-03-12-keble-college-02/raw/rosbag/1710255615_2024-03-12-15-00-16_0.bag` | `5,128,342,401` | LFS SHA-256 `cade2da753b755d8c646f92f47b8985c8dbe8a628d98ba39596ff0da` | 原始 ROS 1 bag（约 `4.78 GiB`） |
| `sequences/2024-03-12-keble-college-02/raw/imu.csv` | `16,326,650` | LFS SHA-256 `203cc367ea90c2f14304bae6e42415bc7c87e7c5a37c182318ee48676aa542e5` | 原始 IMU CSV |
| `sequences/2024-03-12-keble-college-02/raw/lidar-clouds.zip` | `2,167,408,814` | LFS SHA-256 `8d39357b5f8f88faec5329c1d0674593f0eb6ce224e36a890c64400655ebecfe` | 原始点云归档 |
| `sequences/2024-03-12-keble-college-02/raw/images.zip` | `5,761,127,874` | LFS SHA-256 `f4a77e99b0a4f1b6569bdba605b078a3185b62d32ca2a7e1776b929dc89c0570` | 图像归档（纯 LiDAR-IMU 回放可不下载） |
| `sequences/2024-03-12-keble-college-02/raw/ros2bag/1710255615_2024-03-12-15-00-16_0/` | 目录 | Git OID `6327b2a2698c1757382bfaba6908f44687835c56` | 原始 ROS 2 bag 目录 |

## 3. 正式回放前待核实项

1. **外参与标定适用性**：确认 2024-03-12 采集批次与 2024-03-18（Christ Church 03）是否共用同一份 `configs/sensor.yaml` 外参（`T_IL`、`T_IB`、`T_BL`）与雷达/IMU 硬件配置，禁止默认直接套用。
2. **ROS 1 话题与时间戳**：检查 `1710255615_2024-03-12-15-00-16_0.bag` 的实际雷达/IMU topic 名称、消息类型、扫描频率、首帧时间与 `gt-tum.txt` 的时间同步和覆盖区间。
3. **GT 采样与间断**：核实 `gt-tum.txt` 行数、最大相邻间隔（`> 60 ms` 缺口比例）及官方约 1–2 cm 参考精度说明，沿用与 Christ Church 03 相同的刚体对齐规则与插值阈值。
4. **严格冻结迁移**：下一步若在 Keble 开展验证，应**直接冻结** `exp06a` 在 Christ Church 03 拟合得到的简单基线参数（优先 `shape`、`scalar` 与无协方差参照 `fixed`），**不得**在 Keble 上重拟合后宣称“跨地点泛化”。
5. **磁盘与带宽预算**：仅下载 `raw/rosbag/` + `gt-tum.txt` 需约 `5.13 GB` 原始存储（另需预留 FAST-LIO2 回放派生输出空间）。
