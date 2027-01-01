# exp03 — 同一条真实序列的三档扫描体素实验

本目录归档 `exp03`（Oxford Spires `2024-03-18-christ-church-03` 序列，同一份新编译 FAST-LIO2 二进制下 `filter_size_surf` = `0.25 m` / `0.50 m` / `1.00 m` 三档空地图独立重启回放）的完整可复算材料。仅检验闭环 H1 现象，未修改任何滤波数学公式、未改动任何历史实验分支。

## 核心结论速览

- **主报告**：[EXP03_DENSITY_REPORT.md](EXP03_DENSITY_REPORT.md)
- **一页摘要**：[EXP03_ONE_PAGE_SUMMARY.md](EXP03_ONE_PAGE_SUMMARY.md)
- **数据来源与许可**：[DATA_LICENSE.md](DATA_LICENSE.md)（衍生自 Oxford Spires Dataset，CC BY-NC-SA 4.0）
- **补丁哈希核验**：`exp02b1` 构建记录中的 `52f55631...` 与 Git/SHA256SUMS 中的 `0a9e60da...` 仅在 15 行 `diff`/`---`/`+++` 文件路径头上有脱敏差异，改动块（hunk）逐字节一致（`09519f47...`），5/5 线上源码匹配 `post_patch.sha256`。详见 [logs/patch_hash_audit.json](logs/patch_hash_audit.json)。
- **新构建基线复现**：同一份新编译二进制（`3a5362c5...`）重跑 `v050` 后，与归档 `exp02b1` 的 `traj.SQUARE`（`4c046ec1...`）和 `belief_odom.csv`（`cfa959a3...`）逐字节相同，位置/姿态/协方差/有效点数最大差异均为 `0.0`。详见 [results/v050_vs_reference.json](results/v050_vs_reference.json)。
- **主协议 `bracket60`（base 原点，冻结 `(5, 65] s`，评价 `> 65 s`，`n_eval = 2461`）**：
  - `v100 (1.00 m)`: `eff_p50 = 464`, `RMSE = 20.79 mm`, `pred = 3.85 mm`, `R = 5.40`, `k = 26.52`, `hits90 = 58/2461`, `LogS = 28.56 nats`
  - `v050 (0.50 m)`: `eff_p50 = 1272`, `RMSE = 22.23 mm`, `pred = 2.47 mm`, `R = 9.00`, `k = 81.39`, `hits90 = 6/2461`, `LogS = 100.64 nats`
  - `v025 (0.25 m)`: `eff_p50 = 2232`, `RMSE = 22.60 mm`, `pred = 1.91 mm`, `R = 11.83`, `k = 175.04`, `hits90 = 1/2461`, `LogS = 210.22 nats`

## 目录结构

| 路径 | 内容 |
|---|---|
| `EXP03_DENSITY_REPORT.md` | 完整中文实验报告 |
| `EXP03_ONE_PAGE_SUMMARY.md` | 一页核心摘要 |
| `TASK_03.md` / `GITHUB.md` | 脱敏任务书与交付约定 |
| `DATA_LICENSE.md` | 数据来源与 CC BY-NC-SA 4.0 许可 |
| `config/` | 三档 YAML（`v050.yaml`/`v025.yaml`/`v100.yaml`）、`prepared.json`、`pre_registration.json`、`frames.json` |
| `patches/` | `exp02b1_hesai_and_telemetry.patch`（`0a9e60da...`）、`belief-publisher.patch`（`0649e43a...`）、`post_patch.sha256` |
| `scripts/` | `prepare_exp03.py`、`compare_exp03.py`、`analyze_exp03.py`、`plot_exp03.py`、`bag_to_square.py` 及 `tools/{extract_bag.cpp,replay_fastlio.py}` |
| `results/` | 汇总 CSV/JSON 及确定性 `gzip -9 -n` 压缩的三档 `SQUARE`/`telemetry`/`belief_odom` 与 `paired.csv.gz` |
| `figures/` | 4 张 300 dpi PNG 与矢量 PDF 图表 |
| `logs/` | 环境审计、补丁差异审计、构建信息、`ldd`、缓存验证、三档回放日志与元数据、命令及退出状态、首次问题与修复、数据来源与哈希清单 |
| `SHA256SUMS` | 本目录所有文件的相对路径 SHA-256 校验清单 |

## 校验与复算说明

- 校验本目录完整性：`cd exp03 && sha256sum -c SHA256SUMS`
- 离线复算评分：需配合原始任务包中的 `inputs/gt-tum.txt`、`inputs/frames.json`、`inputs/pre_registration.json` 与 `reference/`，解压 `results/*.gz` 至 `runs/<tier>/` 后执行 `python3 -B compare_exp03.py`、`python3 -B analyze_exp03.py` 与 `python3 -B plot_exp03.py`。始终保持断言开启（`-B`，严禁 `-O`）。
- 原始 ROS 1 bag（`5.54 GB`）和派生 LZ4 bag（`4.02 GB`）未提交至 Git，定位信息与 SHA-256 见 [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json)。
