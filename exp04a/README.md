# exp04a — 固定地图与先验后的首次线性化嵌套匹配行对照

本目录归档 `exp04a`（以 `exp03` 固定提交 `0230cf4175249b35fa9b784e893917e1874b2724` 为基准，在同一条 Oxford Spires `2024-03-18-christ-church-03` 序列及 `v050` 配置下，仅增加只读首次线性化快照记录，并在离线副本上执行 `25%` / `50%` / `100%` 嵌套匹配行对照）的可复算交付材料。未修改任何滤波公式、未针对结果调参、未将子集结果反馈给滤波器或地图。

## 核心入口

- **主报告**：[EXP04A_REPORT.md](EXP04A_REPORT.md)
- **一页摘要**：[EXP04A_ONE_PAGE_SUMMARY.md](EXP04A_ONE_PAGE_SUMMARY.md)
- **数据来源与许可**：[DATA_LICENSE.md](DATA_LICENSE.md)（Oxford Spires Dataset，CC BY-NC-SA 4.0）
- **校验清单**：[SHA256SUMS](SHA256SUMS)（`cd exp04a && sha256sum -c SHA256SUMS`）

## 核心结果速览

- **Gate 1（主链零副作用）**：`traj.SQUARE`（`4c046ec1...`）与 `belief_odom.csv`（`cfa959a3...`）与 `exp03` `v050` 归档逐字节一致，位置/姿态/协方差最大差 `0.0`，非耗时遥测字段零差异。
- **Gate 2（100% 首次线性化复算）**：`3,120 / 3,120` 帧全部通过（`dx_new > 1e-9 = 0`, `invalid = 0`, `short < 96 = 0`, `failed = 0`）；`max_dx_abs = 2.327e-13`，`max_P_abs = 1.729e-14`（容差比上限 `1.238e-5` / `1.720e-3`）。
- **Analysis A（冻结 `v050` Kabsch，`bracket60`，`n_eval = 2,461`）**：
  - `prior_0pct`：`RMSE = 22.86 mm`, `pred = 3.51 mm`, `R = 6.50`, `LogS = 44.99`, `hits90 = 19/2461`
  - `first_lin_25pct`（5 种子）：`RMSE = 22.57–22.60 mm`, `pred = 3.13 mm`, `R = 7.21–7.22`, `LogS = 58.58–58.80`, `hits90 = 11–17/2461`
  - `first_lin_50pct`（5 种子）：`RMSE = 22.41–22.46 mm`, `pred = 2.85 mm`, `R = 7.85–7.87`, `LogS = 72.56–72.84`, `hits90 = 5–11/2461`
  - `first_lin_100pct`：`RMSE = 22.23 mm`, `pred = 2.47 mm`, `R = 9.01`, `LogS = 100.74`, `hits90 = 3/2461`
- **Analysis B（无需参考的嵌套更新差 `Q`，全部合格 `t > 65 s`，`n = 2,473`）**：
  - `25% vs 100%`（5 种子）：`Q = 1.609–1.643`（`obs = 3.100–3.166 mm`, `exp = 1.927 mm`），`24/24` 完整块 `Q > 1`
  - `50% vs 100%`（5 种子）：`Q = 1.574–1.595`（`obs = 2.254–2.285 mm`, `exp = 1.432 mm`），`24/24` 完整块 `Q > 1`
- **真实 `H` 合成理想噪声校验（`10` 帧 × `2,000` 次）**：pooled `Q_syn(25%) = 1.00276`，`Q_syn(50%) = 0.99827`。

## 目录结构

| 路径 | 内容 |
|---|---|
| `EXP04A_REPORT.md` / `EXP04A_ONE_PAGE_SUMMARY.md` | 主报告与一页摘要 |
| `TASK_04A.md` / `GITHUB.md` / `DATA_LICENSE.md` | 脱敏任务书、交付约定与数据许可 |
| `config/` | `v050.yaml`、`frames.json`、`pre_registration.json` |
| `patches/` | `exp04a_first_lin_snapshot.patch`、`exp04a_post_patch.sha256` 及上游 `belief`/`hesai` 补丁 |
| `scripts/` | 完整可执行 `build.sh`、`replay.sh`、`analyze.sh`（环境变量传参、无省略号）、`snapshot_core.py`、`prepare_exp03.py`、`compare_exp03.py`、`make_smoke_bag.py`、`analyze_exp04a.py`、`plot_exp04a.py`、`verify_sample_snapshots.py` 及 `tools/{extract_bag.cpp,replay_fastlio.py}` |
| `samples/` | `sample_snapshots.npz`（8 帧全双精度抽样，可直接用 `verify_sample_snapshots.py` 复算） |
| `results/` | 门限验收 JSON、Analysis A/B 汇总与 10 s 区块表、真实 `H` 合成验证 JSON 及 `.csv.gz` 逐帧明细 |
| `figures/` | 4 张 300 dpi PNG 与矢量 PDF 图表 |
| `logs/` | 环境审计、构建信息、`ldd`、缓存验证、冒烟检查、完整回放日志与元数据、命令/退出状态、首次失败与修复、数据来源与哈希清单 |

## 快速校验

```bash
cd exp04a
sha256sum -c SHA256SUMS
python3 -B scripts/snapshot_core.py
python3 -B scripts/verify_sample_snapshots.py --sample samples/sample_snapshots.npz --core-dir scripts
```

注：原始 ROS bag（5.54 GB）、派生 LZ4 bag（4.02 GB）与完整双精度快照 `first_lin_snapshots.bin`（450 MiB，SHA-256 `401bec72...`）按约定未提交至 Git，定位与校验摘要见 [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json)。
