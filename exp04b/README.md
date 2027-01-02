# exp04b：单步更新偏差的单行对角项与行间交叉项分解

本目录为 `wangsong20261207-sys/test-slam_2026_12_31` 独立分支 `exp04b` 的全部轻量交付物，基准固定为 `exp04a` 提交 [`93d77f1a429a8dfac8ed242b970bc2ec8c7cef4d`](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/commit/93d77f1a429a8dfac8ed242b970bc2ec8c7cef4d)。

- **实验类型**：基于已核验 `exp04a` 首次线性化二进制缓存的事后离线诊断 + 8 个真实 $H$ 矩阵上的固定增益合成正对照（**未重跑 FAST-LIO2，未修改滤波器或增益**）。
- **核心结论**：见 [`EXP04B_ONE_PAGE_SUMMARY.md`](EXP04B_ONE_PAGE_SUMMARY.md)（一页摘要）与 [`EXP04B_REPORT.md`](EXP04B_REPORT.md)（完整中文报告）。

## 目录结构

```text
exp04b/
├── README.md                              # 本说明与复现命令
├── EXP04B_ONE_PAGE_SUMMARY.md             # 一页结论摘要
├── EXP04B_REPORT.md                       # 完整中文实验报告
├── DATA_LICENSE.md                        # Oxford Spires 数据来源与 CC BY-NC-SA 4.0 许可
├── TASK_04B.md                            # 本轮任务书
├── GITHUB.md                              # GitHub 交付规范
├── SHA256SUMS                             # 本目录相对路径 SHA-256 校验清单
├── config/
│   └── frames.json                        # 8 帧样例与配置元数据（原始字节）
├── scripts/
│   ├── moments.py                         # 未修改核心分解脚本（原始字节）
│   ├── run_moments.sh                     # 缓存核验 + check8 + full 可复现入口
│   ├── analyze.sh                         # 分解、5 模型、128 种子、合成对照与出图入口
│   ├── analyze_exp04b.py                  # 主分析脚本（纯 NumPy/SciPy，无 pandas）
│   └── plot_exp04b.py                     # 4 张论文级 PNG (300 dpi) + PDF 图表脚本
├── results/
│   ├── check8_summary.json                # 8 帧样例 5 种子汇总
│   ├── check8_moments.csv.gz              # 8 帧样例 80 行矩表（确定性 gzip）
│   ├── full_summary.json                  # 全段 2,473 帧 5 种子汇总
│   ├── full_moments.csv.gz                # 全段 24,730 行矩表（确定性 gzip）
│   ├── block_reconciliation_250.json      # 与 exp04a 250 行 B 分段表对账结果
│   ├── decomposition_summary.csv          # full/check8 合并与逐种子分解表
│   ├── decomposition_summary.json         # 分解汇总 JSON（含反例计数）
│   ├── decomposition_blocks_10s.csv       # 24 个完整 10 s 块 + 尾段 block 24 分解表
│   ├── eight_frame_128seeds.csv           # 8 帧样例新增 128 种子（8101–8228）逐种子表
│   ├── eight_frame_128seeds_summary.json  # 128 种子抽样波动统计
│   ├── variance_models_fit_and_eval.json  # 5 种固定增益方差尺度模型拟合与评价 JSON
│   ├── variance_models_summary.csv        # 5 模型 train/holdout/tail 指标表
│   ├── variance_models_blocks_eval.csv    # 5 模型逐块残差表
│   └── synthetic_controls_real_H.json     # 8 帧真实 H 上的 (1,1)/(1,3)/(4,1) 正对照
├── figures/
│   ├── fig01_decomposition_and_10s_blocks.{png,pdf}
│   ├── fig02_eight_frame_128seeds.{png,pdf}
│   ├── fig03_five_models_eval.{png,pdf}
│   └── fig04_synthetic_positive_controls.{png,pdf}
└── logs/
    ├── environment_audit.json             # 硬件、系统与 Python 依赖版本
    ├── snapshot_cache_verify.json         # first_lin_snapshots.bin 缓存校验记录
    ├── snapshot_cache_verify.log
    ├── check8_run.log
    ├── full_run.log
    ├── analyze_exp04b.log
    ├── plot_exp04b.log
    ├── data_sources_and_hashes.json       # 输入来源、大缓存哈希及排除清单
    ├── commands_and_exit_codes.json       # 全部执行命令与退出状态
    └── first_failures_and_fixes.md        # 运行状态、反例、模型边界异常与未验证项
```

## 复现方式（使用环境变量，禁用 `python -O`）

```bash
set -euo pipefail
export WORK_DIR="/path/to/unpacked_Gemini_Ubuntu_04B_moments"
export VENV_PY="/path/to/python3"   # Python 3.12 + NumPy + SciPy + Matplotlib
export SNAPSHOT_BIN="/path/to/runs/v050_full/first_lin_snapshots.bin"

# 1) 校验输入包
env -C "${WORK_DIR}" sha256sum -c SHA256SUMS

# 2) 核验 471 MB 缓存并运行未修改的 moments.py（check8 + full）
bash "${WORK_DIR}/run_moments.sh"

# 3) 运行 250 行对账、分解、128 种子、5 模型对照、合成正对照与出图
bash "${WORK_DIR}/analyze.sh"

# 4) 校验本仓库归档目录
env -C exp04b sha256sum -c --quiet SHA256SUMS
```

> 说明：`first_lin_snapshots.bin`（`470,999,064` 字节，SHA-256 `401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d`）、备用包 `recovery/Gemini_Ubuntu_04A_snapshot.zip`、重复的 `inputs/sample_snapshots.npz`、原始 bag、虚拟环境与缓存均按规范排除出 Git 仓库与轻量备份 ZIP。完整校验哈希见 [`logs/data_sources_and_hashes.json`](logs/data_sources_and_hashes.json)。
