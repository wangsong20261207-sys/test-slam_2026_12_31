# exp04c：平移与旋转先验拆分诊断

本目录为 `wangsong20261207-sys/test-slam_2026_12_31` 独立分支 `exp04c` 的全部脱敏交付物，接续 `exp04b` 固定提交 [`e70afee6ddb032ca59ec659df39e4469c8853b2e`](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/commit/e70afee6ddb032ca59ec659df39e4469c8853b2e)。

- **实验性质**：基于已核验 `exp04a` 首次线性化二进制缓存（`first_lin_snapshots.bin`）的固定增益事后离线诊断 + 8 个真实 $H$ 矩阵上的 4 工况精确秩 3 合成正对照。**未修改 FAST-LIO2、增益、匹配、先验线性化点或抽样索引；禁止将试算倍数写回滤波器。**
- **主要文档**：[`EXP04C_ONE_PAGE_SUMMARY.md`](EXP04C_ONE_PAGE_SUMMARY.md)（一页摘要）、[`EXP04C_REPORT.md`](EXP04C_REPORT.md)（完整中文报告）、[`logs/first_failures_and_fixes.md`](logs/first_failures_and_fixes.md)（修复、负结果与反例）。

## 目录结构

```text
exp04c/
├── README.md                                  # 本说明与复现命令
├── EXP04C_ONE_PAGE_SUMMARY.md                 # 一页摘要（含三层结论）
├── EXP04C_REPORT.md                           # 完整中文报告
├── DATA_LICENSE.md                            # Oxford Spires 数据来源与 CC BY-NC-SA 4.0 许可
├── TASK_04C.md                                # 本轮任务书
├── GITHUB.md                                  # GitHub 交付规范
├── SHA256SUMS                                 # 本目录相对路径 SHA-256 校验清单
├── config/
│   └── frames.json                            # 传感器外参元数据（原始字节）
├── scripts/
│   ├── moments.py                             # 未修改 exp04b 核心（原始字节）
│   ├── split_prior.py                         # 未修改 exp04c 核心（原始字节）
│   ├── run_split_prior.sh                     # 缓存校验 + check8/extra/full 复现入口
│   ├── analyze.sh                             # 全量分析与绘图复现入口
│   ├── analyze_exp04c.py                      # 对账、11 模型、稳定性与 4 工况合成对照
│   └── plot_exp04c.py                         # 4 张论文级 PNG (300 dpi) + PDF 脚本
├── results/
│   ├── check8_summary.json                    # 8 帧×5 种子汇总
│   ├── check8_split.csv.gz                    # 8 帧×5 种子 80 行拆分表（确定性 gzip）
│   ├── check8_extra_summary.json              # 8 帧×128 种子汇总
│   ├── check8_extra_split.csv.gz              # 8 帧×128 种子 2,048 行表（确定性 gzip）
│   ├── full_summary.json                      # 全段 2,473 帧×5 种子汇总
│   ├── full_split.csv.gz                      # 全段 24,730 行拆分表（确定性 gzip）
│   ├── reconciliation_checks.json             # 与 exp04b 原表及时间戳/α=γ 退化核验
│   ├── prior_split_summary.json               # 全段/分段/正反分解/符号与阈值汇总
│   ├── prior_split_blocks_10s.csv             # 24 个完整 10 s 块 + 尾段 block 24 明细
│   ├── check8_extra_128seeds_summary.json     # 同批 8 帧 128 种子分布（非新场景）
│   ├── models_fit_and_eval.json               # 11 模型完整拟合、OLS、奇异值与评价 JSON
│   ├── models_summary.csv                     # 11 模型 train/holdout/tail 指标表
│   ├── models_blocks_eval.csv                 # 11 模型逐块残差表
│   ├── models_holdout_timeblocks_12.csv       # 留出集 12 个连续 10 s 块合并对照表
│   ├── stability_swap_and_loto.json           # 交换前后时段与 12 折 LOO 稳定性 JSON
│   ├── stability_loto_blocks.csv              # LOO 逐折参数与残差表
│   └── synthetic_controls_real_H.json         # 8 帧真实 H 上 4 工况秩 3 合成对照
├── figures/
│   ├── fig01_prior_split_cross_blocks.{png,pdf}
│   ├── fig02_models_comparison_holdout.{png,pdf}
│   ├── fig03_parameter_stability_and_blocks.{png,pdf}
│   └── fig04_synthetic_controls_4regimes.{png,pdf}
└── logs/
    ├── environment_audit.json
    ├── snapshot_cache_verify.json
    ├── snapshot_cache_verify.log
    ├── check8_run.log
    ├── check8_extra_run.log
    ├── full_run.log
    ├── analyze_exp04c.log
    ├── plot_exp04c.log
    ├── data_sources_and_hashes.json
    ├── commands_and_exit_codes.json
    └── first_failures_and_fixes.md
```

## 复现方式（环境变量参数化，禁用 `python -O`）

```bash
set -euo pipefail
export WORK_DIR="/path/to/unpacked_Gemini_Ubuntu_04C_prior"
export VENV_PY="/path/to/python3"   # Python 3.12 + NumPy + SciPy + Matplotlib
export SNAPSHOT_BIN="/path/to/runs/v050_full/first_lin_snapshots.bin"

# 1) 校验任务包
env -C "${WORK_DIR}" sha256sum -c SHA256SUMS

# 2) 核验 471 MB 缓存并运行未修改 split_prior.py（check8 + check8_extra + full）
bash "${WORK_DIR}/run_split_prior.sh"

# 3) 运行对账、11 模型对照、稳定性检验、4 工况合成正对照及 4 张图表
bash "${WORK_DIR}/analyze.sh"

# 4) 校验本仓库归档目录
env -C exp04c sha256sum -c --quiet SHA256SUMS
```

> 说明：完整二进制 `first_lin_snapshots.bin`（`470,999,064 B`，SHA-256 `401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d`）、备用包 `recovery/Gemini_Ubuntu_04B_moments.zip`、重复的历史输入（`sample_snapshots.npz`、`full_moments.csv.gz`、`per_frame_summary.csv.gz`、`variance_models_*.csv`）、原始 bag、虚拟环境与构建缓存均未入库。完整哈希见 [`logs/data_sources_and_hashes.json`](logs/data_sources_and_hashes.json)。
