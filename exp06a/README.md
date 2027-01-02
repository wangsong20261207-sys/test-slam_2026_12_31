# exp06a：最终位置协方差对误差大小有没有预测价值

本目录保存 `exp06a` 的全部脱敏程序、独立复核结果、汇总表、图表、下一地点元数据与中文报告。父提交为 [`exp05b` 固定提交 `429af6e962250fffd6b336243d802572d53e77c8`](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/tree/429af6e962250fffd6b336243d802572d53e77c8)。本轮**未修改 FAST-LIO2 或任何随包评分脚本**，**未重新运行 ROS 或 Docker**，**未根据结果修改时间窗或评价协议**。

## 核心结论（`TASK_06A.md` §4 第 3 条）

- **实验状态**：已完成全部输入校验、评分、独立复核、图表与报告（`INDEPENDENT_VERIFY_PASS overall_max_abs_diff = 1.645e-09`，全模型 `RMSE_SPREAD = 0.0`）。
- **结论判定**：默认档 `v050` 上 `both` **未通过**预登记晋级门控（`meets_all_candidate_criteria: false`），**不将有效匹配点数修正（`both`）或累计里程项（`travel`）作为在线校准候选推进**；下一地点 `2024-03-12-keble-college-02` 的冻结验证优先保留简单基线 **`shape`（`s · P/tr(P)`）** 和 **`scalar`（`s · P`）**，并以 **`fixed`（`s · I/3`）** 作为无协方差强参照（尤其在高密度 `v025` 下 `fixed` 已优于 `scalar`）。

## 关键文件导航

- 一页摘要：[EXP06A_ONE_PAGE_SUMMARY.md](EXP06A_ONE_PAGE_SUMMARY.md)
- 完整中文主报告：[EXP06A_REPORT.md](EXP06A_REPORT.md)
- 下一地点元数据核查：[NEXT_SITE.md](NEXT_SITE.md)
- 任务书、约定与输入定位：[TASK_06A.md](TASK_06A.md) · [GITHUB.md](GITHUB.md) · [INPUTS.md](INPUTS.md) · [DATA_LICENSE.md](DATA_LICENSE.md)
- 原始 `score06a.py` 四张输出表：[results/parameters.csv](results/parameters.csv)（48 行） · [results/summary.csv](results/summary.csv)（144 行） · [results/blocks.csv](results/blocks.csv)（1,200 行） · [results/contrasts.csv](results/contrasts.csv)（54 行）
- 独立复核与扩展审计表：[results/independent_paired_verification.json](results/independent_paired_verification.json) · [results/exp06a_summary.json](results/exp06a_summary.json) · [results/models_eval_table.csv](results/models_eval_table.csv) · [results/contrasts_full.csv](results/contrasts_full.csv) · [results/large_error_blocks_audit.csv](results/large_error_blocks_audit.csv)
- 实验图（300 dpi PNG + PDF）：
  - [figures/fig01_calibrated_logs_and_coverage.png](figures/fig01_calibrated_logs_and_coverage.png)（[PDF](figures/fig01_calibrated_logs_and_coverage.pdf)）
  - [figures/fig02_both_vs_travel_blocks_and_tail.png](figures/fig02_both_vs_travel_blocks_and_tail.png)（[PDF](figures/fig02_both_vs_travel_blocks_and_tail.pdf)）
- 脚本：[scripts/score06a.py](scripts/score06a.py)（未修改） · [scripts/run06a.sh](scripts/run06a.sh) · [scripts/verify_from_paired.py](scripts/verify_from_paired.py) · [scripts/analyze_exp06a.py](scripts/analyze_exp06a.py) · [scripts/plot_exp06a.py](scripts/plot_exp06a.py)
- 日志与哈希清单：[logs/environment_audit.json](logs/environment_audit.json) · [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json) · [logs/commands_and_exit_codes.json](logs/commands_and_exit_codes.json) · [logs/first_failures_and_fixes.md](logs/first_failures_and_fixes.md) · [SHA256SUMS](SHA256SUMS)

## 重复输入排除与复现

按 `TASK_06A.md` §5 要求，本目录与备份 ZIP **不包含** `inputs/` 下的 7 个重复输入文件（三档 `*_belief_odom.csv.gz`、`paired.csv.gz`、`frames.json`、`pre_registration.json`、`gt-tum.txt`）及附件压缩包。恢复方式与全部 SHA-256 见 [INPUTS.md](INPUTS.md) 与 [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json)。恢复 `inputs/` 至独立工作目录后执行：

```bash
PY=/path/to/venv/bin/python bash exp06a/scripts/run06a.sh
"$PY" -B exp06a/scripts/verify_from_paired.py \
  --paired inputs/paired.csv.gz \
  --results-dir results \
  --out independent_paired_verification.json
```

## 许可说明

衍生自 Oxford Spires Dataset（`2024-03-18-christ-church-03`），遵循 **CC BY-NC-SA 4.0**，详见 [DATA_LICENSE.md](DATA_LICENSE.md)。
