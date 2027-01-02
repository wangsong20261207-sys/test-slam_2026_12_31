# exp05b：冻结五近邻与历史扫描位移的一阶平面响应诊断

本目录保存 `exp05b` 的全部脱敏程序、原始汇总输出、诊断图表、中文报告与校验清单。基准父提交为 [`exp05a` 固定提交 `2809d1bbd442a63f5cbfd27cb541abbf3facc6ff`](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/tree/2809d1bbd442a63f5cbfd27cb541abbf3facc6ff/exp05a)。本轮**未修改 FAST-LIO2、滤波公式、权重、增益或任何随包脚本**，**未将拟合系数或人工尺度写回滤波器**。

## 核心结论（对应 `TASK_05B.md` §5 停止条件）

- **实验状态**：已完成全部校验、重拟合、敏感性分析、图表与报告（`RECHECK_BYTE_IDENTICAL_OK`）。
- **结论判定**：**暂停开发按帧号分组的在线算法**。在人工注入每轴独立 1 mm 历史扫描平移下，冻结增益位置响应确实显示 `source/point > 1`（`25%`/`50%` 两档均为 `24/24` 个 10 s 块大于 1，全段比值 `1.4929` 与 `1.2659`）；但在时段外线性诊断中，将精确同源灵敏度 `sens0` 加入已含连续时间项的 `binary_time` 后，主指标 `100 × (1 − MSE_both / MSE_binary_time)` 仅 `+0.002%` 至 `+0.015%`（`7/12`–`8/12` 块获胜），且全部 `8/8` 组 `both` 拟合的 `sens0` 系数均为**负值**（`-555.54` 至 `-699.52`），`binary_exact` 相对 `binary` 在 `8/8` 组均为负改善（`-0.0003%` 至 `-0.0076%`），按 §4 判定为**不支持精确同源加性模型 / 共线性下不可区分**。

## 关键文件导航

- 一页摘要：[EXP05B_ONE_PAGE_SUMMARY.md](EXP05B_ONE_PAGE_SUMMARY.md)
- 完整中文主报告：[EXP05B_REPORT.md](EXP05B_REPORT.md)
- 任务书与仓库约定：[TASK_05B.md](TASK_05B.md) · [GITHUB.md](GITHUB.md) · [DATA_LICENSE.md](DATA_LICENSE.md)
- 原始 `refit05b.py` 四项输出：[results/frames.csv](results/frames.csv) · [results/statistics.npz](results/statistics.npz) · [results/fits.csv](results/fits.csv) · [results/weighted_contrasts.csv](results/weighted_contrasts.csv)
- 衍生审计与汇总表：[results/exp05b_summary.json](results/exp05b_summary.json) · [results/power_blocks_10s.csv](results/power_blocks_10s.csv) · [results/fits_comparison.csv](results/fits_comparison.csv) · [results/weighted_contrasts_support.csv](results/weighted_contrasts_support.csv) · [results/worst_frames_float_audit.json](results/worst_frames_float_audit.json)
- 实验图（300 dpi PNG + PDF）：
  - [figures/fig01_geometry_fd_audit.png](figures/fig01_geometry_fd_audit.png)（[PDF](figures/fig01_geometry_fd_audit.pdf)）
  - [figures/fig02_frozen_gain_power.png](figures/fig02_frozen_gain_power.png)（[PDF](figures/fig02_frozen_gain_power.pdf)）
  - [figures/fig03_model_comparison_out_of_window.png](figures/fig03_model_comparison_out_of_window.png)（[PDF](figures/fig03_model_comparison_out_of_window.pdf)）
  - [figures/fig04_weighted_permutations_support.png](figures/fig04_weighted_permutations_support.png)（[PDF](figures/fig04_weighted_permutations_support.pdf)）
- 日志与哈希记录：[logs/environment_audit.json](logs/environment_audit.json) · [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json) · [logs/commands_and_exit_codes.json](logs/commands_and_exit_codes.json) · [logs/first_failures_and_fixes.md](logs/first_failures_and_fixes.md)
- 完整性清单：[SHA256SUMS](SHA256SUMS) · [PROBE_SHA256SUMS](PROBE_SHA256SUMS)

## 排除的大体积输入与校验哈希

本目录与备份 ZIP 排除原始 `.bag`、`.bin`、`.lineage`、重复 `probe_inputs.zip`、`per_frame_summary.csv.gz`、旧恢复压缩包 `recovery/Gemini_Ubuntu_05A_history.zip`、真实三维点坐标、虚拟环境与凭据。大输入定位如下（详见 [logs/data_sources_and_hashes.json](logs/data_sources_and_hashes.json)）：

| 输入 | 字节数 | SHA-256 | 来源 |
|---|---:|---|---|
| `first_lin_snapshots.bin` | 470,999,064 | `401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d` | 复用 `exp04a`/`exp05a` 已核验快照 |
| `first_lin_snapshots.bin.lineage` | 332,314,204 | `30cab8a5fc1cf2ec7a017d2d6ee8f958b19673a9f3e54231ba2082ec1e3d02f5` | 复用 `exp05a` 邻域谱系伴随文件 |
| `inputs/probe_inputs.zip` | 13,615,297 | `3e90bf497336a3ff036bcafa5963c1037be9173dab362f194ead94fc7ff75da0` | `prepare05b.py` 自动补齐（亦发布于 `exp05a` 固定提交） |
| `inputs/per_frame_summary.csv.gz` | 529,318 | `21090f54ed5acb322e8d80c57ce540ba2155b86433b2ef7248aebf1b26ff603f` | 随任务包下发，与 `exp04a`–`exp05a` 相同 |

## 复现命令

在仅含 `results/statistics.npz` 的情况下可直接复算拟合与置乱汇总表（无需大文件）：

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B exp05b/scripts/refit05b.py --evaluate exp05b/results/statistics.npz --out /tmp/exp05b_recheck
cmp exp05b/results/fits.csv /tmp/exp05b_recheck/fits.csv
cmp exp05b/results/weighted_contrasts.csv /tmp/exp05b_recheck/weighted_contrasts.csv
```

完整从 `.bin` + `.lineage` + `probe_inputs.zip` 重跑（需在解压后的独立任务包目录中执行，并设置 `SNAPSHOT_BIN`、`EXP05A_PROBE`、`VENV_PY`）：

```bash
bash exp05b/scripts/run05b.sh
```

## 许可说明

衍生自 Oxford Spires Dataset（`2024-03-18-christ-church-03`），遵循 **CC BY-NC-SA 4.0**，详见 [DATA_LICENSE.md](DATA_LICENSE.md)。
