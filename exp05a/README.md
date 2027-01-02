# exp05a：地图点历史扫描来源追溯与分层置乱残差关联筛查

本目录为 `wangsong20261207-sys/test-slam_2026_12_31` 独立分支 `exp05a` 的全部脱敏交付物，接续 `exp04c` 固定提交 [`f1739ec5038fb4dc896d356e6764f30edf226344`](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/commit/f1739ec5038fb4dc896d356e6764f30edf226344)。

- **实验性质**：在锁定 `exp04a` 源码、容器镜像 `slam-exp02a:local` 与已核验的 Christ Church 03 派生 bag 上追加只读 C++ 历史追踪器（`history05.hpp`），重新构建并完成 150 扫描开关对照与 3,123 扫描全量回放；随后执行来源可追溯性统计、容器内精确 `float32` 列主元 QR `esti_plane` 重算核验，以及预设的 240 帧空间/历史年龄分层置乱对照。**未调整滤波、权重、地图、门限或参数。**
- **主要文档**：[`EXP05A_ONE_PAGE_SUMMARY.md`](EXP05A_ONE_PAGE_SUMMARY.md)（一页摘要）、[`EXP05A_REPORT.md`](EXP05A_REPORT.md)（完整中文报告）、[`logs/first_failures_and_fixes.md`](logs/first_failures_and_fixes.md)（差异、反方向区间与未验证项）。

## 目录结构

```text
exp05a/
├── README.md                                # 本说明与复现命令
├── EXP05A_ONE_PAGE_SUMMARY.md               # 一页结论摘要
├── EXP05A_REPORT.md                         # 完整中文实验报告
├── DATA_LICENSE.md                          # Oxford Spires 数据来源与 CC BY-NC-SA 4.0 归属
├── TASK_05A.md                              # 本轮任务书
├── GITHUB.md                                # GitHub 交付规范
├── SHA256SUMS                               # 本目录相对路径 SHA-256 校验清单
├── config/
│   ├── frames.json                          # 传感器外参元数据（原始字节）
│   └── v050.yaml                            # 锁定 0.50 m 配置（041a654c...）
├── patches/
│   ├── history05.hpp                        # 只读历史记录头文件（原始字节）
│   ├── exp05a_trace.patch                   # 相对 exp04a 基准的最小统一补丁
│   └── exp05a_post_patch.sha256             # 补丁后 6 个源码文件 SHA-256 清单
├── scripts/
│   ├── moments.py / setup_05a.py / test05.py / trace05.py / probe05.py   # 未修改任务脚本
│   ├── run05.sh / build.sh / replay.sh / make_smoke_bag.py               # 未修改执行脚本
│   ├── verify_esti_plane.cpp                # 容器内精确 float32 列主元 QR 校验程序
│   ├── analyze_exp05a.py                    # 主链验收、遥测比对、3 集合排除维恩与审计
│   └── plot_exp05a.py                       # 4 张论文级 PNG (300 dpi) + PDF 脚本
├── results/
│   ├── history_frames.csv                   # 3,120 帧来源追溯统计表
│   ├── lineage.json                         # trace05.py 汇总 JSON
│   ├── probe_frames.csv                     # 240 个预设帧置乱支持度与观测/置乱均值
│   ├── probe_blocks.csv                     # 24 个 10 s 块及 early/late/all 汇总
│   ├── contrasts.npz                        # (240, 65, 2) 实测+64 次置乱协方差张量
│   ├── probe_inputs.zip                     # 脱敏复算包（12.98 MiB，仅编号/层号/标签/乘积，无原始坐标）
│   ├── main_chain_acceptance.json           # 开关对照、主链哈希与 3,123 行遥测核验
│   ├── lineage_exclusion_venn.json          # A/B/C 三集合排除维恩分解（all/after65/probe240）
│   ├── probe_audit_summary.json             # 支持度分布、正负块清单与脱敏 schema 核验
│   └── esti_plane_verify.json               # 全量 4,335,449 行精确 QR 重算核验
├── figures/
│   ├── fig01_lineage_traceability_and_sources.{png,pdf}
│   ├── fig02_probe_24blocks_pre_post.{png,pdf}
│   ├── fig03_early_late_all_permutation_dist.{png,pdf}
│   └── fig04_shuffle_support_and_diagnostics.{png,pdf}
└── logs/
    ├── environment_audit.json / build_info.json / ldd_fastlio_mapping.txt
    ├── catkin_build.log / test05_cpp.log / execution.log / probe_recheck.log
    ├── analyze_exp05a.log / esti_plane_verify.log / plot_exp05a.log
    ├── data_sources_and_hashes.json / commands_and_exit_codes.json
    └── first_failures_and_fixes.md
```

## 快速复算预设分层置乱对照（无需 bag / Docker）

```bash
set -euo pipefail
python3 -B exp05a/scripts/probe05.py exp05a/results/probe_inputs.zip /tmp/probe_recheck
cmp exp05a/results/probe_frames.csv /tmp/probe_recheck/probe_frames.csv
cmp exp05a/results/probe_blocks.csv /tmp/probe_recheck/probe_blocks.csv
```

## 完整构建与回放复现（环境变量参数化）

```bash
set -euo pipefail
export BAG_PATH="/path/to/christ_church_03_imu_lidar_lz4.bag"   # 4,017,514,678 B, 08f45f2f...
export WORK_DIR="/path/to/unused_exp05a_run_dir"
export VENV_PY="/path/to/python3"                               # NumPy + SciPy + Matplotlib
export DOCKER_IMAGE="slam-exp02a:local"

sha256sum -c SHA256SUMS
"$VENV_PY" -B test05.py --cpp
bash run05.sh 2>&1 | tee execution.log
```

> 说明：本仓库与备份 ZIP 严格排除派生 `.bag`（`4.02 GB`）、`first_lin_snapshots.bin`（`471 MB`）、`.lineage`（`332 MB`）、嵌套 `04A` 包、编译产物与容器镜像。`results/probe_inputs.zip`（`12.98 MiB`）已通过 schema 核验，严格仅含 `{'group','i','j','pidx','products','seq','src'}`，不含原始三维坐标。数据来源及 **CC BY-NC-SA 4.0** 归属详见 [`DATA_LICENSE.md`](DATA_LICENSE.md)。
