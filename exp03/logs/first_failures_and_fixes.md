# exp03 首次失败、异常与修复记录

本轮 `exp03` 的补丁哈希核验、源码准备、`compare_exp03.py --self-test`、全新 `catkin_make -j2` 编译、缓存 bag 校验以及三档（`v050`、`v025`、`v100`）Docker 空地图独立回放均在**首次尝试即退出码 0 完成**，无编译失败、无崩溃、无 OOM、无更新回写失败。

以下如实记录分析与绘图阶段出现的 3 个工程/脚本小问题及最小修复（未修改任何滤波公式、阈值、输入数据或断言）：

1. **`compare_exp03.py` 首次运行遇到预建空目录**
   - 现象：执行前手动 `mkdir -p comparison`，而原版 `compare_exp03.py` 第 116 行使用 `out.mkdir(exist_ok=False)`，报错 `FileExistsError: [Errno 17] File exists: '<EXP03_WORK>/comparison'`。因管道 `| tee` 未加 `set -o pipefail`，shell 表面返回 0，已立即识别并改为 `set -eo pipefail`。
   - 修复：删除空的 `comparison/` 目录后使用 `set -eo pipefail` 重跑 `compare_exp03.py`，退出码 0，全部断言通过。未修改 `compare_exp03.py`。

2. **`analyze_exp03.py` 末尾不满 10 s 区块的边界判定误差**
   - 现象：首次运行将末尾 `[305.0, 315.0]`（实际序列结束于 `t_rel = 312.008 s`，时长 `7.008 s`，`n_frames = 71`）误标为 `is_full_10s = True` 并因 `n_frames < 80` 计入低覆盖完整块，导致汇总报告为 `25 full / 14 low_cov / 0 partial`。
   - 修复：将 `analyze_exp03.py` 的分块循环改为仅在 `lo + 10.0 <= max_t_rel + 1e-9` 时生成完整 10 s 块，将剩余 `[305.0, 312.008]` 标记为 `is_full_10s = False`（`duration_s = 7.008`）。重跑后修正为 `24 full / 13 low_cov / 1 partial`（其中 11 个无 GT 缺口 `> 60 ms` 的干净完整块）。在修改时顺手误删 `max_t_rel = float(t_rel.max())` 一行，在启动前即补回并重跑通过。

3. **`plot_exp03.py` 初版图例与高值峰值轻微重叠**
   - 现象：通过目视检查 4 张 PNG 发现 `fig01`（第 1、2、4 子图）和 `fig03`（第 2、3 子图）的图例边缘触碰高值曲线峰值或柱顶。
   - 修复：仅提高 `fig01` 和 `fig03` 对应子图的 `ylim` 顶部留白，并将 `fig01` 第 4 子图图例调整为 `upper center, ncol=5`，重绘并二次目视复核，无遮挡。

历史 `exp02b1` 的首次失败记录保持在原分支 `exp02b1/logs/first_failures_and_fixes.md` 中不变。
