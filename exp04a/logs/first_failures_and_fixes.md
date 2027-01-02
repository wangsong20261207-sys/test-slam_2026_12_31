# exp04a 首次失败、异常与修复记录

本轮 `exp04a` 的输入包校验、`snapshot_core.py` 自测、`prepare_exp03.py`、`compare_exp03.py --self-test`、缓存 bag 校验、短片段冒烟对照、完整 3,123 帧回放、`analyze.sh` 门限验收（Gate 1 & Gate 2）、A/B 两项分析、真实 `H` 合成验证及 4 张图表目视复核均已通过。以下如实保留全部首次失败及修复过程（未删除任何断言、未扩大容差、未修改任何滤波公式）：

1. **补丁脚本首次运行触发唯一匹配断言（`esekfom.hpp`）**
   - 现象：通过 Python 字符串替换向 `esekfom.hpp` 的 `dyn_share_datastruct` 添加 `std::vector<int> row_down_idx;` 时，锚点 `Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic> R;\n};` 在 `dyn_share_datastruct` 和 `dyn_runtime_share_datastruct` 中共出现 2 次，触发 `AssertionError: dyn_share_row_down_idx: expected 1 match, got 2`（退出码 1）。
   - 修复：先从备份 `orig_files/` 完整还原 `esekfom.hpp`，将锚点扩展为包含 `z`、`h`、`h_v`、`h_x`、`R` 的完整结构体尾部，重新执行并唯一命中 1 次，生成相对路径补丁 `patches/exp04a_first_lin_snapshot.patch`。

2. **`build.sh` 首次运行 `catkin_make` 识别工作区为 `/`（退出码 1）**
   - 现象：首次在 `docker run` 中使用 `bash -lc "... env -C /ws catkin_make -j2"` 时，`catkin_make` 输出 `Base path: /`、`The specified source space "/src" does not exist` 并退出码 1。
   - 修复：改为在 `docker run` 参数中使用标准 `-w /ws`，容器内直接调用 `catkin_make -j${BUILD_JOBS}`，并同步更新 `build_info.json` 的 `build_command` 字段。重跑后退出码 0，`ldd` 缺库 0 个。

3. **如实记录的反例与运行间非状态差异**
   - **`map_size_before` / `map_size_after` 异步树节点数差异**：`GATE 1` 中主链轨迹、姿态、6×6 协方差及全部非耗时遥测字段差值均为 `0.0` / 空，仅 `map_size_after` 从第 6 帧、`map_size_before` 从第 7 帧起出现如 `4167` vs `4163` 的差异（ikd-Tree 后台重建线程调度所致，`TASK_04A.md` §2 已明确允许树节点数和耗时不同）。
   - **Analysis A 区块反例**：尽管全部 `24` 个完整 10 s 块（含 `11` 个干净完整块）及全部 5 个种子均满足 `pred↓ 且 R↑`，仍有 **`28/120`** 个“块×种子”对（`25%→100%` 涉及区块 8、15–20）和 **`28/120`** 个“块×种子”对（`50%→100%` 涉及区块 4、7、8、14、16–20）出现 `RMSE_100 > RMSE_sub`（例如区块 16 `[225, 235] s` seed `4101`：`29.15 → 29.76 mm`）。全部反例均保留在 `results/analysis_A_blocks_10s.csv` 中。
