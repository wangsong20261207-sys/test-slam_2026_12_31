# exp05a 首次失败、调整、反方向区间与未验证项记录

## 1. 运行期与验证状态

本轮 `exp05a` 全部主要阶段均一次成功，退出状态码均为 `0`，**未发生编译错误、运行时断言失败、回放异常或主链不符**：

- 输入包 `Gemini_Ubuntu_05A_history.zip`（`3,937,288 B`，SHA-256 `2989b3426231bbd44cefcd5bb9779d7326c9a68e0ed51a899df641681f57b406`）`sha256sum -c SHA256SUMS`：`20/20` 通过。
- 宿主机 `test05.py --cpp`（`g++ 13.3.0` + Python 断言开启）：一次通过，`C++ writer tested = True`。
- 容器 `slam-exp02a:local` `catkin_make -j2`：一次通过，`fastlio_mapping`（`78,827,128 B`，SHA-256 `5708bf852b08e413f6210c4229029257ee786acdc5397abea09d40eb728334d4`），`ldd_missing_count = 0`（编译过程中仅包含原有的 PCL `uint16_t` deprecated 警告，未修改源码）。
- 150 扫描开关对照（`smoke/off` vs `smoke/on`）：`traj.SQUARE` 与 `belief_odom.csv` 均逐字节一致，`147` 帧快照可读，容器退出码 `0`、`OOMKilled=false`。
- 3,123 扫描全量回放（`full`）：`FULL_CHAIN_OK`，`traj.SQUARE`（`4c046ec1…`）、`belief_odom.csv`（`cfa959a3…`）、`first_lin_snapshots.bin`（`470,999,064 B`, `401bec72…`）全部与 `exp04a` 逐字节一致。
- `probe_recheck`：`probe_frames.csv` 与 `probe_blocks.csv` 逐字节 `cmp` 一致。
- 容器内 `verify_esti_plane.cpp`（精确 `float32` Eigen `colPivHouseholderQr().solve(-1)`）：全量 `3,120` 帧 / `4,335,449` 行 `esti_plane_fail = 0`, `rank_lt_3 = 0`, `normal_flip = 0`, `exact_zero_h_diff_count = 4,335,449`。

## 2. 轻微工具细节与可视化修正（非算法故障）

1. **`main_chain_acceptance.json` 的 `wall_replay_s_*` 键名为 `None`**：`analyze_exp05a.py` 读取 `replay_meta.json` 时使用了 `wall_elapsed_s`，而 `replay_fastlio.py` 实际在 `execution.log` 中打印了 `wall_replay_s=124.77s`（对照 `exp04a` 的 `inputs/main_chain_diff.json` 为 `112.02s`）。主报告已准确引用 `execution.log` 中的 `124.77 s` 与 `exp04a` 的 `112.02 s`，并保留原 JSON 不改。
2. **图表布局微调（已修复并复检）**：首次目视检查发现 `fig01` Panel A 右上角图例轻压 `305s` 标签、`fig03` 直方图顶部图例及 `excess` 文本框空间较紧。已提高 `fig01` Panel A `ylim` 至 `3420` 并将图例居中、调整 `305s` 标签偏移，将 `fig03` `ylim` 扩大至 `1.44×` 并微调文本框位置，重跑 `plot_exp05a.py` 无警告并重新目视核验通过。
3. **打包脱敏**：所有日志与 JSON 中的个人主机路径与会话/上传标识已替换为 `<REPO>`、`<EXP05A_TASK>`、`<EXP05A_RUN>`、`<EXP04A_WORK>`、`<BAG_CACHE>`、`<SESSION_ID>`、`<UPLOAD_ID>`。

## 3. 保留的差异项、近奇异点与反方向时间块

1. **`map_size_before` / `map_size_after` 差异（与 `exp04a` 一致）**：相对 `exp04a`，`map_size_before` 有 `3,115` 行、`map_size_after` 有 `3,116` 行存在微小差异（首次出现在 `seq 7/6`：`4163` vs `4167`，相差 `4` 点）。这与任务包内 `inputs/main_chain_diff.json` 记录的既有非确定性树大小现象完全一致，且 `27` 个非计时遥测列（含位姿、协方差、有效行、迭代次数、收敛状态、`pre/post_tr_Ppos_m2`）均为 **`0` 差异**。
2. **离线追踪计时开销（不可当成实时部署耗时）**：`wall_replay_s = 124.77 s`（`exp04a` 为 `112.02 s`）；`node_ms` p50/p95 为 `32.59 / 52.01 ms`（`exp04a` 为 `29.48 / 44.52 ms`）；`pre_plus_node_ms` p50/p95 为 `34.92 / 54.28 ms`（`exp04a` 为 `31.71 / 46.87 ms`）。
3. **近奇异 QR 计数（虽然零秩亏、零翻转）**：全量 `4,335,449` 行中，`qr.rank() < 3` 为 `0`，但 `|R(2,2)/R(0,0)| < 1e-4` 有 **`246` 行**（`probe_240` 中 `13` 行，`seq=3..7` 中 `24` 行），`< 1e-3` 有 **`62,588` 行**（`probe_240` 中 `3,074` 行）。
4. **反方向（负 `excess`）10 s 时间块保留**：
   - **`pre`（主指标，21/24 正）**：3 个负块为 **`b0 [65–75 s]`**（`obs=+2.35, null=+2.38, excess=-0.03`）、**`b6 [125–135 s]`**（`obs=-2.67, null=-1.69, excess=-0.97`）、**`b10 [165–175 s]`**（`obs=-1.74, null=+0.62, excess=-2.36`）。三者均位于置乱 `[P5, P95]` 区间内。
   - **`post`（敏感性，22/24 正）**：2 个负块为 **`b6`**（`excess=-0.80`）与 **`b10`**（`excess=-2.30`），`b0` 转为正（`excess=+0.41`）。
5. **正向非零置乱基线与时变非平稳性**：分层置乱均值并非为 0（`pre`: `early +0.7376`, `late +0.8927`, `all +0.8152 mm²`；`post`: `+0.8629 / +1.0180 / +0.9404 mm²`），说明空间近邻与年龄层本身携带部分残差同向性；且部分块（如 `b16` `obs=+13.41, null=+5.51`）幅值远高于 `early` 平均水平。
6. **未将候选点数当成实际插入数**：`offered_1 = 2,254`, `offered_2 = 210,637`, `offered_3 = 12,754` 仅为送入 `ikd-Tree` 前的候选点数，不可解读为真正被树接纳插入的点数。

## 4. 本轮未验证项

- 尚未对冻结五近邻开展按历史来源扰动的平面重拟合（`exp05b`）。
- 尚未在第二条独立开发序列或新地点复验本轮发现。
- 尚未结合外部真值参考轨迹检验最终位置概率评分（NEES/Log-Score/覆盖率）。
- 尚未验证二维激光雷达实机是否能暴露地图线段/栅格/子图的更新来源历史。
- 本轮结果为探索性 H2 筛查，**不构成地图漂移的因果证明**；64 次分层置乱的 `[P5, P95]` 为描述性范围，非独立性显著性 `p` 值。
