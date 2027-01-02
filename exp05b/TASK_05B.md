# exp05b　冻结五近邻，检查历史扫描的位移如何影响拟合平面

只需上传 `Gemini_Ubuntu_05B_Lite.zip` 至原 Gemini 云端对话，复制下段。恢复包已内置。

```text
请在 Ubuntu 云端解压 Gemini_Ubuntu_05B_Lite.zip 到仓库外的新目录，只执行 exp05b。先读 TASK_05B.md 和 GITHUB.md，按第 2 节执行 sha256sum -c SHA256SUMS，再运行 python3 -B prepare05b.py 自动补齐 exp05a 的 probe_inputs.zip，最后执行 sha256sum -c PROBE_SHA256SUMS。可设置 EXP05A_REPO 指向已有仓库或 EXP05A_PROBE 指向上轮缓存。继续核验原始快照与 .bin.lineage，执行固定五近邻重拟合和全部对照，不改滤波器。基于 wangsong20261207-sys/test-slam_2026_12_31 的 2809d1bbd442a63f5cbfd27cb541abbf3facc6ff，将脱敏成果推至独立 exp05b 分支。核验远端后返回分支、完整 SHA、固定报告链接和 ZIP。失败也保留记录，分别报告实验和 GitHub 同步状态。
```

## 1　问题与预定范围

在 Oxford Spires Christ Church 03 上，exp05a 发现共享历史来源的匹配行，其有符号新息经法向对齐后更容易同向。按 2 m 格子和原年龄档置乱，更新前的超额关联是 +3.689 mm²。复核时年龄按每 10 次扫描细分后为 +1.251 mm²，共享状态的改变率也从 10.45% 降到 4.84%。原定检验和事后敏感性对照的可交换范围不同。不能将二者之差直接归因于时间。

本轮固定五近邻和当前匹配，专门研究平移扰动的一阶传递。五个来源的权重可以有正负，不能用来源数量或五分之一代替。只沿用已选 240 帧。先验证数值，再检验固定几何上的响应能否提供额外解释力。此处把 t 和 s 两次历史扫描的位移协方差当作指定的测试条件，不假设真实位姿漂移独立，也不根据结果挑选时间常数。禁止把算例尺度或拟合系数反馈给 FAST-LIO2。

## 2　数据和运行

### 轻量包先补齐一项输入

为满足本次 Gemini 云端的 8 MB 附件限制，将已发布的 `inputs/probe_inputs.zip` 改为解压后读取。其余实验程序和数据、旧轮恢复包均保留原字节。`SHA256SUMS` 校验上传内容，`PROBE_SHA256SUMS` 单独校验补齐的文件。不要因为初次解压没有此文件就中止。

在解压根目录运行下方完整命令。若有上轮文件，在运行前设置 `EXP05A_PROBE` 为云端旧工作目录中 `traced/probe_inputs.zip` 的实际路径，或设置 `EXP05A_REPO` 为已有仓库根目录。两者均可省略。程序依次检查已有文件、给定缓存、给定仓库的固定 Git 对象和工作树、固定提交的 GitHub API 与 raw 地址。所有候选均核对同一个 SHA-256。云端已有上轮归档时也可以运行 `python3 -B prepare05b.py --archive /path/to/exp05a_results.zip`。校验不通过不得开始实验。


先核对 [exp05a 固定提交](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/tree/2809d1bbd442a63f5cbfd27cb541abbf3facc6ff/exp05a)。解压在仓库外的新目录。入口文件在顶层。Python 需 NumPy 和 SciPy，禁用 `-O`。以实际缓存的绝对路径设置 SNAPSHOT_BIN。

| 必要输入 | 字节数 | SHA-256 |
|---|---:|---|
| exp05a 完整快照 `first_lin_snapshots.bin` | 470999064 | `401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d` |
| 实际邻域 `first_lin_snapshots.bin.lineage` | 332314204 | `30cab8a5fc1cf2ec7a017d2d6ee8f958b19673a9f3e54231ba2082ec1e3d02f5` |
| 脱敏对照 `inputs/probe_inputs.zip` | 13615297 | `3e90bf497336a3ff036bcafa5963c1037be9173dab362f194ead94fc7ff75da0` |

```bash
set -euo pipefail
sha256sum -c SHA256SUMS
python3 -B prepare05b.py | tee prepare05b.log
sha256sum -c PROBE_SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B test05b.py > test05b.log
sha256sum "$SNAPSHOT_BIN" "$SNAPSHOT_BIN.lineage"
python3 -B refit05b.py --bin "$SNAPSHOT_BIN" --out results | tee run.log
python3 -B refit05b.py --evaluate results/statistics.npz --out recheck > recheck.log
cmp results/fits.csv recheck/fits.csv
cmp results/weighted_contrasts.csv recheck/weighted_contrasts.csv
```

若缺伴随文件，旧 H 和脱敏点对无法还原原始三维邻域。先查云端旧运行，再用 `recovery/Gemini_Ubuntu_05A_history.zip` 从旧派生 bag 和镜像按 exp05a 原任务恢复双文件并完整核验。旧推送步骤不用执行。不得拿不一致的邻域与旧匹配混算，不能删掉哈希检查。原输入不一致时先诊断并保留失败。记录所有程序、依赖、输入、版本、真实执行命令和退出码。代码异常须先保存首错，修复时单列补丁。

## 3　几何检验

1. 逐帧对齐 exp05a 扫描号、原始有效行顺序、查询点五近邻、历史来源、分层、两个残差乘积。复核 3,120 帧快照读完，入选 240 帧，305,744 行中使用 300,753 行，730,052 对，其中 68,649 对有共同历史帧。按帧核验 25%、50% 嵌套增益差与 4101 种子的标称量和实测量。含初始化点等排除行继续参与原滤波增益，附加扰动仅加在合格行。报告实际分母。
2. 原始平面用 float32 列主元 QR。诊断程序在相同五点顺序上用 double 的 SVD 求解 X a≈−1，法向按原 H 对齐，h=−(qᵀa+1)/‖a‖。对原 5 点的位置求 h 的导数 g，不能改用 PCA。此处固定查询点与邻域，重算平面时允许法向改变。报告 double 与原 float 的 h、法向差分布、符号对齐、近奇异比例与极端帧。对偏差大的帧回查原始 float 计算，不得拿双精度结果替代原始残差。原始程序的浮点复核见 exp05a/scripts/verify_esti_plane.cpp。
3. 同一历史扫描的所有点共用一次三轴平移，各轴符号由 [5160,seq] 的固定随机向量给出。不同当前帧独立测试，不能宣称已模拟跨帧物理漂移。以 ±10 μm、±100 μm 和 ±1 mm 的中心差分对照解析方向导数。报告每档按有效行数加权的 RMS 偏差及其与方向导数 RMS 的比值、最差行、法向过界和病态行。若 10 μm 的整体相对差超过 1% 或不收敛，先定位原因并单列，未经解释不得给出算法有效结论。近奇异敏感性另用双精度 σ_min/σ_max≥10⁻⁴ 的两行均通过组，勿与原 QR 对角比混用。
4. `power` 用 U 表示按原始增益计算的子集减全量底座位置修正算子。在历史帧各轴相互独立、单位标准差 1 mm 的人工条件下，同一历史帧的 3×3 贡献等于所有对应点的 U 列与点梯度外积之和。跨来源加平方 Frobenius 范数。另按唯一物理点分组，保留重复使用同一点的影响。对比 source 与 point 的预测附加更新差平方，分别按两档、每 10 s 段和全段先加总再取比值，给出大于 1 和小于 1 的区间。与原始标称平方量比较只作量级检查，严禁把注入方差当作测得的地图误差。

## 4　比较同源、连续时间和几何灵敏度

两个合格行 i、j 已排除共用地图点。以 g_ik 为平面 i 的新息对其第 k 个历史点位置的导数。两行法向对齐后定义

$$
W_{ij}=\mathrm{sign}(n_i^\top n_j)\sum_{k,l}g_{ik}^\top g_{jl}\,K(s_{ik},s_{jl}).
$$

- `sens0` 取 K 为同历史帧的 0/1 指示。`sens10` 使用 exp(−|s−t|/10) 的连续时间模型，10 指扫描数，仅作预定对照。保留负值、近零贡献和大值。`shared` 为来源集合有交集的二值标签。`lag10` 在 25 个来源对上平均时间核，未乘几何梯度。
- 目标仍为 exp05a 的法向对齐新息乘积 Y，主分析用 pre，post 只作敏感性检查。特征和目标在每帧内分别去均值，汇总矩阵时每帧等权。只检验帧内关联。评价段中心化目标仅定义对比，不构成在线预测。在 [65,185) s 拟合，冻结到 [185,305) s，另做前后对换。只在训练段解系数。`fits.csv` 中 block=−1 是评价段合计，其余以 evaluation=1 的块比较。主指标是连续时间和二值共享均已入模时，额外加入精确同源的灵敏度能降低多少 MSE，即 100×(1−MSE_both/MSE_binary_time)。报告绝对误差、相对改善、12 段胜负、系数符号、秩和条件数。不要把乘积的 MSE 写成位置 RMSE。
- 同列报告 geometry_age、binary、binary_exact、binary_time 和 both，不能只留最优。另报告 binary_exact 相对 binary、binary_time 相对 binary 的改善，观察时间相近能否解释原关联。`statistics.npz` 中各帧中心化二阶矩足以重算，不提交点坐标。若病态或给出负灵敏度系数，标为不支持模型或不可区分。线性拟合为诊断，不声明证明实际相关核。
- 对 `sens0` 重做 64 次原分层和 64 次细年龄对照，实际点和姿态不移动，分层内保持唯一点频数。同一物理点只置乱一次。报告两种时段的观测与置乱协方差差、逐段方向及支持度。用 exp05a 原表列出可置乱的比例变化。置乱分位数不充当独立的显著性证明。

## 5　停止条件与交付

若只看得见几何传递，但时段外预测没有稳定的额外收益，或实际增益响应接近点级对照，暂停开发按帧号分组的在线算法。若增益响应可见且灵敏度相对简单与时间基线均有可重复收益，再安排另一开发地点验证。无论结果如何，H3 还需与冻结的全局缩放比较最终位置 LogS、覆盖、精度及成本，H4 仍需二维后端能力和实机证据。

按 `GITHUB.md` 从指定父提交创建独立 `exp05b`，只提交 `exp05b/` 的脱敏程序和必要材料。包含 SHA256SUMS、任务书、完整执行命令与版本、输入摘要、首次错误与修复、四项原始输出 frames.csv、statistics.npz、fits.csv、weighted_contrasts.csv、汇总脚本与表、图、许可来源及中文 `EXP05B_REPORT.md`。排除原始 bag、.bin、.lineage、实际坐标、镜像、重复代码包和凭据。保留所有历史分支，禁止覆盖或强推。推送后比较 `git rev-parse HEAD` 与 `git ls-remote --exit-code --heads origin refs/heads/exp05b`，若冲突按 GITHUB.md 使用后缀并核对实际分支。部分结果也应归档并如实标注。交付实际分支、SHA、固定报告、ZIP 与远端核验状态。
