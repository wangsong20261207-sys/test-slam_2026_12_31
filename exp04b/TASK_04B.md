# exp04b　把单步更新的偏差拆开检查

上传 `Gemini_Ubuntu_04B_moments.zip`，复制下面一段。包中附 8 帧验收样例和备用的 exp04a 输入包。约 471 MB 的完整快照仍需云端缓存或重新生成。

```text
请在 Ubuntu 云端执行附件 TASK_04B.md 和 GITHUB.md。只做 exp04b，以 exp04a 固定提交 93d77f1a429a8dfac8ed242b970bc2ec8c7cef4d 为基准。优先查找原先的 first_lin_snapshots.bin，校验后离线处理，保留原始快照和旧结果。先复现 8 帧样例和全段 Q，再在完整快照上分解单行与行间交叉项，比较简单的方差尺度模型，保留反例。不要改滤波器或用真值选参数。将脚本、完整命令、轻量输出、中文结论与失败记录同步至 wangsong20261207-sys/test-slam_2026_12_31 独立分支 exp04b，推送后从远端核对完整提交号，返回分支、固定提交、报告链接和备份 ZIP。失败也要按交付约定同步已完成部分，严禁把 8 帧样例当成全段。
```

## 1　唯一问题及边界

exp04a 固定逐帧先验和匹配，在 2,473 帧上发现抽取 25%、50% 匹配行相对于全量的修正差 RMS 超过当前模型预期。现检查两项。第一，偏差有多少来自各行平方项，又有多少来自行与行的交叉项。第二，保持增益不动，仅改变假定的先验和观测方差尺度，能否解释完整数据中的这些差距。

这是对已知开发轨迹的事后诊断。用过的 8 个样例分布在全段，后半段只用于时间稳定性检查。全段实测结果优先，不追求与 8 帧方向一致。不要把交叉项自动归因于历史地图、空间观测相关或传感器噪声。暂不做 H2–H4、定位器部署、滤波增益调参或新地点测试。

## 2　运行与验收

在工作树外的空目录解压，用原 NumPy 环境，记录版本和资源。执行以下命令，目录名冲突时改用空的新输出路径。

```bash
set -euo pipefail
sha256sum -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B moments.py --out check8
```

- 读 [exp04a 固定报告](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/blob/93d77f1a429a8dfac8ed242b970bc2ec8c7cef4d/exp04a/EXP04A_REPORT.md)，查原工作目录的 `runs/v050_full/first_lin_snapshots.bin`，应为 470999064 字节，SHA-256 为 `401bec729e7b451f2ccddfc33e82d27131a1dcb20a5a8d6eae195f91eb29d68d`。设 `SNAPSHOT_BIN` 为已核验文件的绝对路径。执行 `python3 -B moments.py --bin "$SNAPSHOT_BIN" --out full`。禁止使用 `python -O`。
- 8 帧 5 种子合并的 Q 约为 1.37350、1.58413。全段 5 种子按分子与分母分别求和后开方，约为 1.62417、1.58314。核心会核验原时间、行数、先验、增量、协方差、嵌套差协方差恒等式、4101 逐帧值、五种子逐帧均值和 10 组总量。二进制含全部 3,120 行记录，此处对 65 s 后 2,473 个时刻做分解，不依赖参考位置。核验 `full/moments.csv.gz` 共 24,730 行，与 exp04a 的 250 行 B 分段表按块和种子复算。其余 4 个种子的逐帧原始结果上轮没有单独保留。
- 缺缓存时，使用 `recovery/Gemini_Ubuntu_04A_snapshot.zip` 在新目录解压校验，执行 `python3 -B prepare_exp03.py`。从上述固定提交的 `exp04a/` 核对 `SHA256SUMS`。将 `scripts/` 内的运行与分析脚本按原结构置于新工作目录，两个 `patches/exp04a_*` 放入 `work_diag/`。在 `prepared/catkin_ws/src/FAST_LIO` 中先 `git apply --check`，再 `git apply` 追加一次 `exp04a_first_lin_snapshot.patch`，校验 `exp04a_post_patch.sha256`。`build.sh` 不会代为安装该补丁。沿用原任务书的缓存或官方输入核验，运行原 `build.sh`、`replay.sh`、`analyze.sh`，依照 [原回放参数](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/blob/93d77f1a429a8dfac8ed242b970bc2ec8c7cef4d/exp04a/logs/commands_and_exit_codes.json) 设置路径并重新验收主链与 3,120 帧首次更新。仅在重跑通过时用 `--bin "$NEW_BIN" --rebuilt --out rebuilt`，明确另报文件摘要和差异。不得把不同摘要的文件当原缓存。若复算不符，定位首个差异，保留日志，勿放宽断言。

## 3　分解定义与简单模型对照

固定先验 $P$、位姿观测矩阵 $H$、标称方差 $v=0.001$、带符号创新 $h$、底座雅可比 $A$。子集增益补零回全量列顺序，以 $D=A(K_S-K_F)$ 记两个更新之差的线性映射。核查 $V=D(HPH^\top+vI)D^\top=A(P_S^+-P_F^+)A^\top$。用小矩阵算，不生成真实数据的稠密行数平方矩阵。

- 实际总量 `obs` 为 $\|Dh\|^2$，逐行对角项 `obs_diag` 为 $\sum_i\|D_i\|^2 h_i^2$，余项 `obs_cross` 为带符号交叉项。模型总量 `model` 为 $\mathrm{tr}(V)$，同样保留 `model_diag` 和 `model_cross`。共同先验本来就会产生交叉项。不能把它设成零。
- 对两种行数比例分开，输出全部 5 个原种子及合并值。先求和再取比值，列出 $Q^2-1$、$(\sum O_d-\sum M_d)/\sum M$、$(\sum O_c-\sum M_c)/\sum M$。后两项必须加回第一项。报告原始量与符号，不用占比遮蔽相互抵消。按 65 s 起每 10 s 分段，24 个完整区间和第 305 s 后尾段单列。复核 8 帧能否代表全段。另以新增种子 8101–8228 仅复算 8 帧，报告抽样波动。
- 继续做**固定增益**下的方差对照。令 $a,b$ 分别作用于先验和观测方差，$\widehat M=a\,M_p+b\,M_v$，$\widehat M_d=a\,M_{p,d}+b\,M_v$，$\widehat M_c=\widehat M-\widehat M_d$。对应 CSV 的 `model_prior`、`model_noise`、`model_prior_diag`。评价标称 $(1,1)$、共同倍数 $(c,c)$、仅观测 $(1,b)$、仅先验 $(a,1)$、两者分开 $(a,b)$。仅作偏差诊断，禁止把这些数写回滤波器。不要用改了噪声后的重算增益代替固定 D。
- 在 [65,185) s 的 12 个完整块上合并 5 个种子，两个比例共用同一组非负参数。每个“块 × 比例”提供两个残差，分别为预测总量和预测对角项与各自实测的差，均除以该块相应比例的**标称总量**。等权非负最小二乘拟合。交叉项由相减得到，不重复参与拟合。报告设计矩阵条件数与边界解。在 [185,305) s 冻结参数，报总量、对角项、交叉项的上述归一化残差绝对值均值，分比例给出区块方向和最坏区间，尾段单列。若模型改善缺乏稳定性，直接保留不确定结论。
- 在少量实际 H 上固定原增益，生成共享先验与重叠行噪声的理想对照，再做只放大观测方差、只放大先验方差两种正对照，核查期望总量和对角项。保留随机种子、误差范围和程序。若简单尺度已足够解释，优先在另一条开发序列验证。若交叉项仍然异常，下一轮再考虑按空间、法向或拟合来源分组的对照。绝不据本轮直接宣布某种相关性成立。

## 4　交付

严格按 `GITHUB.md` 执行。从 `93d77f1a429a8dfac8ed242b970bc2ec8c7cef4d` 建独立分支 `exp04b`，只提交 `exp04b/` 内的可执行命令、脚本、输入索引和哈希、轻量逐帧矩表、分段与验证表、失败记录、图、`EXP04B_REPORT.md`、SHA-256 清单。路径用环境变量，命令不留省略号。勿上传完整快照、原始 bag、重复历史输入包、凭据或私人路径。推送后比较本地 `git rev-parse HEAD` 与 `git ls-remote --exit-code --heads origin refs/heads/exp04b` 的完整 SHA，若冲突则按约定使用新后缀。返回分支、固定提交、主报告链接、核验回执及可下载 ZIP。分别报告实验和同步状态。
