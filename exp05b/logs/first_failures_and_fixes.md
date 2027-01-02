# 首次失败与修复记录（exp05b）

1. **官方主执行链（`run05b.sh`）**：零失败，首次执行即全部以退出码 `0` 通过：
   - `sha256sum -c SHA256SUMS`：16 项全部 `OK`。
   - `prepare05b.py`：复用已核验 `exp05a` 缓存 `probe_inputs.zip`（13,615,297 字节，SHA-256 `3e90bf497336a3ff036bcafa5963c1037be9173dab362f194ead94fc7ff75da0`），`PROBE_SHA256SUMS` 校验通过。
   - `test05b.py`：合成自检全部 `PASS`（保留 Python 断言，未使用 `-O`）。
   - `first_lin_snapshots.bin` 与 `.lineage` SHA-256 核验通过。
   - `refit05b.py --bin "$SNAPSHOT_BIN" --out results` 与 `--evaluate results/statistics.npz --out recheck` 退出码 `0`，两份 CSV 逐字节一致（`RECHECK_BYTE_IDENTICAL_OK`）。
   - **未对任何原始输入或随包脚本（`prepare05b.py`、`test05b.py`、`refit05b.py`、`moments.py`、`trace05.py`、`probe05.py`）做任何修改**；**未修改滤波器公式、参数或门限**。

2. **辅助环境与诊断脚本中的非阻断小问题及修复**：
   - **系统默认 `python3` 未安装 NumPy**：云端系统 `/usr/bin/python3` 仅含标准库。修复方式：全程使用仓库已有虚拟环境 `<REPO>/.venv/bin/python -B`（Python 3.12.16、NumPy 2.6.0、SciPy 1.18.1、Matplotlib 3.11.2），同时固定 `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`。
   - **一次性诊断命令列名笔误**：首次在终端快速查询 `results/frames.csv` 时误写列名 `fd_100um_max`（`KeyError`），实际列名为 `100um_max`（`10um_max`、`1mm_max`、`1mm_nflip`）。已改用真实列名重新查询并纳入 `scripts/analyze_exp05b.py`。
   - **`g_norm` 口径区分**：`results/frames.csv` 的 `max_g_norm`（`seq=1721` 为 `38.68`）取自 `refit05b.py` 的单邻域点最大范数 `max_{i,k} ||g_{ik}||_2`；`results/worst_frames_float_audit.json` 的 `g_norm`（`seq=1721` 第 `533` 行为 `57.87`）为 5 个邻域点的 Frobenius 范数 `||g_i||_F`。两者物理含义不同，已在报告与图轴标签中明确区分。
   - **图表排版迭代（视觉审核后修复）**：首轮渲染无任何 Matplotlib 警告，但经逐图目检发现 `fig01(a,b,c)` 图例/标注靠近数据、`fig02(a,b)` 注释框与峰值及图例轻微贴近、`fig03(b)` 子图标题与 `rev=1` 标签重叠且 `b12 (-0.293%)` 与 `b18 (+0.328%)` 被截断、`fig04(a,b,c)` 顶部留白偏紧。已修改 `scripts/plot_exp05b.py` 调整坐标范围（`fig03(b)` 改为 `[-0.34, 0.44]` 完整显示全部 24 块）及图例位置，重绘并再次目检确认无遮挡、无截断。
