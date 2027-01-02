# 首次失败与修复记录（exp06a）

1. **官方主评分链（`scripts/run06a.sh` / `score06a.py`）**：零失败，首次执行即全部退出码 `0`：
   - `sha256sum -c SHA256SUMS`：12 项全部 `OK`。
   - `score06a.py --check`：`PASS`，三档 `INPUT_OK`（`max_logS_delta`：`v100` `2.877e-10`、`v050` `3.605e-10`、`v025` `1.571e-9`）。
   - `score06a.py --out results`：`SCORE_OK 48 144 1200 54`。
   - **未对任何输入文件或 `score06a.py` 做任何修改**；未修改滤波器、轨迹、外参、时间窗或评价协议；未使用 `-O`。

2. **辅助执行与独立复核中的非阻断首次失败及修复**：
   - **解压前命令工作目录不存在**：首次调用解包命令时将 `Cwd` 指向尚未创建的 `<WORK>`，返回 `exit 127`（`cmdlauncher: chdir: No such file or directory`）。修复：从 `<HOME>` 启动命令并先执行 `mkdir -p`，再通过 `env -C <WORK> PY=<VENV_PY> bash run06a.sh` 执行。
   - **独立复核脚本 `verify_from_paired.py` 首次 Brent 无导数搜索收敛精度略逊于 BFGS**：初版仅用 `scipy.optimize.minimize_scalar(..., method='brent', options={'xtol': 1e-13})` 拟合一维 `count` 模型时，与 `score06a.py`（`BFGS`, `gtol=1e-10`）的最大绝对差为 `1.247088e-06`（出现在 `v025 rev=1 count b=6 pred_mm`，因 `Δbeta_N = 1.93e-7`，相对误差约 `4.0e-8`；而 `raw`/`scalar`/`fixed`/`scale` 全部解析项已小于 `1e-7`）。修复方式：**保留严格独立性（不引入 `score06a.py`，也不放宽 `atol=1e-6`）**，在 Brent 搜索后追加最多 10 步精确一维 Newton 抛光，使最终梯度小于 `1e-11`，复跑后 `overall_max_abs_diff` 降至 **`1.645e-09`**（`scalar`/`fixed`/`scale` 为 `3.296e-11`，`count` 为 `1.642e-10`）。
   - **图表目检微调**：首轮 `fig01_calibrated_logs_and_coverage.png` 无任何 Matplotlib 警告，但右上子图（`v025`）`shape` 柱顶 `+0.27` 标签与灰色 `RMSE (mm)` 文本轻触，且 `v100 count` 等极小柱未标值。已调整第 1 行纵轴至 `[-2.16, 0.80]` 并标出全部柱值，重绘后再次目检确认无遮挡、无截断。`fig02_both_vs_travel_blocks_and_tail.png` 首轮即无遮挡。
