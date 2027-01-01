# exp02b0　Oxford Spires 坐标系核验

本目录补存 2027-01-01 交付的参考系实验。任务范围包括旧参考轨迹、外参方向、评分原点及纯位置重算。该阶段未回放真实 rosbag。已去掉本机路径与临时会话标识，保留原始交付的哈希。旧脚本或报告中的交付约定只反映当轮历史。

## 结论

[中文摘要](./EXP02B_ONE_PAGE_SUMMARY.md) · [实验报告](./EXP02B_FRAME_VERIFICATION_REPORT.md) · [逐配置结果](./results/origin_tables.csv) · [原始输入来源](./results/official_sources.json)

- 旧 ref.tum 839 行对应上传清单所指 gt-tum.txt 的第 148–986 行，评分参考点是 [base](https://github.com/ori-drs/oxford_spires_dataset/wiki/Ground-Truth#ground-truth-trajectory)。
- 滤波器输入使用 T_IL，base 评价使用 T_IB。历史启动配置未知。309 帧全段拟合，base 位置 RMSE 12.554 mm，预测 RMS 1.418 mm，k 77.19，标称 90% 命中 0/309。参考精度约 1–2 cm，不能将差额直接归因于点数。
- 独立复算 36 行见 [复算表](./review/recomputed.csv)。[额外时间检查](./review/verification.json) 使用同一开发序列更长的已保存估计，10 ms 筛选保留 2,393/3,120 帧，排除 727 帧。该筛选与定位器丢帧应分别记录。

## 重现

1. 先在本目录用 `sha256sum -c ARCHIVE_SHA256SUMS` 核对补存副本。原始附件 `exp02b_frames_deliverables.zip` 的 SHA-256 为 `483bdb68376f8f8a3fe974c9ff870fff18bae9999b08f325750e543257394793`。原附件不在本目录中。资料已清理临时路径，不重复上传原始点云、第三方网页正文和上游完整代码。
2. 复制本目录到临时运行目录，使用 Python、NumPy、SciPy，保留断言。`SHA256SUMS` 是当时七项输入的原始清单，数据摘录与来源见 [许可](./DATA_LICENSE.md) 和 [历史来源](./fixture/PROVENANCE)。`TASK_02B0.md` 仅用于还原校验。
3. 依照 `results/official_sources.json` 在固定版本下载 [gt-tum.txt](https://huggingface.co/datasets/ori-drs/oxford_spires_dataset/resolve/6dd5b6ec224e098b1dc1a795668392fc3d3e8d81/sequences/2024-03-18-christ-church-03/processed/trajectory/gt-tum.txt) 至 `downloads/gt-tum.txt`。核对 SHA-256 为 `1c3e1883702f158f103f5c4d8c713f2860c0567c6a40ff9d6757b6921c0bb8fe`。标定文件按 [sensor.yaml](https://github.com/ori-drs/oxford_spires_dataset/blob/main/configs/sensor.yaml) 复核。
4. 在运行副本执行以下各步。复算结果与保存表格允许浮点末位差。

```bash
sha256sum -c SHA256SUMS
python3 -B check_spires_frames.py fixture --out results/sensitivity.json
python3 -B check_spires_frames.py fixture --gt downloads/gt-tum.txt --out results/comparison.json
python3 -B verify_spires_frames.py
```

归档副本保留作者与数据署名，适用原数据许可。完整实验材料和复算记录仅用于这一轮坐标系判断。
