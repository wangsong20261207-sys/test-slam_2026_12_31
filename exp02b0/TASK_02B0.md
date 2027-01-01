# exp02b 开始前先查清参考轨迹的坐标系

将同目录的 `Gemini_Ubuntu_02B0_frames.zip` 上传至 Gemini 云端。解压后可直接要求它执行 `TASK_02B0.md`。这是为真实回放做准备的核查，尚未运行官方轨迹比对。

## 给 Gemini 的任务

延续 SLAM 研究。exp02a 的容器、合成回放和协方差导出已通过。先单独完成 exp02b 的参考系核验。只需 Python、NumPy、SciPy 和小型公开文本，暂不下载点云包，暂不修改滤波器、调整阈值或做密度实验。

1. 解压到空目录，保持 Python 断言开启。记录环境、输入哈希、执行命令、退出状态及所有失败。执行 `sha256sum -c SHA256SUMS` 和 `python3 -B check_spires_frames.py fixture --out sensitivity.json`。后者使用归档的 309 对样本进行三种外参假设的敏感性分析，不能确认参考文件的实际原点。
2. 从 [Oxford Spires 官方序列](https://huggingface.co/datasets/ori-drs/oxford_spires_dataset/tree/main/sequences/2024-03-18-christ-church-03/processed/trajectory) 获取原始 `gt-tum.txt`，并获取 [标定文件](https://github.com/ori-drs/oxford_spires_dataset/blob/main/configs/sensor.yaml)。记录版本、网址、文件大小与 SHA-256，保留原始时间精度。核查 [参考轨迹说明](https://github.com/ori-drs/oxford_spires_dataset/wiki/Ground-Truth) 与 [标定定义](https://github.com/ori-drs/oxford_spires_dataset/wiki/Sensors)。网络失败或需要登录时，报告具体限制，继续完成本地可做的检查。
3. 用 `python3 -B check_spires_frames.py fixture --gt gt-tum.txt --out comparison.json` 比对。检查 `official_gt_comparison`。程序只报告数字，不自动判定文件同一。先比较旧 `ref.tum` 全 839 行和官方同时间位姿，报告相差 1 微秒以内的一一配对数、最大位置差和姿态夹角。禁止先做刚体对齐。检查四元数顺序与正负号等价。若不一致，排查时间版本、裁剪、插值、坐标变换与 `ref-tum.txt` 的来源。检查同时间右乘的相对变换是否接近固定的 `T_BL`、其逆或单位阵。匹配不足时不能宣称两个文件等价。不要对着自身做比较当作通过。
4. 统一 `T_AB` 为将 B 系点转到 A 系。用官方前相机标定独立计算 `T_IL = inv(T_CI) @ T_CL`、`T_IB = T_IL @ inv(T_BL)`，与脚本中的快照比较。用一个非零激光点及原点验证 `T_CI @ T_IL @ p_L = T_CL @ p_L`。确认 [FAST-LIO2 实现](https://github.com/hku-mars/FAST_LIO/blob/7cc4175de6f8ba2edf34bab02a42195b141027e9/src/laserMapping.cpp#L207-L217) 接收 `T_IL`。旧 `imu_to_lidar.json` 与这份标定的 `T_IL` 互逆，不要照搬或根据文件名决定方向。
5. 官方 `gt-tum.txt` 按说明对应 base。若确认旧参考与之相同，保留旧复现表，另用 `T_WB=T_WI @ T_IB` 及完整右扰动协方差 `Ad(inv(T_IB)) P Ad(inv(T_IB))^T` 输出 base 原点表。若选择雷达原点，则同时将参考转为 `T_WL=T_WB @ T_BL`，估计转为 `T_WL=T_WI @ T_IL`，报告各物理点的差别。位置只看平移误差，不混入 SE(3) 对数平移。尚未确认旧参考来源时，仅将换算表列作条件分析。严禁按得分挑外参。报告官方参考约 1–2 cm 的精度限制，不把量级当单轴噪声方差。
6. 交付中文结论、执行记录、输入与输出哈希、脚本、矩阵、数值及无法确认项。明确新的真实回放应使用的传感器配置、评价原点和公式。若旧裁剪来源仍不清楚，可为新回放独立使用官方原始 gt 和对应标定，并把旧表保留为工具复现。不得覆盖 exp01 和 exp02a。仅返回结果包，向 GitHub 推送需要用户另行指定分支并授权。保留 `DATA_LICENSE.md` 与 `fixture/PROVENANCE`。

本轮不把旧参考文件的物理身份、真实数据精度、点数根因、实时性或二维机器人迁移性写成已证实结论。
