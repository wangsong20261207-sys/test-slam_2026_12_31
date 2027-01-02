# exp06a 输入与许可

按以下清单恢复 inputs/。使用原始文件名，保留压缩字节，不要先解压。程序和任务书与 inputs/ 同级。

仓库为 [固定版本](https://github.com/wangsong20261207-sys/test-slam_2026_12_31/tree/0230cf4175249b35fa9b784e893917e1874b2724/exp03)，本轮从父提交 429af6e962250fffd6b336243d802572d53e77c8 读取经校验的 exp03 文件。

参考为 [Oxford Spires 原始公开文件](https://huggingface.co/datasets/ori-drs/oxford_spires_dataset/resolve/6dd5b6ec224e098b1dc1a795668392fc3d3e8d81/sequences/2024-03-18-christ-church-03/processed/trajectory/gt-tum.txt)，Christ Church 03。沿用原实验包中的 7,969 行字节。衍生数据沿用 CC BY-NC-SA 4.0，作者与出处见 DATA_LICENSE.md。本轮添加校准评分。

| 文件 | 字节 | SHA-256 |
|---|---:|---|
| exp03/results/v100_belief_odom.csv.gz | 1362784 | `8778beed6d3f37d541890c8f5941275c627ecf917d72dfd74af8e5d3b9f9fd2a` |
| exp03/results/v050_belief_odom.csv.gz | 1369279 | `6fc03da32d37a34b18e2f32282999f9e54fad6ad12e3eb20f58abf497579a23b` |
| exp03/results/v025_belief_odom.csv.gz | 1368861 | `bc65fd5c9aafd3c94abd79f4cd23578f6b55ed0112ca012f88412917af4bb55a` |
| exp03/results/paired.csv.gz | 323553 | `ae908cf021abc03abd9c13ad9e5111c1805802570f678226379e166b3b939d3d` |
| exp03/config/frames.json | 2239 | `4bc0953c282b36f1691214aff1de974c1d2244eea176efef78920c32e8e14f66` |
| exp03/config/pre_registration.json | 6047 | `7bf272ec33888674d17d4d500999250da3d19c358c61dabdc50ef5d83de59438` |
| gt-tum.txt | 1236394 | `1c3e1883702f158f103f5c4d8c713f2860c0567c6a40ff9d6757b6921c0bb8fe` |
