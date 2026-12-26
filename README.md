# Wannier90 入门教程 01 · 硅的成键轨道与能带插值

硅的导带谷底在 Γ 到 X 的什么位置？这期从四个 Si–Si 键中心出发，先把四条价带变成局域轨道，再从十二条能带中选出八维子空间，用 VASP 的独立计算点检验插值。

**[下载 Si_W90.zip（约 17 MB）](https://raw.githubusercontent.com/pauli589/Wannier90-Tutorial-01/main/Si_W90.zip)**　·　**[在线阅读跟练手册](docs/guide.md)**　·　[上一期 VASP 硅晶体入门](https://github.com/pauli589/VASP-Tutorial-01)

![硅的价带与解纠缠后的八条能带，比较 VASP 直接计算和 Wannier90 插值](docs/bands.png)

## 选一个起点

| 你想做什么 | 第一步 |
| --- | --- |
| 先看三维轨道 | 解压上方 **Si_W90.zip**，用浏览器打开 `Si_W90/轨道查看器.html`。切换键中心和 sp³ 轨道，拖动旋转。 |
| 对照视频跟练 | 打开同目录的 `跟练手册.html`。其中有 15 节讲解、命令、能窗试算与谷底对照。 |
| 已安装 Wannier90，想先跑一遍 | 用压缩包里的接口矩阵[重做两组局域化](docs/guide.md#replay)，不需要运行 VASP。 |
| 从 VASP 开始 | 打开[逐步计算指南](docs/guide.md#live)，准备自己的 Si 势和带 Wannier90 接口的 VASP。 |

请优先下载上面的 **Si_W90.zip**。GitHub 的 Code → Download ZIP 会把仓库再打包一层，使用前仍需解压里面的 `Si_W90.zip`。仓库中的 [HTML 手册](docs/跟练手册.html) 和 [轨道查看器](docs/轨道查看器.html) 供下载，交互功能在解压后本地使用。

## 按视频找到输入文件

| 视频起点 | 计算内容 | 输入与检查 |
| --- | --- | --- |
| 05:00 | [00 静态自洽](files/00_scf/) | [POSCAR](files/00_scf/POSCAR) · [INCAR](files/00_scf/INCAR) · [KPOINTS](files/00_scf/KPOINTS)，生成 CHGCAR |
| 07:15 | [01 键中心模型 A](files/01_bonds/) | [INCAR](files/01_bonds/INCAR) · [KPOINTS](files/01_bonds/KPOINTS) · [post.win](files/01_bonds/post.win)，四条价带 → 四个轨道 |
| 15:11 | [02 sp³ 模型 B](files/02_sp3/) | [INCAR](files/02_sp3/INCAR) · [KPOINTS](files/02_sp3/KPOINTS) · [post.win](files/02_sp3/post.win)，十二条能带 → 八个轨道 |
| 19:05 | [选择外窗与冻结窗](docs/guide.md#windows) | [逐点计数脚本](files/windows.py) · [216 个点的记录](tables/windows_216.csv) |
| 23:31 | [03 高对称路径](files/03_check/) | [重建能带](files/si_model.py) · [比较误差](files/check.py) |
| 25:23 | [04 Γ–X 谷底](files/04_valley/) | [201 点对照表](tables/valley_201.csv) |
| 27:32 | 加密原始网格 | [05 10×10×10](files/05_dense/) · [06 12×12×12](files/06_dense12/) |
| 29:55 | [改变冻结窗](docs/guide.md#exercise) | [练习脚本](files/exercise.py) · [结果图](docs/exercise.png) |

各步共用 00 的晶体结构。完整矩阵和参考计算放在练习包的 `reference/`。仓库额外把两套加密输入从 `reference/` 提取到 `files/`，方便直接查看。未附带 POTCAR、授权程序、原始波函数和视频。

## 读图练习 · 带隙接近，谷底也一定准吗？

![Γ–X 的第 5 条带及相对于直接计算的误差](docs/valley.png)

VASP 在 Γ–X 的 201 个点上找到的最低点位于全程的 **84.0%**。6³ 模型给出 **80.85%**。比较时把三套均匀网格中出现过的点都去掉，剩下 194 个共同检验点。第 5 条带的均方根误差由 6³ 的 **51.75 meV** 降至 12³ 的 **4.81 meV**。

[查看统计结果](docs/metrics.json) · [理解误差与能量零点](docs/guide.md#check) · [查看沿键方向的轨道截面](tables/bond_111.csv)

本例采用硅原胞、PBE、非磁性、无 SOC。能窗数值与本次能量参考有关，换材料或计算设置后需要重新检查。
