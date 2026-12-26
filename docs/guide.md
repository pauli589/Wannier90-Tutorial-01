# 从硅键到能带插值

[返回首页](../README.md) · [下载 Si_W90.zip](https://raw.githubusercontent.com/pauli589/Wannier90-Tutorial-01/main/Si_W90.zip)

第一次跟练，建议先让脚本产生 `bands.png`，再改一次能窗，最后从 VASP 开始做。若只看图，解压后直接打开 `轨道查看器.html`，可在五个视图间切换。离线版 `跟练手册.html` 按视频的 15 节组织，含公式、完整命令和交互练习。两份 HTML 放在一起，便于来回跳转。

<a id="replay"></a>
## 1　用已保存的接口矩阵运行 Wannier90

以下命令假设已经在 WSL 的 Linux 主目录解压出 `~/Si_W90`。如果放在其他位置，先进入能看到 `files`、`reference` 和 `replay.sh` 的目录。推荐用 Linux 文件系统，练习脚本会创建符号链接。

需要 Bash、Python 3.9 或更高版本、NumPy、Matplotlib 和 `wannier90.x`。课程使用 Ubuntu 22.04、Wannier90 3.1.0。先检查环境和数据。

~~~bash
cd ~/Si_W90
command -v wannier90.x
python3 -c 'import numpy, matplotlib; print(numpy.__version__, matplotlib.__version__)'
sha256sum --quiet -c SHA256SUMS
~~~

校验命令成功且无输出时，运行下面的脚本。

~~~bash
bash replay.sh
~~~

脚本新建 `replay/`，用两个 6×6×6 网格的 `.amn`、`.mmn`、`.eig` 重算模型 A 和 B，并把 B 的冻结窗上限改为 7.5 eV 再做一次。10³、12³ 模型、独立 VASP 对照点和三维轨道截面来自参考数据。这里不调用 VASP，也不重新生成 UNK。

**途中会看到两次预设的 FAIL。** 第一次是外窗太窄，第二次是冻结窗太宽。后续应出现 `PASS`、收敛信息和 `Done.`。如需再跑一次，用 `bash replay.sh replay2` 新建输出目录。其他失败请检查对应目录的 `run.log`、`wannier90.wout`，不要跳过错误进入下一步。

| 输出 | 读图问题 |
| --- | --- |
| [bands.png](bands.png) | 只选四条价带的模型，能描述导带吗？ |
| [valley.png](valley.png) | 最低点在 X 点之前多远？ |
| [test_f075/exercise.png](exercise.png) | 缩小冻结窗后，谷底位置和能量是否同时改善？ |

<a id="live"></a>
## 2　从空目录开始做 VASP 接口计算

以下步骤与上一节可以独立进行。使用已授权的 VASP、MPI、Si 的 PBE 势和支持 Wannier90 接口的编译版本。课程原算例用 VASP 6.6.0、`-DVASP2WANNIER90` 和 `PAW_PBE Si 05Jan2001`。保持同一个 Bash 终端。先把下面的示例路径改为自己的硅势路径。

~~~bash
cd ~/Si_W90
export src="$PWD/files"
export si="$HOME/your-potential-library/Si/POTCAR"
test -s "$si" && echo "Si potential found"
command -v vasp_std wannier90.x mpirun
~~~

确认硅势存在、三个程序都能找到，再创建空目录。若已有 `live`，换新名字，避免覆盖之前的结果。

~~~bash
mkdir live && cd live
pwd
ls -A
~~~

确认当前目录为空，再准备自洽输入。

~~~bash
mkdir 00_scf 01_bonds 02_sp3 03_check 04_valley
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd 00_scf
cp "$src"/00_scf/{POSCAR,INCAR,KPOINTS} .
cp "$si" POTCAR
grep TITEL POTCAR
~~~

### 05:00　自洽与后台运行

[自洽输入](../files/00_scf/) 采用 11×11×11 网格，设置 `LCHARG = .TRUE.` 保存电荷密度。每次进入新的 VASP 计算目录，准备好四个输入文件后，在该目录执行一次下面的命令。

~~~bash
mpirun -np 4 vasp_std > vasp.log 2>&1 &
pid=$!
jobs -l
tail -n 4 vasp.log
wait "$pid"
echo "exit = $?"
tail -n 12 OUTCAR
~~~

`> vasp.log` 把标准输出写入文件并覆盖同名旧日志，`2>&1` 把错误信息写到同一处，末尾的 `&` 让程序在后台运行。`wait` 等待这次任务结束。退出码为 0 后，还要检查电子步是否收敛、OUTCAR 是否正常结束。自洽完成应有非空的 CHGCAR。本例中的 4 个进程是本机设置。

### 07:15　四个键中心，四个局域轨道

~~~bash
cd ../01_bonds
cp ../00_scf/{POSCAR,POTCAR,CHGCAR} .
cp "$src"/01_bonds/{INCAR,KPOINTS,post.win} .
~~~

在这里执行上面的 VASP 运行段。[A 的 INCAR](../files/01_bonds/INCAR) 用四个键中心的 s 投影，`NBANDS = NUM_WANN = 4`。这里用 `ICHARG = 11` 读取并固定上一步的密度，在新的完整均匀网格上得到接口数据。

确认 VASP 完成，再执行下面的局域化步骤。保留一份干净的 `interface.win`，修改参数时重新拼接，不要反复追加相同字段。

~~~bash
ls wannier90.{win,amn,mmn,eig}
grep -E 'num_bands|num_wann|mp_grid' wannier90.win
cp wannier90.win interface.win
cat interface.win post.win > wannier90.win
wannier90.x wannier90 > run.log 2>&1
grep -E 'criteria satisfied|All done|Final Spread' wannier90.wout
~~~

`.amn` 记录与初始投影的重叠，`.mmn` 记录相邻 k 点之间的重叠，`.eig` 给出本征值。这里四条价带形成孤立子空间。A 的总展宽约为 7.6585 Å²。

### 15:11　两个硅原子，八个 sp³ 轨道

~~~bash
cd ../02_sp3
cp ../00_scf/{POSCAR,POTCAR,CHGCAR} .
cp "$src"/02_sp3/{INCAR,KPOINTS,post.win} .
~~~

再执行一次 VASP 运行段。[B 的 INCAR](../files/02_sp3/INCAR) 给每个硅原子四个 sp³ 投影。计算 12 条能带，目标维数为 8。先检查生成的文件，再决定从这 12 条带中选择哪部分。

<a id="windows"></a>
## 3　先数能带，再运行解纠缠

在 `02_sp3` 里执行。这里的能窗单位为 eV，直接使用 `wannier90.eig` 中的能量。不要预先减去画图用的费米能。

~~~bash
python3 "$src"/compare_valence.py
python3 "$src"/windows.py 17 9
~~~

[计数脚本](../files/windows.py) 的两个数字依次是外窗和冻结窗的上限。两者下限在本例中均为 −7 eV。外窗给出可选状态，冻结窗规定必须保留的状态。每个 k 点至少有 8 个候选态，同时最多有 8 个必须保留的态。其余自由度用来选择随 k 变化平滑的子空间。

| 外窗上限 | 冻结窗上限 | 6³ 网格上的结果 |
| ---: | ---: | --- |
| 15 | 9 | 3 个点候选不足，第 22 个点只有 6 个候选 |
| 17 | 12 | 12 个点冻结过多，第 12 个点要保留 9 个态 |
| 17 | 9 | 216 个点全部通过，外窗 10–12 个态，冻结窗 5–8 个态 |
| 17 | 7.5 | 计数也通过，插值精度还要独立检验 |

确认 [post.win](../files/02_sp3/post.win) 选择了 17 和 9 eV。按 A 的局域化步骤保存接口文件、拼接参数并运行 Wannier90。B 要同时查看 `Disentanglement` 和 `Wannierisation` 的收敛信息。参考总展宽约为 19.8677 Å²，两组轨道数不同，不能只靠总展宽判断哪个模型更好。

<a id="check"></a>
## 4　用独立的 VASP 路径验算

从 `02_sp3` 开始准备两个对照目录。

~~~bash
cd ..
for d in 03_check 04_valley; do
    cp 00_scf/{POSCAR,POTCAR,CHGCAR} "$d/"
    cp "$src"/"$d"/{INCAR,KPOINTS} "$d/"
done
~~~

分别进入 `03_check` 和 `04_valley` 执行 VASP 运行段。第一个目录沿 L–Γ–X–U｜K–Γ 采样，保留各段端点共 160 条记录。第二个目录只在 Γ–X 取 201 点。完成后回到 `live`，运行以下命令。

~~~bash
python3 "$src"/check.py
~~~

[检查脚本](../files/check.py) 用实空间哈密顿量和 `_wsvec.dat` 中的平移信息重建能带。若要添加 10³ 与 12³，按离线手册第 14 节从 B 组准备两个新目录。仓库也提供 [10³](../files/05_dense/) 和 [12³](../files/06_dense12/) 的现成输入，需分别运行 VASP、检查能窗并执行 Wannier90。加密组关闭了 UNK 写出和三维轨道绘制。在 `live` 再运行检查脚本前，先另存想保留的旧图。

![硅的导带谷底与插值偏差](valley.png)

| 模型 | Γ–X 最低点位置 | 路径带隙 / eV | 第 5 条带 RMS / meV |
| --- | ---: | ---: | ---: |
| VASP 201 点 | 0.8400 | 0.609856 | 参考 |
| B 6³ | 0.8085 | 0.596274 | 51.75 |
| B 10³ | 0.8340 | 0.611318 | 6.75 |
| B 12³ | 0.8450 | 0.609106 | 4.81 |

位置 0 表示 Γ，1 表示 X。整条能带图以自洽费米能为零点，本次为 5.9306 eV。谷底对照图以 VASP 的 Γ 点价带顶为零点，表中各模型的带隙则相对各自的 Γ 点价带顶计算。误差只统计三套原始网格都未覆盖的 194 个共同测试点，不能代表全布里渊区。

<a id="exercise"></a>
## 5　只改变一个参数

重放已包含这一步。想单独检查数据，可以在解压后的 `Si_W90` 根目录执行以下命令。

~~~bash
python3 tables.py my_tables replay
~~~

它会把轨道截面、216 点能窗计数及 201 点谷底对照写到新目录。未运行重放时可改用 `python3 tables.py my_tables`，读取参考数据。

![改变冻结窗上限后的谷底位置和误差](exercise.png)

把冻结窗上限从 9.0 改到 7.5 eV，谷底位置由 0.8085 移到 0.8433，更接近参考的 0.8400。带隙却从 0.596274 eV 降至 0.551546 eV，偏差变大了。选择能窗时要同时检查关心的能量和位置。

## 延伸阅读

[Wannier90 方法说明](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/methodology/) · [VASP 的 Wannier 轨道构造](https://vasp.at/wiki/Constructing_Wannier_orbitals) · [VASP 接口设置](https://vasp.at/wiki/LWANNIER90)

以上数值来自本课硅算例。若改变晶格、能量参考或投影，需重新核对能带顺序、能窗和收敛性。
