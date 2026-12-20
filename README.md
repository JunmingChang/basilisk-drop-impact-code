# 液滴撞击壁面附着液滴的轴对称 VOF 数值模拟

本仓库为论文《液滴撞击壁面附着液滴的流体力学机制》的配套计算代码，包含轴对称流体体积法（VOF）求解器、参数扫描与网格收敛作业脚本，以及 16 个工况的汇总指标表。全部结果均基于开源求解器 [Basilisk](http://basilisk.fr)（发布版 `'25-02-26`）计算，未使用商业软件或受限数据。

## 1. 物理问题与数值方法

考虑直径 $D$、速度 $V$ 的入射液滴沿对称轴下落，撞击刚性壁面上接触角 $90^\circ$ 的半球形附着液滴。以 $D$、$V$ 与液相密度 $\rho_l$ 无量纲化，取 $D=V=\rho_l=1$；控制参数为
$We\in\{5,15,40,100\}\times V^{*}\in\{0.5,1,2,4\}$（$V^{*}=V_p/V_i$ 为靶液滴与入射液滴的体积比），共 16 个工况。固定参数为 $Re=2000$、$Bo=0.5$、$\rho_l/\rho_g=850$、$\mu_l/\mu_g=55$、初始间距 $0.3D$、接触角 $90^\circ$，半球靶液滴半径 $R_s/D=(V^{*}/4)^{1/3}$。

求解器采用轴对称 Navier--Stokes 方程与几何 VOF 界面重构（PLIC），表面张力以平衡力格式结合高度函数曲率计算，重力项以静水平衡格式离散；气相与液相黏度按体积分数作调和平均。四叉树自适应网格最低层级为 6，最高层级由 `MAXLEVEL` 给定；体积分数场与速度场的小波容差分别为 $10^{-4}$ 与 $10^{-2}$。生产计算采用 `LBOX=5` 的正方形计算域，对射流接近上边界的工况另以 `LBOX=8` 复算；网格独立性检验对基线工况（$We=15$，$V^{*}=1$）比较 Level 9、10、11。

## 2. 运行环境

| 组件 | 版本 | 说明 |
|---|---|---|
| Basilisk | `'25-02-26` | `qcc` 须在 `PATH` 中，如 `export BASILISK=~/basilisk/src; export PATH=$PATH:$BASILISK` |
| GCC | ≥ 9.3 | 需支持 OpenMP；低版本（如 GCC 4.8）无法编译 |
| 作业调度器 | Torque/PBS（可选） | 批量计算使用，亦可在本地后台运行 |

单个 Level 10 工况（$T_{\mathrm{END}}=8D/V$）建议采用 8 个 OpenMP 线程；全部 16 个工况可按第 4.2 节批量提交，实际耗时取决于计算资源。

## 3. 仓库结构

```
basilisk-drop-impact-code/
├── README.md
├── LICENSE
├── src/
│   ├── drop_impact.c        # 轴对称 VOF 求解器：能量、液冠、界面高度与壁面压力
│   │                        #   诊断，液相连通域（SAT）与界面线段输出
│   └── drop_impact_viz.c    # 网格可视化导出：t=0 与 0.6D/V 的叶子网格及界面线段
├── jobs/
│   ├── sweep.pbs            # 16 工况矩阵：2 批 × 8 工况 × 4 线程，LBOX=5
│   └── sweep_fix.pbs        # 8 个射流到达域顶工况的 LBOX=8 复算
└── results/
    └── sweep_metrics.csv    # 16 个生产工况的汇总指标
```

## 4. 运行模拟

### 4.1 单工况计算

在仓库根目录执行：

```bash
CASE=we15_v1 && mkdir -p run-$CASE && cd run-$CASE
cp ../src/drop_impact.c .
qcc -disable-dimensions -O2 -fopenmp \
    -DWE=15 -DVSTAR=1 -DMAXLEVEL=10 -DLBOX=5 -DTEND=8 -DHIT=1 \
    -autolink drop_impact.c -o sim_$CASE -lm
OMP_NUM_THREADS=8 ./sim_$CASE > /dev/null 2> log.txt
```

源文件须置于编译目录；`-disable-dimensions` 用于关闭本版 Basilisk 对轴对称与壁面边界组合的维度检查。计算在算例目录生成以下文件：

- `log.txt`：每步输出 `LOG t dt KE Esigma Eg Vol apex crown Fwall`，每 $0.2D/V$ 输出 `SAT t nclusters v1 v2 ...`。其中 `apex` 为界面最高点，`crown` 为近壁区（$x<R_s+0.25$）界面最大径向坐标，`Fwall` 为壁面压力积分，`Eg` 为重力势能；`nclusters` 为 $f>0.5$ 的液相连通域个数（含主体液团）。
- `f.gif.ppm`：`output_ppm` 输出的多帧原始 PPM 界面帧序列。
- `facets.dat`：每 $0.1D/V$ 一帧的界面线段，帧头为 `# t <t>`。

源程序中 `LBOX` 默认值为 4；论文结果均显式传入 `-DLBOX=5` 或 `-DLBOX=8`。网格独立性检验对基线工况分别以 `-DMAXLEVEL=9/10/11` 重编译运行。

### 4.2 批量计算

在仓库根目录提交 Torque 作业：

```bash
qsub jobs/sweep.pbs          # 16 工况矩阵，输出至 run-<case>/
qsub jobs/sweep_fix.pbs      # LBOX=8 复算，输出至 run-<case>_L8/
```

## 5. 汇总指标与适用范围

`results/sweep_metrics.csv` 列定义如下：`t_contact` 为接触特征时间；`crown_max`、`t_crown_max` 为液冠最大半径及其时刻；`apex_rebound` 为回弹或射流阶段主体界面最高点；`ceiling_touched` 表示界面最高点到达计算域顶部（非物理射流）；`final_clusters` 为 $t=8D/V$ 时液相连通域总数；`satellite_events` 为出现多于一个液相连通域的采样次数（字段名沿用代码命名）；`vol_drift_pct` 为液相体积相对误差（%）；`Esigma_ratio` 为末态与初始表面能之比；`lbox` 为计算域边长。表中为各工况首轮单次运行结果；末态分离液团的存留需结合重复运行判断。

结果适用范围与局限：

1. **气膜排液未解析。** 聚并发生在网格尺度（约 $10^{-3}D$），释放的界面能偏大并以网格敏感的毛细射流耗散。低 $We$ 工况中该非物理射流可到达计算域顶部（表 3 以 `†` 标记），相应 `apex` 仅作定性参考。
2. **末态分离液团为网格尺度。** 其体积约 $10^{-6}$--$10^{-7}D^3$，仅占数个网格单元，且在重复运行间是否保留至末态不确定；不能视为宏观子液滴，亦不足以确定部分聚并的分区边界。
3. **模型简化。** 采用轴对称假设，未考虑偏心撞击、冠缘周向失稳与接触角变化；壁面载荷谱仅输出而未系统分析。宏观量（液冠最大半径、能量收支、主体形态）在 Level 10 及以上网格适用；聚并/回弹阈值与射流细观结构不宜由本数据集定量判定。

## 6. 引用与许可

本仓库中 `src/*.c` 与 `jobs/*.pbs` 基于 Basilisk（GPL-3.0-or-later）编写，按 **GPL-3.0-or-later** 发布；`results/` 按 **MIT License** 发布。完整条款见 `LICENSE`。

原始逐工况日志与帧序列数据量较大，未随仓库附带；可按第 4 节重新生成，汇总数值见 `results/sweep_metrics.csv`。使用本仓库代码或数据时，请引用：

> 常峻铭. 液滴撞击壁面附着液滴的流体力学机制. 西安交通大学, 2026.

Copyright (c) 2026 常峻铭
