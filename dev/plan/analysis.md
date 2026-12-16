# 待办：ferro-analysis（MD 分析、数据集、网络）

> 从 `dev/plan.md` 按需读取；定级规则见 `plan.md` 顶部。

## 优先级高

### BVS 键价和：从 MD 轨迹逐帧计算（2026-12-16 提出；功能类，用户明确要求定为高）

2026-12-16 调研结论（未落地，无代码）：业内没有统一的「MD 轨迹 BVS」规程，通行做法是逐帧逐原子求和、
再对时间平均 / 看分布。落地须按 `add-analysis` 技能走，动手前先出计划给用户批。

**公式**：$S_i=\sum_j \exp((R_0-r_{ij})/b)$，$j$ 只取反离子；$R_0$ 按「元素对 + 阳离子价态」查表，$b$ 常取 0.37 Å
（软离子可到 0.5 Å 以上）。派生量：偏差 $d_i=S_i-V_i$；GII $=\sqrt{\langle d_i^2\rangle}$（稳定结构 < 0.1 vu，
0.1–0.2 vu 为应变结构）；键价矢量和（理想为 0）。

**参数与截断必须配套**（截断对结果影响大：Adams 的 Li–O，截断 2.67 Å 时 $R_0=1.466$、$b=0.37$，
≥ 4.2 Å 时 $R_0=1.1525$、$b=0.515$）：

| 参数集 | 特点 | 截断约定 |
|---|---|---|
| IUCr `bvparm2020.cif`（Brown & Altermatt 1985、Brese & O'Keeffe 1991 等） | 最常用，$b$ 基本固定 0.37 | 第一配位壳 |
| Gagné & Hawthorne 2015（Acta Cryst. B） | 128 种阳离子–O 重评 | 第一配位壳 |
| softBV（Chen & Adams, IUCrJ 2017） | 706 对，$b$ 由 Pearson 软度差定 | 自洽大截断，玻璃约 6 Å |
| softNC1（Chen & Adams） | softBV 的变体 | 第一配位壳，适合合理性检查 |

**现有实现**：pymatgen `BVAnalyzer`（源码核实：O'Keeffe–Brese 1991 的 r / c 电负性公式推 $R_0$，$b$ 写死 0.31，
硬截断 `max_radius=4` Å；用途是猜氧化态，不适合定量）；softBV（静态结构的位点能 / 迁移通道）；LAMMPS
`pair bondval`（BV 当力场，非后处理）。

**轨迹上的三类做法**：
1. 逐帧求 BVS 再平均 / 看分布 —— Bickmore 等 AIMD 水与水合离子（J. Phys. Chem. A 113, 1847, 2009）；
   Rossano 等 $CaO$–$FeO$–$2SiO_2$ 玻璃用平均 BVS 检验 MD 势（J. Non-Cryst. Solids 2002）。**玻璃 / 熔体唯一普适的做法**
2. 时间平均结构上求 BVS —— Müller / Maass 等 $Li_2SiO_3$ 玻璃（arXiv cond-mat/0607523）：能估位点数目、定位差
3. BV 失配 / 位点能网格图 —— Adams（离子迁移通道），产物是网格，可进 `map` 家族

**口径陷阱**：$\exp$ 是凸函数，逐帧 BVS 的平均 ≥ 平均距离代入的 BVS（热振动使前者偏高）；Brown 有键的热膨胀
与参数温度修正的工作（1997），公式未取到。

**与 Ferro 的契合**：方法 1 套现有逐帧累加（`NeighborList` + accumulator，分箱走 `util::bins`），按元素出 $S$ 的直方图
与逐帧 GII；可按配位态分组（如 Al4 / Al5 / Al6，借 `net` 的分类），直接服务用户的 Al5→Al6 研究。

**待用户拍板**：参数表用哪套、能否随软件分发（许可待查）；价态怎么给（用户指定 / 元素默认）；截断（随参数集 /
g(r) 第一极小 `md/shell.rs` / 固定值）；平均按原子还是按元素；要不要做方法 3。

**未核实**：Brown 2009 综述（Chem. Rev.，PMC2791485）的公式是图片、末尾约 15% 未读；Rossano、Adams、Bickmore 的
数值与截断约定来自摘要转述，落地前要读原文；softBV 位点能的软度常数与截断值未找到。

## 优先级中

### 分析侧逐帧消费（2026-12-12 由低提到中，审查 2026-12-10 F8-1 / D2，用户批准）

整条轨迹一次读进内存：5003 原子 × 400 帧 `info` 峰值 71.7 MB、`traj gr` 82.3 MB（约 36 B/原子/帧），
10 万帧外推 18–21 GB。三步：

1. ✅ ferro-io 的按帧读入 `read_each`（2026-12-12）：xyz / extxyz / LAMMPS dump 真流式（reader 写进
   `FrameSink`，整读是 `Trajectory`、流式只留上一帧），其余格式整读后逐帧交出；`ferro info` 已改用，
   同规模实测峰值 RSS 59.0 → 7.4 MB。CLI 入口 `io_dispatch::read_frames`
2. ✅ 与帧无关的统计（gr / angle / map / net）逐帧累加（2026-12-13 完成，判据见 `decisions.md`「分析侧逐帧消费的口径」；2026-12-12 用户定口径：gr 单遍乐观 + 罕见回退、
   `--last-n` 先数帧再跳过、ferro-py 仍整读）。CLI 入口 `batch::drive_frames` / `args::common::Frames`。
   - ✅ gr / sq：`GrAccumulator`，5003 原子 × 400 帧峰值 RSS 73 → 27 MB（800 帧仍 27 MB）
   - ✅ angle：`AngleAccumulator`，类型按出现序编号、低端按规范序的 `rank` 判（编号序 ≠ 规范序，Gemini
     审查指出），峰值 RSS 73 → 17 MB
   - ✅ net：`NetworkAccumulator`，组成 / 截断逐帧查；`auto` 截断先流式 gr 再流式 net；峰值 RSS 85 → 42 MB。
     `--export-traj`（2026-12-13 方案 A，用户选）：分类时每原子每帧只存类型编号（u16），带标注的帧交给
     `ferro_io::WritePlan::see`；统计成功后重读输入、套标签、`FrameWriter` 逐帧写出。峰值 362 → 49 MB
     （不导出 44 MB），挂钟 1.6 → 2.0 s。被否：分类两遍（方案 B，分类最慢）、type 编号由参数预先枚举（方案 C，
     产物 type 号变，破坏性）
   - ✅ map density / velocity / force / radius：`CubeDensityAccumulator` / `CubeRadiusAccumulator`，参考结构
     `build_avg_frame` 改为逐帧累加的 `util::AvgFrame`；峰值 RSS density 70 → 20 MB、radius 60 → 11 MB。
     `map sdf` / `jump` 随挂起组仍整读（`AvgFrame::of`）
3. ✅ 时间相关分析（msd / vacf / vanhove / rotcorr / bondlife）只把存储缩到选中原子（2026-12-13）：
   `TrackedFrames` 逐帧收下选中的原子（`--elements`，或 `--center` ∪ `--neighbor`），每帧只留坐标、胞、
   周期性、步号，vacf 另留速度；力、电荷、标签不存。`calc_*` 不变，产物、报错及其先后逐字节相同。
   CLI 入口 `traj.rs::tracked`。同 400 帧（文件带速度）峰值 RSS：msd 全原子 114 → 64 MB、Zn 114 → 25 MB，
   vanhove Zn 114 → 25 MB，rotcorr P–O 128 → 64 MB，bondlife Zn–O 132 → 76 MB，vacf Zn 114 → 35 MB；
   vacf 全原子 114 → 115 MB（坐标与速度本就都存，多出第 0 帧与读入块）。时间序列本身仍随帧数线性涨。
   非逐帧格式（`Format::streamed()` 为假：OUTCAR、vasprun、QE、CP2K、DeePMD…）整条轨迹本就在内存里，
   `tracked` 经 `Frames::into_held` 直接整条交给分析，峰值同整读（2026-12-13；初版并存瘦轨迹，OUTCAR
   全原子 msd 55 → 71 MB，Gemini 审查 `796c673` 前身 `91b3937` 指出；按值交出再释放无效，见 `issues.md`）

ferro-py 的 `read` 仍整读，不给 Python 逐帧接口（2026-12-12 用户定）。

### 搁置项

- **`vanhove` 加 `tau` 列**：现在一次只算一个 τ、写在 `#` 头里。加列后将来支持多 τ 是
  加行而非改列结构


## 优先级低

### bondlife 的后续（2026-09-27 记）（2026-10-22 由中降为低：功能类，按定级规则；瘦身 E-12 / E-20，用户定）

- **氢键几何判据**（供体–H–受体角度）：水–玻璃界面的 H 键需要它；现只有距离判据
- **cell list**：候选搜索是逐帧 中心数 × 邻居数 全扫；上万原子 × 上千帧会慢
- **Luzar–Chandler 速率常数** k、k′：需另定义 n(t)（键断但仍在第二阈值内的对），
  gmx hbond-legacy 用 `-r2`
- Yamamoto–Onuki 严格的端点定义（t₀ 时 r ≤ A₁、t₀+Δt 时 r ≤ A₂，不看中间）与现行
  滞后序列只在 r_break > r_bond 时略有差别；如需逐字复现可加 FFT 互相关

2026-10-10 对照业内做法补记三条：

- **`tau_int_integral` 随 `max_lag` 不收敛**：间歇 $C_I$ 有平台（约 $\sum p^2/\sum p$，键在窗内
  反复回来），尾部按 $t^{-3/2}$ 走，积分值取决于截到哪。手册应写明，或只报 1/e 交点 /
  多指数拟合积分（Schulze & Spiekermann 2023 的做法：去掉前 ~100 fs 后积分，未衰减完就
  2–3 指数拟合后积分）—— 待定
- **事件的最短持续过滤**：截断附近来回进出的 O 产生大量假事件。配位态原型（下一节）实测
  单截断比双截断核心态的计数速率虚高 44%（合成轨迹，已知真值）
- **按近邻集合的停留分析**：「近邻集合不变」判据（集合身份，不只是 CN 不变），与下一节
  共用实现

### 配位态动力学：逐中心 CN(t)、核心态转变、集合身份自相关（2026-10-10 提出，中；未落地）（2026-10-22 由中降为低：功能类，按定级规则；瘦身 E-12 / E-20，用户定）

用户研究 Al5→Al6（ZnO–P₂O₅–Al₂O₃ 玻璃，DPMD）。bondlife 只看原子对，缺「逐中心原子的近邻
集合时间序列」。Python 原型在仓库外（用户计算目录 `…/DC2/al_cn_kinetics/al_cn_kinetics.py`
+ `test_synthetic.py`），落地须按 `add-analysis` 技能走，且先问用户要不要进 Ferro。

**判据**（原型已实现并经合成轨迹验证）：

- 核心态：缓冲带 $[r_c-\delta, r_c+\delta)$ 内无配体、且 $r_c-\delta$ 以内恰 n 个 → 态 n；否则
  沿用上一个核心态（milestoning / 基于转变的划分，Schütte 2011）。只有进入另一核心态才计转变
- Schulze & Spiekermann 2023（GRL）的间歇配位自相关：$s_i=1$ 当 $t_0$ 时 CN=n 且 $t_0+t$ 时
  近邻**集合**与 $t_0$ 相同；集合比较用 Zobrist 异或哈希。该文指出连续型「寿命分箱」低一个
  数量级且排序会反
- 转变概率 $P_{ij}(\tau)=P(m(t+\tau)=j \mid m(t)=i)$；可逆（同一配体进出，访问前后集合相同）
  与净交换拆分；逐中心转变次数分布（不均匀性）
- $r_c$ 取 g(r) 第一极小；谷底平坦时 argmin 位置是噪声，跨输入取中位数统一

**被实测推翻的原计划**：

- 原以「$k_{56}=N/T$ + Arrhenius」为主结果。真实数据上 $k$ 随 δ 单调降、**无平台**（Al–O
  自由能垒仅 2–4 kT）；转移矩阵 `logm` 的滞后扫描 1–150 ps 也无平台 → CN 不是马尔可夫变量，
  单一速率常数不存在。改以 $\tau\ge10$ ps 的 $P_{ij}(\tau)$ 与净交换率为主（后者对 $r_c$、δ
  半宽 ±17–33%，而温度趋势 ×8–13）
- 多指数外推在刚过 1/e 的曲线上给出 $10^6$ ps 量级：只在 $C(t_{end})<1/e$ 时报寿命，且拟合 τ
  超过 2 倍窗口不报

**已对拍**：原型 lammpstrj 读取（`x/xu/xs` 列、NPT/NVT）的 Al 配位计数与 `ferro net --Al-O=2.5`
逐项一致（examples 的 NPT 文件 + 一条 500 帧 NVT）。

### VDOS：振动态密度（2026-09-27 提出，中）（2026-10-22 由中降为低：功能类，按定级规则；瘦身 E-12 / E-20，用户定）

VACF 的傅里叶变换，业内常用（如 LAMMPS/MDAnalysis 生态的 power spectrum）。等 vacf
改 FFT 后顺手做：窗函数（Hann？）、归一化、频率单位（THz / cm⁻¹）需先查规范。

### D 的统计误差：GLS / 贝叶斯（2026-09-27 提出，低）

`d_err` 是 gmx msd 的半窗差，本质是线性度检查。严格误差需要 MSD 协方差，见 kinisi
（PMC11736684）。msd 已是全原点平均（2026-09-27），原点数不再是前提。

### ferro dataset filter：多层周期镜像（2026-08-25 提出，2026-09-25 降低）

几何判据（`--oo-min`、`-r` Al6）现在把最小镜像当上界（超出报错），没做
`private/filter_dataset.py` 的多层扫描（`n = floor(rcut / w + 0.5)`）。当前体系
盒子约 15 Å、截断约 2.4 Å，按该公式 n = 0，两种做法逐位相同；只有小胞体系才需要。
Al6 走 `ferro-core` 的 `classify_frame`，要做多层得动 net 共用的近邻搜索，面更大。

上界检查原先只看第 0 帧，NPT 缩盒时会漏判；2026-09-25 改为逐帧取最紧的一帧
（`5833ff6`），报错点名帧号。这一半已做完，剩下的只是多层扫描本身。

### 机器学习集成

- 阶段一：`linfa`（K-Means/DBSCAN/PCA）→ `ferro-analysis/src/ml/`
- 阶段二：`candle`（ONNX 推理，加载 DeepMD-kit 势函数）
- 阶段三：`burn`（纯 Rust 训练，远期）

## 2026-10-21 从各审查节归拢的条目（定级沿用原节，见各条）

### 其他 analysis 待办（2026-10-21 从各审查节归拢）

- **S(q) 的 Lorch 窗**（10-19 用户定 1：归新功能，低；做的时候再查文献）
- **bondlife 手册口径**（10-03 物理 / 口径，未改）：$S_C$ 是「比值的和」（Luzar–Chandler / gmx 同构），MDA `autocorrelation` 是「比值的平均」，lag 1 差 3e-4。手册 `bondlife.md` 应改说「与 MDA 只差平均顺序」
