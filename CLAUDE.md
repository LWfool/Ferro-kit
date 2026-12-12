# CLAUDE.md

> **动手前先读 `dev/`**：`overview.md`（定位与版本）→ `progress.md`（各 crate 现状）
> → `plan.md`（待办大纲；细节在 `plan/` 子文件，按需读）→ `issues.md`（编码陷阱，**改代码前必查**）。
> 各文件放什么见文末「信息放在哪」。问到进度或下一步时读 `dev/progress.md` / `dev/plan.md`，
> **不要凭记忆作答**。用法问题（CLI 参数、输出列、数据模型）查 `docs/src/`，不在本文件重述。

## Build & Test

```bash
cargo build                                   # 整个 workspace
cargo test                                    # 全部测试
cargo test --package ferro-core test_name     # 单个测试
cargo clippy                                  # 必须零警告
cd ferro-python && cargo check                # 独立 workspace，主 workspace 会跳过它
```

`cargo fmt` **不要全仓跑**：本仓未纳入 rustfmt 管理，会淹没真实 diff（见 `dev/issues.md`「构建 / 工具链陷阱」）。

测试 fixture：`tests/`，清单与来源见 `dev/progress.md` 的 fixture 表。

## 分层铁律

```
ferro-cli / ferro-python        ← 唯一允许组合多个 crate 的层
    ├── ferro-core                纯数据结构 + 静态数据 + Table + PeriodicCell
    ├── ferro-io        → core    格式读写；write_table 是分析产物的唯一出口
    ├── ferro-structure → core    超胞、真空层、合并、建盒
    ├── ferro-analysis  → core    纯计算，**不碰文件系统**
    └── ferro-render              `ferro doc` 的终端渲染（markdown + LaTeX）与进度条，不依赖任何 ferro crate
```

**中间层 crate 不得互相依赖。** 共享类型下沉而非横向依赖：

> 一个类型该放 `ferro-core`，**当且仅当两个以上中间层需要叫出它的名字**。

范例与论证见 `dev/overview.md`「架构」。

## 编码约定

- **代码与手册一律英文**：`docs/src/`、`//` / `#` 注释、`///` / `//!` / docstring、测试断言消息，
  Rust 与 Python 都算。**已有的中文不算违规**，不专门去翻；改到哪一段时把那一段同步改成英文。
  提交信息与 `dev/` 文档不在此列
- 手册的公式与化学式**一律 LaTeX `$...$`**（写 `$P_2O_5$`，不写 `P₂O₅`）。**三处不动**：
  ① 单位符号（`Å³`、`Å⁻¹`、`g/cm³`、`cm²/s`）；② 代码块与行内代码；③ `SUMMARY.md` 的目录标题
- 库 crate 用 `ferro_core::ChemError` / `ferro_core::Result<T>`；CLI 用 `anyhow::Result`。
  **`ferro-io` 例外**，用 `anyhow`（理由见 `dev/decisions.md`「库 crate 的错误类型」）
- 顶层类型恒为 `Trajectory`，单帧文件也是（`frames: vec![frame_0]`）
- **`Molecule` 类型不存在** —— `Frame` 覆盖分子与周期体系，由 `pbc: [bool; 3]` 区分
- 原子索引是**隐式的**（在帧里的下标），不存 `index` 字段。`Frame` 是拓扑 / 坐标分离存储：
  元素、标签、质量、磁矩在 `Arc` 共享的 `Site` 表里，坐标、电荷、力、速度是帧自己的私有数组，
  只经访问器读写（`atom(i)` / `atoms()` / `positions()` / `set_forces`…）；重排原子用 `Frame::permuted`
- **矩阵一律行优先**：落盘取九个数走 `matrix3_row_major()`，**禁止对 nalgebra 类型用
  `as_slice()`**（列优先即转置，对称张量下完全静默；`clippy.toml` 守着）
- **直方图分箱一律调 `ferro-analysis/src/md/util.rs::bins`**，新增按距离 / 角度 / 位移分 bin 的分析
  **不许自己写 `floor` / `ceil`**；结果与文件头报它返回的实际宽度（取整规则与起因见该函数文档）

内部单位（DeePMD-kit / VASP 约定）：长度 Å · 能量 eV · 力 eV/Å · 应力 eV/Å³ ·
时间 fs · 质量 amu · 电荷 e · 温度 K。转换走 `units.rs` 的枚举，不引入 `uom`。

## 提交后审查

**每个需求提交后，不等用户开口，自动调用内置 `code-review` 技能，级别 `high`**。

- 一个需求 = 计划里的一项任务（如审查清单的一条），完成并 `git commit` 后立即审
- 只审这个需求改动的代码，即刚提交的那个 commit（`HEAD~1..HEAD`）
- 审出的问题**先报给用户，同意后才修**；修复 amend 进原提交，amend 后不再审查

## 版本规则

版本号在根 `Cargo.toml` 集中管理，各 crate 继承 `workspace.package.version`；
`ferro-python` 是独立 workspace，需**手动同步**。

**只在用户明确要求时才动版本号**，不要每次改代码就自动 +1。
当前版本见 `dev/progress.md` 顶部，版本批次与破坏性改动见 `dev/overview.md`，
何时升版本号见 `dev/memory.md`「版本号更新规则」。

## 公共 API 与 CLI 约定

（完整陷阱清单在 `dev/issues.md`）

- `ferro-analysis` / `ferro-io` / `ferro-core` 的公开项只从 crate 根导出（`ferro_analysis::GrParams`、
  `ferro_io::read`、`ferro_core::Frame`），子模块私有；新加的公开项记得在根上 `pub use`，否则 dead_code 报它。
  例外：core 的 `units` 与 `data::elements` 是命名空间，保持 `pub mod`、根上不导出；`ferro_analysis::ml`
  按任务分命名空间（目前只有 `ml::dataset`），每项只有 `ml::<任务>::<项>` 一条路径，新 ML 功能在 `ml` 下并列加
- 绝不从 `AtomType::label()` 的字符串反解析数字 —— 直接读字段
- 列并集下缺失值填 `f64::NAN`（渲染为空字段），**绝不补零** —— 零是「测到了 0」
- 批内单文件失败：跳过 + 记入 `[inputs]` + **退出码 1**；参数错误在读第一个文件前快速失败
- 不按输入文件数分派单/批两条路径，N=1 是 N 的特例
- **`-o` 恒为目录**，只写一个产物的命令也一样；批次标记走 `-s/--suffix`；目录缺失经 `outpath.rs`
  询问，非交互须给 `--mkdir`。**`convert` 例外**：缺失目录直接建，不问、没有 `--mkdir`
  （其余见 `docs/src/cli-reference.md`「`ferro convert`」）
- 产物名一条规则：`<mode>[_<表>][_<选择>][_<输入>][_<-s>].<ext>`，由 `batch::product_name` 拼，
  逐输入产物（map、bader、net 导出）单输入也带输入名
- 全部帮助页（含 `ferro net`）在 `help.rs`；共用参数块只写一份：`traj` / `map` / `net` 的 `COMMON_OPTS`，
  convert / info / build 的 `READ_OPTS`，build 与 chg-sdf 的 `OUT_OPTS`，页面里写 `{COMMON_OPTS}` 等
- 帮助页与 clap 是**两处手写同一份事实**，靠 `help_sync` 测试盯着。别放宽它的断言来让测试变绿：
  有意不写的进白名单并写明理由

## 扩展项目

**加文件格式** → 技能 `add-format`。格式识别与读写**只在 `ferro-io/src/format.rs`**（`Format` 表）；
CLI 与 Python 不各写扩展名分支，reader 不打印（告警随结果返回）。

**加分析方法** → 技能 `add-analysis`。三条违反了会静默出错的：
- `meta_lines` **只放批内共享的参数**；逐输入才有意义的量走 `[inputs]` 清单
- 帮助页**五段，且只有五段**（用途 / `Parameters:` / `Output:` / `Examples:` / `Full documentation:`）；
  判据与「为什么」一律进手册
- 加手册页后 **`ferro-cli/src/doc.rs` 的 `PAGES` 加一条**，否则帮助页末行的 `ferro doc <topic>` 指向空

**加 ferro-py 手册页** → `docs/src/python/` + `SUMMARY.md` + `ferro-python/src/doc.rs` 的 `PAGES`
（漏登记 pytest 会拦）。这些页**只由 `ferro-py doc` 收录**，Rust 的 `ferro doc` 不收。
`ferro doc python` 只读 `docs/src/python.md`：ferro-python 的构成与架构，不写用法。

**结构操作只收单帧**：`ferro-structure` 收发 `Frame`，不认识 `Trajectory`；CLI / Python 入口遇多帧输入
**报错**、要求先取一帧，不逐帧循环（见 `dev/decisions.md`「`ferro build`」）。加一个要改：
`ferro-structure/src/` → `ferro-python/src/structure.rs` → `ferro-cli/src/cmd/build.rs`（帮助页、
`help_sync` 的 `PAGES`、`docs/src/build.md` 一节、`doc.rs` 的 `PAGES`）。

**加数据集判据**：`ferro-analysis/src/ml/dataset/filter.rs` 的 `criteria!` 里加变体（`ALL` 与位号
由声明序派生；`name`、`enabled` 两处 `match` 由编译器查全）→ `judge_frame` 里逐帧判定、置位 → `FilterParams` 加参数 → `ferro-cli/src/cmd/dataset/filter.rs` 接 CLI。判据一律表达成「符合条件则**删**」，
交叉表才不用分裂。

## 信息放在哪

项目的规则、记忆、技能**全部放在本项目内**，不写进用户级的 `~/.claude/` 目录。

| 类别 | 位置 | 放什么 |
|---|---|---|
| 规则 | 本文件 | 任何时候都要守、违反就出错的约束 |
| 用法 | `docs/src/` | 用户手册（mdBook） |
| 状态 / 计划 | `dev/progress.md`、`dev/overview.md` / `dev/plan.md` + `dev/plan/*.md` | 完成了什么、版本批次；接下来做什么 |
| 判据 | `dev/decisions.md` | 设计判据、用户定、被实测推翻的原计划 |
| 记忆 | `dev/memory.md` | 被纠正过的协作做法、容易答错的工具语义（精简文档、动版本号、提交之前读） |
| 细节 | `dev/issues.md`、`dev/bader.md`、`dev/glossary.md` | 编码陷阱、算法规格、译名（改代码前读） |
| 技能 | `dev/skills/*/SKILL.md` | 反复做、步骤固定的操作 |

新信息按上表归位：**进度变了改 `dev/progress.md`，不改本文件**；被用户纠正过一次的做法记进 `dev/memory.md`。

技能：`add-analysis`、`add-format`、`update-dev-records`（「更新开发记录」「发版」）。
实体在 `dev/skills/`（进 git）；Claude Code 只扫 `.claude/skills/`，那里是指向它的软链接。
`.claude/` 被 `.gitignore` 忽略，新 clone 后须重建：`ln -s ../dev/skills .claude/skills`
