# 批 5 dev 记录要写的内容（5f 做完后一次补齐）

照批 3、批 4 的样子（`git show 00920de`、`git show dac80d6`），补一个 `docs(dev): ...` 提交：
- `dev/plan/review-2026-12-10.md`：每条标「✅ 已修（2026-12-11 <hash>：要点）」，更新进度行，把「修复计划」表里批 5 那一行标为完成。各条要点从对应小批的提交信息里摘。
- `dev/plan.md` 的索引行：写明批 5 已完成，下一步是批 6。
- `dev/progress.md`：更新测试总数。现在是 cargo test 1194 个、5 个 ignored，pytest 287 个；5f 之后以重新跑的结果为准。
- `docs/src/changelog.md` 的「Code review fixes (2026-12-10)」一节：只写用户看得到的变化，见下面「行为变化」。
- 删除整个 `HANDOFF/`。

## 偏离原计划、要写进审查计划的地方
- F2-16：deepmd 测试里的 `scratch` 没改。它故意返回一个还不存在的路径，好让 writer 自己建目录；换成 `fresh_dir` 就测不到这条路径了。已经加了注释说明。
- F4-4：只删了 gr、density、radius 三处的前置检查。angle 和 net 在调用 `all_periodic_cells` 之前就要读 `frames[0]`，所以保留。
- F4-5：新函数放在 `correlate.rs`，挨着 `lag_meta_line`，没有按审查建议放进 `util`。
- F5-13：撤销不做，原因是 Windows 跨盘符时不等价（见 `workflow.md`）。两处已互相加注释说明。
- F6-4：没有按 D13 逐项手写，而是照 E6-10 用 `page!` 宏。另外新加了测试 `every_subcommand_has_a_page`，补回原来穷尽 `match` 在编译期提供的保证。
- F6-5：`ok()` 加了断言；「`while` 改 `resize`」那一半不做。
- F3-2：`ferro_io::write_numbered` 的公开签名改了，编号参数变成 `Option<&[usize]>`。

## 行为变化（写进 changelog）
- F2-5：cp2k_md 里，力块的原子顺序和坐标块不一致的帧，现在算作组成不符被丢弃；原来按排序后比较，会放行。
- F2-15：CP2K 输入的 FORCE_EVAL_ORDER 报错前面多了 `parsing <path>:` 前缀。
- F6-2：`--ncore 0` 现在报用法错误（退出码 2）；`--last-n 0` 的报错改为 `expects a whole number >= 1, got \`0\``。
- 5a 的 dump reader：一行里同时有元素大小写错误和数字解析不了时，先报数字的错误。
- F3-2 是 Rust 库 API 的变化（`write_numbered`）。如果 changelog 里有 Rust 库那一条，就写在那里。
