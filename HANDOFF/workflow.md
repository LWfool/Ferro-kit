# 批 5 每个小批的做法（用户 2026-12-11 批准）

## 流程
1. **先建基线，再改代码**。在干净的 HEAD 上写一个 R5 脚本，覆盖这个小批要动的代码路径，连跑两次，`diff -r` 结果应该完全相同。5b 时漏过这一步，只能事后用 `git stash` 回到 HEAD 补建。
2. 逐条修改。会改变行为的条目，先写一个改前失败的测试。
3. 用同一个 R5 脚本重跑，与基线逐字节比对。除了事先告诉过用户的行为变化，必须完全一致。
4. 跑 `cargo test --workspace`、`cargo clippy --workspace --all-targets`（要求零警告），以及 `cd ferro-python && cargo clippy --all-targets`。动到 Python 或被 Python 绑定的 crate 时，还要重编 wheel 并跑 pytest，命令见 `dev/memory.md`「ferro-python 的 pytest 环境」。
5. 整个小批作为一个提交。提交信息用英文，写清每一条改了什么、函数拆分前后的行数、R5 覆盖了哪些命令、测试数。不加署名行。提交信息里的中文先写进文件，再用 `git commit -F` 提交，不能经 heredoc 或命令行参数传。
6. 并行跑两路审查：
   - `/code-review high <hash>~1..<hash>`，用 Skill 工具调用，会在后台运行
   - Gemini：在仓库根目录用 Bash 后台运行下面这条命令。用户已经在 `/permissions` 里允许了 `Bash(agy:*)`

     `agy -p "Review this git diff for correctness bugs and real risks. Do not modify files or run tools. For each finding give file:line, the problem, and a concrete failure scenario. Be concise; say 'no issues' if none. Reply in Simplified Chinese. Context: <说明本批哪些行为是有意改变的，并列出需要重点核对的地方> $(git show <hash>)" --mode plan --model gemini-4-neon --effort high < /dev/null`
7. Gemini 报的每一条都要对照源码逐条核实，再报给用户，讲清哪条成立、哪条不成立、理由是什么。用户同意后修复，amend 进原提交，并在提交信息末尾补一段 `Post-commit review: ...`。amend 后不再审查。两份审查都回来之前，不做下一个小批的代码改动；建基线、读代码不受此限。

## R5 脚本
- 5a～5e 的脚本在 `/private/tmp/claude-501/s/053507219370/scratchpad/r5{,a,b,c,d,e}.sh`。scratchpad 可能已经被清掉。写法很简单：`run name cmd...` 把 stdout、stderr 和退出码分别落盘，最后 `find . -type f | sort > files.txt`。
- 输出目录名不要依赖外层目录名。dataset collect 的产物名取自上一级目录，5a 曾因此出现假差异。
- 渲染 `ferro doc` 需要一个伪终端：用 Python 的 `pty.fork` 运行命令，并设 `PAGER=cat COLUMNS=60`。伪终端偶尔会多插一个 `\r`，所以比对前用 `tr -d '\r'` 去掉。
- 5f 的基线：pytest 全量；再用假的 POTCAR、UPF、CP2K 数据目录写一份 `FERRO_CONFIG`，具体写法照 `ferro-python/tests/test_vasp.py`、`test_cp2k.py`、`test_conv.py` 里的 fixture，然后跑 `ferro-py job`（vasp、qe、cp2k 的 sp、opt、aimd）和 `ferro-py conv`，比对生成的文件。

## 这一批踩过的坑（都已修，不要再犯）
- **插入新函数时抢走别人的文档注释**（5a、5d 各犯一次）。用脚本按 `fn xxx(` 定位、插在它前面时，新函数会落在 `xxx` 的 `///` 文档注释和签名之间。应该改用文档注释的首行作锚点，插完 `grep -B` 检查一遍。
- **`Vec::resize` 不能代替「只补齐」的 `while` 循环**：列过长时它会截断，把误用藏起来（5e）。
- **`common_ancestor` 和 filter 的 `pop` 循环不等价**：Windows 上跨盘符的路径没有公共分量，前者返回空路径，导致 `-o` 被丢掉（5d，F5-13 因此撤销）。
- **脚本按「起点标记 → 终点标记」切割时，终点标记可能就在起点处匹配上**，切下来的是空串（5c 搬测试时发生）。`cargo build` 不编译测试，发现不了，要跑 `cargo test`。
- **D13（`doc.rs` 的 `PAGES` 不用宏）已被 E6-10 取代**：那张表后来改成了 `page!` 宏。`help::PAGES` 也照此用宏（5e）。
- **改到哪一段，就把那一段原有的中文注释改成英文**（CLAUDE.md 的约定）。
