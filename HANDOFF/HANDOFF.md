# 交接：审查 2026-12-10 批 5（低级重构）

> **仅用于批 5**。批 5 完成（5f 提交并审查完、dev 记录提交写好）后，**删除整个 `HANDOFF/`**，删除也进那次提交。

## 目标
修完 `dev/plan/review-2026-12-10.md` 「修复计划」中的批 5（B 面低级重构），按 crate 分 6 个小批，每个小批一个提交，提交后做两路审查。

## 状态
- 5a io 读（F2-2..8、F2-12、F2-13、F2-15、F2-16）：`5faceeb`，两路审查已过，Gemini 报的 1 条已 amend
- 5b io 写（F3-2..4、F3-9）：`ef0d496`，两路审查均无发现
- 5c md（F4-2..6、F4-10、F4-11）：`796cf34`，Gemini 报的 1 条已 amend
- 5d network / dataset（F5-4..7、F5-9..12、F5-G6）：`b4a1fc3`；**F5-13 撤销不做**，原因写在提交信息里
- 5e cli（F6-2、F6-4..8、F6-11）：`afbf7e3`，Gemini 报的 1 条已 amend（`while` 改 `resize` 那一半不做）
- 5f python（F7-6..10）：**未开始**，代码一行没改，基线也没建
- dev 记录（批 5 一次补齐）：**未写**，`dev/plan/review-2026-12-10.md` 里仍显示批 5 未开始

## 文件索引
- `HANDOFF/workflow.md`：开始 5f 之前读。每个小批的固定流程、R5 基线做法、Gemini 审查命令、这一批踩过的坑
- `HANDOFF/records.md`：写批 5 的 dev 记录提交时读。各条目的结论、偏离原计划之处、行为变化，供回填审查计划和 changelog
- `dev/plan/review-2026-12-10.md`：F7-6..10 的原文在「F7 ferro-python」一节，批 5 的定义在「修复计划」
- 各小批的提交信息（`git show <hash>`）：每条改了什么、前后行数、R5 覆盖范围、审查结论

## 待定
- 无需用户拍板的事项。5f 里如果出现计划外的行为差异，先停下来问用户
- 已经批准、必须照做：每个小批提交后并行跑 `/code-review high <hash>~1..<hash>` 和 Gemini；审出的问题先报用户，用户同意后再 amend

## 下一步
先读 `HANDOFF/workflow.md`。然后做 5f：在干净的 HEAD 上建基线（pytest，加上 `ferro-py job` / `conv` 的生成产物），再逐条改 F7-6..10。
