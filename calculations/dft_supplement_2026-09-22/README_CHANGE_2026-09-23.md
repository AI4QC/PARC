# 2026-09-23 修改记录

`05_optional_D2_rks` 的 3,475 个输入加了

    STABPerform true
    STABRestartUHFifUnstable false

并把 `manifests/jobs.csv` 里 rks 行的 `require_stability` 改为 1、`input_sha256` 重算，
`CHECKSUMS.sha256` 同步更新（3,477 条），`workflow.py verify` 通过。

原因：这一批的用途是判断每个结构的自旋限制解是否稳定，因此不能在不稳定时自动跳到
UHF；`restart=false` 让 ORCA 只报告稳定性判断而保留限制解本身的能量。这样
`E(RKS) - E(UKS)` 才是可解释的自旋极化稳定化能。

这一批由此从"可选"变为必做，理由见仓库根目录的
`DFT_supplement_adjustment_2026-09-23.md`。`build_bundle.py` 已同步修改，重新生成
会得到同样的输入（注意该脚本引用的仓库路径在仓库重组后已失效，需要先更新路径）。
