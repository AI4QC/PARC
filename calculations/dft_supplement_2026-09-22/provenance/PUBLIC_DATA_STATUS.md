# 公开数据获取状态（2026-09-22）

Liu et al. 正文 Data availability 和 SI 首页均明确：逐反应原始数据已放入补充文件 `RDB7_refined.xlsx`，包含全库、各子集及修正参考相关数据。原 Claude 方案将 D2(b)、D8(b) 的获取途径写为“论文 SI 或联系作者”，现在可以确认应优先检查公开附件。

本次已通过出版商全文检索和 SI 核实软件、基组与方法，并读取了 SI 第 7 节输入设置。出版商正文页面的直接下载返回 HTTP 403；尝试的 XLSX/ZIP 文件名返回 HTTP 404。因此 **本包未包含也未解析该 Excel**，未声称其中的 ID、列定义、覆盖数量或几何与本地已匹配。

获取入口：

- [出版商论文页面](https://pubs.rsc.org/en/content/articlelanding/2025/cp/d5cp01181g)
- [SI PDF（已核对）](https://www.rsc.org/suppdata/d5/cp/d5cp01181g/d5cp01181g2.pdf)

后续拿到 Excel 后，先核对 reaction ID、方向、能量/误差列含义、基组、几何来源和参考值版本，再导出逐反应 DFT 对照及 refined reference。公开 def2-TZVP 数据不能直接替代本包 D2(c) 的 def2-TZVPD 数据；也不能将修正前后参考值混在一个未标记的列中。

---

# 2026-09-27 update

The publisher supplementary archive `d5cp01181g1_suppl.zip` was obtained.
It contains `RDB7_refined_worksheet.xlsx`.

Workbook SHA256:

`f39039fc7e6b838501c6509768e2a5e59168dd3937c6ce479ae1d0db13699da8`

The workbook has now been parsed. The `Full RDB7 without refinement`
worksheet contains reaction-resolved R/TS/product electronic energies and
FBH/RBH/RE values for restricted wB97X-D3, RHF:CCSD(T)-F12a,
RHF:CCSD(T)-F12b, unrestricted wB97X-D3, wB97M-V, MN15 and wB97M(2).

The difficult-collection worksheets also contain the published refined
CCSD(T)-F12 references.

A reference audit found that the historical `Green-mol.csv` `ref` values
used by the UMA and Uni-Mol2 experiments numerically correspond to the
public F12b energies rather than F12a. A separately validated F12a
manifest has therefore been generated for final retraining.

See:

`experiments/uma_unimol2_rawbarrier/F12_REFERENCE_AUDIT_2026-09-27.md`
