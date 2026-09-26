# 下一步做什么（2026-09-23）

按先后顺序写。DFT 和耦合簇的具体步骤不在这里，见
`calculations/dft_supplement_2026-09-22/CALCULATION_SCOPE.md`（范围、软件选择、各批结果的去处）
和同目录的 `README.md`（上传与提交流程）。

先说一个常见误解：**D3、D10a、D10b、D12 都不是 DFT 计算。** 真正需要新做 DFT 的只有
D2(c) 和 D8(c)，输入已在补算包里。当前最大的缺口是模型训练（GPU），约 27–38 次微调、
几百 GPU 小时，比 13,900 个 DFT 单点还重。

---

## 第 1 步 · 零成本，今天就能做

### 1.1 把 UMA 的训练代码和日志入库

这是第 3 步全部工作的前置，不做则一项都动不了。

- 看：`experiments/uma_unimol2_rawbarrier/README.md`（路径仍指向训练机）、
  `experiments/uma_unimol2_rawbarrier/configs/uma_rdb7_reaction_aware_FINAL_train.yaml`
- 做：把训练机上的微调脚本、启动命令、第一次微调那一轮的配置和训练日志拷回
  `experiments/uma_unimol2_rawbarrier/`。日志尤其要紧：正文声称第一次运行"能量误差下降
  而能垒误差上升"，目前只有端点对比没有曲线，图 2(d) 左画的是最终那次运行的进度。

### 1.2 取两批公开数据（D2a、D2b）

- 看：RDB7 的 Zenodo 记录；PCCP 2025 补充材料 `RDB7_refined.xlsx`
- 做：下载 ωB97X-D3/def2-TZVP 能量和四个泛函的逐反应结果，按 rxn 编号与
  `paper/analysis/tables/test_set_merged_errors.csv` 合并，落到 `paper/analysis/tables/`。
  核对几何版本。**不要用 ORCA 重算这两批**，Liu 的 DFT 是 Q-Chem、def2-TZVP。

### 1.3 核对 D3 的频率

- 看：RDB7 Zenodo 里的频率与速率系数文件
- 做：确认覆盖全部 1,192 个测试反应的 R 和 TS，且几何版本与
  `data/geometries/RDB7_xyz.zip` 一致。这一步的结论决定 D3 是纯数据处理，还是要补
  DFT Hessian（后者比单点贵一个量级）。

### 1.4 D13 几何敏感性

- 看：`data/geometries/RDB7_xyz.zip` 与旧版几何
- 做：两版几何各推理一次，看能垒预测对 TS 几何的敏感度。只要有 checkpoint 就几乎免费。

---

## 第 2 步 · 提交 DFT（与第 3 步并行）

详细流程见 `calculations/dft_supplement_2026-09-22/README.md`。提交顺序按价值排：

1. `d2` 和 `rks` —— 最要紧。这两批解锁正文图 2(b)、图 1(d)、图 4 的三个面板，以及新图 5
   的一半，也是唯一能回答"Δ 里有多少来自限制解不稳定"的测量。
2. `uhf`、`fod` —— 补齐新图 5 的强关联诊断。
3. `force` —— 力预检，进 SI。

先导任务必须先跑通：本地没有可用的 ORCA，**输入关键词组合尚未经真实程序验证**。

---

## 第 3 步 · 模型训练（当前最大缺口）

四项都不是量子化学，都是重新微调 UMA。按优先级：

| 顺序 | 编号 | 解决什么 | 落在正文哪张图 |
|---|---|---|---|
| 1 | **D1** | 99.5% 的测试反应物在训练集里，正文现在明写着这个实验没做。用 `reactant_grouped_v1.json` 的 train 分区重训，在其 test 分区评测 | 图 1(d)：UMA 从 709 个通道对升到 72,512 个，与快速方法同基准；图 4(b)：判对率可在全部 1,139 个反应物上算，两组合并；图 2(b)：加"分组划分"第二组 |
| 2 | **D8(a)** | Δ 可能只是复现了 difficult 参考值的系统偏差，这是图 3 自带的未排除混淆。只用 easy + intermediate 训练，重算 Δ 的 AUC | 图 3(b) 加一条 ROC；可加训练 tier × 测试 tier 的 3×3 矩阵 |
| 3 | **D5** | 图 2(d) 左画的是最终那次运行，正文讲的是第一次；消融支撑"训练要盯能垒不是总能量"；种子给 0.84 一个训练方差 | 图 2(d) 左；消融进 SI；种子进图 2(b) 的误差棒 |
| 4 | **D6** | 摘要、讨论、结尾都写着"约一万个 CC 反应就够"，目前只有一个数据点支撑 | 现无图位（老的 2(e) 是假曲线，已换成能垒区间面板）。需新开一格或进 SI，或把能垒区间那格挪去 SI 让 D6 拿回 2(e) |

- 看：`calculations/d1_split/README.md`（为什么现有的 D1 评测无效）、
  `data/splits/README.md`、`data/splits/reactant_grouped_v1.json`
- 规模：D1 五折、D5 八到十二次、D6 十二到十八次（小数据量的很快）、D8(a) 两到三次。
  单次按 31,648 个结构、10 epoch、batch 16 算，约两万步，一块卡十几小时。

---

## 第 4 步 · 模型推理（便宜，几小时）

- 看：`paper/analysis/stratified_test_errors.py`，新结果按同样的表格格式落盘
- 做：D7（全库 Δ 与降维图，用 D1 的折外预测更干净）、D9（GMTKN55 动力学子集与 BH9 的
  zero-shot）、D11（对无 CC 标签的反应批量预测）。D10a 的主体（UMA + Sella 鞍点优化）
  要先看第 2 步 `force` 批次的结论。

---

## 第 5 步 · 基线与耦合簇

- 看：`experiments/uma_unimol2_rawbarrier/scripts/`（Uni-Mol2 的三个脚本，可作样板）
- D4 基线：chemprop 的 D-MPNN、DimeNet++、Uni-Mol2 的 R+TS 双输入版、AIQM2，
  以及 eSEN-OMol25 / AIMNet2 / MACE-OFF 任选两个做 zero-shot。只有 AIQM2 算半个量化，
  且极便宜。
- 耦合簇部分见 `CALCULATION_SCOPE.md` 的 D-2 和 D-3。

---

## 第 6 步 · 结果回填与改写

详见 `FIGURE_PLAN_2026-09-23.md`：五处正文面板各补哪条线、Δ 的分解进 SI 的哪张图、
以及取决于结果的三处文字改写。

要点：补进正文的大多不是新图，是往已有面板里补上空着的那条线；Δ 的分解放 SI，正文
保持四张主图。等 D3 和 D10 齐了，原来那张应用图（k(T) parity、分支比、TS 优化、反应
网络、成本对精度）可以作为图 5 回来。

- 看：`FIGURE_PLAN_2026-09-23.md`、`paper/figures/README.md`、`paper/figures/scripts/`、
  `paper/manuscript/main.tex`

---

## 不花机时但卡着正文的事项

1. 第一次微调和最终微调差在哪些设置（正文现在写不清）。
2. 那次运行的训练日志是否还在（决定图 2(d) 左能不能画它该画的东西）。
3. 训练用的是哪一版几何；854 个重新优化的 TS 属于 Liu 已发表的重访还是我们后续做的。
4. 选模指标、硬件、训练耗时（Methods 里留着空）。
5. Zhilong 的通讯邮箱、致谢、作者贡献。
