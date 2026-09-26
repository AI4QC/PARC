# rRDB7 论文写作方案

文中的数据标记：`R:` 指 GitHub 仓库 `AI4QC/PARC` 里的文件，`T:` 指 `paper/analysis/tables/` 下由脚本生成的表，`D` 加数字指还需要补充的数据。三类标记的完整说明在第 10 节。

## 1. 标题与摘要

标题已定：

Ranking competing reaction pathways at coupled-cluster accuracy with a fine-tuned universal interatomic potential

摘要的结构：第 1 句背景和意义，第 2 句尚未解决的问题，第 3、4 句我们做了什么，第 5 到 8 句结果和应用，最后两句升华。草稿如下，方括号内待补，现在约 250 词，投稿前按期刊上限压缩。

Barrier heights control reaction rates and decide which of a molecule's competing pathways dominates, and an error of 1.4 kcal/mol already changes a room-temperature rate tenfold. Coupled-cluster theory reaches this accuracy but is too costly for reaction networks, while density functional theory and faster approximations are affordable but cannot reliably rank pathways that differ by a few kcal/mol. Here we fine-tune the universal interatomic potential UMA on CCSD(T)-F12a energies of 9,534 reactions from the revisited RDB7 data set, using no forces, so that one model predicts reactant, transition-state and product energies at coupled-cluster quality. We also recast RDB7 as 1,155 reactants with about ten competing pathways each, which turns it into a benchmark for pathway selectivity. On 1,192 held-out reactions the model predicts forward barriers, backward barriers and reaction energies with mean absolute errors of 0.84, 0.88 and 0.43 kcal/mol [, below the error of best-practice density functional theory]. It ranks 97% of pathway pairs separated by 2–5 kcal/mol correctly, compared with about 60% for semi-empirical and general-purpose machine-learning methods, and reduces the estimated error in room-temperature rate constants from a factor of 25 to a factor of 4. The gap between pretrained and fine-tuned predictions flags strongly correlated reactions without any quantum-chemical calculation (AUC 0.86). [Applications: transition-state optimization without DFT, branching ratios in a reaction network, and a library of 10⁵ coupled-cluster-quality barriers.] About ten thousand coupled-cluster reactions thus suffice to carry a potential trained on density functional theory beyond the accuracy of density functional theory. This makes coupled-cluster-quality energetics affordable for entire reaction networks, so that reaction rates and product selectivities can be predicted quantitatively where only qualitative estimates were practical.

| 句 | 作用 | 依据 |
|---|---|---|
| 1 | 背景和意义：能垒决定速率和通道选择性 | RT ln10 = 1.36 kcal/mol（298 K） |
| 2 | 未解决的问题：CC 太贵，DFT 和更快的方法分辨不了几个 kcal/mol 的通道差 | Results 1 |
| 3 | 我们做了什么之一：用 9,534 个反应的 CC 能量 fine-tune UMA，只用能量 | Results 2；`R:manifest`、`R:configs` |
| 4 | 我们做了什么之二：把 rRDB7 重组为反应物与通道的 benchmark | Results 1；`T:fullkey` |
| 5 | 结果：三个量的 MAE | `T:overall`、`T:overall_b`、`T:decomp`；方括号待 D2 |
| 6 | 结果：通道排序和速率误差 | `T:comp_test_pair`、`T:comp_full_pair`、`T:rate`；25 来自 DFT 水平的预训练 UMA |
| 7 | 结果：强关联诊断 | `T:triage`；待 D8a 确认 |
| 8 | 应用 | Results 4；D3、D10、D11 |
| 9、10 | 升华：一条一般性认识，以及本工作的意义（整个反应网络可以用 CC 质量的能量，速率和选择性可以定量预测） | 2.5 节 |

---

## 2. 引言思路

### 2.1 科学问题

一个分子通常有多条反应通道。哪条通道占主导、各通道多快，取决于各过渡态的能量。本文的问题是：

> 给定一个分子，能否以足够低的成本，把它各条反应通道的能垒算到足以判断主导通道和速率常数的精度？

重访后的 RDB7（下文记作 rRDB7）适合回答这个问题，理由见 2.2 节。最直接的一条是它的结构：11,916 个反应只来自 1,155 个反应物，平均每个反应物约 10 条通道，最多 34 条（`T:leakage`、`T:fullkey`），每条通道都有 CCSD(T)-F12a 能垒。

在有两条以上通道的 1,139 个反应物中，最低与次低能垒之差的中位数是 7.0 kcal/mol，40% 的反应物小于 5 kcal/mol（`T:comp_full_top1`）。同一反应物的两条通道相比较时，反应物能量相互抵消，ΔΔE‡ = E(TS₁) − E(TS₂)，所以通道选择性只取决于过渡态能量。过渡态的键处于部分断裂状态，DFT 的自相互作用误差在这里最大，约 15% 的情形下单参考耦合簇也失效，高精度数据也最少。

举一个 RDB7 里的例子。一个 C₅H₃NO 反应物（`T:fullkey` 中 `reactant_key` 为 −201899.206）有 9 条通道。CC 给出的最低能垒通道是 rxn009380，42.9 kcal/mol；其次是 rxn009381，47.0 kcal/mol。GFN2-xTB 给这两条通道的能垒是 69.1 和 17.6，AIQM1 是 55.8 和 29.2，ODM2 是 70.0 和 37.3。四种方法没有一种选对最低能垒通道。这类情形在 RDB7 中很常见，见 3.2 节的统计。

### 2.2 重访后的 RDB7（rRDB7）的优势

本文用的是重访后的 RDB7，下文记作 rRDB7，仓库名也是这个意思。引言里用三四句话交代，放在第 4 段开头，重点写重访带来了什么。草稿：

We base this study on the revisited RDB7 data set (rRDB7). RDB7 is, to our knowledge, the only reaction data set that combines coupled-cluster reference energies with more than ten thousand reactions, each with optimized reactant, transition-state and product geometries. Its recent revisit classified every reference value by orbital stability, showed that about 15% of the barrier heights involve strongly correlated species for which the original RHF-based CCSD(T) references are unreliable, and refined part of them, so the reliability of each label is now known. The 11,916 reactions originate from only 1,155 reactants, about ten pathways each, which allows a direct test of pathway selectivity.

这几句对应三条优势。

1. 继承自原始 RDB7：CC 参考能量、上万个反应、R、TS、P 三套几何同时具备。
2. 重访新增：每个能垒有可靠性等级（easy 43.6%、intermediate 40.9%、difficult 15.4%）；difficult 中的一部分有 UCCSD(T)-F12 加 Yamaguchi 自旋投影的修正参考值；仓库里还有整体更新过的几何，以及 854 个在 U-ωB97X-D3/def2-TZVP 下重新优化并验证的 TS（全部属于 difficult）。原始 RDB7 上 ωB97X-D3 的 MAE 为 3.5、RMSE 为 5.0，被不可靠的参考值和不稳定的 SCF 解抬高；重访后 easy 子集上 DFT 的 RMSD 回到约 2，与其他高质量基准一致。此前所有在 RDB7 上训练和评测的 ML 工作，包括 Spiekermann 2022，用的都是未分级的原始参考值。
3. 本文第一次用到的结构：每个反应物平均约 10 条通道，可以直接检验通道选择性。

立足于 rRDB7 带来两个写作上的要求。主结果以参考值可靠的 easy 加 intermediate 为准（fine-tune 模型 0.78 kcal/mol），difficult 单独报告，有修正参考值的反应用修正值评测（D8b）。目前 fine-tune 用的标签是原始参考值（`R:manifest` 的 `ref_kcal_mol` 与 `R:green` 的 `ref` 一致），不含 difficult 的训练由 D8a 补上。

其余细节放 Methods 和 SI 的 S1，不进引言：

- 参考能量为 CCSD(T)-F12a/cc-pVDZ-F12//ωB97X-D3/def2-TZVP，共 23,838 个正逆能垒，TS 经 IRC 验证。
- 反应由 growing string method 从 GDB-7 的分子出发自动搜索得到，覆盖 C、H、N、O 体系的十多类反应，正向能垒从 11 到 190 kcal/mol（`R:readme`）。
- 同一套几何上有 B97-D3、ωB97X-D3 和 CC 的能量，Zenodo 还提供振动频率和 TST 速率系数，分别用于 D2 和 D3。
- RDB7 是这个领域常用的数据集，Spiekermann 2022 和 JCP 2023 都在上面报告过结果，新结果可以直接对比。

与其他反应数据集的对比表放 SI 的 S1：

| 数据集 | 反应数 | 参考能量的理论水平 | R、TS、P 几何 | 可靠性标签 | 同一反应物多条通道 |
|---|---|---|---|---|---|
| rRDB7，重访后的 RDB7 | 11,926 | CCSD(T)-F12a/cc-pVDZ-F12，部分 difficult 反应有 UCCSD(T)-F12 修正值 | 有，部分 TS 重新优化 | 有 | 有，平均约 10 条 |
| 原始 RDB7 | 11,926 | CCSD(T)-F12a/cc-pVDZ-F12 | 有 | 无 | 有，未被利用 |
| Grambow 2020，RDB7 的母库 | 16,365 和 11,961 | B97-D3/def2-mSVP 和 ωB97X-D3/def2-TZVP | 有 | 无 | 有 |
| Transition1x | 10,073 | ωB97x/6-31G(d) | 有，含 NEB 路径 | 无 | 部分 |
| RGD1 | 176,992 | B3LYP-D3/TZVP | 有 | 无 | 有 |
| BH9 | 449 | DLPNO-CCSD(T)/CBS | 有 | 无 | 无 |
| GMTKN55 的能垒子集 | 约 200 | W1-F12、W2-F12 等 | 有 | 无 | 无 |

rRDB7 的局限放到 Discussion：重原子不超过 7 个，气相的闭壳层单重态，能垒整体偏高，difficult 子集的大部分反应还没有修正参考值。

### 2.3 本文具体做了什么

1. 建立通道选择性的 benchmark。由 `R:manifest` 重建反应物与通道的对应关系，得到 1,155 个反应物、1,139 个有竞争通道的反应物和 72,512 个通道对。定义三个指标：最低能垒通道的 top-1 准确率、成对排序准确率、分支比误差。每个能垒带上 Liu et al. 的可靠性等级。
2. 在这个 benchmark 上评测现有方法。GFN2-xTB、ODM2、AIQM1、ANI-1ccx 的结果已有，Uni-Mol2 已训练；DFT 各泛函、D-MPNN、AIQM2 等待补（D2、D4）。
3. 训练模型。以 UMA-s-1p1 为起点，用 9,534 个反应共 31,648 个结构（R、TS 和各产物片段）的 CCSD(T)-F12a 总能量 fine-tune，只用能量，不用力。模型对单个结构输出 CC 水平的总能量，正向能垒、逆向能垒和反应能都由能量差得到。
4. 提出强关联诊断量 Δ，即预训练模型与 fine-tune 模型对同一能垒的预测之差。
5. 把模型用到动力学上：TST 速率常数和分支比（D3），不依赖 DFT 几何的 TS 优化流程（D10a），一个真实反应网络（D10b），以及对无 CC 标签的 10⁵ 量级反应的批量预测（D11）。

### 2.4 fine-tune 后的模型能做什么

| 能力 | 输入 | 输出 | 现有证据 | 取代的常规计算 |
|---|---|---|---|---|
| CC 质量的能垒和反应能 | R、TS、P 的 3D 几何 | 自洽的正向能垒、逆向能垒、反应能；单结构推理为毫秒量级 | MAE 0.84 / 0.88 / 0.43 kcal/mol，71.6% 的反应达到化学精度（`T:overall`） | CCSD(T)-F12 单点，每个结构在 10 核上 8 分钟到 3 小时（`R:demo`） |
| 判断同一反应物的主导通道 | 各通道的 TS 几何 | 通道排序 | ΔΔE‡ 为 2–5 kcal/mol 的通道对，成对排序准确率 96.9%，SQM 方法约 60%（`T:comp_test_pair`） | 对每条通道做 CC 或 DFT 单点 |
| 速率常数和分支比 | 能垒加振动频率 | TST 的 k(T) 和分支比 | 由 MAE 估算，298 K 下速率误差因子 4.1，DFT 水平的预训练模型为 24.6（`T:rate`）；逐反应结果待 D3 | CC//DFT 加 TST |
| 强关联预警 | 同上，另加预训练模型的一次推理 | Δ；Δ 大于 2 到 3 kcal/mol 时提示该反应可能涉及强关联，单参考方法的结果不可信 | 识别 difficult 类的 AUC 0.86（`T:triage`） | RHF 稳定性分析加 κ-OOMP2 |
| TS 几何优化 | TS 初猜 | 鞍点几何和能垒 | 待 D10a 验证 | DFT 的 TS 优化 |
| 大规模筛选 | 10⁵ 量级反应的几何 | 带 Δ 标记的能垒库 | 待 D11 | 用 CC 无法完成 |

适用范围要在正文写清：C、H、N、O，重原子不超过 7 个，气相的闭壳层单重态；目前的输入需要 TS 几何。

### 2.5 意义

对做动力学和机理建模的人。自动机理生成目前用 rate rules、group additivity 或 DFT 来估计能垒。模型把单个基元反应的能垒误差降到约 1 kcal/mol，室温下的速率误差因子由几十降到约 4，主导通道和分支比的判断因此可以定量。

对做电子结构的人。Δ 指出哪些反应需要多参考方法或 UCCSD(T) 加自旋投影的修正，CC 机时可以集中用在这些反应上。D2 完成后，还能给出 DFT 在同一反应物各通道之间误差抵消程度的大样本统计。

对做 ML 原子势的人。本文给出一条可以照做的路线：从通用原子势出发，用约 10⁴ 个目标理论水平的能量 fine-tune，不需要高水平的力，精度就能超过预训练所用的泛函。同时给出一个失败模式和一套评测协议：energy-only fine-tune 时 R 和 P 的能量很快收敛，TS 能量几乎不动；评测时按反应物划分数据，并报告通道选择性指标。

总的含义用于摘要、引言和 Discussion 的结尾：约一万个 CC 参考反应就能让 DFT 训练出来的势超过 DFT；由此反应网络的每个基元步骤都用得起 CC 质量的能量，反应速率和选择性的预测从定性变为定量；同样的做法可以推广到其他"有几千个高水平参考计算、DFT 是瓶颈"的问题。成本转移到 TS 几何、剩下强关联难例这类分析放在 Discussion 倒数第二层，不放在结尾。

支撑这些说法的数字：

1. RDB7 的 39,541 个结构每个在 10 核上需要 8 分钟到 1 小时（`R:demo`，由 3 个体系外推），总计约 10⁵ 核时。fine-tune 后的模型能对这张表以外的反应给出同等精度的预测。
2. fine-tune 模型在 easy 子集上对 CC 的 RMSE 为 1.10（`T:rmse`），Liu et al. 报告的 DFT 约为 2。UMA-s 单结构推理在毫秒到几十毫秒量级，实测由 D12 给出。
3. 使用者不必选泛函、做稳定性分析或决定是否用自旋极化轨道，一次前向计算同时给出能量和 Δ。
4. Uni-Mol2 有明显的 regression to the mean，预测对参考的斜率为 0.77，能垒低于 40 和高于 120 kcal/mol 时 MAE 为 18.8 和 16.0。fine-tune 模型在各能垒区间的 MAE 为 0.7–1.2，斜率 0.998（`T:bins`）。
5. 298 K 下速率误差因子约 4，1000 K 下约 1.5（`T:rate`）。

### 2.6 全文逻辑

| 步 | 论断 | 现有依据 | 还缺什么 | 所在章节 |
|---|---|---|---|---|
| 1 | 判断主导通道要求能垒差的误差远小于 5 kcal/mol | 最低与次低能垒差的中位数 7.0，40% 小于 5（`T:comp_full_top1`） | RDB7 的通道由自动搜索生成，能垒均值 84 kcal/mol，要补一个低能垒通道子集的分析 | Results 1 |
| 2 | 半经验（SQM）方法和通用 ML 势达不到这个精度 | 1,139 个反应物上最低能垒通道的 top-1 准确率：GFN2-xTB 65.6%、AIQM1 64.7%、ODM2 57.9%、ANI-1ccx 47.0%；ΔΔE‡ 为 2–5 kcal/mol 的通道对，成对排序准确率 58–62%（`T:comp_full_top1`、`T:comp_full_pair`） | DFT 的同口径结果（D2）。预训练 UMA 处于 DFT 理论水平，它在测试集上的成对排序准确率已有 97%，DFT 本身可能也很高，这一步的结论要等 D2 | Results 1 |
| 3 | 这个差距来自方法本身，与参考值质量无关 | 四种方法在全部 23,838 个能垒上的 MAE：easy 7.2–11.7，difficult 9.7–18.7，去掉 difficult 后只降 1–2 kcal/mol（`T:fullset`） | 无 | Results 1 |
| 4 | 用 CC 能量 fine-tune 的 UMA 达到了这个精度 | 测试集 1,192 个反应，正向能垒、逆向能垒、反应能的 MAE 为 0.84、0.88、0.43 kcal/mol；同一批 709 个通道对中，ΔΔE‡ 为 2–5 kcal/mol 的成对排序准确率 96.9%，AIQM1 62.5%，xTB 59.4%（`T:overall`、`T:comp_test_pair`） | 现有划分存在 data leakage：99.5% 的测试反应物在训练集中出现过（`T:leakage`），要做按反应物分组的划分（D1）；同协议基线（D4）；多个随机种子（D5） | Results 2 |
| 5 | 剩余的能垒误差主要来自过渡态能量 | 去除组成趋势后，最终模型的 R / TS / P 能量 MAE 为 0.21 / 0.85 / 0.41；energy-only fine-tune 的旧模型 R 从 0.96 降到 0.42，TS 停在 2.00，能垒 MAE 从 1.90 升到 2.10（`T:decomp`） | 仓库里最终模型的配置只有能量 loss，UMA 训练代码不在仓库，2.10 到 0.84 的改进来自哪一处改动要靠消融确定（D5） | Results 2 |
| 6 | 预训练模型与 fine-tune 模型的预测之差 Δ 可以在没有参考值的情况下诊断强关联 | Δ 在 easy、intermediate、difficult 上的均值为 −0.43、+1.46、+3.85 kcal/mol，识别 difficult 类的 AUC 为 0.86（`T:triage`） | fine-tune 模型在含 difficult 的参考值上训练过，Δ 可能只是复现了这些参考值的系统偏差，要用不含 difficult 的训练集重做（D8a） | Results 3 |
| 7 | 能垒精度的提高会传递到速率常数和分支比 | 按 exp(MAE/RT) 估算，298 K 下的速率误差因子：fine-tune 模型 4.1，预训练模型 24.6，Uni-Mol2 大于 10⁴（`T:rate`） | 真实的 k(T) 和分支比（D3）；不依赖 DFT 几何的工作流和一个反应网络（D10） | Results 4 |

第 2 步和第 4 步的 top-1 准确率口径不同。第 2 步在每个反应物的全部通道上计算。第 4 步只能用测试集，308 个反应物各有 2 到 4 条通道落在测试集里，在这个口径下 fine-tune 模型为 98.4%，AIQM1 为 82.1%，xTB 为 81.2%（`T:comp_test_top1`）。两组数字不能并列，D1 完成后所有方法都在全部通道上比较。

### 2.7 背景的写法：沿用 Spiekermann 2022 的脉络

Spiekermann, Pattanaik, Green（*J. Phys. Chem. A* 126, 3976, 2022）的引言逻辑是：机理建模需要能垒；实验数据少，高精度量化计算的标度太陡；作者用近 2.4 万个 CC 级能垒训练 D-MPNN，并强调合理的数据划分；测试 MAE 2.6 kcal/mol，优于一次好的 DFT 计算；transfer learning 有帮助。我们的引言沿用这条线，并在下表各项上推进。

| 方面 | Spiekermann 2022 | 本文 |
|---|---|---|
| 研究对象 | 单个反应的能垒 | 同一反应物各通道的能垒和选择性 |
| 精度 | MAE 2.6 kcal/mol | MAE 0.84 kcal/mol，71.6% 的反应达到化学精度（<1 kcal/mol） |
| 与 DFT 比较的基准 | ωB97X-D3 在 RDB7 上的 MAE 3.5。Liu et al. 后来说明这个值被不稳定的 SCF 解和不可靠的参考值抬高了 | Liu et al. 重新评测的 DFT 误差，easy 子集上 RMSD 约 2 |
| 参考值 | 未分级 | 按轨道稳定性分级，分层报告 |
| 模型输出 | 由反应物和产物的 2D 图直接回归能垒 | R、TS 和各产物片段的总能量，由此得到自洽的正向能垒、逆向能垒和反应能 |
| 预训练 | 同一批反应的 DFT 数据 | 通用原子势 UMA，不需要针对反应的 DFT 预训练数据 |
| 适用域指示 | 无 | 强关联诊断量 Δ |

有两点对我们不利，正文要写明。我们的输入包含过渡态的 3D 几何，他们只用 2D 图，所以 0.84 和 2.6 的输入条件不同。对策是在同一划分上重跑他们的模型（D4），并用不依赖 DFT 几何的工作流说明 TS 几何可由模型优化得到（D10a）。另一点是他们采用 scaffold split，我们目前的划分更松，D1 完成前 0.84 只能表述为"已知反应物的新通道"场景下的误差。

### 2.8 与 Liu et al. 2025 的关系

Liu, Spiekermann, Menon, Green, Head-Gordon（*PCCP* 27, 13326, 2025）研究的是 DFT 在 RDB7 上的表现及误差来源，结论是 DFT 计算的 best practices。本文使用他们的分级，引用他们的泛函评测，不重复这些工作，研究的是这批数据用于 AI 后能做到什么。他们建议 ML 应用去掉 difficult 子集，但没有检验，D8a 可以给出检验。

仓库里的分级表、854 个新 TS 和 UCCSD(T) 示例如果来自他们，使用和公开前要取得同意。Green 组同时是 RDB7、Spiekermann 2022 和 Liu 2025 的作者，很可能审稿。

### 2.9 五段的内容

第 1 段从过渡态和通道竞争写起。过渡态寿命只有几十飞秒，极少能被直接观测，能垒却以指数形式进入速率常数，室温下 1.4 kcal/mol 对应 10 倍的速率差。一个分子通常有多条通道，哪条占主导取决于几个 kcal/mol 的能垒差。段末接应用规模：自动机理生成涉及 10³ 到 10⁶ 个基元反应，可举电解液分解、聚合物热解、CVD 前驱体气相反应和燃烧为例。

英文首句草稿：Every elementary reaction passes through a transition state that lives for tens of femtoseconds and has been observed directly in only a few systems. Its energy relative to the reactant enters the rate constant exponentially, so an error of 1.4 kcal/mol changes a room-temperature rate by a factor of ten.

第 2 段讲电子结构计算为什么难。过渡态的键部分断裂，DFT 的自相互作用误差（离域误差）在这里最大，通常低估能垒。CCSD(T) 是 gold standard，但成本按 N⁷ 标度，无法用于整个反应网络。Liu et al. 重访 RDB7 时还发现，约 15% 的能垒涉及 RHF 不稳定且 κ-OOMP2 下仍发生自旋对称性破缺的物种，RHF:RCCSD(T)-F12 参考值不可靠。他们提出的 best practices 提高了可靠性，也增加了每个反应的计算量。

第 3 段回顾机器学习的进展并指出空白。Grambow 等人 2020 年用深度学习预测活化能，Spiekermann 等人 2022 年在 CC 数据上达到 2.6 kcal/mol。此后有三点变化：重访给出了更准确的 DFT 误差，并表明训练用的参考值有一部分不可靠；直接回归能垒的模型给不出自洽的正逆能垒和反应能，也无法用于几何优化；在约一亿次 DFT 计算上预训练的通用 ML 原子势（UMA、OMol25）出现，zero-shot 能量已达 DFT 水平，但上限也就是 DFT。现有工作都以单个能垒的 MAE 为指标，没有人检验过各方法能否正确排出同一反应物的竞争通道。

第 4 段交代本文做了什么。开头用 2.2 节的几句话说明为什么用 rRDB7、重访带来了什么，然后按 2.3 节的五件事写：建立通道选择性的 benchmark；在分级后的参考值上评测现有方法；用 CC 能量 fine-tune UMA，让同一个模型预测 R、TS 和产物片段的总能量；用预训练模型与 fine-tune 模型的预测之差诊断强关联；把模型用于速率常数和分支比、不依赖 DFT 几何的 TS 优化和一个反应网络。

第 5 段写结果和意义。按 2.6 节的顺序每步一句结果，带数字，再用两三句写模型能做什么（2.4 节前四行）和意义（2.5 节）。末句说明公开的内容：模型权重、数据划分、各方法的预测和评测脚本。

引言里有三类内容不要出现。一是 ML 势的发展综述。二是"通用"这类表述，因为体系只含 C、H、N、O，重原子不超过 7 个，且都是气相的闭壳层单重态。三是把 Liu et al. 的分级写成本文贡献。

---

## 3. Results 1：通道选择性 benchmark，以及现有方法的表现

### 3.1 要证明什么

对应 2.6 节第 1 到 3 步：判断主导通道需要分辨几个 kcal/mol 的能垒差；SQM 方法和通用 ML 势做不到；这个结论不受参考值质量影响。

### 3.2 现有结果

RDB7 的通道结构：1,155 个反应物，通道数分布，最低与次低能垒之差的分布（`T:fullkey`）。

四种方法的成对排序准确率（`T:comp_full_pair`，72,512 对）：

| ΔΔE‡ / kcal/mol | 对数 | AIQM1 | ODM2 | GFN2-xTB | ANI-1ccx |
|---|---|---|---|---|---|
| 0–1 | 2,379 | 51.1% | 51.4% | 53.8% | 51.7% |
| 1–2 | 2,069 | 54.3% | 53.7% | 56.3% | 52.1% |
| 2–5 | 6,203 | 61.6% | 60.6% | 62.3% | 58.1% |
| 5–10 | 9,791 | 72.4% | 68.5% | 74.1% | 63.9% |
| 10–20 | 16,858 | 84.9% | 81.8% | 86.9% | 71.9% |
| >20 | 35,212 | 97.5% | 96.6% | 97.3% | 89.3% |

随机排序的准确率为 50%。ΔΔE‡ 小于 5 kcal/mol 时，四种方法只比随机高 1 到 12 个百分点。

按可靠性分层的 MAE（`T:fullset`），依次为 AIQM1 / ODM2 / GFN2-xTB / ANI-1ccx：easy 7.22 / 10.21 / 8.27 / 11.73，intermediate 8.87 / 10.78 / 9.12 / 13.45，difficult 12.84 / 13.11 / 9.70 / 18.69。AIQM1 误差超过 20 kcal/mol 的比例在 easy 上是 2.8%，在 difficult 上是 20.2%。

CC 单点的墙钟时间（`R:demo`，ORCA，10 核；成本对精度的图在 Fig. 4e）：9 到 10 个原子的体系，RHF 参考 8 到 9 分钟，UHF 参考 31 到 38 分钟；19 个原子的体系，RHF 参考 50 到 61 分钟，UHF 参考 185 到 200 分钟。

### 3.3 Fig. 1（4 个子图）

| panel | 内容 | 画法 | 数据来源 | 现在能否画 |
|---|---|---|---|---|
| a | 全文流程图：rRDB7 的 CC 数据和可靠性分级，重组为反应物与通道的 benchmark，fine-tune UMA，模型的四类输出（能垒和反应能、通道排序、速率常数和分支比、Δ） | 示意图 | 无 | 能 |
| b | 一个反应物的全部通道，标出 CC 能垒和 GFN2-xTB、AIQM1 的能垒，最低能垒通道不同 | 辐射状示意图加真实 3D 结构 | 首选 2.1 节的例子：`T:fullkey` 中 `reactant_key` 为 −201899.206 的 C₅H₃NO 反应物，9 条通道，四种方法都选错。备选是 `reactant_key` 为 −179595.296 的 C₄H₇NO 反应物，11 条通道，前三条通道的参考值都属于 easy。结构取自 `R:xyz` 中对应的 rxn 目录 | 能 |
| c | 最低与次低能垒之差的分布，标出中位数 7.0 和 5 kcal/mol 处的累积比例 40%；内嵌每个反应物的通道数分布 | 直方图加累积曲线，内嵌小直方图 | `T:fullkey`，按 `reactant_key` 分组，取 `ref` 最小的两个值之差；通道数为每组的行数 | 能 |
| d | 成对排序准确率随 ΔΔE‡ 的变化，各方法一条线，50% 处画虚线 | 折线，横轴分箱 | SQM 和通用 ML 势用 `T:comp_full_pair`；UMA 现用 `T:comp_test_pair`，D1 后改用全库的 out-of-fold 预测；DFT 用 D2 | 前四条线能画 |

放到 SI 的图：四种方法按 easy、intermediate、difficult 分面的误差分布（S10，数据为 `T:fullkey` 的四个误差列和 `T:fullset`）。各方法的单反应成本对 MAE 的散点图在 Fig. 4e。

### 3.4 需要补充的数据

| 编号 | 数据 | 用途 | 获取方式 | 成本 |
|---|---|---|---|---|
| D2 | DFT 对照。(a) RDB7 原始 Zenodo 中的 ωB97X-D3/def2-TZVP 能量；(b) Liu et al. 对 U-ωB97X-D3、ωB97M-V、MN15、ωB97M(2) 的逐反应结果；(c) 测试集 3,945 个结构的 ωB97M-V/def2-TZVPD 单点 | (a)(b) 给出 DFT 的 top-1 和成对排序准确率以及 MAE，决定第 2 步的结论。(c) 把预训练 UMA 的 1.90 拆成模型对 DFT 的误差和 DFT 对 CC 的误差，在 Results 2 使用 | (a) 下载 Zenodo 的 `wb97xd3.csv`，按 rxn 编号与 `R:green` 合并；(b) 论文 SI 或联系作者；(c) ORCA 或 PySCF | (a)(b) 无计算成本；(c) 64 核节点一到两天 |
| 低能垒子集 | 只保留能垒低于某阈值（例如 60 kcal/mol）的通道，重算 3.2 节的表 | 回应"RDB7 的通道多数在实际条件下不发生" | 对 `T:fullkey` 加筛选条件，改脚本即可 | 无 |

### 3.5 写作时注意

D2 的结果可能显示 DFT 的排序准确率已经很高，因为同一反应物各通道之间 DFT 的系统误差会部分抵消。那样的话，本节的结论改为：SQM 方法和通用 ML 势不足以判断通道选择性，DFT 基本可以；Results 2 的结论相应改为 fine-tune 模型以远低于 DFT 的成本达到相同或略高的排序准确率，并在绝对能垒和速率常数上优于 DFT。DFT 在同一反应物各通道之间的误差抵消程度，目前没有人在这个规模上报告过，可以单独写一段。

---

## 4. Results 2：用 CC 能量 fine-tune UMA，得到 CC 精度的能垒模型

### 4.1 要证明什么

对应 2.6 节第 4、5 步：约 1 万个反应的 CC 能量足以把 UMA 的能垒误差降到化学精度附近，并正确排出竞争通道；剩余误差主要来自过渡态能量。

### 4.2 方法要点

同一个 UMA 预测每个结构的总能量。29.6% 的反应有多个产物片段，产物能量取各片段之和。标签是 CCSD(T)-F12a/cc-pVDZ-F12//ωB97X-D3/def2-TZVP 电子能。UMA 的预训练标签是 ωB97M-V/def2-TZVPD，所以 fine-tune 同时改变了能量的理论水平。报告两种划分下的结果：现有的 reaction-level split，以及按反应物分组的划分（D1）。

### 4.3 现有结果

主结果（`T:overall`、`T:overall_b`、`T:comp_test_top1`）：

| 方法 | 正向 MAE | RMSE | 化学精度内的比例 | 逆向 MAE | 测试集内 top-1 准确率 |
|---|---|---|---|---|---|
| UMA fine-tune | 0.84（95% CI 0.79–0.89） | 1.23 | 71.6% | 0.88 | 98.4% |
| UMA 预训练（zero-shot） | 1.90 | 2.60 | 38.5% | 1.84 | 97.1% |
| Uni-Mol2-84M | 6.49 | 11.10 | 19.5% | 无 | 85.1% |
| GFN2-xTB | 7.71 | 10.38 | 9.0% | 10.21 | 81.2% |
| AIQM1 | 8.63 | 10.93 | 7.0% | 8.45 | 82.1% |
| DFT 各泛函、D-MPNN、DimeNet++、AIQM2 | 待补（D2、D4） | | | | |

最后一列在 308 个反应物上计算，口径见 2.6 节。反应能 MAE：fine-tune 0.43，预训练 1.39（`T:decomp`）。验证集上正向和逆向 MAE 为 0.835 和 0.870，与测试集一致（`R:pred_valid`）。

测试集上共有 709 个通道对（`T:comp_test_pair`）。ΔΔE‡ 为 2–5 kcal/mol 时，成对排序准确率为：fine-tune 96.9%，预训练 93.8%，Uni-Mol2 65.6%，AIQM1 62.5%，xTB 59.4%。ΔΔE‡ 为 0–2 kcal/mol 的只有 40 对，两个 UMA 模型都是 67.5%，样本太少，结论留到 D1 之后。

按可靠性分层看（`T:class`、`T:rmse`、`T:easyint`），fine-tune 模型的 MAE 为 0.76 / 0.80 / 1.27，RMSE 为 1.10 / 1.14 / 1.82；预训练模型的 MAE 为 1.22 / 2.01 / 4.22。去掉 difficult 后 fine-tune 模型整体为 0.78。difficult 的参考值本身不可靠，1.27 不能解释为模型精度。

预训练 UMA 的行为与 DFT 一致：easy 上 RMSE 1.51，difficult 上平均偏高 4.04 kcal/mol（`T:bias`），方向与 Liu et al. 报告的 DFT 误差相同。这一条作为对工具的说明放在本节。

fine-tune 模型的误差随能垒大小和体系大小变化不大（`T:bins`、`T:heavy`、`T:np`）：各能垒区间 0.7–1.2；重原子数 5、6、7 时为 0.64、0.78、0.93；产物为 1、2、3 个片段时为 0.83、0.85、0.95。

把能垒误差拆成各结构的能量误差（`T:decomp`），R / TS / P 的能量 MAE 为：预训练 0.96 / 1.97 / 1.35，energy-only fine-tune 0.42 / 2.00 / 0.94，最终模型 0.21 / 0.85 / 0.41。旧模型的 TS 能量平均偏低 0.89，直接造成 −0.84 的能垒 bias。R 与 TS 误差的相关系数在三个模型中为 0.31、0.08、0.12。两个 fine-tune 模型的相关系数相近，可见二者的差别在于 TS 能量拟合得好不好，误差相关性并没有起作用。

### 4.4 Fig. 2（5 个子图）

| panel | 内容 | 画法 | 数据来源 | 现在能否画 |
|---|---|---|---|---|
| a | Uni-Mol2、UMA 预训练、UMA fine-tune 的 parity plot，标 MAE、RMSE、斜率 | 三张 hexbin，坐标范围一致 | `T:merged`，横轴 `ref_f`，纵轴 `ref_f` 加各模型的 `_f` 列（该列是有符号误差） | 能 |
| b | 各方法的正向、逆向 MAE，两种划分各一组，带 95% CI，1 kcal/mol 处画线 | 横向点图，对数轴 | `T:overall`、`T:overall_b` 的 `MAE`、`CI_lo`、`CI_hi`；DFT 和其他基线用 D2、D4；分组划分用 D1 | 部分 |
| c | 按可靠性等级的 MAE：预训练 1.22 / 2.01 / 4.22，fine-tune 0.76 / 0.80 / 1.27 | 斜线图 | `T:class` | 能 |
| d | 左：energy-only fine-tune 过程中验证集能量 MAE 与能垒 MAE 随训练步数的变化。右：三个模型的 R、TS、P 能量 MAE | 双轴折线；分组柱状 | 右图用 `T:decomp` 的 `detr_MAE_R`、`detr_MAE_TS`、`detr_MAE_P`；左图用 D5 的训练日志 | 右图能 |
| e | learning curve：MAE 和成对排序准确率随训练数据量的变化，第二横轴换算为 CC 核时 | 对数坐标折线，带种子误差带 | D6；核时换算用 D12 | 否 |

放到 SI 的图：误差的累积分布，标出化学精度内的比例（S5，数据为 `T:merged` 各模型 `_f` 列的绝对值）；MAE 随能垒区间和重原子数的变化，对比 Uni-Mol2 的 regression to the mean（S6，数据为 `T:bins`、`T:heavy`）。

### 4.5 需要补充的数据

| 编号 | 数据 | 用途 | 获取方式 | 成本 |
|---|---|---|---|---|
| D1 | 按反应物分组的 grouped 5-fold CV，得到全部 11,916 个反应的 out-of-fold 预测 | 消除 data leakage，给出严格划分下的主结果；把通道选择性分析从 308 个反应物扩大到 1,139 个；为 D7 提供输入 | 用 `R:manifest` 中 R 行的 `ref_kcal_mol`（取到 0.001）作为反应物编号分组；输出格式与现有预测文件相同，存为 `results/uma_groupcv_fold{k}_predictions.csv` | 5 次 fine-tune |
| D4 | 同协议基线：Spiekermann 的 D-MPNN（chemprop，CGR 表示）、DimeNet++、AIQM2、R 加 TS 输入的 Uni-Mol2、另外两个 zero-shot 通用势（如 eSEN-OMol25、AIMNet2） | 与前作在同一划分上比较；现有 Uni-Mol2 基线只输入 TS 几何，不含反应物信息，需要修正 | 使用 D1 的划分，输出带 rxn 编号的预测，存为 `results/<model>_predictions.csv` | 每个模型半天到一天 |
| D5 | 消融、训练日志和随机种子。方案：同划分同预算的 energy-only fine-tune，加 barrier loss，TS 样本加权，冻结 backbone。每 500 步记录验证集能量 MAE 和能垒 MAE。最终模型 3 到 5 个种子 | 确定 2.10 到 0.84 的改进来源；提供 Fig. 2d 左图 | UMA 训练代码入库；日志存为 `results/ablation/<name>_log.csv`，列为 step、val_energy_mae、val_fwd_mae、val_bwd_mae | 8 到 12 次 fine-tune |
| D6 | learning curve：1%、5%、10%、25%、50%、100% 的训练反应物 | 给定精度需要多少 CC 数据 | 在 D1 的一折上进行，存为 `results/data_efficiency.csv` | 12 到 18 次训练，小数据量的很快 |

### 4.6 写作时注意

D5 完成前，方法部分不能写"联合 barrier loss 提高了精度"，因为仓库里的配置只有 per-atom 能量 MAE 一项 loss。严格划分下 MAE 会上升，这在预期之内；相对 SQM 方法的优势幅度很大，预计仍然成立。

---

## 5. Results 3：模型附带的强关联诊断量 Δ

### 5.1 要证明什么

对应 2.6 节第 6 步：预训练模型（DFT 水平）与 fine-tune 模型（CC 水平）的预测之差，可以在不做任何量化计算的情况下指出哪些反应涉及强关联。Liu et al. 做同样的判断需要 RHF 稳定性分析和 κ-OOMP2 计算。

### 5.2 现有结果

定义 Δ = 预训练模型预测的能垒 − fine-tune 模型预测的能垒，计算它不需要参考值。

Δ 的均值为 −0.43、+1.46、+3.85 kcal/mol（easy、intermediate、difficult）。识别 difficult 类的 AUC 为 0.86。阈值取 2 kcal/mol 时 recall 79%、precision 35%；取 3 时为 65% 和 43%；difficult 在测试集中占 12.3%（`T:triage`、`T:merged`）。作为对照，|预训练误差|、|AIQM1 误差|、|fine-tune 误差| 的 AUC 为 0.84、0.70、0.65，这三个量都需要 CC 参考值。

Δ 近似于 DFT 与 RHF:RCCSD(T) 之间的能垒差。Liu et al. 正是从这个差值最大的反应入手，发现了参考值的问题。

### 5.3 Fig. 3（4 个子图）

| panel | 内容 | 画法 | 数据来源 | 现在能否画 |
|---|---|---|---|---|
| a | Δ 的定义和分布：同一个反应，预训练模型（ωB97M-V 水平）和 fine-tune 模型（CCSD(T)-F12a 水平）各给一个能垒；Δ 在三类可靠性等级上的分布 | 小示意图加三条密度曲线 | `T:merged` 的 `delta_pre_minus_FT`，按 `cat_f` 分组 | 能 |
| b | 识别 difficult 类的 ROC：Δ、\|预训练误差\|、\|AIQM1 误差\|、\|fine-tune 误差\|，以及 FOD 等廉价诊断量 | ROC 曲线 | `T:merged`：标签为 `cat_f == "difficult"`，分数取 `delta_pre_minus_FT`、`abs(UMA-pre_f)`、`abs(AIQM1_f)`、`abs(UMA-FT_f)`；AUC 汇总见 `T:triage`；FOD 等用 D8c | 前四条能画 |
| c | 全部反应的化学空间图，用 Δ 着色，叠加 difficult 标记，标出 Δ 最大的几类反应及结构 | UMAP 散点加结构插图 | D7 | 否 |
| d | difficult 反应上，各模型的预测到原始参考值和到修正参考值的距离。拿不到修正值时，改为训练子集对测试子集的 3×3 MAE 矩阵 | 哑铃图或热图 | D8b 或 D8a | 否 |

放到 SI 的图：precision 和 recall 随 Δ 阈值的变化，标出 2 和 3 kcal/mol 两个工作点（S9，对 `T:merged` 的 `delta_pre_minus_FT` 扫阈值）。

### 5.4 需要补充的数据

| 编号 | 数据 | 用途 | 获取方式 | 成本 |
|---|---|---|---|---|
| D7 | 预训练模型和 fine-tune 模型（D1 的 out-of-fold 预测）在全部 11,916 个反应上的 Δ；反应表示的降维；Δ 最大的反应类型 | Fig. 3c；全库上的 AUC | 推理；反应类型由 RDB7 的 atom-mapped SMILES 提取键变化 | 几小时 |
| D8a | 只用 easy 和 intermediate 训练，重算 Δ 和 AUC；同时得到训练子集（easy、easy+intermediate、全部）对测试子集（三类）的 3×3 MAE 矩阵 | 检验 Δ 是否只是复现了 difficult 参考值的系统偏差；检验 Liu et al. 关于 ML 应去掉 difficult 的建议 | 2 到 3 次 fine-tune | 小 |
| D8b | Liu et al. 对 difficult 反应的修正参考值（UCCSD(T)-F12 加 Yamaguchi 自旋投影） | 模型与旧参考值不一致时，判断哪个更接近修正值 | 联系作者；仓库只有 3 个示例（`R:demo`） | 无 |
| D8c | 廉价的多参考诊断量：xTB 的 FOD、UHF 的 ⟨S²⟩、AIQM1 的 NN 标准差 | 与 Δ 比较 | xTB 和 UHF 计算；NN 标准差取自 `R:greenmol` 的 `std` 列 | 小 |

### 5.5 写作时注意

D8a 有两种可能的结果。AUC 基本不变，说明 Δ 反映了两种理论水平在这些反应上的真实分歧。AUC 明显下降，则结论收窄为"模型复现了 DFT 与 RHF:RCCSD(T) 的分歧"，用途不变。两种情况都能写，但措辞不同，本节要等 D8a 的结果再定稿。

---

## 6. Results 4：应用

### 6.1 要证明什么

对应 2.6 节第 7 步。前三节说明模型的能垒准、排序对、知道哪里不可信。这一节把它放进四个实际任务，说明 fine-tune 后的模型能替代哪些常规计算、结论是否与 CC 一致、成本是多少。

### 6.2 四个应用

应用一，RDB7 全库的速率常数和分支比（D3 加 D1）。对 1,139 个有竞争通道的反应物，用 RDB7 提供的频率和 TST 计算每条通道的 k(T)，能垒分别取 CC 参考值、DFT 和模型预测。统计三件事：逐反应的速率误差因子，主导通道的分支比误差，主导通道发生改变的反应物比例。温度取 298、500、1000、1500 K。

应用二，不依赖 DFT 几何的 TS 优化（D10a）。取几百个测试反应，从扰动后的 TS 或 xTB/GSM 的初猜出发，用 UMA 和 Sella 做鞍点优化，再用 fine-tune 模型算能垒。报告收敛率、虚频数、IRC 连通性、与 ωB97X-D3 几何的 RMSD、自洽几何上的能垒误差和全流程耗时。

应用三，一个真实反应网络（D10b）。保底方案是 γ-酮氢过氧化物（KHP）的分解网络，文献有 CCSD(T)-F12 参考。更贴近材料期刊的方案是碳酸酯电解液溶剂的中性分解，或聚合物热解的小分子模型。对网络的每一步给出模型能垒和 Δ，计算各通道的 k(T) 和分支比，与 CC 和 DFT 比较主导通道是否一致；Δ 大的步骤单独用高水平方法复核。

应用四，CC 质量的能垒库（D11）。对 RDB7 母库中没有 CC 标签的约 4 千个反应，以及 RGD1 和 Transition1x 中的 CHNO 小分子反应做批量预测，每个反应给出正逆能垒、反应能和 Δ，随论文发布。对 8 到 10 个重原子的体系抽几十个补 CC 单点，给出外推误差。

### 6.3 现有结果

由 MAE 估算的速率误差因子 exp(MAE/RT)（`T:rate`）：

| T / K | UMA fine-tune | UMA 预训练 | Uni-Mol2 |
|---|---|---|---|
| 298 | 4.1 | 24.6 | >10⁴ |
| 500 | 2.3 | 6.7 | 687 |
| 1000 | 1.5 | 2.6 | 26 |
| 1500 | 1.3 | 1.9 | 8.8 |

四个应用的结果都依赖补充数据。

### 6.4 Fig. 4（5 个子图）

| panel | 内容 | 画法 | 数据来源 | 现在能否画 |
|---|---|---|---|---|
| a | 应用一：模型能垒与 CC 能垒分别给出的 TST 速率常数，内嵌速率误差因子随温度的变化 | 对数坐标散点，内嵌折线 | 内嵌图用 `T:rate`；主图用 D3 | 内嵌图能 |
| b | 应用一：各反应物主导通道的分支比，模型对参考；主导通道发生改变的反应物比例，CC 对 DFT、CC 对模型 | 散点加柱状 | D3 和 D1 | 否 |
| c | 应用二：优化所得 TS 几何与 DFT 几何的 RMSD 分布，收敛率，自洽几何上的能垒误差 | 小提琴图，内嵌 parity plot | D10a | 否 |
| d | 应用三：网络算例的能量剖面或网络图，CC、DFT、模型三条线，标出 Δ 大的步骤和各通道的分支比 | 反应坐标图或网络图 | D10b | 否 |
| e | 成本：各方法的单反应成本对 MAE；旁边给出预测 10⁵ 个反应的总成本，CC、DFT、模型三根柱 | 对数坐标散点加对数柱状 | MAE 用 `T:overall`；CC 成本取 `R:demo` 中 ORCA 输出的 `TOTAL RUN TIME`；其余用 D12；DFT 误差用 D2 | 缺成本数据 |

放到 SI 的图：应用四能垒库的概览，包括预测能垒的分布、Δ 超过阈值的比例和外推抽检的 parity plot（S13，D11）；GMTKN55 和 BH9 的结果（S11，D9）。

### 6.5 需要补充的数据

| 编号 | 数据 | 用途 | 获取方式 | 成本 |
|---|---|---|---|---|
| D3 | 由 RDB7 Zenodo 提供的频率计算每条通道的 TST 速率常数和分支比 | 应用一 | CC 能垒加 DFT 配分函数得到参考 k(T)，换成模型能垒得到预测值 | 只需数据处理 |
| D10a | 不依赖 DFT 几何的 TS 优化流程 | 应用二；回应"模型依赖 DFT 的 TS 几何" | 先用 50 个反应检查力的质量。如果 energy-only fine-tune 损害了力，改用预训练模型优化几何、fine-tune 模型算单点，对应 CC//DFT 的常规做法 | 中等 |
| D10b | 一个真实反应网络 | 应用三 | KHP 保底；电解液和热解体系的重原子数可能超过 7，属于外推，先小规模试算 | 中等 |
| D11 | 无 CC 标签反应的批量预测，加外推抽检的 CC 单点 | 应用四 | 推理加少量 CC 计算 | 推理成本低，CC 抽检较贵 |
| D9 | GMTKN55 动力学子集（BHPERI、BHDIV10、INV24、BHROT27、PX13、WCPT18，共 79 个反应）和 BH9（203 个反应）上的 zero-shot 预测 | 检验泛化和 fine-tune 后是否出现 catastrophic forgetting；与 JCP 2023 的结果对照 | 几何用 `R:bhperi` 和两个数据集的公开几何；现有方法的结果在 `R:gmtkn`、`R:bh9`，加上 UMA 两列 | 半天 |
| D12 | 统一硬件上的计时：CCSD(T)-F12、含稳定性分析的 DFT、xTB、AIQM1、UMA（GPU 和 CPU） | Fig. 4e；加速比 | CC 已有 3 个体系的实测（`R:demo`），再测 20 到 50 个，按原子数外推 | CC 部分较贵 |
| D13 | 用仓库里的新旧两版几何各预测一次 | 估计预测对 TS 几何的敏感程度，为应用二提供背景 | 推理 | 无 |

### 6.6 写作时注意

现有的速率误差因子只是由 MAE 推出的估算，D3 完成后换成逐反应计算的结果。目标期刊是 JCTC，读者是理论与计算化学的同行，应用三用 KHP 网络即可，不必为了贴近材料而外推到更大的体系。稿件按 ACS 格式写：Introduction、Methods、Results and Discussion、Conclusions，SI 称 Supporting Information，图表编号为 Figure S1、Table S1。

---

## 7. Discussion

第 1 段回到科学问题：判断主导通道需要多高的精度，哪些方法达到了，用 2.6 节第 1、2、4 步的数字回答。对 DFT 怎么表述要等 D2。

第 2 段给同行几条具体建议：数据按反应物划分；模型预测能量，由能量差得到能垒；从通用原子势出发，在目标理论水平上 fine-tune；训练和选模时除总能量 MAE 外还要监控 TS 能量和能垒；按参考值可靠性分层报告误差；在 MAE 之外报告通道排序准确率和速率误差。

第 3 段写局限：体系只含 C、H、N、O，重原子不超过 7 个，闭壳层单重态，气相；difficult 子集没有可靠的参考值；只 fine-tune 了能量，力和 Hessian 的质量没有检验；RDB7 的能垒偏高，低于 40 kcal/mol 的测试反应只有 16 个；只试了 UMA-s 一个预训练模型。

第 4 段写意义，按 2.5 节的三类读者各写两三句，以"总的含义"那两句收尾。

第 5 段写后续工作：用 Δ 挑选需要重算参考值的反应，形成 active learning；扩展到开壳层体系、溶剂和表面；与 TS 几何生成模型结合。

## 8. Methods

小节：数据集、几何版本和分级来源；两种划分的算法和随机种子；target 定义和多片段求和；通道选择性指标的定义（top-1 准确率、成对排序准确率、分支比）；UMA fine-tune 的设置（uma-s-1p1，omol task，重新拟合 elem_refs，loss，AdamW，学习率 1e-4，weight decay 1e-3，cosine 调度，10 epochs，batch 16，选模指标）；各基线的设置；Δ 的定义；误差统计和 bootstrap；外部基准；工作流和网络算例；计时方法和硬件。数据和代码通过 GitHub 和 Zenodo 公开。

补充数据的先后：第 1 周做 D1 的第一折、D2(a)、D3、D13 和低能垒子集，同时把 UMA 训练代码入库、给 Uni-Mol2 的预测文件补上 rxn 编号。第 2 周做 D1 的其余四折、D5 第一轮、D7、D8a，联系 Liu 索取 D2(b) 和 D8b，启动 D2(c) 和 D12。第 3 周做 D4、D6、D9 和 D10a 的预实验。第 4 到 5 周做 D10a、D10b、D11。Fig. 1a–c、2a、2c、2d 右图、3a、3b 现在就能画，SI 里的累积分布、分层误差和 precision–recall 图也能画。

## 9. SI 规划

| 节 | 内容 | 数据来源 |
|---|---|---|
| S1 数据集 | 与其他反应数据集的对比表（2.2 节）；反应数；排除的 10 个不完整反应（145、1632、6781、7290、9062、9211、9220、9877、10561、10784）；元素和大小分布；多片段比例 29.6%；反应物与通道的对应；三个 split 的 target 统计；新旧几何的 RMSD；854 个重优化 TS 的清单 | `R:manifest`、`R:readme`、`R:xyz`、`R:xyzold`、`R:newts`、`T:fullkey` |
| S2 划分 | 两种划分的算法；反应物重叠率 99.5%；两种划分下的结果 | `T:leakage`；D1 |
| S3 分级与参考值修正 | 分级定义（引用 Liu et al.）；3 个示例体系的 RHF、UHF 单重态、UHF 三重态 CCSD(T)-F12 能量和墙钟时间 | `R:demo` |
| S4 训练细节 | UMA 两份 yaml 的超参；elem_refs；各基线的设置；训练曲线 | `R:configs`、`R:readme`、`R:scripts`；D4、D5 |
| S5 完整指标表 | 各模型的正向、逆向、反应能误差统计和 CI，全体与分层；误差的累积分布图 | `T:overall`、`T:overall_b`、`T:easyint`、`T:class`、`T:class_b`、`T:bias`、`T:rmse` |
| S6 分层误差 | 按能垒区间、重原子数、片段数、是否重优化 TS、键变化数；MAE 随能垒区间和重原子数变化的图 | `T:bins`、`T:heavy`、`T:np`、`T:newts`；键变化数由 atom-mapped SMILES 计算 |
| S7 通道选择性 | 指标定义；全库和测试集结果；按可靠性分层；低能垒子集 | `T:comp_full_top1`、`T:comp_full_pair`、`T:comp_test_top1`、`T:comp_test_pair`；D1、D2 |
| S8 消融 | 能量 MAE 与能垒 MAE 的训练曲线；R、TS、P 误差分解；误差相关系数 | `T:decomp`；D5 |
| S9 Δ | 分布；precision 和 recall 随阈值变化的图；逆向能垒的结果；对比诊断量；Δ 最大的 50 个反应 | `T:merged`、`T:triage`；D7、D8 |
| S10 SQM 方法和通用 ML 势在分级数据上的评测 | 四种方法按三类可靠性等级的误差分布图；JCP 2023 的 Fig. 2–5 在全集、easy、intermediate 上的三套图 | `R:jcpfigs`、`T:fullkey`、`T:fullset` |
| S11 外部基准 | GMTKN55、BH9 的逐反应结果；解离曲线 | `R:gmtkn`、`R:bh9`、`R:bhperi`、`R:dissoc`；D9 |
| S12 工作流、网络、几何敏感性 | 设置、收敛率、频率和 IRC、速率公式、网络的全部能垒 | D10、D13 |
| S13 计时与预测能垒库 | 各方法耗时和硬件；库的字段、Δ 阈值、外推抽检；能垒库概览图 | `R:demo`；D11、D12 |

---

## 10. 数据来源索引

`R:` 是 GitHub 仓库 `AI4QC/PARC`（commit f615f4f）里的文件，路径相对于仓库根目录。本文档和分析脚本在仓库的 `paper/` 目录下。`T:` 是 2026-09-21 由 `paper/analysis/stratified_test_errors.py` 生成的表，位于 `paper/analysis/tables/`，在该目录下直接运行脚本即可复现。`D` 加数字是各 Results 节"需要补充的数据"里的条目。

### 10.1 仓库文件

| 标记 | 路径 | 内容和关键列 |
|---|---|---|
| `R:manifest` | `experiments/uma_unimol2_rawbarrier/data/rdb7_uma_reaction_aware_manifest.csv` | 39,511 行，每行一个结构。列：`Mol, reaction, rxn_id, type, ref_kcal_mol, energy_ev, split, xyz_path`。`ref_kcal_mol` 是 CCSD(T)-F12a 总能量。R 行的该值取到 0.001 后可作为反应物编号 |
| `R:readme` | `experiments/uma_unimol2_rawbarrier/README.md` | 划分规模、排除的反应、target 统计、各模型汇总指标、Uni-Mol2 训练设置 |
| `R:pred_ft` | `experiments/uma_unimol2_rawbarrier/results/uma_reaction_aware_FINAL_test_barrier_predictions.csv` | 最终 fine-tune 模型，测试集 1,192 行。列：`reaction, n_products, ref_R, pred_R, ref_TS, pred_TS, ref_P_sum, pred_P_sum, ref_forward, pred_forward, forward_error, ref_backward, pred_backward, backward_error`，单位 kcal/mol |
| `R:pred_pre` | 同目录 `uma_pretrained_FINAL_test_barrier_predictions.csv` | 预训练 UMA-s-1p1，格式同上。绝对能量与 CC 相差约 −264 kcal/mol 的理论水平偏移，只有能量差可比 |
| `R:pred_eonly` | 同目录 `uma_FINAL_test_barrier_predictions.csv` | 旧的 energy-only fine-tune 模型，格式同上 |
| `R:pred_valid` | 同目录 `uma_reaction_aware_FINAL_valid_barrier_predictions.csv` | 最终模型的验证集预测，1,190 行 |
| `R:pred_unimol` | 同目录 `unimol2_rdb7_rawbarrier_test_predictions.csv` | 列：`index, target_kcal_mol, prediction_kcal_mol, error_kcal_mol`。没有 rxn 编号，行顺序与 UMA 的文件不同，脚本按 target 值排序后对齐 |
| `R:summary` | 同目录 `rdb7_forward_barrier_final_comparison.csv`、`rdb7_uma_forward_backward_final_comparison.csv`；`tables/*.tex` | 汇总指标和 LaTeX 表 |
| `R:configs` | `experiments/uma_unimol2_rawbarrier/configs/` 下两份 yaml | UMA fine-tune 的超参、elem_refs、loss（只有 per-atom 能量 MAE） |
| `R:scripts` | `experiments/uma_unimol2_rawbarrier/scripts/*.py` | Uni-Mol2 的数据准备、训练和评估脚本。UMA 的脚本不在仓库 |
| `R:green` | `data/benchmarks/Green-reaction.csv` | 23,838 行。列：`reaction, ref, AIQM1, ODM2*, ODM2, GFN2-xTB, ANI-1ccx`。`reaction` 形如 rxn006966_f 或 _b。`ref` 是 CC 能垒。各方法列是有符号误差，预测值等于 `ref` 加该列 |
| `R:greenmol` | `data/benchmarks/Green-mol.csv` | 39,530 行，每行一个物种。列：`Mol, reaction, type, ref, AIQM1, ODM2*, ODM2, ANI-1ccx, GFN2-xTB, NN_1…NN_8, atomic, D4, std`。`ref` 是 CC 总能量，`std` 是 AIQM1 的 NN 标准差，覆盖全部 R、TS、P，包括 difficult 类 |
| `R:cat` | `data/tiers/` 下的 `Green-reaction-{easy,intermediate}{,-f,-b}.csv` 和 `Green-mol-{easy,intermediate}-ts.csv` | easy 和 intermediate 的反应表，格式同 `R:green`。TS 分子表的列与 `R:greenmol` 相同。不在这两类中的反应属于 difficult |
| `R:xyz` | `data/geometries/RDB7_xyz.zip` | 39,541 个 xyz，路径形如 `RDB7_xyz/rxn005639/{r,ts,p}005639.xyz`，多片段产物带 `_0`、`_1` 后缀。`new/RDB7_xyz .zip` 与它完全相同 |
| `R:xyzold` | `data/geometries/RDB7_xyz_old.zip` | 旧版几何，文件名相同，全部结构都被新版替换，只为溯源保留 |
| `R:newts` | `data/geometries/diff_new_TS_xyz_round1.zip` | 854 个在 U-ωB97X-D3/def2-TZVP 下重新优化并验证的 TS，路径 `validated_new_TS/tsXXXXXX.xyz`，注释行含 ORCA 能量 |
| `R:demo` | `calculations/UCCSDpT_F12_demo/{rxn000022,rxn000242,ts010399}/{orca,qchem}/` | 文件名后缀 `_r` 为 RHF 参考，`_u_s` 为 UHF 单重态，`_u_t` 为 UHF 三重态。ORCA 输出中的 `TOTAL RUN TIME` 是墙钟时间，计算使用 10 核 |
| `R:gmtkn` | `data/benchmarks/GMTKN55-reaction.csv`、`GMTKN55-mol.csv` | 79 个反应。列：`reaction, dataset, ref, AIQM1, ODM2, GFN2-xTB, ANI-1ccx, B3LYP/6-31G*, B3LYP-D3/def2-QZVP, M08HX-D3/def2-QZVP` |
| `R:bh9` | `data/benchmarks/BH9-reaction.csv`、`BH9-mol.csv` | 203 个反应。列：`reaction, subtype, ref, AIQM1, ODM2, GFN2-xTB, ANI-1ccx, B3LYP/6-31G*` |
| `R:bhperi` | `data/benchmarks/BHPERI_opt_xyz.zip` | BHPERI 的优化几何 |
| `R:dissoc` | `data/benchmarks/Data_GMTKN55_dissociation.xlsx`、`data/benchmarks/ethanol_dissociation.xyz` | 解离曲线数据 |
| `R:jcpfigs` | `scripts/fig2_table_heatmap.py` 到 `fig5c_bhperi.py` 六个脚本和公共包 `scripts/rdb7plots/`；成图在 `results/`（全集）、`results/easy/`、`results/intermediate/`；汇总表 `results/Barrier_height_MAE_with_UQ.csv` 及两个子目录下的同名文件 | JCP 2023 Fig. 2–5 在全集、easy、intermediate 上的复现脚本和图。`new/` 目录是已被取代的旧副本 |

仓库里还缺的东西：UMA 的训练和评估代码、旧的 energy-only fine-tune 的配置和训练日志、DimeNet++ 的代码和结果；`experiments/uma_unimol2_rawbarrier/README.md` 里的路径仍是 `/root/projects/` 下的绝对路径；Uni-Mol2 的预测文件没有 rxn 编号。

### 10.2 生成的表

| 标记 | 文件 | 内容 | 由哪些文件算出 |
|---|---|---|---|
| `T:merged` | `test_set_merged_errors.csv` | 画图用的主表，测试集 1,192 行。列：`rxn, nP, ref_f, ref_b`；各模型的有符号误差 `UMA-FT_f/_b, UMA-pre_f/_b, UMA-Eonly_f/_b, UniMol2_f, AIQM1_f/_b, GFN2-xTB_f/_b, ODM2_f/_b, ANI-1ccx_f/_b`；`cat_f, cat_b, newTS, heavy, reactant_key, delta_pre_minus_FT` | `R:pred_ft`、`R:pred_pre`、`R:pred_eonly`、`R:pred_unimol`、`R:green`、`R:cat`、`R:newts`、`R:xyz`、`R:manifest` |
| `T:fullkey` | `fullset_forward_with_reactant_key.csv` | 全部正向反应。列：`rxn, reactant_key, cat, ref` 和四种方法的有符号误差 | `R:green`、`R:cat`、`R:manifest` |
| `T:overall`、`T:overall_b` | `overall_forward.csv`、`overall_backward.csv` | 各模型的 N、MAE、CI_lo、CI_hi、RMSE、bias、median、P95、pct_lt1、pct_lt2 | `T:merged` |
| `T:easyint` | `easy_plus_intermediate_forward.csv` | 同上，去掉 difficult | `T:merged` |
| `T:class`、`T:class_b` | `by_class_forward.csv`、`by_class_backward.csv` | 按可靠性等级的 MAE | `T:merged` |
| `T:bias`、`T:rmse` | `bias_by_class_forward.csv`、`rmse_by_class_forward.csv` | 按等级的 bias 和 RMSE | `T:merged` |
| `T:bins`、`T:heavy`、`T:np`、`T:newts` | `by_barrier_bin_forward.csv`、`by_heavy_atoms_forward.csv`、`by_n_products_forward.csv`、`by_reoptimised_TS_forward.csv` | 按能垒区间、重原子数、产物片段数、是否重优化 TS 的 MAE | `T:merged` |
| `T:decomp` | `energy_error_decomposition.csv` | 三个 UMA 模型的 R、TS、P 能量误差（先对 C、H、N、O 原子数线性回归去除趋势），R 与 TS、P 与 TS 的误差相关系数，标准差，平均偏移，反应能 MAE | `R:pred_ft`、`R:pred_pre`、`R:pred_eonly`、`R:xyz` |
| `T:rate` | `rate_error_factor.csv` | exp(MAE/RT)，T 取 298.15、500、1000、1500 K | `T:merged` |
| `T:fullset` | `fullset_fast_methods_by_class.csv`、`fullset_share_err_gt20_by_class.csv` | 四种方法在 23,838 个能垒上按等级的 MAE，以及误差超过 20 kcal/mol 的比例 | `R:green`、`R:cat` |
| `T:triage` | `triage_auc.csv` | 识别 difficult 的 AUC：Δ、\|Δ\|、\|预训练误差\|、\|fine-tune 误差\|、\|AIQM1 误差\| | `T:merged` |
| `T:comp_full_top1`、`T:comp_full_pair` | `competition_fullset_top1.csv`、`competition_fullset_pairwise.csv` | 全库：四种方法的 top-1 准确率（1,139 个反应物）；成对排序准确率按 ΔΔE‡ 分箱（72,512 对） | `T:fullkey` |
| `T:comp_test_top1`、`T:comp_test_pair` | `competition_testset_top1.csv`、`competition_testset_pairwise.csv` | 测试集：UMA 两个模型、Uni-Mol2、AIQM1、xTB 的同类指标（308 个反应物，709 对） | `T:merged` |
| `T:leakage` | `analysis/stratified_test_errors.log` 末尾 | 反应物数 1,155；测试反应物出现在训练集中的比例 99.5%；最低与次低能垒之差的中位数 7.0，小于 5 的比例 0.40 | `R:manifest`、`T:fullkey` |

还有三处数字不在表里。划分规模和 target 统计取自 `R:readme`。"854 个新 TS 全部属于 difficult"以及新旧几何的 RMSD 统计（TS 中大于 0.1 Å 的 2,726 个，大于 0.5 Å 的 39 个）来自对 `R:xyz`、`R:xyzold`、`R:newts` 的 Kabsch 对齐，这一步还没有写进脚本，画图前要补上。CC 计时取自 `R:demo`。

codex 会话（2026-09-15）里提到的数字没有对应文件，需要重新产出：DimeNet++ 在 Hard 集上的 10.86；旧 Uni-Mol2 以 dE0 为 target 得到的 5.92，与现在的表不可比；Uni-Mol2 的误差随键变化数从 3.0 升到 6.3；energy-only fine-tune 时能量 MAE 降到约 0.040 eV 而能垒没有改善。前两项归入 D4，后两项归入 D5 和 S6。

---

## 11. 参考文献

- Spiekermann, Pattanaik, Green. *J. Phys. Chem. A* 126, 3976 (2022)
- Liu, Spiekermann, Menon, Green, Head-Gordon. *Phys. Chem. Chem. Phys.* 27, 13326 (2025). DOI 10.1039/d5cp01181g
- Spiekermann, Pattanaik, Green. *Sci. Data* 9, 417 (2022)，RDB7
- Grambow, Pattanaik, Green. *Sci. Data* 7, 137 (2020)，RDB7 的母库；*J. Phys. Chem. Lett.* 11, 2992 (2020)，活化能的深度学习
- Chen, Ou, Zheng, Huang, Ge, Dral. *J. Chem. Phys.* 158, 074103 (2023)
- Wood et al. UMA, arXiv:2506.23971；Levine et al. OMol25, arXiv:2505.08762
- Eyring 1935；Evans, Polanyi 1935；Zewail 的 Nobel lecture
- Mardirossian, Head-Gordon. *Mol. Phys.* 115, 2315 (2017)；Lee, Head-Gordon 的 κ-OOMP2 系列；Cohen, Mori-Sánchez, Yang. *Science* 321, 792 (2008)
- Heid, Green. *J. Chem. Inf. Model.* 62, 2101 (2022)；Uni-Mol2；DimeNet++；AIQM2
- arXiv:2505.00604；*Nat. Commun.* 2026, s41467-026-72945-0；*JCTC* 2026, "From Pretrained to Precision"；*Small Structures* 2026，RDB7 上的 Δ-learning
- GMTKN55；BH9；Transition1x；RGD1；KHP 网络（Grambow et al. *JACS* 2018）；Sella；FOD（Grimme, Hansen 2015）

## 附：需要确认的问题

1. 仓库 README 写明几何已整体更新，854 个 TS 在 U-ωB97X-D3/def2-TZVP 下重新优化。这部分工作属于 Liu et al. 已发表的重访，还是我们这边后续做的？这决定引言里"重访"那句话怎么写、归谁。
2. 能否从 Liu、Head-Gordon、Green 方面得到各泛函的逐反应结果和修正参考值列表（D2b、D8b）？
3. 最终模型训练时是否使用了 barrier loss？训练代码和 energy-only fine-tune 的训练日志是否还在（D5）？
4. 反应网络算例选 KHP，还是电解液或热解体系（D10b）？
5. 批量预测的能垒库是否随论文公开（D11）？
