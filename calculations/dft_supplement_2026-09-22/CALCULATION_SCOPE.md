# 需要补算什么，以及目前可以直接提交什么

依据：2026-09-21 Claude 会话、`paper/paper_plan_rRDB7_UMA_2026-09-21.md`、当前正文/SI、Xiao Liu 2025-07-22 幻灯片、JCP 158, 074103 (2023)，并于 2026-09-22 核对 Liu et al. 原文 Methods 与公开 SI。

## 逐项整理

| 原编号 | 所缺证据 | 本次处理 |
|---|---|---|
| D1 | 按反应物分组的交叉验证 | 模型训练任务。当前 DFT 包先覆盖已明确的 1,192 个 test reactions；以后全库 out-of-fold 结果需要更大的 DFT 覆盖或复用公开数据 |
| D2(a) | 原始 ωB97X-D3 对照 | 原 Zenodo 数据检索、ID 对齐及几何版本核查；不默认全部重算 |
| D2(b) | Liu 四泛函逐反应结果 | 论文明确公开 `RDB7_refined.xlsx`。优先取得公开表格，原方案“只能联系作者”应据此更新；不能把这些 def2-TZVP 数据当成 def2-TZVPD 数据 |
| **D2(c)** | UMA 预训练理论水平的 DFT 基线 | **已生成 3,475 个独立 UKS ωB97M-V/def2-TZVPD 单点，对应完整 3,945 条结构记录** |
| D3 | TST 速率、分支比 | 原频率数据获取和计算。先核对频率对应的几何版本。当前包不无依据地新增全库频率任务 |
| D4–D7 | 基线、消融、学习曲线、全库模型诊断 | 模型训练/推理与数据分析任务 |
| D8(a) | 可靠子集训练的诊断验证 | 模型训练任务 |
| D8(b) | difficult 修正的高水平参考 | 先审查公开 Excel 的 refined 子表。若需新增参考，应同时准备稳定 UHF 单重态/三重态、高水平能量与 UCCSD ⟨S²⟩；不是普通 DFT 单点可替代 |
| **D8(c)** | FOD、UHF ⟨S²⟩、AIQM1 NN std | **UHF、ORCA FOD 和可选 xTB FOD 输入已生成。AIQM1 std 已随映射导出，无需重算** |
| D9 | GMTKN55、BH9 zero-shot | 模型推理与公开基准对齐；并非新 DFT 基准的计算请求 |
| **D10(a) 前期** | 微调前后模型的力是否可靠 | **50 个反应、150 个原 TS/扰动 TS 梯度任务已生成**。用相同 XYZ 对照模型力，勿与微调能量精度混为一谈 |
| D10(a) 后期 | 模型优化的 TS、虚频和 IRC | 必须先得到模型优化后的 XYZ 和反应路径。当前原始 TS 不能冒充模型优化结构；后续应对模型结构单独做 Hessian/频率与路径验证 |
| D10(b) | KHP 或其他真实反应网络 | 缺少选定网络、反应节点、结构与自旋信息。本次不生成猜测的网络计算 |
| D11 | 外推反应的 CC 抽检 | 缺少所选外推结构及模型预测；属于后续 CC 工作，不包装成已就绪 DFT 任务 |
| **D12 DFT 部分** | 单结构/单反应耗时 | **直接由主 DFT 任务记录**。同一硬件上的 CC 和其他方法计时仍待开展 |
| D13 | 新旧几何上的模型敏感性 | 模型推理任务；不混用两版结构计算同一能垒 |

## D10 力预检的确定性选择

从现有 test 集按 `cat_f × heavy-atom count` 分层，用固定种子 20260922 在各层轮流选择，共 50 个反应。选择没有使用模型误差、Δ 或最终模型成绩。每个反应提供原 TS、一组正扰动和对应负扰动。

扰动为独立高斯向量，去掉整体平移后缩放到每原子矢量 RMS 0.05 Å。两个扰动的方向相反、幅度相同。原始原子顺序不变。输出 `.engrad` 的梯度单位为 Hartree/Bohr；比较模型力时使用负梯度，并统一单位。

这一组是局部力质量诊断，不提供优化成功率、单虚频数、IRC 连通性或速率常数。后续重新优化 TS 所需的结构尚未出现，因此没有把这些缺失任务伪装成可直接计算的输入。

## 已知的证据边界

1. 现有 test split 是按反应划分的，不能称为未见反应物的严格测试。补 DFT 不会修复数据划分问题。
2. 当前参考总能量与测试参考能垒已按 R/TS/全部 P 片段重新核对。difficult 的旧 CC 参考仍需区别报告，DFT 与其不一致不自动说明 DFT 错误。
3. 当前 manifest 不含逐物种 charge/multiplicity；本包沿用数据集定义的中性单重态，逐结构检查 CHNO 和偶数电子。奇偶检查只做一致性检查，不等于证明该物种的物理基态为单重态。
4. 使用 UKS 混合初猜和稳定性检查可以发现部分低能破缺对称解，不能保证找到了全局最低 SCF 解。较大 ⟨S²⟩应保留供分析，不能直接作为 spin-projected CC 的输入诊断替代品。
5. 以服务器可用的 ORCA 为交付目标。若今后要求逐项复现 Liu 的 DFT，应使用 Q-Chem 5.4 和原文 def2-TZVP 设置；跨程序、基组和几何版本都需要明确标注。

## 已核对的公开来源

- [Liu et al. Methods 与数据可用性声明](https://pubs.rsc.org/de-at/content/articlepdf/2025/cp/d5cp01181g)
- [Liu et al. SI：第 7 节 Q-Chem/ORCA 输入及公开数据表说明](https://www.rsc.org/suppdata/d5/cp/d5cp01181g/d5cp01181g2.pdf)
- [OMol25 附录 A：ORCA 6.0.0、网格及积分阈值](https://arxiv.org/html/2505.08762v1#A1)
- [ORCA SCF 稳定性检查与局限](https://orca-manual.mpi-muelheim.mpg.de/contents/essentialelements/stabilityanalysis.html)
- [ORCA FOD 协议](https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/fod.html)
- [xTB FOD 与电子温度](https://xtb-docs.readthedocs.io/en/latest/properties.html#fractional-occupation-density-fod-calculation)

公开表格的获取状态另见 `provenance/PUBLIC_DATA_STATUS.md`。本次原始论文和会话内容仅用于判定补算范围，没有修改论文稿件。

---

# 2026-09-23 更新

## A. OMol25 的自旋处理（已从原文核实）

OMol25 附录 A：计算用 ORCA 6.0.0、ωB97M-V/def2-TZVPD、DEFGRID3、RI-J + COSX；对含过渡金属/镧系的单重态**以及成键正在断裂的单重态**用 UKS，并在初猜时把 β 空间的 HOMO 与 LUMO 旋转 20° 破坏自旋对称性；其余单重态未说明用 UKS。全文没有对收敛解做稳定性分析。

因此预训练集是"部分自旋极化 + 部分自旋限制、且都未验证稳定性"的混合体。Δ（预训练减微调）同时包含"限制解不稳定"和"强关联"两种来源，这是本次调整的出发点。正文已按此改写，引 OMol25 原文。

## B. 软件选择：ORCA 为主，Q-Chem 只做对照

| 目的 | 用哪个 | 理由 |
|---|---|---|
| 刻画预训练理论水平、分解 Δ（`d2`、`rks`、`uhf`、`fod`、`force`） | **ORCA** | OMol25 本身就是 ORCA 6.0.0 算的。这里换 Q-Chem 反而错位：要刻画的是 UMA 学到的那个 DFT |
| 放进 Liu 等的四泛函表 | **Q-Chem** | PCCP 2025 的 DFT 是 Q-Chem、def2-TZVP。这批数应取其公开的 `RDB7_refined.xlsx`，**不要重算** |
| 程序依赖性对照 | **Q-Chem，小批量** | 见下面的 D 项 |

本包主体用 ORCA 一个软件即可，且必须是 ORCA。

## C. `rks` 批次的修改

`05_optional_D2_rks` 的 3,475 个输入加了

    STABPerform true
    STABRestartUHFifUnstable false

`restart=false` 是关键：只报告稳定性判断、不在不稳定时自动跳到 UHF，这样每个结构同时拿到"限制解稳定/不稳定"的标签和限制解本身的能量，`E(RKS) − E(UKS)` 才是可解释的自旋极化稳定化能。`manifests/jobs.csv` 的 rks 行 `require_stability` 改为 1、`input_sha256` 重算，`CHECKSUMS.sha256` 同步更新 3,477 条，`workflow.py verify` 通过，`build_bundle.py` 已同步。详见 `README_CHANGE_2026-09-23.md`。

**这一批从"可选"改为必做**：它是分离那两种来源的唯一直接测量。

## D. 尚未准备输入的 QM 任务

下面三项属于本包范围但还不能生成输入，需要前置结果：

**D-1 Q-Chem 小批量对照。** 等 `rks` 跑完、拿到"限制解不稳定"的结构清单后，按 tier 分层抽 100–200 个，用 Q-Chem 在同样的 ωB97M-V/def2-TZVPD 下各做一次 RKS 和 UKS，比较两个程序的稳定性判断和 `E(RKS) − E(UKS)`。阻塞于 `rks` 的结果。

**D-2 difficult 子集的修正参考值（原 D8(b)）。** 首选从 Liu 等的公开表里取。若确需新增，要准备稳定的 UHF 单重态与三重态、UCCSD(T)-F12 能量、以及 UCCSD 层面的 ⟨S²⟩ 做 Yamaguchi 自旋投影——这是一整套高水平波函数计算，不是普通 DFT 单点能替代的。参考成本：本包 `UCCSDpT_F12_demo` 里 19 原子体系的 UHF 参考 CCSD(T)-F12 单点在 10 核上约 3 小时。阻塞于是否确认公开表不够用。

**D-3 外推抽检的 CC 单点（原 D11）。** 对 8–10 个重原子的体系抽几十个补 CCSD(T)-F12 单点。体系比本包大，单个可能十几到几十核时。阻塞于先选定外推集合并跑完模型推理。

## E. 各批结果的去处

见仓库根目录的 `FIGURE_PLAN_2026-09-23.md`：哪条线补进正文哪个面板、Δ 的分解进 SI 的
哪张图、以及每处要改的脚本和源数据文件。这里不重复。

一条标注要求写在这里以免漏掉：`d2` 和 `rks` 算的是 ωB97M-V/def2-TZVPD（ORCA），图里要
标成"预训练集所用的理论水平"，不能笼统写 DFT；Liu 等的四个泛函是 def2-TZVP、Q-Chem，
若一并列出必须分开标注程序和基组。

## F. 结果出来后可能要改写的结论

图 2(b) 里 DFT 落在哪里、以及它的通道排序准确率，会决定正文三处措辞怎么写。两种写法
都已列在 `FIGURE_PLAN_2026-09-23.md` 第五节，数出来再定。
