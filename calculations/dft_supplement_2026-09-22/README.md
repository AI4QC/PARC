# rRDB7 补充计算提交包

本目录可以整体上传至 Slurm 服务器。计算结构、ORCA 输入、反应/片段映射、提交脚本和结果汇总脚本均已包含。服务器需要 Python 3.9+、量化程序 ORCA 6.x 及与其匹配的 MPI；主任务不依赖 Python 科学计算库。

输入来自当前 `RDB7_xyz.zip` 和 UMA 实验的 test manifest：**1,192 个反应，3,945 条结构记录，去重后 3,475 个独立结构**。只合并字节完全相同、且电荷和多重度一致的 XYZ；全部产物片段及其重复出现次数都保留在映射表中。当前交付仅准备计算，尚未运行量化任务。

## 上传后开始计算

解压后进入本目录，加载服务器已有的 ORCA/MPI 环境。如果程序已在 PATH 中、允许使用默认分区，配置可直接使用。否则只需在 `env.sh` 写入本站的 `module load` 命令，或在 `server.json` 的 `orca` 填入 ORCA 安装目录下可执行文件的绝对路径；分区、账户和 QoS 也在同一文件设置。

```bash
# 检查输入、结构映射和校验和
python3 workflow.py verify

# 检查服务器的 ORCA、MPI 和 Slurm 环境（先 source 本站环境）
source env.sh
python3 workflow.py verify --environment

# 先提交覆盖三个难度等级的 3 个反应，共 10 个去重结构
bash submit.sh --batch d2 --pilot

# 先导任务结束后汇总，查看是否有失败或不稳定的 SCF
python3 workflow.py collect

# 提交全部 D2 单点，已通过检查的先导结果会自动跳过
bash submit.sh --batch d2
```

查看提交命令但不入队：在任意提交命令末尾加 `--dry-run`。先导任务用于确认本机 ORCA 版本、MPI 和输入关键词组合；本地没有可用的量化 ORCA，尚未做原生程序试算。

## 已准备的批次

| `--batch` | 目录 | 独立任务数 | 计算内容与用途 |
|---|---|---:|---|
| `d2` | `01_D2_wb97mv_uks/` | 3,475 | ωB97M-V/def2-TZVPD 非限制性单点，自旋混合初猜及稳定性分析；D2(c) 主 DFT 对照 |
| `uhf` | `02_D8_uhf/` | 3,475 | UHF/def2-TZVP 单点及稳定性分析，输出 ⟨S²⟩；D8(c) 廉价诊断 |
| `fod` | `03_D8_fod_tpss/` | 3,475 | TPSS/def2-TZVP、电子温度 5,000 K 的 ORCA FOD；服务器仅有 ORCA 时可用 |
| `force` | `04_D10_force_pilot/` | 150 | 50 个测试反应的原 TS 和正负扰动 TS，ωB97M-V/def2-TZVPD 能量及梯度；D10(a) 力质量预检 |
| `rks` | `05_optional_D2_rks/` | 3,475 | 相同 DFT 泛函/基组的限制性单点，含稳定性分析且不自动跳 UHF；与 `d2` 配对分离"限制解不稳定"与"强关联"。**2026-09-23 起从可选改为必做**，见 `README_CHANGE_2026-09-23.md` |
| `xtb` | `06_optional_D8_xtb_fod/` | 3,475 | GFN2-xTB、5,000 K FOD；对应原方案，需服务器另有 xTB，可选 |

```bash
# 分别提交独立批次
bash submit.sh --batch uhf
bash submit.sh --batch fod
bash submit.sh --batch force

# 或统一提交三个主要批次，合计 10,425 个任务
bash submit.sh --batch all

# 可选控制计算
bash submit.sh --batch rks
bash submit.sh --batch xtb

# 仅重试已有失败记录的任务，保留上次输出
bash submit.sh --batch d2 --retry-failed
```

`all` 包括 `d2,uhf,fod`。FOD-TPSS 与 FOD-xTB 是不同诊断方法，汇总时使用独立列。两者都不能用于替代 D2 的零电子温度能量。50 反应的力预检只提供 DFT 参考梯度，需要之后在相同坐标上运行模型；它不等于 TS 优化、虚频或 IRC 验证已经完成。

## Slurm 资源与续算

默认每个结构一个单节点任务：8 个 MPI ranks、每 rank 1 线程、32 GiB 内存、`%maxcore 3000` MB/rank、24 小时。每个数组最多 500 个任务，**同一次提交**中的数组通过 `afterany` 串联，最多同时运行 8 个结构。分别运行多次 `submit.sh` 会分别获得并发额度；希望总并发仍为 8 时用 `--batch all` 或逗号合并批次。

在 `server.json` 调整资源，脚本会同步改写每次运行副本中的 `%pal` 和 `%maxcore`。原始科学输入不改动。`maxcore × nprocs` 不得超过申请内存的 75%。ORCA 由主程序自行启动 MPI，脚本不在其外层再套 `mpirun` 或 `srun`。

运行文件保存在 `runs/<job_id>/<UTC时间>/`，包括实际输入、XYZ、`job.out`、轨道文件和其他原生输出。失败重试新建时间目录，不覆盖旧输出。任务锁防止同一结构被重复同时计算。服务器强制中断且没有最终状态文件的任务，会在再次提交原批次时补交；`--retry-failed` 只处理已写下失败记录的任务。

每个提交批次在 `submissions/` 保存任务表、资源配置快照和 Slurm job ID；调度器日志在 `logs/`。当前采用共享文件系统上独立任务目录，便于保留失败证据；未自动清理轨道和临时文件，计算后按实际空间占用管理。

## 结果汇总

```bash
python3 workflow.py collect
```

生成文件：

| 文件 | 内容 |
|---|---|
| `results/job_status.csv` | 全部任务状态、能量、⟨S²⟩、FOD、墙钟时间、核数、节点和程序版本 |
| `results/d2_barriers.csv` | 全部 1,192 个反应的正逆向电子能垒、反应能和参考误差；不完整的反应保留空值 |
| `results/rks_barriers.csv` | 可选限制性 DFT 的同类结果 |
| `results/structure_diagnostics.csv` | 映射回 3,945 条结构记录的诊断值，附已有 AIQM1 标准差 |
| `results/completion_summary.json` | 各批次完成、失败、待计算数 |

能垒为 `E_TS − E_R` 和 `E_TS − Σ E_Pk`，从 Hartree 转成 kcal/mol。**不加入 ZPE 或热修正**，与当前 raw electronic barrier target 一致。某个产物未完成时，该反应不输出完整能垒。HF/FOD/DFT 的能量不会混合使用。

ORCA 输出必须同时通过退出码、正常结束、SCF 收敛、有限能量检查；要求稳定性的任务还须在最后一次稳定性分析中得到 stable。FOD 任务必须有有限的 FOD 值；梯度任务还检查 `.engrad`。收集时复核已完成输出和实际输入的 SHA256，改动或丢失的文件不继续作为成功结果使用。

D12 的 DFT 耗时由这些任务直接记录，无需另算同一单点。去重后的实际计算成本与按每个反应独立计算的成本口径不同；做 CC/DFT/模型计时比较时必须统一口径、硬件与程序版本。CC、AIQM1 和模型计时尚不包含在这批 DFT 运行里。

## 与 Xiao Liu 论文设置的关系

Xiao Liu et al. 的 DFT 使用 **Q-Chem 5.4 + def2-TZVP**，四个泛函为 ωB97X-D3、ωB97M-V、MN15、ωB97M(2)，并使用自旋极化初猜和 GDM。ORCA 5.0.4 用于 UHF 稳定性及 UCCSD(T)-F12 计算，κ-OOMP2 与 UCCSD ⟨S²⟩使用 Q-Chem。[原文 Methods](https://pubs.rsc.org/de-at/content/articlepdf/2025/cp/d5cp01181g)

本包的 `d2` 使用 ORCA + **def2-TZVPD**，目的是对照 UMA 的 OMol25 预训练理论水平；采用 `TightSCF`、`DEFGRID3`、`Thresh=1e-12`、`TCut=1e-13` 及 RIJCOSX，与 OMol25 文中给出的主要数值设置对应。ωB97M-V 使用 ORCA 自带 VV10，未额外叠加 D3/D4；非局域项按 ORCA 默认 post-SCF 处理。[OMol25 附录 A](https://arxiv.org/html/2505.08762v1#A1)、[ORCA B97-V 文档](https://www.faccts.de/docs/orca/6.0/manual/contents/detailed/model.html)

这不是 Xiao Liu 原计算的原样复现。廉价 UHF 和 FOD 也不能重建 κ-OOMP2 分级或代替自旋投影 CC 参考。本仓库现存 ORCA 输出显示版本为 6.1.1，亦不能据此倒推其论文用的版本。

几何使用当前 ZIP，未混入 `RDB7_xyz_old.zip` 或 854 个单独重优化的 TS。历史模型运行只留下路径，没有坐标哈希，因此不能仅凭路径证明训练服务器当时的坐标与当前 ZIP 完全相同。做模型误差与 DFT 误差分解前，应在本包 XYZ 上重新推理，或核对训练端坐标哈希。

## 文档与复现

- `CALCULATION_SCOPE.md`：D1–D13 逐项审查、当前补算边界、后续缺失材料。
- `provenance/source_inventory.json`：来源文件哈希、Git 提交、规模统计。
- `provenance/SESSION_REVIEW.md`：Claude 会话中与本任务有关的段落定位。
- `manifests/structure_map.csv`：原物种、反应、片段、去重结构、原始 ZIP 路径与校验和。
- `manifests/force_pilot.csv`：50 个反应、分层属性、扰动幅度和坐标哈希。
- `build_bundle.py`：仅在原仓库中重建输入，不属于服务器运行依赖；存在运行记录时拒绝覆盖重建。

```bash
python3 -m unittest discover -s tests -v
```

包内 Python/Bash 检查与输出解析测试只能证明准备和工作流检查通过；实际 ORCA 输入解析、SCF 收敛和服务器执行结果以先导计算为准。
