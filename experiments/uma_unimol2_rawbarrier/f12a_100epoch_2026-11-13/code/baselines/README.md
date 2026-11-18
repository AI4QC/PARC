# F12a 基线训练与自动接续

本地：`<WORKDIR>/parc_f12a_20261110/baselines`

服务器：`<EXPERIMENT_ROOT>/baselines`

## 启动条件

用户最终指令：**当前六个 PARC 100-epoch 任务全部结束后，再做所有后续
推理、评估和新训练**。达到 100 epochs 或按已批准的 20-epoch patience
早停均算正常结束。准备环境、输入数据和 CPU 单元测试不执行科研推理。

`supervise.py` 同时检查：六个原进程不再运行、当前阶段退出码为 0、
`FINISHED.json`、`COMPLETION_REASON.json`、早停标记（如适用）、验证势垒
最佳 checkpoint 的 `COMPLETE/.metadata/state.json`。进程异常退出不放行。
各 GPU 继续使用原项目 `records/gpuN.lock`，防止重叠占卡。

## 自动任务

1. 门控放行后，运行 Uni-Mol2 的小规模 GPU 训练和 checkpoint 读写检查，以及固定预测
   的 F12a 重评分。小规模检查不计入科研结果。
2. 六张卡分别评估 random/fold1–5 的 **验证势垒最佳 PARC EMA** 权重。
3. GPU 0 额外完成完整数据集的固定预训练 UMA 推理；其余卡可先进入下一步。
4. 每张卡训练相应划分的 Uni-Mol2 84M，再评估验证集选出的最佳 checkpoint。
5. 汇总所有对照、五折 OOF、分折均值/标准差、反应能、路径排序、top-1、
   难度分组（原随机测试集）、反应物簇 bootstrap、对比表及 PNG/PDF 图。

固定对照包括：历史 PARC、预训练 UMA、首次微调、历史 Uni-Mol2、AIQM1、
GFN2-xTB、ODM2、ANI-1ccx、同几何 ωB97M-V/def2-TZVPD。
历史结果一律恢复预测值后再对 F12a 评分；不把旧 error 列当作预测。
所有匹配都用 reaction ID，禁止把 Uni-Mol2 的行号当作其他表的行号。

## Uni-Mol2 协议与续算

已按用户指定的 [2026-09-11 实验档案](https://github.com/AI4QC/PARC/tree/paper-cleanup/experiments/uma_unimol2_rawbarrier/unimol2_rdb7_de0_2026-09-11)
核对模型来源。该目录记录的是 **RDB7 dE0 微调实验**：第 40 epoch 的
`checkpoint_best.pt` 是微调后权重。此次六个新训练任务统一从微调前的
**官方 Uni-Mol2-84M 预训练权重**（历史文件名 `checkpoint_84m.pt`）开始。
架构及 Uni-Mol/Uni-Core 两个 upstream commit 与档案一致。

档案没有原始预训练文件的校验和，不能声称现用文件与当时文件逐字节相同；
现用文件已按官方公开 SHA256 验证。档案记录的微调后 checkpoint 哈希
`f6a533902b27f29805c8faa80c2c1ffb191c70ab0fef1c2585a31e3b99c068dc`
禁止用于新训练初始化。来源、代码版本和两类权重角色记录在
`records/model_initialization.json`，训练入口和每个配置都会验证并保存这些信息。

本次仍采用与 PARC 一致的 **F12a 电子势垒标签和划分**；旧 dE0 结果不混入
当前对比。此前表格中的 6.49 来自另一套后续 raw-barrier 实验，输出名称已明确为
`UniMol2_rawbarrier_F12b_archived`，不再笼统称为旧 Uni-Mol2。

- 官方 84M 初始化权重，SHA256：
  `5b9241630f1cf0b173fb06d1e76096e5daf5f91c3e51b066ba69524dafe60e35`。
- 使用当前 PARC 的 F12a TS 坐标、同一随机划分和五折划分；移除 H、中心化，
  `drop_feat_prob=1`、无 2D 坐标。官方 dropped-graph 特征与简化构造有逐张量测试。
- 只预测电子正向势垒 `E_TS-E_R`，单位 kcal/mol；每折仅用训练集拟合均值/标准差。
- 官方 Uni-Mol2 模型和特征代码，原生 PyTorch 训练循环。smooth-L1 归一化目标，
  Adam 1e-4，betas=(0.9,0.99)，eps=1e-6，clip=1，batch=16×累积2，seed=0。
- 上限 **100 epochs**，6% warm-up 后线性衰减到 1e-6；验证 forward MAE
  连续 20 epochs 无超过 0.001 kcal/mol 的改善早停。最低误差仍单独保存。
- FP32 主权重和 AMP FP16；完整保存 optimizer、scaler、RNG、epoch/step、
  early-stop 状态、数据和配置指纹。每 epoch 原子写入，最多重做一轮。
- AMP 梯度溢出时先由 GradScaler 跳过该次更新并降低缩放，再恢复批次 RNG，
  重算同一批输入；不跳过训练样本、不推进学习率步数。最多连续回退 9 次，
  非有限 loss 或持续非有限梯度仍停止。溢出事件、缩放值及累计次数写入日志和 checkpoint。
- 自动恢复 `last.json`；保留最新、最佳和第 40 epoch checkpoint（若达到）。
  测试集从不用于训练、选 checkpoint 或早停。
- 历史 Uni-Mol2 只训 40 epochs；新 100-epoch 协议和原生 AMP 并非历史运行
  的逐位复现，最终报告需同时披露标签、训练预算和实现差异。

## 评估边界

- 随机测试 1,192、matched DFT 1,171、五折 OOF 11,916，单独报告。
- 验证与测试分开；每个完整对照都使用该 cohort 全部 reaction IDs。
- 不存在的模型/cohort 组合写入 `coverage.json`，不静默缩小样本量。
- Uni-Mol2 无反向势垒和反应能预测，不补造对应指标。
- 预训练 UMA 使用官方分子接口 charge=0、spin=1（多重度）；全量复现结果存于
  `evaluation/uma_pretrained_spin1`，统一汇总存于 `evaluation/final_verified`。
  PARC 保持训练时使用的 spin=0 条件输入，不能把该输入约定套用于未微调的预训练模型。
  `evaluation/uma_pretrained` 的 spin=0 结果仅保留作排查存档，不作为论文基线。
- DFT 数值异常排除集沿用稿件；不根据本次模型预测误差追加删除样本。
- 路径选择以相同反应物几何哈希分组。参考能垒并列不计排名，预测并列计错误。
- 生成分析表和图，不修改 Overleaf 或 GitHub。

## 查看与恢复

```bash
cd <EXPERIMENT_ROOT>/baselines
../env/bin/python supervise.py --status
systemctl --user status parc-baselines-after100.service
tail -f logs/supervisor.log
cat records/queue_state.json
```

任务失败自动重试最多 3 次，已有完整 checkpoint 会恢复。失败不会被记成完成，
依赖任务保持等待，独立任务可以继续。修复原因后，将对应 task 的 attempts 归零、
status 改为 pending，再重启服务；不要删除科研 checkpoint。

输出：`evaluation/final/REPORT.md`、`metrics.csv`、`selectivity.csv`、
`paired_cluster_bootstrap.csv`、`fold_mean_std.csv`、`selected_checkpoints.json`、
`predictions.csv`、`comparison.png/pdf`、`COMPLETE.json`。

## 实现和验证

`prepare.py`：数据哈希、结构角色、分组隔离、OOF 覆盖、train-only normalizer。
`unimol.py`：训练、恢复、预测和 CPU 权重兼容检查。
`evaluate_parc.py`：复用已经验证的 PARC 推理路径，核对最佳验证指标复现。
`evaluate_pretrained.py`：固定 UMA 全量推理，逐结构持久化，可恢复。
`score.py`：统一统计；`supervise.py`：严格等待及持久化任务依赖。

```bash
CUDA_VISIBLE_DEVICES='' env/bin/python -m unittest discover -s tests -v
CUDA_VISIBLE_DEVICES='' env/bin/python unimol.py preflight --device cpu
```

GPU 测试放在门控之后；当前准备阶段不声称已通过真实 GPU 新训练测试。
来源记录在 `records/vendor.json`、`input_sources.json`、`environment.lock.txt`。
官方代码与模型来源：
[Uni-Mol2](https://github.com/deepmodeling/Uni-Mol/tree/main/unimol2)，
[84M checkpoint](https://huggingface.co/dptech/Uni-Mol2/blob/main/modelzoo/84M/checkpoint.pt)。
