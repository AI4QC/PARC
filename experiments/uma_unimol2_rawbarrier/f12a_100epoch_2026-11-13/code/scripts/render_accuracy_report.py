"""Render a source-linked, descriptive report from verified evaluation tables."""
from pathlib import Path
import hashlib
import json
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'analysis/accuracy_20261111_baseline10'


def table(columns, rows):
    return '\n'.join(['| '+' | '.join(columns)+' |','| '+' | '.join(['---']*len(columns))+' |']+['| '+' | '.join(map(str,row))+' |' for row in rows])


def main():
    m=pd.read_csv(OUT/'all_metrics.csv'); b=pd.read_csv(OUT/'checkpoint_comparison.csv');boot=pd.read_csv(OUT/'paired_cluster_bootstrap.csv')
    runs=['random']+[f'fold{i}' for i in range(1,6)]
    def row(run,split,model,ref,direction):
        return m[(m.run==run)&(m.split==split)&(m.model==model)&(m.reference==ref)&(m.direction==direction)].iloc[0]
    out=['**PARC F12a 重训：10 epochs 精度核查与历史模型对比**','统计日期：2026-11-11；本报告只评价固定的第 10 epoch EMA 权重。后续续训权重未混入结果。',
    '**结论：现有结果合理，整体 MAE 和测试集 RMSE 优于历史模型；还不能称为所有指标全面改善，也不能据此证明已经收敛。** 随机验证/测试误差相近，反应物分组五折的误差略高，符合较严格泛化任务的表现。六个模型前 10 epochs 中按验证总能量 MAE 选出的最佳 checkpoint 都在第 10 epoch。',
    '比较分三种口径：旧模型/F12b 是历史原始报告；旧模型/F12a 是固定旧预测换成 F12a 参考值重新评分；新模型/F12a 是本次真正以 F12a 标签重训的结果。下文“旧→新”默认同一反应、同一 F12a 参考值。能量差单位均为 kcal/mol。',
    '**验证集 MAE：每一折分别比较，五折验证集不能合并当作独立测试集。**']
    rows=[]
    for run in runs:
        f=lambda model,ref,d: row(run,'val',model,ref,d).MAE
        rows.append([run,int(row(run,'val','old','F12a','forward').N),f"{f('old','F12b','forward'):.4f} / {f('old','F12b','backward'):.4f}",f"{f('old','F12a','forward'):.4f} / {f('old','F12a','backward'):.4f}",f"{f('new10','F12a','forward'):.4f} / {f('new10','F12a','backward'):.4f}",10])
    out.append(table(['模型','验证反应数','旧原始 F12b 正/反','旧重评分 F12a 正/反','新 F12a 正/反','新最佳能量 epoch'],rows))
    out += ['五折验证 MAE 的折间均值±样本标准差：正向旧 0.9416±0.0279 → 新 0.8894±0.0333；反向旧 0.9729±0.0401 → 新 0.9142±0.0228。该标准差描述折间变化，不是重复随机种子训练的不确定性。',
    '**验证集其他指标，同一 F12a 口径：**']
    rows=[]
    for run in runs:
        for d in ['forward','backward']:
            old=row(run,'val','old','F12a',d);new=row(run,'val','new10','F12a',d)
            rows.append([run,d,f'{old.RMSE:.4f} → {new.RMSE:.4f}',f'{old.R2:.6f} → {new.R2:.6f}',f'{old.Bias:+.4f} → {new.Bias:+.4f}',f'{old.P95AE:.4f} → {new.P95AE:.4f}'])
    out.append(table(['模型','方向','RMSE 旧→新','R² 旧→新','Bias 旧→新','P95 绝对误差 旧→新'],rows))
    out += ['Fold 2 正向验证 MAE 仅下降约 0.0025，RMSE 从 1.4647 增至 1.4775，R² 略降；因此该折不能描述为全面改善。Bias 定义为预测−参考，负值表示低估势垒。',
    '**固定测试集结果：** 随机测试 1,192 个反应；五折 OOF 11,916 个反应，每个反应恰好一次处于相应模型的外层测试集，覆盖 1,155 个反应物几何组。']
    rows=[]
    for run in ['random','cv5_oof']:
        for d in ['forward','backward']:
            orig=row(run,'test','old','F12b',d);old=row(run,'test','old','F12a',d);new=row(run,'test','new10','F12a',d)
            rows.append([run,d,f'{orig.MAE:.4f}',f'{old.MAE:.4f} → {new.MAE:.4f}',f'{100*(1-new.MAE/old.MAE):.2f}%',f'{old.RMSE:.4f} → {new.RMSE:.4f}',f'{old.Bias:+.4f} → {new.Bias:+.4f}',f'{old.R2:.6f} → {new.R2:.6f}'])
    out.append(table(['集合','方向','旧 F12b MAE','同 F12a MAE 旧→新','MAE 降幅','RMSE 旧→新','Bias 旧→新','R² 旧→新'],rows))
    out += ['需要保留的限制：随机测试正向 Bias 从 +0.0500 变为 −0.1338，五折正向从 −0.1195 变为 −0.1668，系统性低估有所增加。整体 MAE 下降并不意味着偏差也改善。五折新模型约 68.9%/68.6% 的正向/反向预测误差不超过 1 kcal/mol，P95 误差为 2.73/2.79，最大为 15.15/15.44；平均 MAE 低于 1 不代表每个反应都达到这一阈值。所有预测误差均保留，没有根据误差大小事后删除异常值。',
    '**配对统计：** 以反应物几何组为重采样单位，10,000 次 bootstrap，固定随机种子 20261111。区间针对这次已训练模型的配对误差，未覆盖重新训练或不同随机种子的变动。']
    rows=[]
    for r in boot.itertuples():
        rows.append([r.dataset,r.direction,r.n_groups,f'{r.delta_mae:+.4f}',f'[{r.delta_ci95_low:+.4f}, {r.delta_ci95_high:+.4f}]'])
    out.append(table(['集合','方向','几何组数','ΔMAE 新−旧','95% 配对组 bootstrap CI'],rows))
    out += ['随机测试和五折 OOF 的两个方向，ΔMAE 区间均低于零，支持本次固定模型的平均误差确有下降。不能将下降全部归因于 F12a 标签本身：本次环境为 fairchem-core 2.10.0，历史代码版本与数据库顺序不能保证完全相同，未完成只改变标签的严格消融重训。',
    '**最佳 checkpoint 与收敛判断：**']
    rows=[]
    for r in b.itertuples():
        rows.append([r.run,r.best_energy_epoch,r.best_energy_step,f'{r.previous_epoch_energy_mae_ev:.8f}',f'{r.best_validation_energy_mae_ev:.8f}',f'{100*(1-r.best_validation_energy_mae_ev/r.previous_epoch_energy_mae_ev):.2f}%', '10 epochs FINAL；最佳 epoch 未知'])
    out.append(table(['模型','新最佳 epoch','step','第9 epoch能量 MAE/eV','第10 epoch能量 MAE/eV','9→10降幅','历史 checkpoint 证据'],rows))
    out += ['“最佳”依据是训练日志中的逐结构总能量验证 MAE，不是反应势垒 MAE。本次只对第 10 epoch 完整计算了势垒，因此无法确定 1–10 epochs 中哪一轮势垒最优。第 9→10 epoch 的能量误差仍下降约 0.50%–1.10%，改善已放缓，但没有证据支持连续 20 epochs 无改善或已经过拟合。',
    '历史归档有最终模型预测及 10 epochs 配置，缺少可核验的完整逐 epoch 验证曲线，不能填写旧最佳 epoch。额外检查的 reaction-aware step17000 归档中所有正向预测为零、反向接近零；其原因未核实，不能拿这一文件重建有效的势垒学习曲线。本次比较使用历史稿件和仓库汇总所依据的 FINAL 与完整五折 OOF 预测。',
    '历史逐结构能量预测与完整验证日志也未归档，因此旧、新“全体逐结构能量 MAE”无法严格逐项重算对比。可重建的 R、TS、产品碎片总和能量误差放在 component_energy_mae.csv，产品总和误差不能当成单个碎片误差。所有可取得的势垒指标都已按旧 F12b、旧重评分 F12a、新 F12a 三种口径列入 all_metrics.csv。',
    '**计算与核验：** 原始训练划分保持不变；几何与 F12a 标签来自冻结 manifest。每批验证数据库显式 Subset 索引与 manifest 能量标签逐一匹配；R/TS 各一个，P 按碎片求和。随机与五折对应的旧、新反应 ID 完全一致；没有通过测试集选 checkpoint。六个模型独立推理复现官方验证总能量 MAE，最大差 2.21×10⁻⁸ eV。推理采用 EMA、charge=0、spin=0，与历史训练 transform 保持一致。',
    '数据固定包含 39,511 个结构、11,916 个完整反应。原始 11,926 反应中 10 个不完整反应沿用已有排除表：145、1632、6781、7290、9062、9211、9220、9877、10561、10784。本次没有新增排除。预训练 UMA、数据划分、种子及主要超参数与历史设定对齐；历史 normalizer 索引约定仍保留，不能把本次称为超参数修正实验。',
    '截至 2026-11-11 07:46 UTC，六个 20-epoch 续训进程仍在运行，约到第 11.26–11.52 epoch。本次没有暂停或修改训练任务，尚未设置 100 epochs 或早停。若后续延长，建议逐 epoch 统计验证集正/反向 MAE，并以二者均值保存最佳 checkpoint、记录连续 20 epochs 无有效改善的计数；测试集只用于固定里程碑评估。',
    '**可复现文件：**',
    '- [全部误差指标](all_metrics.csv)：MAE、RMSE、R²、Bias、MedianAE、P90AE、P95AE、MaxAE、误差≤1比例，覆盖每折验证/测试与 OOF。',
    '- [逐 checkpoint 记录](checkpoint_comparison.csv) 与 [训练验证日志](training10_validation_history.json)。',
    '- [配对 bootstrap](paired_cluster_bootstrap.csv)、[五折均值与标准差](fold_mean_std.csv)、[OOF逐反应配对结果](paired_cv5_oof.csv)。',
    '- [对比图 PNG](accuracy_comparison.png) / [PDF](accuracy_comparison.pdf)，[前10 epochs 验证曲线](validation_history.png)。',
    '- random/、fold1/–fold5/ 内保留逐结构预测、势垒、COMPLETE.json 与推理日志；推理日志中的首次随机模型索引断言失败已修复，最终完成标记及官方误差复现通过。',
    '- historical/manifest.json 固定历史源码版本 `2aa01d212e019e7ed576860615c221069e5ab7ce` 与 SHA256；全部本地分析文件的校验和见 SHA256SUMS。',
    '- 脚本位于 ../../scripts/evaluate_baseline10.py、../../scripts/compare_accuracy10.py、../../scripts/render_accuracy_report.py。',
    '本报告及新增图表仅存于独立分析目录；未修改 Overleaf 或 GitHub。']
    (OUT/'REPORT_zh.md').write_text('\n\n'.join(out)+'\n')
    files=[p for p in OUT.rglob('*') if p.is_file() and p.name not in ['SHA256SUMS','evaluation_tables.tar.gz']]
    (OUT/'SHA256SUMS').write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+str(p.relative_to(OUT))+'\n' for p in sorted(files)))
    print('Wrote',OUT/'REPORT_zh.md')


if __name__=='__main__':main()
