"""Measured validation trajectories and grouped five-fold comparison for SI."""
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from common import BASE, SRC, C, save, corner_labels

B=pd.read_csv(SRC/'parc_barrier_validation.csv')
E=pd.read_csv(SRC/'parc_energy_validation.csv')
U=pd.read_csv(SRC/'unimol_validation.csv')
best=pd.read_csv(SRC/'best_epochs.csv').set_index('run')
runs=['random']+[f'fold{i}' for i in range(1,6)]
colors=['#C8372D','#0072B2','#E69F00','#009E73','#CC79A7','#5B5B5B']
labels=['Random split']+[f'Fold {i}' for i in range(1,6)]

fig,axes=plt.subplots(2,2,figsize=(7,5.5))
fig.subplots_adjust(left=.09,right=.98,bottom=.10,top=.89,wspace=.30,hspace=.45)
for ax,letter,title in zip(axes.flat,'abcd',['PARC: validation total energy','PARC: random-split validation barriers','PARC: grouped-fold validation barriers','Uni-Mol2: validation forward barriers']):
    ax.set_title(title,loc='left',fontsize=7,pad=9)
    ax.set_xlabel('Epoch');ax.set_xlim(0,102);ax.set_xticks([0,20,40,60,80,100])
for run,col,label in zip(runs,colors,labels):
    q=E[E.run==run]
    axes[0,0].plot(q.epoch,q.energy_mae_ev,color=col,lw=1.2 if run=='random' else .8,label=label)
axes[0,0].set_yscale('log');axes[0,0].set_ylabel('Total-energy MAE (eV / structure)')
axes[0,0].set_ylim(.008,100)
axes[0,0].text(.97,.93,'Full trajectory; logarithmic axis',ha='right',va='top',transform=axes[0,0].transAxes,fontsize=6)
q=B[B.run=='random'];logged=q[q.epoch>10]
for field,ls,col in [('forward','-',C['UMA-FT']),('backward','--','#536F8C')]:
    ax=axes[0,1];ax.plot(logged.epoch,logged[field],color=col,ls=ls,lw=1.2,label=field.title())
    first=q[q.epoch==10];ax.scatter(first.epoch,first[field],s=18,color=col)
    mark=q[q.epoch==best.loc['random','PARC_best_epoch']]
    ax.scatter(mark.epoch,mark[field],s=43,marker='*',color=col,zorder=6)
ax.set_ylim(.55,.85);ax.set_xlim(7,103);ax.set_xticks([10,40,70,100])
ax.set_ylabel('Barrier MAE (kcal mol$^{-1}$)');ax.legend(loc='upper right',fontsize=6)
ax.text(.04,.05,'Best mean F/B: epoch 100\n0.584 / 0.609 kcal mol$^{-1}$',transform=ax.transAxes,fontsize=6)
ax=axes[1,0]
for run,col in zip(runs[1:],colors[1:]):
    q=B[B.run==run];logged=q[q.epoch>10]
    ax.plot(logged.epoch,logged['mean'],color=col,lw=.9)
    first=q[q.epoch==10];ax.scatter(first.epoch,first['mean'],color=col,s=16)
    mark=q[q.epoch==best.loc[run,'PARC_best_epoch']];ax.scatter(mark.epoch,mark['mean'],s=44,marker='*',color=col,zorder=6)
ax.set_xlim(7,103);ax.set_xticks([10,40,70,100]);ax.set_ylabel('Mean forward/backward MAE (kcal mol$^{-1}$)')
ax.text(.04,.05,'Best epochs: 99 / 100 / 100 / 100 / 100',transform=ax.transAxes,fontsize=6)
ax=axes[1,1]
for run,col in zip(runs,colors):
    q=U[U.run==run];ax.plot(q.epoch,q.forward,color=col,lw=1.1 if run=='random' else .8)
    mark=q[q.epoch==best.loc[run,'UniMol2_best_epoch']];ax.scatter(mark.epoch,mark.forward,s=44,marker='*',color=col,zorder=6)
ax.set_ylabel('Forward MAE (kcal mol$^{-1}$)');ax.set_ylim(4.5, max(U.forward)*1.04)
handles=[plt.Line2D([],[],color=c,label=l) for c,l in zip(colors,labels)]
fig.legend(handles=handles,loc='upper center',ncol=6,bbox_to_anchor=(.52,.99),fontsize=6.4,columnspacing=1.15)
fig.text(.5,.015,'Stars: validation-selected checkpoints. All runs reached epoch 100; patience 20 did not trigger early stopping.',ha='center',fontsize=6)
corner_labels(fig,axes.flat,'abcd')
save(fig,'FigS3')

# OOF and random-split scores are distinct; all historical predictions are rescored
# against the same F12a labels. Individual fold points are not standard errors.
M=pd.read_csv(BASE/'inputs/final/metrics.csv')
Q=M[(M.tier=='all') & M.model.isin(['PARC_F12a','PARC_F12b_rescored','UniMol2_F12a'])].copy()
Q.to_csv(SRC/'cv5_comparison.csv',index=False)
fig,axes=plt.subplots(1,3,figsize=(7,2.9))
fig.subplots_adjust(left=.075,right=.99,bottom=.23,top=.82,wspace=.38)
for ax,di,letter in zip(axes[:2],['forward','backward'],'ab'):
    for model,col,label,marker in [('PARC_F12b_rescored','#9C7B78','Historical PARC','s'),('PARC_F12a',C['UMA-FT'],'F12a PARC','o')]:
        z=Q[(Q.direction==di)&(Q.model==model)].set_index('cohort').loc[[f'fold{i}_test' for i in range(1,6)]]
        ax.plot(range(1,6),z.MAE,color=col,marker=marker,ms=3,lw=.9,label=label)
    ax.set(xticks=range(1,6),xlabel='Held-out reactant fold',ylabel='MAE (kcal mol$^{-1}$)',ylim=(.5,1.2))
    ax.set_title(di.title()+' barrier',loc='left',fontsize=7,pad=9)

ax=axes[2]
for i,(model,col,label) in enumerate([('PARC_F12b_rescored','#9C7B78','Historical PARC'),('PARC_F12a',C['UMA-FT'],'F12a PARC'),('UniMol2_F12a',C['UniMol2'],'F12a Uni-Mol2')]):
    z=Q[(Q.direction=='forward')&(Q.model==model)].set_index('cohort').loc[['random_test','cv5_oof']]
    x=np.arange(2)+(i-1)*.25
    ax.bar(x,z.MAE,.23,color=col,label=label)
    for xx,v in zip(x,z.MAE):ax.text(xx,v*1.07,f'{v:.2f}',ha='center',fontsize=6)
ax.set_yscale('log');ax.set_ylim(.45,9);ax.set_yticks([.5,1,2,5]);ax.set_yticklabels(['0.5','1','2','5'])
ax.set_xticks([0,1],['Random test\nn = 1,192','Grouped OOF\nn = 11,916'])
ax.set_ylabel('Forward MAE (kcal mol$^{-1}$)');ax.set_title('Separate evaluation cohorts',loc='left',fontsize=7,pad=9)
handles,labels=ax.get_legend_handles_labels();fig.legend(handles,labels,loc='upper center',ncol=3,fontsize=6.5)
fig.text(.5,.015,'Every error uses F12a references. OOF: each reaction predicted by its held-out-fold model.',ha='center',fontsize=6)
corner_labels(fig,axes,'abc')
save(fig,'FigS2')
