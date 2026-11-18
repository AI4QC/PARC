"""Refresh SI DFT panels with frozen admission rules and current F12a PARC."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score,roc_curve
from common import SRC,save,corner_labels

d=pd.read_csv(SRC/'dft_matched_refreshed.csv')
assert len(d)==1171 and d.rxn.is_unique
methods={'RKS':'rks','UKS':'d2','Pretrained UMA':'UMA-pre','PARC':'UMA-FT'}
colors={'RKS':'#4D4D4D','UKS':'#3A8E9C','Pretrained UMA':'#E9A29B','PARC':'#C8372D'}
tiers=['easy','intermediate','difficult'];tc=['#0072B2','#E69F00','#CC79A7']
def errors(frame,method,di,s):
    k=methods[method];return frame[f'{k}_{di}_error' if k in ['rks','d2'] else f'{k}_{s}'].to_numpy()
def bootstrap(frame,values):
    codes,groups=pd.factorize(frame.reactant_key,sort=True);n=np.bincount(codes)
    sums=np.stack([np.bincount(codes,weights=v) for v in values],axis=1)
    rng=np.random.default_rng(20261113);draw=[]
    for _ in range(100):
        ix=rng.integers(0,len(groups),(100,len(groups)))
        draw.append(sums[ix].sum(axis=1)/n[ix].sum(axis=1)[:,None])
    return np.quantile(np.concatenate(draw),[.025,.975],axis=0).T
stats=[];inst=[];conditional=[];rocs=[]
for di,s in [('forward','f'),('backward','b')]:
    for tier,z in [('all',d)]+[(t,d[d['cat_'+s]==t]) for t in tiers]:
        arrays=[np.abs(errors(z,k,di,s)) for k in methods]
        ci=bootstrap(z,arrays) if tier=='all' else np.full((4,2),np.nan)
        for i,(m,v) in enumerate(zip(methods,arrays)):
            stats.append(dict(direction=di,tier=tier,method=m,N=len(z),MAE=v.mean(),CI_low=ci[i,0],CI_high=ci[i,1]))
    for tier in tiers:
        z=d[d['cat_'+s]==tier];unstable=int(z[f'{di}_uses_unstable_rks'].sum())
        inst.append(dict(direction=di,tier=tier,N=len(z),unstable=unstable,percent=100*unstable/len(z)))
    for state in [False,True]:
        z=d[d[f'{di}_uses_unstable_rks']==state]
        for m in ['RKS','UKS']:conditional.append(dict(direction=di,state=state,method=m,N=len(z),MAE=np.abs(errors(z,m,di,s)).mean()))
S=pd.DataFrame(stats);U=pd.DataFrame(inst);V=pd.DataFrame(conditional)
S.to_csv(SRC/'dft_metrics.csv',index=False);U.to_csv(SRC/'dft_instability_counts.csv',index=False);V.to_csv(SRC/'dft_conditional_errors.csv',index=False)
def panel(ax,letter,title):
    ax.set_title(title,loc='left',fontsize=7,pad=9)

fig,axs=plt.subplots(2,2,figsize=(7,5.8),layout='constrained')
ax=axs[0,0];xx=np.arange(2);width=.19
for k,m in enumerate(methods):
    z=S[(S.tier=='all')&(S.method==m)].set_index('direction').loc[['forward','backward']]
    ax.bar(xx+(k-1.5)*width,z.MAE,width,color=colors[m],label=m,yerr=[z.MAE-z.CI_low,z.CI_high-z.MAE],capsize=2,error_kw={'lw':.6})
ax.set_xticks(xx,['Forward','Backward']);ax.set_ylabel('Barrier MAE (kcal mol$^{-1}$)');ax.set_ylim(0,3.25)
ax.legend(frameon=False,ncol=2,loc='upper right',fontsize=6);panel(ax,'a','Matched comparison (n = 1,171)')
ax=axs[0,1]
for k,di in enumerate(['forward','backward']):
    z=U[U.direction==di];xs=np.arange(3)+(k-.5)*.36
    ax.bar(xs,z.percent,.36,color=['#3A8E9C','#B1CFD4'][k],label=di.title())
    for x,r in zip(xs,z.itertuples()):ax.text(x,r.percent+2,f'{r.unstable}/{r.N}',ha='center',fontsize=6)
ax.set_xticks(np.arange(3),['Easy','Interm.','Difficult']);ax.set_ylim(0,108);ax.set_ylabel('Barriers with unstable RKS (%)')
ax.legend(loc='upper left',fontsize=6);panel(ax,'b','RKS instability by reliability tier')
ax=axs[1,0];comb=[('forward',False),('backward',False),('forward',True),('backward',True)]
for k,m in enumerate(['RKS','UKS']):
    ys=[V[(V.direction==di)&(V.state==st)&(V.method==m)].MAE.iloc[0] for di,st in comb]
    ax.bar(np.arange(4)+(k-.5)*.35,ys,.35,color=colors[m],label=m)
    for x,y in zip(np.arange(4)+(k-.5)*.35,ys):ax.text(x,y+.12,f'{y:.2f}',ha='center',fontsize=6)
ns=[int(V[(V.direction==di)&(V.state==st)].N.iloc[0]) for di,st in comb]
ax.set_xticks(np.arange(4),[f'{di[0].upper()} / {"unstable" if st else "stable"}\nn = {n}' for (di,st),n in zip(comb,ns)])
ax.set_ylabel('Barrier MAE (kcal mol$^{-1}$)');ax.set_ylim(0,10.2);ax.legend(loc='upper left',fontsize=6);panel(ax,'c','Paired RKS / UKS comparison')
ax=axs[1,1]
for t,c in zip(tiers,tc):
    z=d[d.cat_f==t];ax.scatter(z.spin_shift_f,z.delta_f,s=8,alpha=.55,color=c,label=t.title(),edgecolors='none',rasterized=True)
ax.axhline(0,color='.8',lw=.6);ax.axvline(0,color='.8',lw=.6)
ax.set_xlabel(r'$B_{\rm RKS}-B_{\rm UKS}$ (kcal mol$^{-1}$)');ax.set_ylabel(r'$\Delta=B_{\rm pre}-B_{\rm PARC}$ (kcal mol$^{-1}$)')
rho=spearmanr(d.spin_shift_f,d.delta_f).statistic
ax.text(.96,.96,fr'Spearman $\rho$ = {rho:.2f}',transform=ax.transAxes,ha='right',va='top',fontsize=6)
ax.legend(loc='lower right',fontsize=6);panel(ax,'d','Model gap and spin-relaxation shift');corner_labels(fig,axs.flat,'abcd');save(fig,'FigS6')

fig,axs=plt.subplots(2,2,figsize=(7,5.7),layout='constrained')
for a,(di,s) in enumerate([('forward','f'),('backward','b')]):
    ax=axs[0,a]
    for k,m in enumerate(methods):
        ys=[S[(S.direction==di)&(S.tier==t)&(S.method==m)].MAE.iloc[0] for t in tiers]
        ax.bar(np.arange(3)+(k-1.5)*.19,ys,.19,label=m,color=colors[m])
    ax.set_xticks(np.arange(3),['Easy','Intermediate','Difficult']);ax.set_ylabel('Barrier MAE (kcal mol$^{-1}$)');ax.set_ylim(0,10.5)
    ax.legend(ncol=2,loc='upper left',fontsize=6);panel(ax,'ab'[a],di.title()+' errors by reliability tier')
    ax=axs[1,a];y=d['cat_'+s].eq('difficult')
    scores=[('Model gap',d['delta_'+s],'#C8372D'),('UHF spin',d['uhf_s2_'+s],'#8E7CB0'),('FOD / electron',d['nfod_per_e_'+s],'#3A8E9C'),('RKS instability',d[f'{di}_uses_unstable_rks'].astype(int),'#4D4D4D')]
    for name,v,c in scores:
        fpr,tpr,_=roc_curve(y,v);auc=roc_auc_score(y,v)
        ax.plot(fpr,tpr,color=c,lw=1.1,label=f'{name} ({auc:.3f})')
        rocs.append(pd.DataFrame(dict(direction=di,score=name,fpr=fpr,tpr=tpr,auc=auc)))
        if name=='RKS instability':ax.scatter(fpr[1:-1],tpr[1:-1],color=c,s=12,zorder=4)
    ax.plot([0,1],[0,1],ls='--',lw=.7,color='.7');ax.set(xlim=(0,1),ylim=(0,1.02),xlabel='False-positive rate',ylabel='True-positive rate')
    ax.legend(loc='lower right',fontsize=6);panel(ax,'cd'[a],di.title()+' difficult-tier discrimination')
pd.concat(rocs).to_csv(SRC/'dft_roc.csv',index=False);corner_labels(fig,[axs[0,0],axs[0,1],axs[1,0],axs[1,1]],'abcd');save(fig,'FigS7')
