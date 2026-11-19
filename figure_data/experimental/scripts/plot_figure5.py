"""Publication Figure 5. Read prepared CSV only; no scientific recalculation."""
from pathlib import Path
import sys,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent/'style'))
import paper_style as ps
B=Path(__file__).resolve().parents[1];D=B/'data';O=B/'figures';O.mkdir(exist_ok=True)
ps.apply_style(strict=True)
plt.rcParams.update({'font.size':8.5,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':8,'axes.linewidth':.7})
BLUE='#0072B2';GRAY='#9A9A9A';DARK='#555555';GREEN='#009E73'
ORDER=['B3LYP','BVP86','wB97XD','wB97XD3','PARC']
NAME=dict(zip(ORDER,['B3LYP','BVP86','ωB97X-D','ωB97X-D3','PARC']))
PANEL=ORDER
# One colour and marker per method in every panel; panel a is the key.
STYLE={'B3LYP':(GRAY,'o'),'BVP86':('#E69F00','v'),'wB97XD':('#D55E00','D'),'wB97XD3':('#CC79A7','P'),'PARC':(BLUE,'s')}
fig=ps.new_figure(18.3,16.9)
a=ps.add_axes_cm(fig,2.2,.65,6.0,4.8)
b=ps.add_axes_cm(fig,10.9,.65,6.6,4.8)
c=ps.add_axes_cm(fig,.8,7.0,16.7,2.7);c.axis('off')
d=ps.add_axes_cm(fig,2.2,10.5,6.0,4.7)
e=ps.add_axes_cm(fig,10.9,10.5,6.6,4.7)
# a. All tested DFT protocols, identical 65-condition cohort.
t=pd.read_csv(D/'fig5a.csv').set_index('method').loc[ORDER]
for i,r in enumerate(t.itertuples()):
 a.barh(i,r.reaction_balanced_MAE_kcal,height=.58,color=STYLE[r.Index][0])
 a.text(r.reaction_balanced_MAE_kcal+.10,i,f'{r.reaction_balanced_MAE_kcal:.2f}',va='center',fontsize=8)
a.set_yticks(range(len(t)),t.label);a.invert_yaxis();a.set_xlim(0,5.2);a.set_xticks([0,1,2,3,4,5]);a.set_xlabel('Reaction-balanced MAE (kcal/mol)')
# b. Individual reactions, retain R13 worsening.
t=pd.read_csv(D/'fig5b.csv')
for meth in PANEL:
 q=t[t.method==meth].set_index('reaction').loc[[8,9,10,13]];color,marker=STYLE[meth];top=meth=='PARC'
 b.plot(range(4),q.MAE_kcal,marker=marker,color=color,lw=1.3 if top else .8,ms=4.6 if top else 4.0,zorder=4 if top else 2,label=NAME[meth])
b.set_xticks(range(4),['R8\n(n = 38)','R9\n(n = 5)','R10\n(n = 3)','R13\n(n = 19)']);b.set_ylim(0,11.5);b.set_yticks([0,2,4,6,8,10]);b.set_ylabel('MAE (kcal/mol)');b.legend(loc='upper left',frameon=False,ncol=3,handlelength=1.5,labelspacing=.25,columnspacing=.9,handletextpad=.4,fontsize=9)  # column-major: 2+2+1
# c. Molecular scheme from the supplied product stereochemistry.
at=pd.read_csv(D/'fig5c_atoms.csv');bo=pd.read_csv(D/'fig5c_bonds.csv')
c.set_xlim(0,16.7);c.set_ylim(0,2.7)
def molecule(name,cx,cy,scale=.30):
 aa=at[at.molecule==name].set_index('index');bb=bo[bo.molecule==name];xy=aa[['x','y']].to_numpy();xy-=.5*(xy.max(axis=0)+xy.min(axis=0));xy*=scale;xy+=np.array([cx,cy]);pos=dict(zip(aa.index,xy))
 for r in bb.itertuples():
  p=pos[r.i].copy();q=pos[r.j].copy();v=q-p;unit=v/np.linalg.norm(v)
  if aa.loc[r.i,'symbol']!='C':p+=.23*unit
  if aa.loc[r.j,'symbol']!='C':q-=.23*unit
  v=q-p;perp=np.array([-v[1],v[0]])/np.linalg.norm(v)
  if r.direction=='BEGINWEDGE':c.add_patch(Polygon([p,q+.07*perp,q-.07*perp],closed=True,color=DARK))
  elif r.direction=='BEGINDASH':
   for frac in [.15,.3,.45,.6,.75,.9]:
    mid=p+frac*v;w=.07*frac;c.plot([mid[0]-w*perp[0],mid[0]+w*perp[0]],[mid[1]-w*perp[1],mid[1]+w*perp[1]],color=DARK,lw=.7)
  else:
   shifts=[0.] if r.order==1 else [-.045,.045]
   for shift in shifts:
    pp=p+shift*perp;qq=q+shift*perp;c.plot([pp[0],qq[0]],[pp[1],qq[1]],color=DARK,lw=1.0,solid_capstyle='round')
 for i,r in aa.iterrows():
  if r.symbol!='C':c.text(*pos[i],r.symbol,ha='center',va='center',fontsize=8,color='#CC4C4C')
molecule('cpd',1.4,1.55,.33);molecule('mvk',4.0,1.55,.33)
c.text(2.75,1.55,'+',ha='center',va='center',fontsize=11)
c.text(1.4,.25,'Cyclopentadiene',ha='center',fontsize=8);c.text(4.0,.25,'Methyl vinyl ketone',ha='center',fontsize=8)
c.annotate('',xy=(7.7,1.55),xytext=(5.4,1.55),arrowprops={'arrowstyle':'->','color':DARK,'lw':1.0});c.text(6.55,1.85,'353.15 K',ha='center',fontsize=8);c.text(6.55,1.05,'Benzene',ha='center',fontsize=8)
molecule('endo',10.1,1.55,.32);molecule('exo',14.2,1.55,.32)
c.text(12.1,1.55,'+',ha='center',va='center',fontsize=11)
c.text(10.1,.20,'endo',ha='center',fontstyle='italic',fontsize=8.5);c.text(14.2,.20,'exo',ha='center',fontstyle='italic',fontsize=8.5)
# d. Absolute measured rates for the same reaction at 293 K.
t=pd.read_csv(D/'fig5d.csv');order=['isooctane','methanol','water','formamide','ethylene glycol']
for model in PANEL:
 q=t[t.model==model].set_index('solvent').loc[order];color,mark=STYLE[model];top=model=='PARC'
 d.plot(range(5),q.k_pred,color=color,marker=mark,ms=4.4 if top else 3.8,lw=1.3 if top else .8,zorder=4 if top else 2,label=NAME[model])
q=t[t.model=='PARC'].set_index('solvent').loc[order]
d.plot(range(5),q.k_exp,color='black',marker='*',ms=7,lw=0,zorder=5,label='Experiment')
d.set_yscale('log');d.tick_params(axis='y',labelsize=10);d.set_ylim(3e-8,20);d.set_yticks([1e-7,1e-5,1e-3,1e-1]);d.set_xticks(range(5),['i-Oct','MeOH','Water','FA','EG']);d.set_ylabel(r'Rate constant (M$^{-1}$ s$^{-1}$)',fontsize=10);d.set_xlabel('Solvent (293 K)');d.legend(loc='upper left',frameon=False,ncol=3,handlelength=1.5,labelspacing=.25,columnspacing=.9,handletextpad=.4)  # 9 pt runs past the axes; kept at 8 pt
# e. Product selectivity against measured single-point cost; common correction for every method.
t=pd.read_csv(D/'fig5e.csv').set_index('method');assert len(t)==5 and (t.correction=='Common correction').all()
exp=t.experiment_endo_fraction.iloc[0]*100
e.axhline(exp,ls='--',color='black',lw=.9);e.text(4,exp+1.6,f'Experiment: {exp:.0f}%',fontsize=8,va='bottom')
OFF={'B3LYP':(-7,0,'right','center'),'BVP86':(7,0,'left','center'),'wB97XD':(7,1,'left','center'),'wB97XD3':(-7,-5,'right','center'),'PARC':(0,7,'center','bottom')}
for model in PANEL:
 r=t.loc[model];color,mark=STYLE[model];dx,dy,ha,va=OFF[model]
 e.plot(r.median_seconds,r.endo_fraction*100,ls='',marker=mark,color=color,ms=6.5 if model=='PARC' else 5.5,zorder=3)
 e.annotate(f'{NAME[model]}{chr(10) if model in ("B3LYP","BVP86","PARC") else " "}{r.endo_fraction*100:.1f}%',(r.median_seconds,r.endo_fraction*100),xytext=(dx,dy),textcoords='offset points',ha=ha,va=va,fontsize=8,linespacing=1.05)
e.set_xscale('log');e.set_xlim(.5,3000);e.set_xticks([1,10,100,1000],['1','10','100','1000']);e.set_ylim(38,100);e.set_yticks([40,60,80,100]);e.set_xlabel('Single-point time, 21 structures (s)');e.set_ylabel('endo product (%)')
# ACS-style letters, top edge flush with the top of each panel.
for t in ps.panel_labels(fig,[(a,'a'),(b,'b'),(c,'c'),(d,'d'),(e,'e')],style='paren',size=10,pad_y_cm=0):t.set_va('top')
ps.report_text_problems(fig,panel_letters=['a','b','c','d','e'])
ps.check_alignment(fig,axes=[a,b,d,e],panel_ids=['a','b','d','e'],row_groups=[['a','b'],['d','e']],column_groups=[['a','d'],['b','e']],require_panel_labels=True,json_out=str(O/'Fig5.alignment.json'))
ps.save_figure(fig,O/'Fig5',title='Experimental rates and Diels–Alder product selectivity')
ps.audit_exported(O/'Fig5.pdf',min_pt=6.0)
print('Saved Figure 5')
