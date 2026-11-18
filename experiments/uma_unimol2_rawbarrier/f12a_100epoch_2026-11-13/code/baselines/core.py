"""Strict identities, units and completion semantics; no ML dependencies."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import statistics

RUNS=['random']+[f'fold{i}' for i in range(1,6)]
EV_PER_KCAL=0.0433641153087705

def validate_unimol_initialization(digest,policy,vendor):
    """Separate public pretraining from all RDB7-finetuned historical weights."""
    init=policy['initialization']
    if policy.get('architecture')!='unimol2_84M':raise ValueError('Unexpected Uni-Mol2 architecture')
    if init.get('role')!='pretrained_before_rdb7_finetuning':raise ValueError('Initialization must be pretrained, not RDB7-finetuned')
    if digest in policy['disallowed_finetuned_sha256']:raise ValueError('Historical fine-tuned checkpoint cannot initialize fresh folds')
    if digest!=init['sha256']:raise ValueError('Pretrained checksum does not match initialization policy')
    if vendor!=policy['upstream']:raise ValueError('Code versions differ from the archived Uni-Mol2 backbone')
    return dict(init)

def read_json(p):return json.loads(Path(p).read_text())

def write_json(p,obj):
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    tmp.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');tmp.replace(p)

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()

def read_csv(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))

def write_csv(p,rows):
    if not rows:raise ValueError(f'No rows: {p}')
    p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+f'.{os.getpid()}.tmp')
    with tmp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    tmp.replace(p)

def references(rows):
    seen=set();groups={}
    for r in rows:
        if r['Mol'] in seen:raise ValueError('Duplicate structure')
        seen.add(r['Mol']);e=float(r['ref_kcal_mol'])
        if not math.isfinite(e):raise ValueError('Nonfinite reference')
        g=groups.setdefault(r['reaction'],{'R':[],'TS':[],'P':[],'splits':set()})
        if r['type'] not in ('R','TS','P'):raise ValueError('Unknown structure type')
        g[r['type']].append(e);g['splits'].add(r['split'].replace('valid','val'))
    refs={}
    for k,g in groups.items():
        if len(g['R'])!=1 or len(g['TS'])!=1 or not g['P'] or len(g['splits'])!=1:
            raise ValueError(f'Incomplete or split-leaking reaction: {k}')
        r,t,p=g['R'][0],g['TS'][0],sum(g['P'])
        refs[k]=dict(forward=t-r,backward=t-p,reaction_energy=p-r,split=next(iter(g['splits'])),n_products=len(g['P']))
    return refs

def align(rows,ids,column):
    mapping={}
    for r in rows:
        k=r['reaction']
        if k in mapping:raise ValueError(f'Duplicate reaction: {k}')
        v=float(r[column])
        if not math.isfinite(v):raise ValueError(f'Nonfinite prediction: {k}')
        mapping[k]=v
    missing=set(ids)-mapping.keys()
    if missing:raise ValueError(f'Missing {len(missing)} predictions: {sorted(missing)[:4]}')
    if len(set(ids))!=len(ids):raise ValueError('Duplicate requested IDs')
    return [mapping[k] for k in ids]

def metrics(pred,ref):
    if not pred or len(pred)!=len(ref):raise ValueError('Empty/mismatched metrics')
    err=[float(p)-float(r) for p,r in zip(pred,ref)]
    if not all(map(math.isfinite,err)):raise ValueError('Nonfinite errors')
    ae=sorted(map(abs,err));average=statistics.mean(ref);denom=sum((float(r)-average)**2 for r in ref)
    def quantile(q):
        i=(len(ae)-1)*q;lo=math.floor(i);hi=math.ceil(i)
        return ae[lo]+(ae[hi]-ae[lo])*(i-lo)
    return dict(N=len(err),MAE=statistics.mean(ae),RMSE=math.sqrt(statistics.mean(e*e for e in err)),Bias=statistics.mean(err),
        R2=1-sum(e*e for e in err)/denom if denom>0 else None,MedianAE=quantile(.5),P90AE=quantile(.9),P95AE=quantile(.95),MaxAE=max(ae),
        FractionWithin1=statistics.mean(e<=1 for e in ae),FractionWithin2=statistics.mean(e<=2 for e in ae))

class EarlyStop:
    def __init__(self,patience=20,min_delta=.001):
        self.state=dict(patience=patience,min_delta=min_delta,best=None,best_epoch=None,anchor=None,last_improvement=None,last_epoch=0)
    def observe(self,score,epoch):
        s=self.state
        if not math.isfinite(score) or score<0 or epoch<s['last_epoch']:raise ValueError('Invalid score/epoch')
        best=s['best'] is None or score<s['best']
        if best:s.update(best=score,best_epoch=epoch)
        if s['anchor'] is None or score<s['anchor']-s['min_delta']:s.update(anchor=score,last_improvement=epoch)
        s['last_epoch']=epoch
        return dict(best=best,stop=epoch-s['last_improvement']>=s['patience'],stale=epoch-s['last_improvement'])
    @classmethod
    def from_dict(cls,s):
        obj=cls(s['patience'],s['min_delta']);obj.state=dict(s);return obj

def learning_rate(step,total,peak=1e-4,floor=1e-6,warmup=.06):
    warm=max(1,int(total*warmup))
    if step<=warm:return peak*step/warm
    return floor+(peak-floor)*max(0,(total-step)/max(1,total-warm))

def process_alive(rec,token):
    try:
        p=Path('/proc')/str(rec['pid']);stat=(p/'stat').read_text().rsplit(')',1)[1].split()
        return stat[0]!='Z' and stat[19]==str(rec['start_ticks']) and token in (p/'cmdline').read_bytes().decode().replace('\0',' ')
    except (FileNotFoundError,KeyError,ProcessLookupError):return False

def gate(root,active=None):
    """A dead process alone is NEVER evidence of successful completion."""
    root=Path(root);policy=read_json(root/'records/active_training_policy.json')
    if policy['max_epochs']!=100 or policy['runs']!=RUNS:raise ValueError('Unexpected predecessor policy')
    status={};blocked=False
    for run in RUNS:
        if active is None:
            rp=root/'records'/f'{run}.process.json'
            alive=rp.exists() and process_alive(read_json(rp),'train.py')
        else:alive=active(run)
        if alive:status[run]='running';continue
        p=root/'runs'/run/policy['phase']
        try:
            exitrec=read_json(root/'records'/f'{run}.exit.json')
            if exitrec['returncode']!=0:raise ValueError('nonzero exit')
            if policy['phase'] not in exitrec['config']:raise ValueError('stale exit record')
            if not (p/'FINISHED.json').exists():raise ValueError('missing FINISHED')
            reason=read_json(p/'COMPLETION_REASON.json')
            epoch=reason['progress']['num_epochs_completed']
            if reason['reason']=='early_stopping':
                if not (p/'EARLY_STOPPED.json').exists():raise ValueError('missing early-stop marker')
            elif reason['reason']=='max_epochs_or_requested_limit':
                if epoch<100:raise ValueError('stopped before epoch limit')
            else:raise ValueError('unknown completion reason')
            best=Path(read_json(p.parent/'selected_barrier_checkpoint.json')['best_checkpoint'])
            if not best.resolve().is_relative_to((root/'runs'/run).resolve()):raise ValueError('foreign checkpoint')
            if not all((best/f).exists() for f in ['COMPLETE','.metadata','state.json']):raise ValueError('incomplete best checkpoint')
            status[run]='complete'
        except (OSError,KeyError,ValueError) as exc:
            status[run]='blocked: '+str(exc);blocked=True
    return dict(status='blocked' if blocked else 'ready' if all(v=='complete' for v in status.values()) else 'waiting',runs=status,phase=policy['phase'])
