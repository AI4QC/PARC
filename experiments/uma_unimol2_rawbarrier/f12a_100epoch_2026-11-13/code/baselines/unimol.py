"""Official Uni-Mol2 84M, geometry-only F12a training with resumable full state.

The native PyTorch loop replaces only Uni-Core's trainer. Model, feature padding
and the drop_feat_prob=1 representation are from pinned upstream source.
"""
import argparse
import contextlib
import fcntl
import json
import math
import os
from pathlib import Path
import random
import sys
import time
from core import RUNS,EarlyStop,learning_rate,read_json,write_json,write_csv,sha,metrics,validate_unimol_initialization

BASE=Path(__file__).resolve().parent
sys.path[:0]=[str(BASE/'vendor/Uni-Core'),str(BASE/'vendor/Uni-Mol/unimol2')]
HEAD='rdb7_f12a'
WEIGHT_SHA='5b9241630f1cf0b173fb06d1e76096e5daf5f91c3e51b066ba69524dafe60e35'

def imports():
    global np,torch,UM,features
    import numpy as np
    import torch
    from unimol2.models.unimol2 import UniMol2Model as UM
    from unimol2.data import unimol2_dataset as features

def tensor_features(row):
    numbers={'H':1,'C':6,'N':7,'O':8}
    keep=[i for i,s in enumerate(row['atoms']) if s!='H']
    n=len(keep)
    if n==0 or n>256:raise ValueError('Unexpected heavy-atom count')
    coords=np.asarray(row['coordinates'],dtype=np.float32)[keep]
    coords-=coords.mean(axis=0,keepdims=True)
    # With drop_feat_prob=1 all graph fields are overwritten by constants.
    # Use the official routine: no guessed bonds or atom-order permutations.
    feat=features.get_graph_features(np.empty((0,3),dtype=np.int32),np.empty((2,0),dtype=np.int32),np.zeros((n,9),dtype=np.int32),True)
    feat.update(src_token=torch.tensor([numbers[row['atoms'][i]] for i in keep]),src_pos=torch.from_numpy(coords))
    return feat

def batch(rows,feats,ids,device):
    data=features.Unimol2FinetuneFeatureDataset.collater(None,[feats[i] for i in ids])
    return {k:v.to(device) for k,v in data.items()},torch.tensor([rows[i]['target'] for i in ids],dtype=torch.float32,device=device)

def make_model(checkpoint=None):
    args=argparse.Namespace(mode='train',pooler_dropout=0.0,droppath_prob=0.0)
    model=UM(args,None);model.register_classification_head(HEAD,num_classes=1)
    if checkpoint is not None:
        state=torch.load(checkpoint,map_location='cpu',weights_only=False)
        sd=state.get('model',state)
        # Head and pretraining-only output heads may differ; encoder may not.
        result=model.load_state_dict(sd,strict=False)
        bad=[k for k in result.missing_keys if not k.startswith('classification_heads.')]
        extra=[k for k in result.unexpected_keys if not k.startswith(('lm_head.','classification_heads.','dist_head.'))]
        if bad or extra:raise ValueError(f'Incompatible pretrained weights: {bad}, {extra}')
        write_json(BASE/'records/pretrained_load.json',dict(missing=result.missing_keys,unexpected=result.unexpected_keys,parameter_count=sum(p.numel() for p in model.parameters()),sha256=sha(checkpoint)))
    return model

def autocast(device):return torch.autocast('cuda',dtype=torch.float16) if device=='cuda' else contextlib.nullcontext()

def predict(model,rows,feats,mean,std,device,batch_size=16):
    model.eval();out=[]
    with torch.no_grad():
        for start in range(0,len(rows),batch_size):
            ids=list(range(start,min(start+batch_size,len(rows))))
            data,_=batch(rows,feats,ids,device)
            with autocast(device):raw=model(data,features_only=True,classification_head_name=HEAD)[0]
            values=(raw.reshape(-1).float()*std+mean).cpu().tolist()
            if not all(map(math.isfinite,values)):raise ValueError('Nonfinite prediction')
            out.extend(dict(reaction=rows[i]['reaction'],ref_forward=rows[i]['target'],pred_forward=v) for i,v in zip(ids,values))
    return out,metrics([r['pred_forward'] for r in out],[r['ref_forward'] for r in out])

def rng_state():
    return dict(python=random.getstate(),numpy=np.random.get_state(),torch=torch.get_rng_state(),cuda=torch.cuda.get_rng_state_all() if torch.cuda.is_available() else [])

def restore_rng(state):
    random.setstate(state['python']);np.random.set_state(state['numpy']);torch.set_rng_state(state['torch'])
    if state['cuda']:torch.cuda.set_rng_state_all(state['cuda'])

def amp_optimizer_step(model,opt,scaler):
    """Back off on scaled gradient overflow without updating model weights."""
    scaler.unscale_(opt)
    scale_before=scaler.get_scale()
    try:
        norm=torch.nn.utils.clip_grad_norm_(model.parameters(),1.0,error_if_nonfinite=True)
    except RuntimeError:
        # unscale_ has already recorded nonfinite gradients for GradScaler.
        # Finite gradients with an overflowing total norm are a different error.
        bad=any(p.grad is not None and not bool(torch.isfinite(p.grad).all()) for p in model.parameters())
        if not scaler.is_enabled() or not bad:raise
        scaler.step(opt)  # GradScaler skips this optimizer update.
        scaler.update()
        if not scaler.get_scale()<scale_before:raise RuntimeError('AMP overflow did not reduce scale')
        return dict(applied=False,scale_before=scale_before,scale_after=scaler.get_scale())
    scaler.step(opt);scaler.update()
    return dict(applied=True,scale_before=scale_before,scale_after=scaler.get_scale(),grad_norm=float(norm))

def save_torch(path,state):
    path.parent.mkdir(parents=True,exist_ok=True);tmp=path.with_suffix('.tmp')
    torch.save(state,tmp)
    with tmp.open('rb') as f:os.fsync(f.fileno())
    tmp.replace(path)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('action',choices=['train','evaluate','preflight','smoke'])
    ap.add_argument('--run',choices=RUNS,default='random');ap.add_argument('--epochs',type=int,default=100)
    ap.add_argument('--patience',type=int,default=20);ap.add_argument('--batch-size',type=int,default=16)
    ap.add_argument('--device',choices=['cuda','cpu'],default='cuda');a=ap.parse_args()
    imports();torch.set_num_threads(2)
    weights=BASE/'models/unimol2_84m.pt'
    digest=sha(weights)
    if digest!=WEIGHT_SHA:raise ValueError('Pretrained checkpoint hash mismatch')
    policy=read_json(BASE/'records/model_initialization.json')
    initialization=validate_unimol_initialization(digest,policy,read_json(BASE/'records/vendor.json'))
    data=BASE/'datasets'/a.run;meta=read_json(data/'READY.json')
    for split,h in meta['splits_sha256'].items():
        if sha(data/f'{split}.json')!=h:raise ValueError('Dataset modified')
    if a.action=='preflight':
        model=make_model(weights)
        # Structural compatibility only: no inference/validation during waiting.
        print(json.dumps(dict(status='ready',parameters=sum(p.numel() for p in model.parameters()),torch=torch.__version__,cuda=torch.version.cuda,run=a.run,initialization=initialization)))
        return
    random.seed(0);np.random.seed(0);torch.manual_seed(0)
    if a.device=='cuda':torch.cuda.manual_seed_all(0)
    out=BASE/('smoke' if a.action=='smoke' else 'runs')/a.run;out.mkdir(parents=True,exist_ok=True)
    with (out/'worker.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        rows={s:read_json(data/f'{s}.json') for s in ('train','val')}
        if a.action=='smoke':rows={s:v[:4] for s,v in rows.items()};a.epochs=2;a.batch_size=2
        feats={s:[tensor_features(r) for r in v] for s,v in rows.items()}
        mean,std=meta['train_mean'],meta['train_std']
        config=dict(run=a.run,max_epochs=a.epochs,patience=a.patience,min_delta=.001,batch_size=a.batch_size,accumulation=2,learning_rate=1e-4,lr_floor=1e-6,warmup_ratio=.06,optimizer='Adam',betas=[.9,.99],eps=1e-6,weight_decay=0,clip_norm=1,loss='smooth_l1_normalized',seed=0,precision='AMP fp16 with FP32 master weights',data_hashes=meta['splits_sha256'],weight_sha=WEIGHT_SHA,source=read_json(BASE/'records/vendor.json'))
        config['initialization']=initialization
        config['historical_lineage']=policy['historical_experiment']
        fingerprint=__import__('hashlib').sha256(json.dumps(config,sort_keys=True).encode()).hexdigest()
        model=make_model(weights).to(a.device)
        opt=torch.optim.Adam(model.parameters(),lr=1e-4,betas=(.9,.99),eps=1e-6)
        scaler=torch.amp.GradScaler('cuda',enabled=a.device=='cuda',init_scale=4,growth_interval=256)
        stop=EarlyStop(a.patience,.001);step=0;start=1;amp_overflow_retries=0
        last=out/'last.json'
        if last.exists():
            saved=torch.load(out/read_json(last)['checkpoint'],map_location='cpu',weights_only=False)
            if saved['fingerprint']!=fingerprint:raise ValueError('Resume settings/data changed')
            model.load_state_dict(saved['model'],strict=True);opt.load_state_dict(saved['optimizer']);scaler.load_state_dict(saved['scaler'])
            stop=EarlyStop.from_dict(saved['early_stop']);restore_rng(saved['rng']);step=saved['step'];start=saved['epoch']+1
            amp_overflow_retries=saved.get('amp_overflow_retries',0)
            write_json(out/'resume_verified.json',dict(epoch=saved['epoch'],step=step,fingerprint=fingerprint,optimizer_states=len(opt.state),best_epoch=stop.state['best_epoch']))
        elif a.action=='evaluate':raise ValueError('No trained checkpoint')
        write_json(out/'config.json',config)
        if a.action!='evaluate' and not (out/'FINISHED.json').exists():
            updates_per_epoch=math.ceil(len(rows['train'])/(a.batch_size*2));total=a.epochs*updates_per_epoch
            for epoch in range(start,a.epochs+1):
                if stop.state['last_improvement'] is not None and stop.state['last_epoch']-stop.state['last_improvement']>=a.patience:break
                model.train();order=torch.randperm(len(rows['train']),generator=torch.Generator().manual_seed(epoch)).tolist()
                loss_sum=0;seen=0;t0=time.time()
                for offset in range(0,len(order),a.batch_size*2):
                    ids=order[offset:offset+a.batch_size*2]
                    lr=learning_rate(step+1,total)
                    for group in opt.param_groups:group['lr']=lr
                    batch_rng=rng_state()
                    for retry in range(9):
                        opt.zero_grad(set_to_none=True);batch_loss=0.
                        for j in range(0,len(ids),a.batch_size):
                            chunk=ids[j:j+a.batch_size];x,y=batch(rows['train'],feats['train'],chunk,a.device)
                            with autocast(a.device):pred=model(x,features_only=True,classification_head_name=HEAD)[0].reshape(-1)
                            loss=torch.nn.functional.smooth_l1_loss(pred.float(),(y-mean)/std,reduction='sum')/len(ids)
                            if not torch.isfinite(loss):raise ValueError('Nonfinite training loss')
                            scaler.scale(loss).backward();batch_loss+=float(loss.detach())*len(ids)
                        result=amp_optimizer_step(model,opt,scaler)
                        if result['applied']:break
                        amp_overflow_retries+=1
                        event=dict(epoch=epoch,step=step,offset=offset,retry=retry+1,time=time.time(),**result)
                        with (out/'amp_overflow_events.jsonl').open('a') as f:f.write(json.dumps(event)+'\n')
                        restore_rng(batch_rng)
                    else:raise ValueError('Persistent nonfinite gradients after 9 AMP backoffs')
                    loss_sum+=batch_loss;seen+=len(ids);step+=1
                    if step%25==0:write_json(out/'progress.json',dict(epoch=epoch,step=step,done=min(offset+len(ids),len(order)),total=len(order),loss=loss_sum/seen,lr=lr,amp_scale=scaler.get_scale(),amp_overflow_retries=amp_overflow_retries,time=time.time()))
                val,m=predict(model,rows['val'],feats['val'],mean,std,a.device,a.batch_size)
                decision=stop.observe(m['MAE'],epoch)
                record=dict(epoch=epoch,step=step,validation=m,early_stop=stop.state,seconds=time.time()-t0,lr=lr,amp_scale=scaler.get_scale(),amp_overflow_retries=amp_overflow_retries)
                write_json(out/'history'/f'epoch_{epoch:04d}.json',record)
                ck=out/'checkpoints'/f'epoch_{epoch:04d}.pt'
                save_torch(ck,dict(model=model.state_dict(),optimizer=opt.state_dict(),scaler=scaler.state_dict(),rng=rng_state(),epoch=epoch,step=step,early_stop=stop.state,config=config,fingerprint=fingerprint,amp_overflow_retries=amp_overflow_retries,runtime_sha256=sha(Path(__file__))))
                if decision['best']:
                    write_csv(out/'best_val_predictions.csv',val)
                    write_json(out/'best.json',dict(epoch=epoch,mae=m['MAE'],checkpoint=str(ck.relative_to(out)),unit='kcal/mol'))
                write_json(last,dict(epoch=epoch,checkpoint=str(ck.relative_to(out))))
                # Keep latest, best, and the historical 40-epoch budget snapshot.
                keep={epoch,stop.state['best_epoch'],40}
                for old in (out/'checkpoints').glob('epoch_*.pt'):
                    if int(old.stem.split('_')[1]) not in keep:old.unlink()
                print(json.dumps(record),flush=True)
                if decision['stop']:break
            write_json(out/'FINISHED.json',dict(epoch=stop.state['last_epoch'],best_epoch=stop.state['best_epoch'],best_mae=stop.state['best'],reason='max_epochs' if stop.state['last_epoch']>=a.epochs else 'early_stopping',fingerprint=fingerprint,time=time.time()))
        # Tests are touched only after validation-only training selection is final.
        if a.action=='train':return
        best=out/'checkpoints'/f"epoch_{int(stop.state['best_epoch']):04d}.pt"
        state=torch.load(best,map_location='cpu',weights_only=False);model.load_state_dict(state['model'],strict=True)
        summary={}
        splits=['val'] if a.action=='smoke' else ['val','test']
        for split in splits:
            rr=rows['val'] if a.action=='smoke' else read_json(data/f'{split}.json')
            ff=[tensor_features(r) for r in rr];pred,m=predict(model,rr,ff,mean,std,a.device,a.batch_size)
            write_csv(out/f'{split}_predictions.csv',pred);summary[split]=m
        write_json(out/'EVALUATED.json',dict(checkpoint=str(best),checkpoint_sha256=sha(best),best_epoch=stop.state['best_epoch'],metrics=summary,reference='F12a',unit='kcal/mol'))

if __name__=='__main__':main()
