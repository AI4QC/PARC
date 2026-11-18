"""Validation-only barrier aggregation and resumable epoch-based patience."""
import math

EV_PER_KCAL=0.0433641153087705


class EarlyStopping:
    def __init__(self,patience=20,min_delta=.001):
        if patience<=0 or not math.isfinite(min_delta) or min_delta<0:raise ValueError('Invalid stopping settings')
        self.state=dict(patience=patience,min_delta=min_delta,best_score=None,best_epoch=None,reference_score=None,last_improvement_epoch=None,last_observed_epoch=None)

    def observe(self,score,epoch):
        s=self.state
        if not math.isfinite(score) or score<0 or not math.isfinite(epoch) or epoch<0:raise ValueError('Invalid metric or epoch')
        if s['last_observed_epoch'] is not None and epoch<s['last_observed_epoch']:raise ValueError('Epoch moved backwards')
        best=s['best_score'] is None or score<s['best_score']
        significant=s['reference_score'] is None or score<s['reference_score']-s['min_delta']
        if best:s.update(best_score=score,best_epoch=epoch)
        if significant:s.update(reference_score=score,last_improvement_epoch=epoch)
        s['last_observed_epoch']=epoch
        stale=epoch-s['last_improvement_epoch']
        return dict(new_best=best,significant_improvement=significant,epochs_without_improvement=stale,stop=stale>=s['patience'])

    def to_dict(self):return dict(self.state)

    @classmethod
    def from_dict(cls,state):
        obj=cls(state['patience'],state['min_delta'])
        if set(obj.state)!=set(state):raise ValueError('Invalid early-stop state schema')
        obj.state=dict(state)
        return obj


def barrier_statistics(rows,predictions_ev):
    if not rows or len(rows)!=len(predictions_ev):raise ValueError('Wrong prediction count')
    if len({r['Mol'] for r in rows})!=len(rows):raise ValueError('Duplicate structure')
    reactions={}
    for r,pred in zip(rows,predictions_ev):
        if r['split'] not in ('val','valid'):raise ValueError('Only validation data are allowed')
        if not math.isfinite(pred) or not math.isfinite(float(r['ref_kcal_mol'])):raise ValueError('Non-finite energy')
        reactions.setdefault(r['reaction'],[]).append((r,float(pred)/EV_PER_KCAL))
    output=[]
    for name,members in sorted(reactions.items()):
        rr=[(r,e) for r,e in members if r['type']=='R'];ts=[(r,e) for r,e in members if r['type']=='TS'];ps=[(r,e) for r,e in members if r['type']=='P']
        if len(rr)!=1 or len(ts)!=1 or not ps or len(rr)+len(ts)+len(ps)!=len(members):raise ValueError(f'Incomplete reaction {name}')
        ref_r=float(rr[0][0]['ref_kcal_mol']);ref_ts=float(ts[0][0]['ref_kcal_mol']);ref_p=sum(float(r['ref_kcal_mol']) for r,e in ps)
        output.append(dict(reaction=name,n_products=len(ps),ref_forward=ref_ts-ref_r,pred_forward=ts[0][1]-rr[0][1],ref_backward=ref_ts-ref_p,pred_backward=ts[0][1]-sum(e for r,e in ps)))
    stats=dict(n_structures=len(rows),n_reactions=len(output))
    for d in ('forward','backward'):
        errors=[r['pred_'+d]-r['ref_'+d] for r in output]
        stats[d+'_mae_kcal_mol']=sum(abs(e) for e in errors)/len(errors)
        stats[d+'_rmse_kcal_mol']=math.sqrt(sum(e*e for e in errors)/len(errors))
        stats[d+'_bias_kcal_mol']=sum(errors)/len(errors)
    stats['mean_barrier_mae_kcal_mol']=(stats['forward_mae_kcal_mol']+stats['backward_mae_kcal_mol'])/2
    return stats,output

