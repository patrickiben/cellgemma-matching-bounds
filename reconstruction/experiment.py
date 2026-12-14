"""Run the locked development split. All selectors see early data only at decision time."""
import json,sys,time,hashlib
from pathlib import Path
import numpy as np
from rules import decision,propose,contract,hashfile
from world import train,flat,subset,split,parts,error
from partition import check,panels,gather

def observed(d,plan):
    col,names,axis,genes,prior=panels(d)
    x=gather(d,plan,[0,1]);check(x.shape[1:3]==(2,2) and len(names)==126,'panel')
    obs=np.log2(.5+1.e6*x[:,:,:,col]/x.sum(-1,keepdims=True))
    ref=obs[:,:,0];change=obs[:,:,1]-ref
    defs=json.load(open(d/'immune.json'))['components']
    mat=np.stack([np.isin(names,gl) for gl in defs.values()],axis=-1)
    ma=change@(mat/mat.sum(axis=0))
    zeros=(x[:,:,1,col]==0).sum(-1)
    base=x[:,:,0,axis]
    source=np.log1p(52998*base.astype('f8')/base.sum(-1,keepdims=True)).astype('f4')
    order_blocks=[]
    for data in (source,np.maximum(0,source+prior)):
        rank=np.zeros_like(data);idx=np.argsort(data,axis=-1)[:,:,::-1][:,:,:1000]
        check(np.take_along_axis(data,idx,axis=-1).min()>0,'rank support')
        np.put_along_axis(rank,idx,np.arange(1000,0,-1)[None,None,:],axis=-1)
        order_blocks.append(flat(rank).astype('f8'))
    early=[flat(change),flat(ref),flat(ma)]
    return early,order_blocks,zeros

def later(d,plan,early):
    col=panels(d)[0]
    x=gather(d,plan,[2,3]);obs=np.log2(.5+1.e6*x[:,:,:,col]/x.sum(-1,keepdims=True))
    return [flat(obs[:,:,j])-early[1] for j in [0,1]]
def features(dir,n):
    check((dir/'done.json').exists(),'feature extraction incomplete')
    z=[]
    for i in range(n):
        row=[]
        for a in (0,1):
            with np.load(dir/f'{i:02d}_{a}_real.npz') as v:
                m=json.loads(str(v['info']))
                check((m['index'],m['action'],m['kind'])==(i,a,'real'),'row mismatch')
                row.append(v['hidden'])
        z.append(row)
    z=flat(np.asarray(z).astype(float))
    check(z.shape==(n,5120) and np.isfinite(z).all(),'bad latent features')
    return z
def select_crossfit(train_g,early_train,extra_train,Atrain,Ytrain,early_query,extra_query,do_literal=False):
    # This entry point has no argument for test folds' later measurements.
    w=train(train_g,early_train,early_train+extra_train,Atrain,Ytrain)
    q=w.choose(early_query,early_query+extra_query)
    if do_literal:
        z1=[v[:1] for v in early_query+extra_query]
        e1=[v[:1] for v in early_query]
        check(np.max(abs(w.literal(e1,z1)-q['sim_losses'][:1]))<1.e-9,'scenario regression')
    return w,q
def score(g,early,raw,z,A,Y,validate=True):
    n=len(g)
    losses=np.empty((n,2));perpop=np.empty((n,2,2)); seen=np.zeros(n,int)
    diagnostics={k:np.zeros(n) for k in ('carry16','train_mean','reader_none','reader_both','carry40_both','direct40','composed5','direct5','updated5','composed5_cg','direct40_cg','direct5_cg','updated5_cg')}
    choices={k:np.zeros(n) for k in ('D0','T0','D1','T1','D1_shift','T1_shift','L0','L1','L1_shift','train_fixed','larger_early_change','always_naive','always_memory')}
    choices['always_naive'][:]=-1;choices['always_memory'][:]=1
    choices['larger_early_change'][:]=np.abs(parts(early[0])[1]).mean(1)-np.abs(parts(early[0])[0]).mean(1)
    from world import Ridge
    for fi,(tr,te) in enumerate(split(g)):
        check(len(te)>1 and not set(g[tr])&set(g[te]),'outer block')
        seen[te]+=1
        et,eq=subset(early,tr),subset(early,te)
        pair=[]
        for cg in (0,1):
            add=raw+([z] if cg else [])
            w,q=select_crossfit(g[tr],et,subset(add,tr),A[tr],Y[tr],eq,subset(add,te),do_literal=validate and fi==0)
            for alg in ['D','T','L']:choices[alg+str(cg)][te]=q[alg]
            if cg:
                # Displace the paired embedding at evaluation only. Keep the same model and both measured blocks.
                corrupt=w.choose(eq,eq+subset(raw,te)+[np.roll(z[te],1,axis=0)])
                for k in ['D','T','L']:choices[k+'1_shift'][te]=corrupt[k]
            pair.append((w,q))
        # Only after all choices are computed do we reveal either actual future.
        w=pair[0][0]
        choices['train_fixed'][te]=2*w.fixed-1
        r=w.reader
        losses[te]=r.replay(eq,A[te],Y[te])
        for j,aj in enumerate(parts(A[te])):
            yp=r.one(eq,j,aj)
            perpop[te,j]=np.abs(yp-Y[te]).reshape(len(te),2,-1).mean(-1)
        check(np.allclose(losses[te],perpop[te].mean(-1),rtol=0,atol=1e-12),'population weight')
        check(np.array_equal(losses[te],pair[1][0].reader.replay(eq,A[te],Y[te])),'reader changed')
        for k,value in [('carry16',eq[0]),('reader_none',r.none(eq)),('train_mean',Y[tr].mean(0)),('carry40_both',A[te]),('reader_both',r.both(eq+parts(A[te])))]:
            diagnostics[k][te]=error(Y[te],value)
        for cg,(w,q) in enumerate(pair):
            extra=raw+([z] if cg else [])
            suffix='_cg' if cg else ''
            actual_input=eq+subset(extra,te)
            diagnostics['direct40'+suffix][te]=error(A[te],q['a'])
            diagnostics['composed5'+suffix][te]=error(Y[te],q['y'])
            diagnostics['direct5'+suffix][te]=error(Y[te],Ridge(et+subset(extra,tr),Y[tr])(actual_input))
            diagnostics['updated5'+suffix][te]=error(Y[te],w.model.transition(actual_input,A[te]))
    check(np.all(seen==1) and all(np.isfinite(z).all() for z in choices.values()),'outer coverage')
    return losses,choices,diagnostics,perpop

def evaluate(plan,zeros,losses,choices,perpop,bound):
    n=len(losses);r,a,can=np.array([decision(x,126,bound) for x in zeros]).T
    can=can.astype(bool);i=np.arange(n);base=losses[i,r]
    best=losses.min(1);opportunity=base-best;reachable=opportunity*can
    group=np.array(plan['group']);results={}
    pick={'rule':r}
    for name,dif in choices.items():
        p=propose(dif)
        pick[name]=np.array([decision(x,126,bound,j)[1] for x,j in zip(zeros,p)])
    for name,action in pick.items():
        obtained=losses[i,action];gain=base-obtained;changes=action!=r
        check(np.all(gain<=reachable+1e-12) and np.all(~changes|can),'invalid ceiling')
        results[name]=dict(mae=float(obtained.mean()),gain=float(gain.mean()),switches=int(sum(changes)),
           improves=int(sum(gain>0)),harms=int(sum(gain<0)),naive=int(sum(action==0)),
           correct=int(sum(obtained==best)),by_population=perpop[i,action].mean(0).tolist(),
           positive_gain=float(np.maximum(gain,0).mean()),damage=float(np.maximum(-gain,0).mean()),
           group_mae={j:float(obtained[group==j].mean()) for j in sorted(set(group))})
    diffs={}
    for u,v in [('T0','T1'),('D1','T1'),('D0','T1'),('train_fixed','T1'),('T1_shift','T1'),('D0','D1'),('rule','T1'),('D0','T0'),('L0','L1'),('D1','L1'),('L1_shift','L1')]:
        delta=losses[i,pick[u]]-losses[i,pick[v]]
        diffs[u+' minus '+v]=dict(mean=float(delta.mean()),changed=int(sum(pick[u]!=pick[v])),
            group={j:float(delta[group==j].mean()) for j in sorted(set(group))},
            leave_one_group_out_means={j:float(delta[group!=j].mean()) for j in sorted(set(group))})
    return dict(bound=bound,may_switch=int(can.sum()),available_gain=float(opportunity.mean()),reachable_gain=float(reachable.mean()),
        blocked_gain=float((opportunity-reachable).mean()),hindsight_mae=float(best.mean()),ties=int(sum(zeros[:,0]==zeros[:,1])),
        uniform_choice_mae=float(losses.mean()),models=results,contrasts=diffs),pick,can
def main(d,p,out):
    out.mkdir(exist_ok=False)
    cfg=contract(p);plan=json.load(open(p/'split.json')); n=plan['n']
    check(hashfile(d/'mtx/counts.npz')==json.load(open(p/'cohort_checks.json'))['count_cache_sha256'],'cache hash')
    check(n==65 and len(set(plan['group']))==6,'partition')
    early,raw,zeros=observed(d,plan)
    z=features(d/'early',n);A,Y=later(d,plan,early)
    stamp=time.monotonic()
    loss,ch,diag,pop=score(np.array(plan['group']),early,raw,z,A,Y)
    report=dict(n=n,groups=sorted(set(plan['group'])),diagnostic_mae={k:float(v.mean()) for k,v in diag.items()})
    for b in cfg['sensitivity']:
        ev,pick,can=evaluate(plan,zeros,loss,ch,pop,b)
        report[b]=ev
        if b==cfg['bound']:
            import csv
            with (out/'decisions.csv').open('x') as f:
                w=csv.writer(f);w.writerow(['dev_id','fold','missing_N','missing_M','can_change','loss_N','loss_M',*pick,*['delta_'+j for j in ch]])
                for i in range(n):w.writerow([i,plan['group'][i],*zeros[i],int(can[i]),*loss[i],*[v[i] for v in pick.values()],*[v[i] for v in ch.values()]])
    print('evaluation seconds',round(time.monotonic()-stamp,2))
    (out/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print({k:round(v['mae'],6) for k,v in report[cfg['bound']]['models'].items()})
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
