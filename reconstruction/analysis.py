from pathlib import Path
from experiment import observed,later,features,score,evaluate
from world import split,subset,train,parts,Ridge
from partition import panels
from tokenizers import Tokenizer
from ple import wrap,CONDITION
from rules import hashfile
import csv,sys,json,numpy as np,hashlib
if not __debug__:raise RuntimeError('checks require assertions')
def write(p,x):
 with p.open('x') as f:json.dump(x,f,indent=2,allow_nan=False)
def keep(path,**data):
 with path.open('xb') as f:np.savez_compressed(f,**data)
 with np.load(path,allow_pickle=False) as z:
  assert set(data)==set(z.files)
  for k,x in data.items():assert np.array_equal(x,z[k]) and np.all(np.isfinite(z[k]))
def require_features(w,root,branch,raw,z,plan):
 done=json.load(open(root/'early/done.json'))
 expected={f'{i:02d}_{a}_real.npz' for i in range(len(plan['dev'])) for a in range(2)}
 assert done['branch']==branch and set(done['records'])==expected=={x.name for x in (root/'early').glob('*_real.npz')}
 tok=Tokenizer.from_file(str(w/'weights/official/tokenizer.json'))
 genes=panels(root)[3]
 for i in range(len(plan['dev'])):
  for a in [0,1]:
   p=root/'early'/f'{i:02d}_{a}_real.npz'
   assert hashfile(p)==done['records'][p.name],'feature bytes'
   ranks=[np.split(b[i],2)[a] for b in raw]
   assert all(np.array_equal(np.sort(v[v!=0]),np.arange(1,1001)) for v in ranks)
   text=wrap(CONDITION,*[' '.join(genes[v.argsort()[::-1][:1000]]) for v in ranks])
   ids=tok.encode(text,add_special_tokens=False).ids
   with np.load(p) as f:
    m=json.loads(str(f['info']))
    assert (i,a,'real',branch)==(m['index'],m['action'],m['kind'],m['branch'])
    assert text==str(f['text']) and np.array_equal(f['ids'],ids) and hashlib.sha256(text.encode()).hexdigest()==m['prompt_sha256']
    assert np.array_equal(np.split(z[i],2)[a],f['hidden']),'wrong donor, arm or prompt'
def conduct(w,name):
 d=w/'data';study=w/'study';out=study/name;out.mkdir()
 cfg=json.load(open(study/'contract.json'));plan=json.load(open(study/'split.json'))
 assert cfg['bound']=='0.05' and cfg['ridge']==1 and cfg['panel_genes']==126
 root=d if name=='main' else d/'filtered';g=np.array(plan['group']);n=len(g)
 assert n==65 and len(set(g))==6 and not set(g)&set(plan['reserved_groups'])
 assert hashfile(root/'mtx/counts.npz')==json.load(open(study/('cohort_checks.json' if name=='main' else 'filtered_counts.json')))['count_cache_sha256' if name=='main' else 'count_sha256']
 early,raw,zeros=observed(root,plan);z=features(root/'early',n)
 require_features(w,root,name,raw,z,plan)
 mid,y=later(root,plan,early)
 keep(out/'features.npz',change=early[0],ref=early[1],modules=early[2],r0=raw[0],r1=raw[1],missing=zeros,z=z,a=mid,y=y)
 loss,ch,diag,pop=score(g,early,raw,z,mid,y)
 keep(out/'observations.npz',loss=loss,pop=pop,**ch,**{'mae_'+k:v for k,v in diag.items()})
 report=dict(n=n,groups=sorted(set(plan['group'])),diagnostic_mae={k:float(v.mean()) for k,v in diag.items()})
 for b in cfg['sensitivity']:
  ev,pick,can=evaluate(plan,zeros,loss,ch,pop,b);report[b]=ev
  if b==cfg['bound']:
   with (out/'decisions.csv').open('x') as f:
    wri=csv.writer(f);wri.writerow(['dev_id','fold','missing_N','missing_M','can_change','loss_N','loss_M',*pick,*['delta_'+j for j in ch]])
    for i in range(n):wri.writerow([i,g[i],*zeros[i],int(can[i]),*loss[i],*[v[i] for v in pick.values()],*[v[i] for v in ch.values()]])
   target=pick['T1'].copy()
 write(out/'results.json',report)
 costs={}; draws=0; errmax=0
 for tr,te in split(g):
  assert not set(g[tr])&set(g[te])
  eq=subset(early,te)
  for k in [0,1]:
   Z=early+raw+([z] if k else [])
   fit=train(g[tr],subset(early,tr),subset(Z,tr),mid[tr],y[tr])
   u,v=fit.innovations; qi=subset(Z,te); first=fit.model.to40(qi)
   keep(out/f'{g[te[0]]}-{k}.npz',train=tr,test=te,u=u,v=v,first=first)
   for row,i in enumerate(te):
    rep=lambda xs:[np.repeat(x[row:row+1],len(tr),axis=0) for x in xs]
    state=first[row]+u; pred=fit.model.transition(rep(qi),state)
    cost=np.zeros((2,n,n)); read=[fit.reader.one(rep(eq),a,obs) for a,obs in enumerate(parts(state))]
    keep(out/f'paths-{i}-{k}.npz',state=state,pred=pred,N=read[0],M=read[1])
    for block in np.unique(g[tr]):
     hit=np.where(g[tr]==block)[0];idx=tr[hit]
     actual=pred[hit,None,:]+v[None,hit,:]
     for a in [0,1]:
      estimate=read[a][hit]
      cost[a][np.ix_(idx,idx)]=np.abs(estimate[:,None,:]-actual).mean(2)
     draws+=len(hit)**2
    gap=float(np.trace(cost[0]-cost[1])/len(tr))
    delta=ch['T'+str(k)][i];err=abs(gap-float(delta));errmax=max(err,errmax)
    assert err<1.e-11 and np.sign(gap)==np.sign(delta)
    costs[f'i{i}k{k}']=cost
 keep(out/'costs.npz',**costs)
 print(name,len(costs),draws,errmax,report['0.05']['contrasts']['T0 minus T1'],flush=True)
 rng=np.random.default_rng(271828); controls=[]
 for j,mode in enumerate(['unchanged','empty_block']+['permuted','noise']*(20 if name=='main' else 0)):
  f=z.copy(); ix=np.arange(n)
  if mode=='empty_block':f.fill(0.)
  if mode=='noise':f=rng.normal(size=z.shape)
  if mode=='permuted':
   for _,te in split(g):ix[te]=rng.permutation(te)
   f=z[ix];assert np.array_equal(g[ix],g)
  keep(out/f'control-{j}.npz',z=f,ix=ix)
  l,pr,dg,pp=score(g,early,raw,f,mid,y,validate=False)
  assert np.array_equal(l,loss) and np.array_equal(pp,pop)
  r,picks,enabled=evaluate(plan,zeros,l,pr,pp,cfg['bound'])
  if j==0:assert np.array_equal(target,picks['T1'])
  keep(out/f'control-actions-{j}.npz',**picks,**{'margin_'+a:v for a,v in pr.items()})
  controls.append(dict(mode=mode,index=j,T1=r['models']['T1']['mae'],changed=np.flatnonzero(target!=picks['T1']).tolist(),
       vs_base=np.flatnonzero(picks['T0']!=picks['T1']).tolist()))
  if j<2 or j%10==0:print(controls[-1],flush=True)
  if mode=='empty_block':
   for tr,te in split(g):
    for left,right in [(tr,te)]+[(tr[x],tr[y0]) for x,y0 in split(g[tr])]:
     for terms,response in ((early+raw,mid),(early+raw+parts(mid),y)):
      b=len(terms);X=subset(terms,left);Z0=X+[f[left]];T=subset(terms,right)
      v0=Ridge(Z0,response[left])(T+[f[right]])
      v1=Ridge(X,response[left],lam=(b+1)/b)(T)
      assert np.max(abs(v0-v1))<1e-10
 write(out/'controls.json',controls)
if __name__=='__main__':conduct(Path(sys.argv[1]),sys.argv[2])
