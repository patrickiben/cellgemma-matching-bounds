"""Frozen features on baseline only. Strict pre-reveal input cut. No learned Soskic decoder."""
from pathlib import Path
import sys,hashlib,json,time,resource
import numpy as np
from partition import panels,gather,check
from backend import Runtime,buildprompt,dig,mx
from ple import CONDITION
def inputs(d,plan):
    _,_,col,genes,mean=panels(d)
    x=gather(d,plan,[0])[:,:,0,col]
    check(x.shape==(plan['n'],2,len(genes)) and len(genes)==15915,'axis')
    return np.log1p(52998*x.astype('f8')/x.sum(-1,keepdims=True)).astype('f4'),genes,mean
def cache(d,s,p,out):
    out.mkdir(exist_ok=False)
    plan=json.loads((p/'split.json').read_text())
    check(dig(d/'mtx/counts.npz')==json.load(open(p/'cohort_checks.json'))['count_cache_sha256'],'inputs')
    x,genes,mean=inputs(d,plan)
    start=time.monotonic();r=Runtime(d,s)
    sent={plan['group'].index(g) for g in set(plan['group'])}
    todo=[(i,a,kind) for i in range(len(x)) for a in [0,1] for kind in (['real','null'] if i in sent else ['real'])]
    lists=[]
    for i,a,kind in todo:
        text=buildprompt(genes,x[i,a],mean,CONDITION if kind=='real' else 'unstimulated')
        ids=r.encode(text)
        check(min(r.lookup[ids])>=0,'unknown token')
        lists.append((i,a,kind,text,ids))
    print('prepared',len(lists),'prompts',len(sent)*2,'pairs',round(time.monotonic()-start,2),flush=True)
    for j,(i,a,kind,text,ids) in enumerate(lists):
        t0=time.monotonic();n=128 if i in sent else 0
        z,y,f,k=r.probe(ids,n,seed=1234+2*i+a)
        check(z.shape==(2560,) and np.isfinite(z).all() and np.isfinite(y).all(),'inference')
        parsed=[w for w in f.split() if len(w)>1 and w[0] in '+-' and w[1:].upper() in genes]
        row=dict(index=i,action=a,kind=kind,prompt_sha256=hashlib.sha256(text.encode()).hexdigest(),
            tokens=len(ids),generated=k,cap=n,parsed=len(parsed),top=int(y.argmax()),
            seconds=time.monotonic()-t0,peak_mlx_bytes=mx.get_peak_memory())
        with (out/f'{i:02d}_{a}_{kind}.npz').open('xb') as h:
            np.savez_compressed(h,hidden=z,output=f,info=json.dumps(row),ids=np.array(ids,np.int32),
              logits=y if j in (0,1) else np.array([],np.float32))
        if j<5 or j%8==0:print(j,i,kind,len(ids),k,len(parsed),round(time.monotonic()-t0,2),round(time.monotonic()-start,1),flush=True)
        if j==0:
            # Same token prefix with an independent no-cache prefill.
            zs,ys,_,_=r.probe(ids,0)
            diff=dict(max_logit_diff=float(max(abs(ys-y))),cos=float(z@zs/np.linalg.norm(z)/np.linalg.norm(zs)),same_top=bool(ys.argmax()==y.argmax()))
            print('cache parity',diff,flush=True)
            check(diff['cos']>.99 and diff['same_top'],'cache differs')
    log=dict(prompts=len(todo),elapsed=time.monotonic()-start,peak_mlx_bytes=mx.get_peak_memory(),
             peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,parity=diff)
    with (out/'done.json').open('x') as h:json.dump(log,h,indent=2)
    print(log)
if __name__=='__main__':cache(*map(Path,sys.argv[1:]))
