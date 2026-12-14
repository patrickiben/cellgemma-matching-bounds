"""Only the reference aggregate enters an embedding. No prompt generations are used as predictors."""
from pathlib import Path
import sys,hashlib,time,json,resource
import numpy as np
from backend import Runtime,buildprompt,dig,mx
from infer import inputs
from partition import check
from tokenizers import Tokenizer
def run(root,branch):
 st=time.monotonic()
 data=root/'data'; t=root/'study';w=root/'weights'
 q=data if branch=='main' else data/'filtered'
 plan=json.load(open(t/'split.json'))
 primary=branch=='main'; assert branch in ('main','view')
 rec=json.load(open(t/('cohort_checks.json' if primary else 'filtered_counts.json')))
 assert dig(q/'mtx/counts.npz')==rec['count_cache_sha256' if primary else 'count_sha256']
 assert dig(q/'official/decoders/parse/mean_delta_global.json')==dig(w/'official/decoders/parse/mean_delta_global.json')
 x,genes,mu=inputs(q,plan)
 out=q/'early';out.mkdir(exist_ok=False); recs={}
 np.savez(out/'baseline.npz',source=x,genes=genes,prior=mu,dev=plan['dev'])
 sent={plan['group'].index(g) for g in set(plan['group'])}
 r=Runtime(w,w)
 tokenizer=Tokenizer.from_file(str(w/'official/tokenizer.json'))
 print('model loaded',time.monotonic()-st,flush=True)
 for i in range(plan['n']):
  for a in (0,1):
   text=buildprompt(genes,x[i,a],mu);ids=r.encode(text)
   assert ids==tokenizer.encode(text,add_special_tokens=False).ids and min(r.lookup[ids])>=0
   cache=r.model.make_cache() if primary and i in sent else None
   z,logits=r.forward(ids,cache=cache)
   v=np.array(z[0].astype(mx.float32));assert v.shape==(2560,) and np.isfinite(v).all()
   info=dict(index=i,action=a,kind='real',prompt_sha256=hashlib.sha256(text.encode()).hexdigest(),cache=cache is not None,branch=branch)
   dst=out/f'{i:02d}_{a}_real.npz'
   with dst.open('xb') as f:np.savez_compressed(f,hidden=v,ids=np.array(ids,np.int32),info=json.dumps(info),text=text)
   with np.load(dst) as t0:
    assert np.array_equal(t0['hidden'],v) and np.array_equal(t0['ids'],ids) and str(t0['text'])==text and json.loads(str(t0['info']))==info
   recs[dst.name]=dig(dst)
   if len(recs)==1:
    try:r.forward([-1])
    except ValueError as ex:assert 'unavailable input token' in str(ex)
    else:raise RuntimeError('invalid input accepted')
    print('first input valid, wrong token blocked',len(ids),len(v),flush=True)
   del cache,z,logits
   if len(recs)%10==0 or len(recs)<3: print(branch,len(recs),round(time.monotonic()-st,3),mx.get_peak_memory(),flush=True)
 expected={f'{i:02d}_{a}_real.npz' for i in range(65) for a in range(2)}
 assert set(recs)==expected and {f.name for f in out.glob('*_real.npz')}==expected
 with (out/'done.json').open('x') as f:
  json.dump(dict(branch=branch,records=recs,seconds=time.monotonic()-st,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,peak_mlx=mx.get_peak_memory()),f,indent=2)
if __name__=='__main__':run(Path(sys.argv[1]),sys.argv[2])
