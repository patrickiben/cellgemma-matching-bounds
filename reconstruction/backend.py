"""Exact BF16 checkpoint weights with index-checked PLE input lookup on Apple silicon."""
import json,numpy as np,sys,hashlib,time,copy
from pathlib import Path
import mlx.core as mx
from mlx_lm.models.gemma4_text import Model,ModelArgs,logit_softcap
from mlx_lm.sample_utils import make_sampler
from tokenizers import Tokenizer
from fetch import filemeta
from ple import KEY,wrap,CONDITION
from cohort import check

def dig(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def top(v,genes):
    return ' '.join(genes[i] for i in np.argsort(v)[::-1][:1000] if v[i]>0)
def buildprompt(genes,source,prior,condition=CONDITION):
    check(len(genes)==len(source)==len(prior) and len(set(genes))==len(genes),'axes')
    check(np.all(np.isfinite(source)) and np.min(source)>=0 and np.all(np.isfinite(prior)),'bad input')
    b=np.maximum(0,source+prior)
    a1=top(source,genes);a2=top(b,genes)
    check(len(a1.split())==len(a2.split())==1000,'support')
    return wrap(condition,a1,a2)
class Runtime:
    def __init__(self,d,s):
        o=d/'official';m=filemeta(d)
        self.t=Tokenizer.from_file(str(o/'tokenizer.json'));mx.set_cache_limit(2*2**30)
        self.eos={self.t.token_to_id(k) for k in ('<eos>','<turn|>')}
        self.lookup=np.full(282240,-1,np.int32)
        pack=json.loads((s/'ple.json').read_text())
        check(pack['subset_sha256']==dig(s/'ple.npz') and pack['verified_full_sha256']==m[pack['file']]['lfs']['sha256'],'PLE hash')
        with np.load(s/'ple.npz') as z:
            ids=z['ids'];self.lookup[ids]=np.arange(len(ids));values=mx.array(z['values']).view(mx.bfloat16)
        args=json.loads((o/'config.json').read_text());args['vocab_size_per_layer_input']=len(ids)
        self.model=Model(ModelArgs.from_dict(args));w={KEY:values}
        for j in (1,3):
            fn=f'model-{j:05}-of-00003.safetensors'
            check(dig(s/fn)==m[fn]['lfs']['sha256'],'model shard')
            w.update(mx.load(str(s/fn)))
        index=json.loads((o/'model.safetensors.index.json').read_text())['weight_map']
        check(set(w)==set(index),'checkpoint keys')
        self.model.load_weights(list(w.items()),strict=True);self.model.eval();mx.eval(self.model.parameters())
    def forward(self,ids,cache=None):
        x=np.array(ids,dtype=np.int32)
        check(np.all((0<=x)&(x<len(self.lookup))) and np.all(self.lookup[x]>=0),'unavailable input token')
        m=self.model.model
        p=m._get_per_layer_inputs(mx.array(self.lookup[x][None,:]))
        z=m(mx.array(x[None,:]),cache=cache,per_layer_inputs=p)[:, -1,:]
        logits=logit_softcap(self.model.final_logit_softcapping,m.embed_tokens.as_linear(z))
        mx.eval(z,logits)
        return z,logits
    def encode(self,text):
        seq=self.t.encode(text,add_special_tokens=False).ids
        check(seq[0]==2 and seq.count(2)==1 and len(seq)<8192 and seq[-3:]==[105,4368,107],'turn format')
        return seq
    def probe(self,ids,n=0,seed=13):
        cache=self.model.make_cache() if n else None
        z,y=self.forward(ids,cache=cache)
        out=[]
        if n:
            sampler=make_sampler(temp=.7,top_k=64,top_p=.95);mx.random.seed(seed)
            l=y
            for step in range(n):
                token=int(sampler(l.astype(mx.float32)-mx.logsumexp(l.astype(mx.float32),axis=-1,keepdims=True)).item())
                if token in self.eos:break
                out.append(token)
                if step+1<n:_,l=self.forward([token],cache=cache)
        return np.array(z[0].astype(mx.float32)),np.array(y[0].astype(mx.float32)),self.t.decode(out,skip_special_tokens=True),len(out)
if __name__=='__main__':
    d,s=map(Path,sys.argv[1:3]);st=time.monotonic();r=Runtime(d,s)
    print('loaded',time.monotonic()-st,mx.get_peak_memory(),flush=True)
    cell=json.load(open(d/'official/controls_sample.json'))['tahoe']
    genes=np.array([i.upper() for i in cell['genes']]);source=np.array(cell['cells'][0]['expression'],np.float32)
    # Plumbing control only. No biological interpretation or assay claim.
    seq=r.encode(buildprompt(genes,source,np.zeros_like(source),'unstimulated'))
    st=time.monotonic()
    for ids,n in [(seq[:48],0),(seq,10),(seq,0)]:
        z,y,text,num=r.probe(ids,n)
        print(len(ids),round(time.monotonic()-st,4),mx.get_peak_memory(),y.max(),int(y.argmax()),repr(text),num,flush=True)
        st=time.monotonic()
