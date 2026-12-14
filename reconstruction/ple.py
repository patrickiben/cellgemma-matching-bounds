"""Stream the official embedding shard once. Retain exact BF16 rows for a closed input alphabet.
All model forward calls MUST check the lookup before evaluating. No vocabulary renormalization.
"""
import json,os,hashlib,struct,sys,time,gzip,csv
from pathlib import Path
import numpy as np
from tokenizers import Tokenizer
from fetch import HF,filemeta
from local import stream
from cohort import check
KEY='model.embed_tokens_per_layer.weight'
PROMPT=("Examine how the single-cell sample, captured in 'Source:', responds "
        "transcriptionally to the perturbation under the stated experimental "
        "conditions. You are given the dataset-wide average prediction in 'Mean "
        "Global prediction:' and you need to predict the residual from that mean "
        "to the true final expression.")
CONDITION='anti-CD3/anti-CD28 stimulation'
def wrap(condition,source,prior):
    return (f'<bos><|turn>user\n{PROMPT}\n\n{condition}\n\nSource: {source}\n\n'
            f'Mean Global prediction: {prior}\nTarget: <turn|>\n<|turn>model\n')
def build(d,s):
    t=Tokenizer.from_file(str(d/'official/tokenizer.json'))
    ids=set(range(4096))|set(range(262144,282240))|set(range(236726,237010))
    genes=list(json.load(open(d/'official/decoders/parse/mean_delta_global.json')))
    genes.extend(json.load(open(d/'official/controls_sample.json'))['tahoe']['genes'])
    for c in (CONDITION,'vehicle','unstimulated','CD3/CD28 activation','Drug name:'):
        ids.update(t.encode(wrap(c,' '.join(genes),' '.join(genes)),add_special_tokens=False).ids)
    for s0 in ('+','-',' +',' -',' +CD4 -CD4','+CD4 -CD4','<turn|>','<eos>'):
        ids.update(t.encode(s0,add_special_tokens=False).ids)
    rows=np.array(sorted(ids),np.uint32); print('retaining',len(rows),'rows',flush=True)
    n='model-00002-of-00003.safetensors';meta=filemeta(d)[n];h=hashlib.sha256()
    st=time.monotonic();pos=0;carry=b'';written=0
    for i,b in enumerate(stream(HF+n,meta['size'])):
        h.update(b)
        if i==0:
            length=struct.unpack('<Q',b[:8])[0];head=json.loads(b[8:8+length])
            check(set(head)-{'__metadata__'}=={KEY},'embedding shard')
            p=head[KEY];nr,ncol=p['shape'];check((nr,ncol,p['dtype'])==(282240,10752,'BF16'),'shape')
            check(p['data_offsets']==[0,nr*ncol*2],'offsets')
            data=np.empty((len(rows),ncol),dtype='<u2');b=b[length+8:]
        b=carry+b;r=len(b)//(ncol*2);carry=b[r*ncol*2:]
        v=np.frombuffer(b,dtype='<u2',count=r*ncol).reshape(r,ncol)
        j0,j1=np.searchsorted(rows,[pos,pos+r])
        data[j0:j1,:]=v[rows[j0:j1]-pos,:];written+=j1-j0;pos+=r
        if i%24==0:print(pos,written,round(time.monotonic()-st,2),flush=True)
    check(not carry and pos==nr and written==len(rows) and h.hexdigest()==meta['lfs']['sha256'],'full embedding hash')
    path=s/'ple.npz'
    with path.open('xb') as f:np.savez(f,ids=rows,values=data)
    record={'file':n,'verified_full_sha256':h.hexdigest(),'retained':len(rows),'subset_sha256':hashlib.file_digest(path.open('rb'),'sha256').hexdigest(),'width':ncol}
    with (s/'ple.json').open('x') as f:json.dump(record,f,indent=2)
    print(record)
if __name__=='__main__':build(*map(Path,sys.argv[1:]))
