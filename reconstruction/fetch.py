"""Pinned public metadata and checkpoint shards. Complete-file digests before use."""
from pathlib import Path
import os,json,subprocess,sys,shutil,hashlib,time
from blocks import stream
REV='6212145e0131d3744171739ea5232afc6aaa7c76'
HF='https://huggingface.co/google/cellgemma-e4b/resolve/'+REV+'/'
BASE='https://trynkalab.cog.sanger.ac.uk/3obj/phase2_data_qced_cells_cellCycleScored'
def verify(b,m):
    if m.get('lfs'):return hashlib.sha256(b).hexdigest()==m['lfs']['sha256']
    return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==m['blobId']
def filemeta(d):
    p=d/'official/files.json'
    if not p.exists():
        p.parent.mkdir(parents=True,exist_ok=True)
        p.write_bytes(subprocess.check_output(['curl','-q','-fsSL','--retry','3','https://huggingface.co/api/models/google/cellgemma-e4b/revision/'+REV+'?blobs=true']))
    j=json.loads(p.read_bytes())
    if j['sha']!=REV:raise ValueError('revision')
    return {s['rfilename']:s for s in j['siblings']}
def get(d,files):
    meta=filemeta(d)
    for f in files:
        dest=d/'official'/f
        dest.parent.mkdir(parents=True,exist_ok=True)
        m=meta[f]
        if not dest.exists():
            b=subprocess.check_output(['curl','-q','-fsSL','--retry','3','--max-time','150',HF+f])
            if not verify(b,m): raise ValueError(f)
            with dest.open('xb') as h:h.write(b)
        if not verify(dest.read_bytes(),m):raise ValueError(f)
        print('verified',f,flush=True)
def fetch_shard(d,s,j):
    name=f'model-{j:05}-of-00003.safetensors'
    m=filemeta(d)[name]; t=time.monotonic(); size=m['size']
    dest=s/name
    if not dest.exists():
        if shutil.disk_usage(s).free < size+6*2**30:raise OSError('Keep 6 GiB free')
        tmp=s/(name+'.part')
        h=hashlib.sha256();r=0
        with tmp.open('xb') as fo:
            for b in stream(HF+name,size):
                h.update(b);fo.write(b);r+=len(b)
                if r%(512*2**20)==0:print(name,r,round(time.monotonic()-t,2),flush=True)
        if h.hexdigest()!=m['lfs']['sha256']:raise ValueError('shard hash')
        tmp.rename(dest)
    with dest.open('rb') as fh:
        if hashlib.file_digest(fh,'sha256').hexdigest()!=m['lfs']['sha256']:raise ValueError('disk hash')
    print('verified',name,time.monotonic()-t,flush=True)
if __name__=='__main__':
    d,s=map(Path,sys.argv[1:3])
    get(d,['README.md','config.json','tokenizer.json','tokenizer_config.json','model.safetensors.index.json','generation_config.json','decoders/parse/config.json','decoders/parse/mean_delta_global.json','decoders/parse/model.safetensors','controls_sample.json'])
    for j in sys.argv[3:]:fetch_shard(d,s,int(j))
