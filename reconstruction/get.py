import sys, hashlib,json,shutil,time
from pathlib import Path
from blocks import stream,block
from fetch import get,fetch_shard,filemeta,BASE,HF
from cohort import fetch_data
from download_obs import urls
def download(url,path,size,digest=None):
    if path.exists():raise FileExistsError(path)
    part=path.with_suffix(path.suffix+'.part'); t=time.monotonic()
    sha=hashlib.sha256()
    with part.open('xb') as f:
        for b in stream(url,size):
            f.write(b);sha.update(b)
            if f.tell()%(512*2**20)==0:print(path.name,f.tell(),time.monotonic()-t,flush=True)
    if (digest and sha.hexdigest()!=digest) or part.stat().st_size!=size: raise ValueError('raw hash or length')
    with part.open('rb') as f:
        if hashlib.file_digest(f,'sha256').digest()!=sha.digest():raise OSError('readback')
    part.rename(path)
    print(url,path.name,size,sha.hexdigest(),round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    d=Path(sys.argv[1]);assert d.is_absolute() and not d.is_symlink()
    if shutil.disk_usage(d).free<40*2**30:raise OSError('space')
    for step in sys.argv[2:]:
        if step=='meta':
            get(d,['config.json','tokenizer.json','tokenizer_config.json','model.safetensors.index.json','generation_config.json','decoders/parse/config.json','decoders/parse/mean_delta_global.json','controls_sample.json'])
            fetch_data(d)
        elif step=='matrix':
            download(BASE+'.mtx.gz',d/'cells.mtx.gz',5211165392,'7687c11b32cd55e10650635e3ea8ffd9059f36e76c4c295dbc59859e5eec9684')
        elif step in ('1','2','3'):fetch_shard(d,d,int(step))
        else:
            n=dict(rest=742053546,**{'16h':852199181,'40h':960749397,'5d':1107695269,'low':192025504})[step]
            download('https://trynkalab.cog.sanger.ac.uk/'+urls[step]+'_HVGs_processed.h5ad',d/'viewer'/(step+'.h5ad'),n)
