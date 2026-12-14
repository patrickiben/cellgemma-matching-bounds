"""Read published HDF5 observation axes over HTTP without loading expression from X."""
import re,os,sys,io,pathlib,json,subprocess,time,hashlib,gzip
import h5py,numpy as np
from pathlib import Path
from urllib.request import Request,urlopen
from functools import lru_cache
class Ranges(io.RawIOBase):
 def __init__(self,url):
    self.url=url
    with urlopen(Request(url,method='HEAD'),timeout=20) as f:self.size=int(f.headers['Content-Length']);self.etag=f.headers['ETag']
    self.pos=0;self.bytes=0
 def seekable(self):return True
 def readable(self):return True
 def seek(self,offset,whence=0):
    if whence==0:self.pos=offset
    if whence==1:self.pos+=offset
    if whence==2:self.pos=self.size+offset
    return self.pos
 def tell(self):return self.pos
 @lru_cache(maxsize=32)
 def fetch(self,start):
    end=min(self.size-1,start+2**22-1)
    for i in range(4):
        try:
            req=Request(self.url,headers={'Range':f'bytes={start}-{end}','If-Match':self.etag})
            with urlopen(req,timeout=35) as f:
                if f.status!=206 or f.headers['Content-Range']!=f'bytes {start}-{end}/{self.size}' or f.headers['ETag']!=self.etag:raise ValueError('range')
                block=f.read()
                if len(block)!=end-start+1:raise ValueError('response short')
                self.bytes+=len(block)
                return block
        except Exception:
            if i==3:raise
            time.sleep(i+1)
 def readinto(self,b):
    n=min(len(b),self.size-self.pos);j=0
    while j<n:
        k=self.pos//2**22*2**22
        bb=self.fetch(k);sz=min(n-j,k+len(bb)-self.pos)
        b[j:j+sz]=bb[self.pos-k:self.pos-k+sz]
        j+=sz;self.pos+=sz
    return j
urls={'rest':'restingCells_CD4only','16h':'stimulatedCells_highlyActiveCD4_16h','40h':'stimulatedCells_highlyActiveCD4_40h','5d':'stimulatedCells_highlyActiveCD4_5d','low':'stimulatedCells_lowlyActiveCD4'}
def collect(tag,d):
    st=time.monotonic()
    url='https://trynkalab.cog.sanger.ac.uk/'+urls[tag]+'_HVGs_processed.h5ad'
    r=Ranges(url)
    with h5py.File(r,'r') as f:
        obs=f['obs']
        if isinstance(obs,h5py.Dataset):
            key='index'; cols=list(obs.dtype.names)
            extract=obs.fields(['index','total_counts','n_genes_by_counts'])[:]
            ids=[v.decode() for v in extract['index']]
            totals=extract['total_counts'];det=extract['n_genes_by_counts']
            nvar=len(f['var']);rn=None
        else:
            key=obs.attrs['_index'];cols=list(obs.keys())
            ids=obs[key].asstr()[:];totals=obs['total_counts'][:];det=obs['n_genes_by_counts'][:]
            nvar=len(f['var'][f['var'].attrs['_index']])
            rn=len(f['raw']['var'][f['raw']['var'].attrs['_index']]) if 'raw' in f and 'var' in f['raw'] else None
        print(tag,len(ids),nvar,rn,flush=True)
        body=''.join(f'{i}\t{int(j)}\t{int(k)}\n' for i,j,k in zip(ids,totals,det)).encode()
        rec=dict(tag=tag,url=url,etag=r.etag,bytes=r.size,bytes_read=r.bytes,n=len(ids),axis=key,var=nvar,raw_var=rn,
           columns=cols,sha256=hashlib.sha256(body).hexdigest(),elapsed=time.monotonic()-st)
        with gzip.open(d/(tag+'.txt.gz'),'xb') as h:h.write(body)
        with (d/(tag+'.json')).open('x') as h:json.dump(rec,h,indent=2)
        print('recorded',tag,r.bytes,round(time.monotonic()-st,2),flush=True)
    r.fetch.cache_clear()
if __name__=='__main__':
    for tag in sys.argv[2:]:collect(tag,Path(sys.argv[1]))
