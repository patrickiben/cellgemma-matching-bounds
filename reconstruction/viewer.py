from pathlib import Path
import sys,json,gzip,hashlib,h5py
import numpy as np
from download_obs import urls
d=Path(sys.argv[1]);out=d/'data/viewer';out.mkdir()
for tag,stem in urls.items():
 p=d/'view_inputs/viewer'/(tag+'.h5ad')
 with p.open('rb') as f:digest=hashlib.file_digest(f,'sha256').hexdigest()
 with h5py.File(p,'r') as f:
  obs=f['obs']
  if isinstance(obs,h5py.Dataset):
   sub=obs.fields(['index','total_counts','n_genes_by_counts'])[:]
   ids=[v.decode() for v in sub['index']];totals=sub['total_counts'];det=sub['n_genes_by_counts'];nvar=len(f['var'])
  else:
   ids=obs[obs.attrs['_index']].asstr()[:];totals=obs['total_counts'][:];det=obs['n_genes_by_counts'][:]
   nvar=len(f['var'][f['var'].attrs['_index']])
  body=''.join(f'{i}\t{int(j)}\t{int(k)}\n' for i,j,k in zip(ids,totals,det,strict=True)).encode()
  record=dict(url='https://trynkalab.cog.sanger.ac.uk/'+stem+'_HVGs_processed.h5ad',n=len(ids),var=nvar,etag=None,file_sha256=digest,sha256=hashlib.sha256(body).hexdigest())
  with gzip.open(out/(tag+'.txt.gz'),'xb') as h:h.write(body)
  with (out/(tag+'.json')).open('x') as h:json.dump(record,h,indent=2)
  print(tag,record,flush=True)
