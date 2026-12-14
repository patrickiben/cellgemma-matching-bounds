import sys,os,subprocess,time,json,csv,gzip,hashlib
from pathlib import Path
from fetch import BASE
from local import stream
from cohort import check
import numpy as np
def second(d,p,exe):
    p.mkdir(exist_ok=False)
    gene=list(csv.DictReader(gzip.open(d/'genemeta.gz','rt')))
    raw=[];meta=[];link={}
    with gzip.open(d/'cellmeta.gz','rt') as f:
        for x in csv.DictReader(f):
            key=x['Donor'],x['Cell_type'],x['Cell_state'],x['Time_point']
            raw.append(key)
            link.setdefault(key,len(link))
            meta.append([float(x[k]) for k in ['total_counts','n_genes_by_counts','n_counts','percent_mito']+['pct_counts_in_top_'+str(j)+'_genes' for j in [50,100,200,500]]])
    keys=sorted(link);idx={k:i for i,k in enumerate(keys)}
    side=p/'groups_sorted';side.write_text(str(len(keys))+'\n'+' '.join(str(int(g["index"].startswith("MT-"))) for g in gene)+'\n'+'\n'.join(str(idx[k]) for k in raw)+'\n')
    np.savez(p/'checkmeta.npz',meta=np.array(meta),order=np.array([idx[k] for k in link]))
    started=time.monotonic();sha=hashlib.sha256()
    with subprocess.Popen([str(exe),str(side),str(p/'alternative.bin')],stdin=subprocess.PIPE) as a:
        for j,b in enumerate(stream(BASE+'.mtx.gz',5211165392,width=24*1024**2,jobs=4)):
            sha.update(b);a.stdin.write(b)
            if j%24==0:print(j,round(time.monotonic()-started,2),flush=True)
        a.stdin.close();check(a.wait()==0,'alternate parse')
    check(sha.hexdigest()=='7687c11b32cd55e10650635e3ea8ffd9059f36e76c4c295dbc59859e5eec9684','sha')
    (p/'sha256').write_text(sha.hexdigest())
    print('verified',sha.hexdigest(),time.monotonic()-started)
if __name__=='__main__':second(*map(Path,sys.argv[1:]))
