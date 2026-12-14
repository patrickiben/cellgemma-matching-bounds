"""Join viewer barcodes to the combined Sanger release, independent of any model or prediction."""
import csv,gzip,sys,hashlib,json,collections
from pathlib import Path
import numpy as np
d,p,out=map(Path,sys.argv[1:])
def need(v):
    if not v:raise ValueError('invalid join')
def sha(b):return hashlib.sha256(b).hexdigest()
pool={};rec={}
for tag in ('rest','16h','40h','5d','low'):
    x=json.loads((d/'viewer'/(tag+'.json')).read_text())
    content=gzip.open(d/'viewer'/(tag+'.txt.gz'),'rb').read()
    need(sha(content)==x['sha256'])
    rows=content.decode().splitlines()
    need(len(rows)==x['n'])
    for row in rows:
        i,s,g=row.split('\t')
        need(i not in pool);pool[i]=(tag,int(s),int(g))
    rec[tag]={k:x[k] for k in ('url','n','var','etag','sha256')}
n=len(pool); kept=[];donors={}; sizes=collections.Counter(); types=collections.Counter();checks=collections.Counter()
support=collections.Counter();q=collections.Counter()
with gzip.open(d/'cellmeta.gz','rt') as f:
    for r in csv.DictReader(f):
        i=r['index']; b=r['Cell_state'];t=r['Time_point'];pop=r['Cell_type'];j=donors.setdefault(r['Donor'],len(donors))
        kept.append(i in pool)
        key=j,pop,b,t;support[key]+=1
        if not kept[-1]:continue
        tag,s,g=pool.pop(i)
        checks['umi_match']+=int(float(r['total_counts']))==s
        checks['det_match']+=int(r['n_genes_by_counts'])==g
        types[tag+'_'+b+'_'+t]+=1
        need((tag=='rest' and b=='uns' and t=='16h') or (b=='stim' and tag in (t,'low')))
        sizes[key]+=1
need(len(kept)==713403 and len(donors)==106 and not pool and sum(kept)==n)
def elig(c):
    return set(j for j in range(106) if all(c[j,k,a,t]>=100 for k in ('CD4_Naive','CD4_Memory') for a,t in [('uns','16h'),('stim','16h'),('stim','40h'),('stim','5d')]))
old=elig(support);new=elig(sizes);plan=json.load(open(p/'split.json'));dev=set(plan['dev'])
need(len(old)==81 and dev<=old and new<=old)
check=collections.Counter(plan['group'][k] for k,i in enumerate(plan['dev']) if i in new)
mask=np.array(kept,'u1')
res=dict(views=rec,unique=n,not_matched=len(pool),metadata_comparisons=checks,stages=types,
    mask_sha256=sha(mask.tobytes()),eligible_100_all8=len(new),development_eligible=len(new & dev),
    reserved_eligible=len(new-dev),development_by_group=check,original_development_n=len(dev),
    unfiltered_cell_total=len(mask),excluded=len(mask)-n,
    source_total_655349=n==655349)
with (d/'viewer/mask.bin').open('xb') as f:f.write(mask.tobytes())
with out.open('x') as f:json.dump(res,f,indent=2)
print({k:v for k,v in res.items() if k!='views'})
