"""Use only counts of cells, group keys and technical metadata to freeze a development split."""
import numpy as np,hashlib,json,sys,itertools,csv,gzip
from collections import defaultdict,Counter
from pathlib import Path
from cohort import cells,SCHEMA,check,fetch_data
def partition(d):
    fetch_data(d); cohorts={};links=defaultdict(set);members=defaultdict(set);sizes=Counter()
    for donor,p,s,t,b,sm,pl,n,k,bc in cells(d):
        j=cohorts.setdefault(donor,len(cohorts));members[b].add(j)
        for key in [('plate',pl),('sample',sm),('donor',j)]:links[key].add(b)
        sizes[j,SCHEMA.index((p,s,t))]+=1
    # Merge transitive overlap over the full available metadata, even outside the eligible donors.
    components=[{k} for k in members]
    for v in links.values():
        overlaps=[g for g in components if v&g]
        components=[g for g in components if not v&g]+[set.union(*overlaps)]
    mapping={b:''.join(sorted(g)) for g in components for b in g}
    check(all(len({mapping[b] for b in v})==1 for v in links.values()),'overlap')
    ok={j for j in range(len(cohorts)) if min(sizes[j,i] for i in range(8))>=100}
    groups={j:mapping[b] for b,js in members.items() for j in js if j in ok}
    hist=Counter(groups.values())
    # Two independent components nearest one-fifth of eligible subjects. Hash breaks ties.
    def rank(t):
        return (abs(sum(hist[k] for k in t)*5-len(ok)),hashlib.sha256(('pilot-v1:'+','.join(t)).encode()).hexdigest())
    withheld=min(itertools.combinations(sorted(hist),2),key=rank)
    dev=[j for j in sorted(ok) if groups[j] not in withheld]
    check(len(ok)==81 and len(set(groups.values()))>=5,'eligibility')
    return dict(rule='connected plate, sample and culture batch groups, threshold 100 in all eight strata',eligible=len(ok),group_sizes=dict(sorted(hist.items())),
        reserved_groups=withheld,reserved_n=len(ok)-len(dev),dev=dev,group=[groups[j] for j in dev],n=len(dev))
def panels(d):
    rows=list(csv.DictReader(gzip.open(d/'genemeta.gz','rt')))
    named=[x['index'] for x in rows]
    panel=json.load(open(d/'immune.json'))['components']
    axis=sorted(set(sum(panel.values(),[]))&set(named))
    shared=[i for i,g in enumerate(named) if g in axis]
    prior={k.upper():v for k,v in json.load(open(d/'official/decoders/parse/mean_delta_global.json')).items()}
    cols=[j for j,r in enumerate(rows) if r['biotype']=='protein_coding' and r['index'].upper() in prior]
    symbols=np.array([named[j].upper() for j in cols])
    # Priors apply on precisely the same axis used for source ranking.
    return np.array(shared),np.array([named[j] for j in shared]),np.array(cols),symbols,np.array([prior[x] for x in symbols],np.float32)
def gather(d,plan,stages):
    # No outcome column in the pre-reveal process.
    with np.load(d/'mtx/counts.npz') as f:
        keys=f['keys']; ind={tuple(k):i for i,k in enumerate(keys)}
        ix=np.array([[[ind[j,4*p+i] for i in stages] for p in range(2)] for j in plan['dev']])
        check(len(np.unique(ix))==ix.size and np.min(f['cells'][ix])>=100,'support')
        return f['x'][ix]
if __name__=='__main__':
    d,out=map(Path,sys.argv[1:])
    info=partition(d);print({k:v for k,v in info.items() if k not in ('dev','group')})
    with out.open('x') as f:json.dump(info,f,indent=2)
