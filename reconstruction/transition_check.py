"""Audit the six learned margins on every donor using feature matrices and explicit future draws.
No pilot module imports. The raw reference counts, module definitions and stored activations are shared.
"""
from pathlib import Path
import hashlib,json,numpy as np,sys,csv,gzip
from scipy.spatial.distance import cdist
def demand(ok,why):
    if not ok:raise ValueError(why)
def reconstruct(d,p):
    plan=json.load(open(p/'split.json'));n=plan['n']
    genes=list(csv.DictReader(gzip.open(d/'genemeta.gz','rt')))
    symbols=[i['index'] for i in genes]
    components=list(json.load(open(d/'immune.json'))['components'].values())
    use=[i for i,k in enumerate(symbols) if any(k in c for c in components)]
    mu={g.upper():float(v) for g,v in json.load(open(d/'official/decoders/parse/mean_delta_global.json')).items()}
    vocab=[i for i,k in enumerate(symbols) if k.upper() in mu and genes[i]['biotype']=='protein_coding']
    prior=np.array([mu[symbols[k].upper()] for k in vocab],np.float32)
    data=np.load(d/'mtx/counts.npz')
    bykey={tuple(key):row.astype(float) for key,row in zip(data['keys'],data['x'])}
    blocks=[]
    for a in range(2):
        channels=[]
        for time in range(4):
            q=np.stack([bykey[i,4*a+time] for i in plan['dev']])
            channels.append(np.log2(0.5+1e6*q[:,use]/q.sum(1)[:,None]))
            if time==0:source=q[:,vocab]
        base,early,middle,end=channels
        delta=early-base
        groups=np.column_stack([delta[:,[symbols[i] in c for i in use]].mean(1) for c in components])
        source=np.log1p(52998*source/source.sum(1)[:,None]).astype(np.float32)
        def ranks(z):
            x=np.zeros_like(z,dtype='f8')
            for i,row in enumerate(z):x[i,row.argsort()[-1000:]]=np.arange(1,1001)
            return x
        vec=np.stack([np.load(d/'early'/f'{j:02d}_{a}_real.npz')['hidden'] for j in range(n)]).astype('f8')
        blocks.append([delta,base,groups,ranks(source),ranks(np.maximum(0,source+prior)),vec,middle-base,end-base])
    return np.asarray(plan['group']),[np.hstack(z) for z in zip(*blocks)]
def run(d,p,ledger,out):
    g,b=reconstruct(d,p)
    X=b[:6];U,V=np.hsplit(b[6],2);Y=b[7];n=len(Y)
    # Full pair distances. Training submatrices alone set scaling and prediction coefficients.
    dist={id(w):cdist(w,w,'sqeuclidean') for w in X+[U,V]}
    def get(arms,train,test):
        def matrix(v,x,y):return dist[id(v)][np.ix_(x,y)]
        def std(v):return matrix(v,train,train).mean()/2
        def kernel(x):
            # Obtain product about the training centroid by polarization of distances.
            dm=sum(matrix(w,x,train)/std(w) for w in arms)/len(arms)
            d0=sum(matrix(w,train,train)/std(w) for w in arms)/len(arms)
            return (dm.mean(1,keepdims=True)+d0.mean(0)-d0.mean()-dm)/2,dm
        testK,dd=kernel(test)
        trainK=kernel(train)[0]
        inv=np.linalg.inv(trainK+np.eye(len(train)))
        def fit(z):
            avg=z.mean(0);return avg+testK@inv@(z-avg)
        # Explicit future inputs change only the last observed blocks of the model.
        def varied(z,obs):
            avg=z.mean(0);dual=inv@(z-avg);prod=testK@dual
            for v,simulated in obs:
                centered=v[train]-v[train].mean(0)
                prod=prod+(simulated-v[test])@(centered.T@dual)/(std(v)*len(arms))
            return avg+prod
        return fit,varied,dd
    results={k+str(j):np.zeros(n) for k in 'DTL' for j in (0,1)}
    comparisons=0
    for code in (0,1):
        Z=X[:5+code];obs=X[:3]
        for heldout in np.unique(g):
            tr=np.where(g!=heldout)[0];te=np.where(g==heldout)[0]
            residual=np.zeros_like(Y);innov=np.zeros_like(Y);targets=np.zeros(n)
            for second in np.unique(g[tr]):
                fit=tr[g[tr]!=second];test=tr[g[tr]==second]
                residual[test]=b[6][test]-get(Z,fit,test)[0](b[6][fit])
                innov[test]=Y[test]-get(Z+[U,V],fit,test)[0](Y[fit])
                err=[np.abs(Y[test]-get(obs+[w],fit,test)[0](Y[fit])).mean(1) for w in (U,V)]
                targets[test]=err[0]-err[1]
            short,_,ds=get(Z,tr,te)
            results['D'+str(code)][te]=short(targets[tr])
            da,db=np.hsplit(short(b[6][tr]),2)
            end=get(Z+[U,V],tr,te)[1]
            m0=get(obs+[U],tr,te)[1];m1=get(obs+[V],tr,te)[1];diff=[]
            for k in tr:
                a=da+residual[k,:126];bb=db+residual[k,126:]
                yy=end(Y[tr],[(U,a),(V,bb)])+innov[k]
                e0=np.abs(m0(Y[tr],[(U,a)])-yy).mean(1)
                e1=np.abs(m1(Y[tr],[(V,bb)])-yy).mean(1)
                diff.append(e0-e1);comparisons+=len(te)
            results['T'+str(code)][te]=np.mean(diff,axis=0)
            weights=np.exp(-ds);weights/=weights.sum(1,keepdims=True)
            results['L'+str(code)][te]=(weights*np.asarray(diff).T).sum(1)
    data=list(csv.DictReader(ledger.open()))
    demand(len(data)==n and [x['fold'] for x in data]==list(g),'rows')
    audit=dict(n=n,draw_donor_pairs_across_two_models=comparisons,scope='D, T and L input margins',max_abs_error={})
    for k,v in results.items():
        ref=np.asarray([float(x['delta_'+k]) for x in data])
        err=float(np.max(abs(v-ref)))
        demand(err<1e-9 and np.array_equal(np.sign(v),np.sign(ref)),k)
        audit['max_abs_error'][k]=err
    print(audit)
    with out.open('x') as f:json.dump(audit,f,indent=2)
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
