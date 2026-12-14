"""Apply the CRT design to a partial linkage audit. Pin one side, resolve remaining matchings."""
from measure import load,savecsv,write,Path,S,np,csv,sys,block
from geometry import prices,width_bound,ends,actions,decide
from fractions import Fraction as Q
from collections import defaultdict
from statistics import mean
def audit(root,src,out):
    out.mkdir(exist_ok=False)
    _,g,gates,c=load(root,'main');C=c[1,:,0]-c[1,:,1]
    schemes=list(csv.DictReader((src/'designs.csv').open()))
    detailed=[];stats=[];refs=[];outcomes=defaultdict(list)
    for fold in sorted(set(g)):
        te=[int(i) for i in np.flatnonzero(g==fold) if gates[i][1]]
        train=np.flatnonzero(g!=fold);n=len(train)
        rows=[s for s in schemes if s['fold']==fold]
        assert len(te)>0 and len(rows)==344
        groups={h:np.flatnonzero(g==h) for h in sorted(set(g)-{fold})}
        pairs=[]
        for row in rows:
            A=frozenset(map(int,row['mask'].split('|')))
            B=frozenset(train)-A
            assert A|B==frozenset(train) and abs(len(A)-len(B))<=1
            assert all(abs(len(A.intersection(ids))-len(B.intersection(ids)))<=1 for ids in groups.values())
            pairs.append((A,B))
        # Selection statistic never uses the true matching. Full columns may be shuffled inside a block.
        costs={};edges={}
        for i in te:
          for h,idx in groups.items():
            a=block(C[i],idx);costs[i,h]=a
            edges[i,h]=prices(a)
        mean_edges={h:np.sum([edges[i,h] for i in te],axis=0,dtype=object).tolist() for h in groups}
        def local(ids,U):return tuple(j for j,v in enumerate(ids) if v in U)
        def avg_price(pair):
            return sum(width_bound(mean_edges[h],local(ids,U)) for U in pair for h,ids in groups.items())/(2*S*n*len(te))
        values=[avg_price(pair) for pair in pairs]
        price_order=sorted(range(len(rows)),key=lambda j:values[j])
        ranked=sorted(range(len(rows)),key=lambda j:-float(rows[j]['composite']))
        assert values[price_order[39]]<values[price_order[40]]
        modes=dict(all=list(range(344)),crt=ranked[:40],bound=price_order[:40])
        # Evaluate the full finite design distribution, conditioning on early queries and frozen fits.
        actual=np.empty((len(rows),len(te),2,2))
        for q,i in enumerate(te):
            known=sum(sum(row[j] for j,row in enumerate(costs[i,h])) for h in groups)
            cache={}
            for j,pair in enumerate(pairs):
               for k,U in enumerate(pair): # free side, the other is audited
                  lo=hi=2*known
                  for h,ids in groups.items():
                      ix=local(ids,U)
                      if (h,ix) not in cache:
                          a=costs[i,h]; b=[[a[e][f] for f in ix] for e in ix]
                          (l,r),_=ends(b); fixed=2*sum(a[e][e] for e in ix)
                          assert l<=fixed<=r and Q(r-l,2)<=width_bound(edges[i,h],ix)
                          cache[h,ix]=l-fixed,r-fixed
                      l,r=cache[h,ix];lo+=l;hi+=r
                  assert lo<=2*known<=hi
                  actual[j,q,k]=[(hi-lo)/(2*S*n),int(len(actions(lo,hi,*gates[i]))==1)]
                  # catmech sees only proxy and known entries. Each orientation masks a complementary subset.
                  if j==ranked[0]:
                    for h,ids in groups.items():
                        for a,ii in enumerate(ids):
                            mat=costs[i,h]
                            refs.append(dict(fold=fold,query=i,side=k,scheme=j+1,unit=int(ii),
                              proxy=sum(mat[a])/(S*len(ids)),known='' if ii in U else mat[a][a]/S,
                              prior=gates[i][0],lo=lo/(2*n*S),hi=hi/(2*n*S),identity=known/(S*n)))
        for j in range(len(rows)):
            wid,stable=actual[j].mean(axis=(0,1))
            assert wid<=float(values[j])+1e-13
            detailed.append(dict(fold=fold,scheme=j+1,n=len(te),price=float(values[j]),crt_rank=ranked.index(j)+1,
                bound_rank=price_order.index(j)+1,mean_width=wid,invariant=stable))
        for model,ix in modes.items():
            v=actual[ix].mean(axis=(0,2));outcomes[model].extend(v)
            stats.append(dict(fold=fold,method=model,n=len(te),mean_bound=mean(float(values[j]) for j in ix),
               mean_width=v[:,0].mean(),invariant=v[:,1].mean()))
        print(fold,len(te),[round(r['mean_width'],6) for r in stats[-3:]],flush=True)
    result={model:dict(n=len(v),width=float(np.mean(v,0)[0]),stable=float(np.mean(v,0)[1])) for model,v in outcomes.items()}
    write(out/'results.json',result);print(result)
    for name,v in [('plans',detailed),('folds',stats),('reference',refs)]:savecsv(out/(name+'.csv'),v)
if __name__=='__main__':audit(*map(Path,sys.argv[1:]))
