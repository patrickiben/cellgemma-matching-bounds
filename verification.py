"""Verify the published trial design ranking from the three saved matrices and test the alternate exponent."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys,json,math,statistics as st,itertools as it
root=Path(sys.argv[1])
if not __debug__: raise RuntimeError('assertions required')
assert root.is_absolute() and root.resolve()==root and len(sys.argv)==2
def readcsv(path):
    with path.open() as handle:return list(csv.DictReader(handle))
def normalized(x):return [z/sum(x) for z in x]
def matrix(rows,cols):return [[float(row[k]) for row in rows] for k in cols]
def span(x):return [(y-min(x))/(max(x)-min(x)) for y in x]
def diversity(x):
    p=[v/(sum(x)+1e-9) for v in x]
    return 1+sum(v*math.log(v+1e-12) for v in p)/math.log(len(x))
def ranks(scores):
    assert len(scores)==len(set(scores))==344
    return [sorted(scores,reverse=True).index(v)+1 for v in scores]
def foldcheck(group):
    def subset(name):return [row for row in readcsv(root/'crt'/name) if row['fold']==group]
    matrix_in=subset('designs.csv'); ref=subset('reference_plans.csv'); values=subset('weights.csv')
    assert len(matrix_in)==344 and len(ref)==1000 and len(values)==10
    assert [int(x['index']) for x in matrix_in]==list(range(1,345))
    assert [v['metric'] for v in values if float(v['weight'])==0]==['partitionBIC']
    assert len({v['partitionBIC'] for v in ref+matrix_in})==1
    labels=[v['metric'] for v in values if v['metric']!='partitionBIC']
    def rescale(col,reference,name):
        mu,sd=st.mean(reference),st.stdev(reference)
        return [(1 if name=='density' else -1)*(v-mu)/sd for v in col]
    z=[rescale(a,b,name)
       for name,a,b in zip(labels,matrix(matrix_in,labels),matrix(ref,labels))]
    minmax=list(map(span,z))
    critic=normalized([st.stdev(a)*sum(1-st.correlation(a,b) for b in minmax) for a in minmax])
    entropy=normalized(list(map(diversity,minmax)))
    product=[max(a,1e-6)*max(b,1e-6) for a,b in zip(critic,entropy)]
    weights=normalized([t**(1/3) for t in product])
    square=normalized(list(map(math.sqrt,product)))
    def calc(w):return [sum(a*b for a,b in zip(row,w)) for row in zip(*z)]
    expected=[float(v['weight']) for v in values if v['metric']!='partitionBIC']
    werr=max(abs(a-b) for a,b in zip(weights,expected))
    serr=max(abs(a-float(b['composite'])) for a,b in zip(calc(weights),matrix_in))
    assert werr<1e-11 and serr<1e-10,(werr,serr)
    published=json.loads((root/'calculation'/(group+'.ranking.json')).read_text())
    used=[x for x in scores if x['fold']==group]
    r3,r2=ranks(calc(weights)),ranks(calc(square))
    assert [(x[0],x[3]) for x in published]==[(x['index'],x['crt']) for x in used]==list(enumerate(r3,1))
    print(group,'max errors',werr,serr,'top 40 entries replaced',sum(a<=40<b for a,b in zip(r3,r2)),'top indices',r3.index(1)+1,r2.index(1)+1)
    return dict(cube=r3,square=r2,weights=weights,alt=square)
scores=json.loads((root/'calculation/scores.json').read_text())
groups=['BC','D','HIJKL','NOP','Q','T']
plan=json.loads((root/'study/split.json').read_text())
assert sorted(set(plan['group']))==groups and len(scores)==6*344
for branch in ['main','view']:
    rows=readcsv(root/'study'/branch/'decisions.csv')
    assert len(rows)==65 and [(int(v['dev_id']),v['fold']) for v in rows]==list(enumerate(plan['group']))
    print(branch,'disagreements',[i for i,v in enumerate(rows) if v['T0']!=v['T1']])
radii=json.loads((root/'study/main/stress/radii.json').read_text())
for i in [8,11]:
    entry,=[r for r in radii if r['t']==[i,0]]
    d,hi=entry['d'],entry['hi']
    t=F(-d,hi-d)
    assert t==F(entry['radius']) and not entry['closed'] and entry['prior']==0 and d<0<hi and d+(hi-d)*t==0
    print(i,'strict',t,100*float(t))
# Independently enumerate every nonempty set of one to four vertices on a small integer grid.
# Compare strict attainment on the primal face with uniqueness on the dual envelope.
count=0
for size in range(1,5):
    for vertices in it.combinations(list(it.product(range(-1,3),repeat=2)),size):
        knots={F(0),F(1)}
        for (x,y),(u,v) in it.combinations(vertices,2):
            if x-y!=u-v:
                a=F(v-y,x-y-u+v)
                if 0<a<1:knots.add(a)
        objective={a:max(y+a*(x-y) for x,y in vertices) for a in knots}
        w=min(objective.values())
        opt={a for a in knots if objective[a]==w}
        feasible=[F(x) for x,y in vertices if y>=w]
        for (x,y),(u,v) in it.combinations(vertices,2):
            if min(y,v)<w<max(y,v):feasible.append(x+(w-y)*(u-x)/(v-y))
        assert feasible and (max(feasible)>w)==(opt=={0})
        if opt=={0}: assert any(x>w and y==w for x,y in vertices)
        count+=1
print('Dual vs primal cases',count)
print(json.dumps({key:foldcheck(key) for key in groups}))
