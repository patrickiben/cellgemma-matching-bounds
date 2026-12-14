"""Recover the four paper tables. No paper digits are used by the generators."""
from pathlib import Path
import csv,json,numpy as np,sys
from fractions import Fraction as Q
from collections import Counter
from itertools import product
if not __debug__:raise RuntimeError('Assertions required')
x=Path(sys.argv[1]);w=x/'compute';s=w/'study';a=w/'calculation'
load=lambda p:json.loads(p.read_bytes())
fmt=lambda q,n=6:f'{float(q):.{n}f}'
mean=lambda t:sum(t,Q(0))/len(t)
table={}
for b in ('main','view'):
 d=s/b;rows=list(csv.DictReader((d/'decisions.csv').open()))
 assert [int(r['dev_id']) for r in rows]==list(range(65))
 q=lambda x:Q.from_float(float(x))
 l=[[q(r['loss_'+j]) for j in 'NM'] for r in rows]
 with np.load(d/'observations.npz') as z:
  assert np.array_equal(np.array(l,dtype=float),z['loss'])
  table[b]=[mean(list(map(q,z['mae_reader_none']))),mean(list(map(mean,l)))]
  for key in ['rule','T0','T1','L0','L1']:
   table[b].append(mean([h[int(r[key])] for h,r in zip(l,rows)]))
  for key in ['T0','T1','L0','L1','T1_shift']:
   for i,r in enumerate(rows):
    c=int(r['missing_M'])-int(r['missing_N']);v=np.sign(z[key][i])
    rule=int(c>0)
    assert int(r[key])==(rule if 10*abs(c)>=126 or not v else int(v>0))
 delta=table[b][3]-table[b][4]
 assert str(delta)==load(d/'stress/summary.json')['nominal']['gain']
 print('Table 1',b,*map(fmt,table[b]),'difference',fmt(delta),'measurement',fmt(table[b][0]-table[b][1]))
 if b=='main':
  primary=rows
  assert all(r['L0']==r['T1']==r['T1_shift'] for r in rows)
  ctrls=load(d/'controls.json');assert Counter(r['mode'] for r in ctrls)==dict(unchanged=1,empty_block=1,permuted=20,noise=20)
  print('controls',Counter(r['mode'] for r in ctrls if not r['changed']),fmt(ctrls[1]['T1']))
d=s/'main';r=load(d/'stress/radii.json');st=load(d/'stress/summary.json')
for i in st['nominal']['ids']:
 pair=r[2*i:2*i+2];assert [e['t'] for e in pair]==[[i,0],[i,1]]
 opp=st['opposite'+str(i)];lam=Q(opp['lam']);assert 0<lam<1 and 0<Q(opp['at'])<1
 report=[q(primary[i]['loss_N'])-q(primary[i]['loss_M'])]+[Q(t['d'],t['m']*2**54) for t in pair]
 print('Table 2',i,*map(fmt,report),*(fmt(100*v,3) for v in [*[Q(t['radius']) for t in pair],Q(opp['at'])]))
env=load(w/'envelope.json')
assert len(env)==4 and Q(env[0]['left'])==0 and Q(env[-1]['right'])==Q(3,25)
for j,t in enumerate(env):
 assert t['left_included']==(j==0) and t['right_included'] and Q(t['left'])<Q(t['right'])
 if j:assert env[j-1]['right']==t['left']
 print('Table 3',fmt(Q(t['right'])*100,3),fmt(Q(t['mean'])))
for eps,key in [(Q(14,1000),'switch11_0'),(Q(12,100),'new')]:
 alt=st[key]; assert Q(alt['at'])<eps<Q(alt['until'])
 acts=[]
 for t,z in zip(r,alt['delta'],strict=True):
  gap=Q(t['d'])+eps*Q(z)
  acts.append(int(gap>0) if gap and t['enabled'] else t['prior'])
 pair=[''.join(map(str,acts[k::2])) for k in range(2)];assert pair==alt['right']['pair']
 changes=[[i for i in range(65) if pair[k][i]!=st['nominal']['pair'][k][i]] for k in range(2)]
 print('Action changes by model',eps,changes)
 if eps==Q(14,1000):assert changes==[[8,11],[]] and pair[0]==pair[1]
f=load(a/'scores.json');g=sorted({r['fold'] for r in f})
assert len(f)==6*344==len({(r['fold'],r['index']) for r in f})
price={};intervals=0
for fold in g:
 members=[i for i,r in enumerate(primary) if r['fold']==fold and int(r['can_change'])]
 keys=set(product(range(1,345),members,(0,1)))
 for line in (a/(fold+'.intervals.jsonl')).open():
  j,i,c,lo,hi,stable=json.loads(line);keys.remove((j,i,c))
  action=lambda x:int(x>0) if x else int(primary[i]['rule'])
  assert lo<=hi and stable==int(action(lo)==action(hi));intervals+=1
 assert not keys
 for j,c,den,*ranks in load(a/(fold+'.ranking.json')):price[fold,j]=Q(c[0])/den
assert intervals==39216 and sum(load(a/'totals.json').values())==81796
for key in ('uniform','crt','min','avg','exact'):
 t=[v for v in f if key=='uniform' or v[key]<=40]
 n=sum(2*v['n'] for v in t)
 assert n==(39216 if key=='uniform' else 4560)
 bound=sum(2*v['n']*price[v['fold'],v['index']] for v in t)/n
 width=sum(Q(v['width']*2*v['n'],v['denominator']) for v in t)/n
 stable=Q(sum(v['stable'] for v in t),n)
 assert [str(width),str(stable)]==load(a/'stats.json')['all'][key]['rational']
 print('Table 4',key,fmt(bound),fmt(width),fmt(100*stable,2))
p=list(csv.DictReader((w/'partial.csv').open()))
assert len(p)==len(set((r['query'],r['side']) for r in p))==114
print('Projected',sum(q(r['catmech'])!=q(r['projected']) for r in p),*(fmt(mean([abs(q(r[k])-q(r['margin'])) for r in p])) for k in ['catmech','projected']))
