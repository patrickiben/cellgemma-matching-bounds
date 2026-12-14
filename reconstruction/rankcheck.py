from fractions import Fraction as Q
import json,csv,os,math
from pathlib import Path
base=Path.cwd()
s=json.loads((base/'calculation/scores.json').read_text()); allrow=json.loads((base/'calculation/stats.json').read_text())['all']
pcts={k:100*(1-float(Q(row['rational'][0])/Q(allrow['uniform']['rational'][0]))) for k,row in allrow.items()}
print(pcts)
for k,r in allrow.items():
 tot=0; bound=[Q(),Q(),Q()];z=0
 for v in sorted(set(x['fold'] for x in s)):
  rec=json.loads((base/'calculation'/(v+'.ranking.json')).read_text())
  for score,check in zip(rec,[x for x in s if x['fold']==v],strict=True):
   a,u,d,*ranks=score; n=check['n']
   assert [check[j] for j in ['crt','exact','min','avg']]==ranks
   if k!='uniform' and check[k]>40:continue
   for j in range(3):bound[j]+=Q(u[j])*n/d
   z+=check['stable'];tot+=n
 print(k,z,2*tot,[float(a/tot) for a in bound])
sides=sum(a['avg']<=40 and a['exact']<=40 for a in s)
print('overlap',sides)
p=base/'partial.csv'
rows=list(csv.DictReader(p.open())); print('reference',len(rows),sum(x['catmech']!=x['projected'] for x in rows))
for key in ['catmech','projected','ols','proxy']:
 print(key,sum(abs(float(r[key])-float(r['margin'])) for r in rows)/len(rows))
