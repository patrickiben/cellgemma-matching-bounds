from pathlib import Path
from experiment import observed
import json,numpy as np,csv,sys
d=Path.cwd()/'data';p=Path.cwd()/'study'
def inputs(out):
    plan=json.load((p/'split.json').open())
    b=float(json.load((p/'contract.json').open())['bound'])
    (a,ref,_),_,s=observed(d,plan)
    n=len(s);a=a.reshape(n,2,-1)
    x=np.column_stack([s.mean(1)/126,abs(s[:,0]-s[:,1])/126,np.abs(a).mean((1,2)),np.abs(a[:,0]-a[:,1]).mean(1)])
    with (out/'early.csv').open('x') as f:
        w=csv.writer(f);w.writerow(['id','group','priorMean','gap','amplitude','distance','slack'])
        for j,z in enumerate(x):w.writerow([j,plan['group'][j],*z,max(0.,2*b-z[1])])
if __name__=='__main__':inputs(Path(sys.argv[1]))
