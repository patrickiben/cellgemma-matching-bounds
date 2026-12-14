from pathlib import Path
import sys,subprocess,time,json,datetime,os
dest=Path(sys.argv[1]); command=sys.argv[2:]; t=time.monotonic()
assert dest.is_absolute()
a=dict(utc=datetime.datetime.now(datetime.UTC).isoformat(),argv=command,cwd=os.getcwd())
with open(str(dest)+'.start','x') as f:json.dump(a,f,indent=2)
with open(str(dest)+'.out','xb') as f,open(str(dest)+'.err','xb') as g:
    r=subprocess.run(command,stdout=f,stderr=g)
a.update(seconds=time.monotonic()-t,exit=r.returncode)
with open(str(dest)+'.exit','x') as f:json.dump(a,f,indent=2)
print(dest,a['seconds'],r.returncode,flush=True)
sys.exit(r.returncode)
