"""Validate the exact source groups and public roots. Never fetch a derived cache."""
import os,hashlib,json,sys,shutil,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
def h(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(s):return json.loads((root/s).read_bytes())
def verify(p,expected):
 if p.is_symlink() or not p.is_file() or h(p)!=expected:raise ValueError('unexpected input '+str(p))
def code():
 for key in ('src1','src2','src3','src4','src5','src6','srcR2'):
  for p,d in read(key+'.pins').items():verify(root/p,d)
 pins=read('public-inputs.json')
 for key in ['count_inputs','view_inputs','weights']:
  for p,d in read(key+'.pins').items():
   if pins[p]!=d:raise ValueError('inconsistent source '+p)
 verify(root/'model-index.json',pins['official/files.json'])
 if read('model-index.json')['sha']!='6212145e0131d3744171739ea5232afc6aaa7c76':raise ValueError('model revision')
 if len(pins)!=21:raise ValueError('public roots')
 for f in sorted(root.glob('*.sh')):subprocess.run(['/bin/bash','-n',f],check=True)
 print('Source group pins, shell syntax, input contract and model revision match.')
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Assertions required')
 code()
 if sys.argv[1:]:
  mode=sys.argv[1];r=Path(sys.argv[2]).resolve(strict=True)
  if mode=='copy':
   dest=Path(sys.argv[3]).resolve(strict=True)
   for p,d in read('public-inputs.json').items():
    f=r/p;verify(f,d)
    if (dest/p).exists():raise FileExistsError(dest/p)
    (dest/p).parent.mkdir(exist_ok=True,parents=True)
    shutil.copyfile(f,dest/p);verify(dest/p,d)
  elif mode=='verify':
   for p,d in read('public-inputs.json').items():verify(r/p,d)
  else:raise SystemExit('Use verify or copy')
  print('Verified 21 public input files including model metadata.')
