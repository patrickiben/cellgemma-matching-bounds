"""Validate final argument positions for a stage requiring new, separate output trees."""
from pathlib import Path
import argparse,sys,json,os

def check(argv):
    if '--' not in argv: raise ValueError('Expected -- followed by the actual command')
    i=argv.index('--')
    p=argparse.ArgumentParser(allow_abbrev=False)
    p.add_argument('--input',type=int,action='append',required=True)
    p.add_argument('--output',type=int,action='append',required=True)
    req=p.parse_args(argv[:i])
    actual=argv[i+1:]
    ids=req.input+req.output
    if len(set(ids))!=len(ids) or min(ids)<1 or max(ids)>=len(actual):
        raise ValueError('Check positions against the actual command with the script at index zero')
    def absolute(n):
        name=actual[n]
        f=Path(name)
        if not f.is_absolute() or str(f.resolve())!=name: raise ValueError('Expected canonical absolute path in argument '+str(n))
        return f
    inputs=[absolute(n) for n in req.input]
    if not all(f.is_file() or f.is_dir() for f in inputs): raise ValueError('Missing prerequisite')
    outputs=[absolute(n) for n in req.output]
    for k,f in enumerate(outputs):
        if os.path.lexists(f): raise ValueError('Output already exists')
        if not f.parent.is_dir(): raise ValueError('Missing output parent')
        for other in inputs+outputs[:k]:
            if f.is_relative_to(other) or other.is_relative_to(f):
                raise ValueError('Input and output trees must be separate')
    return {'checked_positions':ids,'command':actual,'scope':'path preflight only'}

if __name__=='__main__':
    try: print(json.dumps(check(sys.argv[1:]),sort_keys=True))
    except (ValueError,OSError) as err: raise SystemExit('Stopped before launch: '+str(err))
