"""Check a reader's artifact and the file boundaries of a source rebuild. Never executes its inputs.

Python >=3.10. Read references/reader-check.md. Evidence of access, source classification,
mathematical validity and the meaning of the cited text require separate checks.
"""
import argparse, hashlib, json, re, sys
from pathlib import Path

def require(ok, message):
    if not ok:
        raise ValueError(message)

def unique(pairs):
    row = dict(pairs)
    require(len(row)==len(pairs), 'duplicate JSON key')
    return row

def read(f):
    return json.loads(f.read_bytes(),object_pairs_hook=unique,
                      parse_constant=lambda n: require(False,'invalid number '+n))

def file(base, name):
    require(isinstance(name,str) and name and '\\' not in name and '\0' not in name,'invalid name')
    part=Path(name)
    require(part.parts and not part.is_absolute() and '..' not in part.parts
            and part.as_posix()==name,'unsafe path '+name)
    f=base/part
    require(f.resolve()==f and f.is_file() and f.stat().st_size,'missing, linked or empty '+name)
    return f

def digest(f):
    h=hashlib.sha256()
    with f.open('rb') as s:
        for b in iter(lambda:s.read(1048576),b''):
            h.update(b)
    return h.hexdigest()

def names(lst, what):
    require(isinstance(lst,list) and lst and all(isinstance(x,str) and x.strip() for x in lst)
            and len(set(lst))==len(lst),'empty or repeated '+what)
    return set(lst)

def check(plan, root, run=None):
    require(plan['format']=='reader-v1','unknown plan')
    root=Path(root).absolute()
    require(root.is_dir() and root.resolve()==root,'unsafe artifact root')
    members=plan['members']
    require(isinstance(members,dict) and members,'no release inventory')
    for name,h in members.items():
        require(digest(file(root,name))==h,'wrong release member '+name)
    claims=plan['claims']
    require(isinstance(claims,dict) and claims,'empty claim census')
    outputs=set()
    for tag,claim in claims.items():
        require(tag.strip() and names(claim['requires'],'claim dependencies')<=members.keys(),
                'unbound release dependency '+tag)
        outputs.update(names(claim['outputs'],'claim outputs'))
    report={'scope':'Declared files and recorded joins only. Check public access, isolation, actual reads and scientific meaning separately.',
            'claims':list(claims),'members':len(members)}
    if run is None:
        report['chain']='unexamined'
        return report
    run=Path(run).absolute()
    require(run.resolve()==run and run.is_dir() and not root.is_relative_to(run)
            and not run.is_relative_to(root),'use a separate new run')
    staged=plan['staged']
    require(isinstance(staged,dict) and staged and set(staged.values())<=members.keys(),
            'unbound staged sources')
    require(len(set(staged.values()))==len(staged),'duplicate staged source')
    known={}
    for name,source in staged.items():
        known[name]=members[source]
        require(digest(file(run,name))==known[name],'source mismatch '+name)
    built=set()
    seen=set()
    consumed=set()
    require(type(plan['steps']) is list and plan['steps'],'no build steps')
    for step in plan['steps']:
        receipt=step['receipt']
        require(receipt not in seen,'duplicate receipt')
        seen.add(receipt)
        row=read(file(run,receipt))
        require(type(row['exit']) is int and row['exit']==0,'failed producer '+receipt)
        args=row['args']
        require(type(args) is list and args and all(type(s) is str for s in args),'no command')
        require(isinstance(row['inputs'],dict) and names(step['reads'],'reads')==row['inputs'].keys(),
                'wrong input set '+receipt)
        for name,h in row['inputs'].items():
            require(name in known and h==known[name],'unproduced or mismatched operand '+name)
            if name in built:
                consumed.add(name)
        products=row['products']
        require(type(products) is dict,'missing products')
        if 'stdout_as' in step:
            name=step['stdout_as']
            require(name not in products,'duplicate stdout')
            products={**products,name:row['stdout']}
        require(names(step['writes'],'writes')==products.keys(),'wrong product set '+receipt)
        for name,h in products.items():
            require(name not in known and name not in seen,'stale or duplicate output '+name)
            require(digest(file(run,name))==h,'changed product '+name)
            built.add(name)
            known[name]=h
    require(outputs<=built,'unbuilt claim outputs '+str(sorted(outputs-built)))
    edges=names(plan['must_consume'],'required intermediates')
    require(edges<=consumed,'missing downstream use '+str(sorted(edges-consumed)))
    require(not seen.intersection(known),'receipt used as data')
    report.update(chain='declared joins matched',receipts=len(seen),products=len(built),consumed=len(consumed))
    return report

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('plan',type=Path)
    p.add_argument('artifact',type=Path)
    p.add_argument('--run',type=Path)
    a=p.parse_args()
    print(json.dumps(check(read(a.plan),a.artifact,a.run),indent=2))
if __name__=='__main__':
    try:
        main()
    except (KeyError,TypeError,OSError,AttributeError,ValueError,RuntimeError) as e:
        sys.exit('HOLD: '+str(e))

