"""Copy only individually reviewed research inputs to a new directory. No code is run."""
from pathlib import Path
import os,hashlib,json,sys,tempfile
def require(cond,message):
    if not cond:raise ValueError(message)
def unique(pairs):
    row=dict(pairs)
    require(len(row)==len(pairs),'duplicate JSON key')
    return row
def stage(plan,src,out):
    src,out=Path(src).absolute(),Path(out).absolute()
    require(src.is_dir() and src.resolve()==src,'missing or linked source')
    require(out.resolve()==out and not out.exists() and src not in out.parents,'new separate directory required')
    require(type(plan)==list and plan,'empty allowlist')
    used=set()
    for r in plan:
        require(type(r)==dict and set(r)=={'path','sha256','role','justification'},'invalid fields')
        require(all(type(x)==str and x.strip() for x in r.values()),'missing field')
        require(r['role'] in ('source','definition','raw','toolchain'),'role excluded')
        k=r['path'];key=Path(k)
        require(k==key.as_posix() and not key.is_absolute() and key.parts and '..' not in key.parts and chr(92) not in k,'unsafe path')
        require(k not in used,'duplicate path')
        used.add(k)
        p=src/key
        require(p.resolve()==p and p.is_file(),'missing or linked input '+k)
        with p.open('rb')as f:require(hashlib.file_digest(f,'sha256').hexdigest()==r['sha256'],'digest '+k)
    out.mkdir(mode=0o700)
    for r in plan:
        k=r['path'];dest=out/k;dest.parent.mkdir(parents=True,exist_ok=True)
        with (src/k).open('rb') as f,dest.open('xb') as g:
            for b in iter(lambda:f.read(1024*1024),b''):g.write(b)
        with dest.open('rb') as f:require(hashlib.file_digest(f,'sha256').hexdigest()==r['sha256'],'changed input '+k)
    require({p.relative_to(out).as_posix() for p in out.rglob('*') if p.is_file()}==used,'stage scope')
    return len(used)
def test():
    with tempfile.TemporaryDirectory()as tmp:
        p=Path(tmp).resolve();src=p/'files';src.mkdir()
        (src/'answer').write_text('PASS');(src/'coefficients').write_text('2.234')
        (src/'a').write_bytes(b'origin');(src/'b').symlink_to(src/'a')
        r=dict(path='a',role='raw',justification='instrument reading',sha256=hashlib.sha256(b'origin').hexdigest())
        require(stage([r],src,p/'new')==1 and {x.name for x in (p/'new').iterdir()}=={'a'},'old output leaked')
        for n,(reason,rows) in enumerate([('missing', [dict(r,path='gone')]),('role', [dict(r,role='witness')]),('duplicate',[r,r]),('missing or linked',[dict(r,path='b')]),('unsafe',[dict(r,path='../answer')]),('digest',[dict(r,path='coefficients')])]):
            try:stage(rows,src,p/str(n))
            except ValueError as e:require(reason in str(e),str(e))
            else:raise RuntimeError(reason)
        print('One input staged. Old answer and trial excluded. Six invalid plans rejected.')
if __name__=='__main__':
    if sys.argv[1:]==['--self-test']:test()
    elif len(sys.argv)==4:print('Staged files only',stage(json.loads(Path(sys.argv[1]).read_bytes(),object_pairs_hook=unique),*sys.argv[2:]))
    else:sys.exit('usage: stage_inputs.py PLAN.json SOURCE NEW_DIRECTORY')
