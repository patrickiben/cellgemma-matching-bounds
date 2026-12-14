"""Verify a declared evidence set. No researcher code is executed."""
import hashlib, json, os, pathlib, sys, tempfile
Path=pathlib.Path

def require(cond, reason):
    if not cond:
        raise ValueError(reason)

def unique(pairs):
    obj={}
    for key,value in pairs:
        require(key not in obj,'repeated JSON key')
        obj[key]=value
    return obj

def check(records, root):
    root=Path(root)
    require(root.is_dir() and not root.is_symlink(),'missing or linked evidence root')
    require(isinstance(records,list) and len(records)>0,'empty or invalid inventory')
    ids=set()
    paths=set()
    for r in records:
        require(isinstance(r,dict) and set(r)=={'id','path','bytes','sha256'},'bad inventory schema')
        name,rel,size,digest=[r[key] for key in ('id','path','bytes','sha256')]
        require(isinstance(name,str) and name.strip() and name not in ids,'missing or repeated ID')
        require(isinstance(rel,str) and rel not in paths and rel and not Path(rel).is_absolute(),'bad path')
        require(type(size) is int and size>0,'bad expected size')
        ids.add(name)
        paths.add(rel)
        p=root
        for part in rel.split('/'):
            require(part not in ('.','..','') and chr(92) not in part,'path escape')
            p=p/part
            require(not p.is_symlink(),'symlink')
        require(p.is_file(),f'{name} missing')
        h=hashlib.sha256()
        with p.open('rb') as f:
            before=os.fstat(f.fileno())
            require(before.st_size==size,f'{name} size')
            for chunk in iter(lambda:f.read(1024*1024),b''):
                h.update(chunk)
            after=p.stat()
        require((before.st_dev,before.st_ino,before.st_size,before.st_mtime_ns)==
                (after.st_dev,after.st_ino,after.st_size,after.st_mtime_ns),f'{name} changed during check')
        require(h.hexdigest()==digest,f'{name} checksum')
    return len(ids)

def test():
    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        rows=[]
        for name,blob in [('summary',b'PASS'),('trial',b'ab'),('control',b'cd')]:
            (root/name).write_bytes(blob)
            rows.append(dict(id=name,path=name,bytes=len(blob),sha256=hashlib.sha256(blob).hexdigest()))
        require(check(rows,root)==3,'positive control')
        def reject(label,plan,needle):
            try: check(plan,root)
            except ValueError as e:
                require(needle in str(e),f'{label} wrong failure: {e}')
                print('rejected',label,str(e))
                return
            raise RuntimeError('missed '+label)
        p=root/'trial'
        p.unlink()
        reject('summary present but trial missing',rows,'missing')
        p.write_bytes(b'a')
        reject('truncated',rows,'size')
        p.write_bytes(b'cd')
        reject('substituted',rows,'checksum')
        p.write_bytes(b'ac')
        reject('one changed byte',rows,'checksum')
        p.write_bytes(b'ab')
        reject('duplicate',rows+rows[:1],'repeated ID')
        reject('empty',[],'empty')
        reject('outside root',[dict(rows[0],path='../summary')],'escape')
        p.unlink()
        p.symlink_to(root/'control')
        reject('linked substitute',rows,'symlink')
        require((root/'summary').read_bytes()==b'PASS','summary changed')
        print('valid input accepted and eight invalid controls rejected')

if __name__=='__main__':
    if sys.argv[1:]==['--self-test']:
        test()
    elif len(sys.argv)==3:
        try:
            n=check(json.loads(Path(sys.argv[1]).read_text(),object_pairs_hook=unique),sys.argv[2])
            print('declared file integrity only',n,'records')
        except (OSError,ValueError) as e:
            sys.exit(str(e))
    else:
        sys.exit('usage: evidence_check.py PLAN.json ROOT | --self-test')
