"""Small reader-check regression cases. Run with python3 -IBS test_release.py."""
import tempfile,runpy,hashlib,json,copy
from pathlib import Path
c=runpy.run_path(str(Path(__file__).with_name('check_release.py')))
check=c['check']
def h(b):return hashlib.sha256(b).hexdigest()
def reject(plan,cause):
    try:check(plan,tree,run)
    except ValueError as exc:
        if cause not in str(exc):raise
    else:raise RuntimeError('accepted '+cause)
    print('rejected',cause)
with tempfile.TemporaryDirectory() as t:
    tree=Path(t).resolve()/'version'
    tree.mkdir()
    run=tree.parent/'scratch'
    run.mkdir()
    b=b'primary program'
    one=b'exact numerical count'
    two=b'strict comparison'
    (tree/'program').write_bytes(b)
    (tree/'summary').write_bytes(b'PASS')
    (run/'program').write_bytes(b)
    (run/'count').write_bytes(one)
    (run/'answer').write_bytes(two)
    (run/'PASS').write_bytes(b'PASS')
    p={'format':'reader-v1','members':{'program':h(b),'second':h(b'consumer')},
       'claims':{'theorem':{'requires':['program','second'],'outputs':['answer']}},
       'staged':{'program':'program','second':'second'},'must_consume':['count'],
       'steps':[{'receipt':'one','reads':['program'],'writes':['count']},
                {'receipt':'two','reads':['second','count'],'writes':['answer'],'stdout_as':'answer'}]}
    reject(p,'missing, linked or empty second')
    (tree/'second').write_bytes(b'old code')
    reject(p,'wrong release member second')
    (tree/'second').write_bytes(b'consumer')
    (run/'second').write_bytes(b'consumer')
    def receipt(name,inputs,products,stdout=None,exit=0):
        (run/name).write_text(json.dumps(dict(exit=exit,args=['local',name],inputs=inputs,
                                             products=products,stdout=stdout)))
    receipt('one',{'program':h(b)},{'count':h(one)})
    def step(count=h(one),status=0):
        receipt('two',{'second':h(b'consumer'),'count':count},{},h(two),status)
    step()
    a=check(p,tree,run)
    if a['consumed']!=1 or a['products']!=2:raise RuntimeError('good chain')
    print('complete chain accepted')
    step(h(b'stale'))
    reject(p,'mismatched operand count')
    step(status=1)
    reject(p,'failed producer')
    step()
    for error,edit in [
        ('unproduced',lambda x:x['steps'].reverse()),
        ('wrong input set',lambda x:x['steps'][1]['reads'].remove('count')),
        ('duplicate receipt',lambda x:x['steps'].append(x['steps'][0])),
        ('unbuilt claim',lambda x:x['claims']['theorem']['outputs'].append('missing')),
        ('missing downstream use',lambda x:x['must_consume'].append('answer')),
        ('unsafe path',lambda x:x['members'].update({'../answer':h(two)}))]:
        q=copy.deepcopy(p)
        edit(q)
        reject(q,error)
    f=run/'count'
    f.write_bytes(one[:-1])
    reject(p,'changed product count')
    f.unlink()
    reject(p,'empty count')
    f.symlink_to(run/'answer')
    reject(p,'linked or empty count')
    try:c['unique']([('a',1),('a',1)])
    except ValueError:print('rejected duplicate JSON key')
    else:raise RuntimeError('duplicate key')

