"""Generate all five tables from a reconstruction and an attribution run.

Use with -IB on the study interpreter. Paths are compute, a new output, analysis.
Check controlled numerical cells of the TeX only after constructing the tables.
Never use the manuscript or the reference report as a source of numerical values.
"""
import csv, hashlib, io, json, re, sys
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
if not __debug__: raise RuntimeError('assertions required')
assert sys.flags.isolated and len(sys.argv)==4
source_root,output_root,trial_root=map(Path,sys.argv[1:])
root=Path(__file__).resolve().parent
for p in (source_root,trial_root,output_root):
    assert p.is_absolute() and p.resolve()==p
for p in (source_root,trial_root,root):
    assert not output_root.is_relative_to(p)
output_root.mkdir()
used={}
def digest(data):return hashlib.sha256(data).hexdigest()
def read(base,name,sha=None):
    f=base/name
    assert f.resolve()==f
    data=f.read_bytes()
    h=digest(data)
    if sha is not None and h!=sha:raise ValueError('wrong file '+name)
    used[str(f)]=h
    return data
def pins(name,h):
    return {key:value for value,key in (line.split() for line in read(root,name,h).decode().splitlines())}
inputs=json.loads(read(root,'analysis/input-pins.json','c94f00a4d9ca7c95d0c4900f29b24facb036d0c486db5fba0ac4547c3c22b522'))
inputs.update(pins('publication.sha256','472c72576d68a47ee96d3c9eb1054f5463d701913b3805d8944a65128bdad85c'))
extra=pins('attribution.sha256','8c36e02993f2273a4bd9c9d0d5c0a6c8b00ee9fe58452bd016fe4a37d4ba7021')
def get(k):return json.loads(read(source_root,k,inputs[k]))
def rows(k):return list(csv.DictReader(io.StringIO(read(source_root,k,inputs[k]).decode())))
def newer(k):return json.loads(read(trial_root,k,extra[k]))
def out(k,data):
    with (output_root/k).open('x') as f:json.dump(data,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
def fmt(x,p=6):return f'{float(x):.{p}f}'
def binary(x):return Q(float(x))
def mean(v):
    v=list(v);return sum(v,Q(0))/len(v)
for step,name in zip(('refit','paths','bounds','counts','counter','qc'),('replacement','linkage','verify_bounds','count_switches','verify_counts','qc'),strict=True):
    assert read(trial_root,step+'.exit')==b'0\n'
    d=json.loads(read(trial_root,step+'.dispatch'))
    assert d['sha256']==digest(read(root,'analysis/'+name+'.py'))
    assert d['launcher_sha256']==digest(read(root,'analysis/launch.py'))
    exe=source_root.parent/'tools/env/bin/python'
    assert Path(d['python'])==exe and d['interpreter_sha256']==digest(exe.read_bytes())
    assert Path(d['cwd'])==trial_root
bounds=json.loads(read(trial_root,'bounds/audit.json'))
counter=json.loads(read(trial_root,'counter/count-check.json'))
counts=counter['result']
# Match each stage's consumed bytes to regenerated files in this run.
consumed={}
for note,key in (('refit/inputs.json',None),('paths/trace.json','used'),('qc/trace.json','inputs')):
    data=json.loads(read(trial_root,note))
    for k,h in (data[key] if key else data).items():
        assert h==inputs[k]
        consumed[k]=h
for k,h in consumed.items():read(source_root,k,h)
assert set(consumed)==set(inputs)-set(pins('publication.sha256','472c72576d68a47ee96d3c9eb1054f5463d701913b3805d8944a65128bdad85c'))
wire={}
for b in ('main','view'):
    wire['refit/'+b+'.json']=extra['refit/'+b+'.json']
    wire['witness/'+b+'.csv']=inputs['study/'+b+'/decisions.csv']
    wire['witness/'+b+'.json']=extra['paths/'+b+'.json']
    wire['witness/count-'+b+'.json']=extra['counts/'+b+'.json']
for k,h in wire.items():read(trial_root,k,h)
for rec,exclude in ((bounds,'witness/count-'),(counter,'witness/main.json')):
    expected={str(trial_root/k):v for k,v in wire.items() if not (k.startswith(exclude) or (rec is counter and k=='witness/view.json'))}
    assert rec['inputs']==expected
assert json.loads(read(trial_root,'counts/trace.json'))['inputs']=={Path(k).name:v for k,v in wire.items() if k.startswith('witness/') and not k.startswith('witness/count-')}
assert bounds['rejected']==['substituted margin','infeasible dual','self match']
qc=newer('qc/checks.json')
thresholds=newer('qc/thresholds.json')
tables={'outcomes':[],'conflict':[],'stress':[],'steps':[],'verify':[]}
report={'tables':tables,'branches':{},'cohort':qc['population'],'precision':qc['scale']}
parts=('main','view')
cols1=[];cols3=[]
for b in parts:
    data=rows('study/'+b+'/decisions.csv')
    fit=newer('refit/'+b+'.json')
    value=newer('paths/'+b+'.json')
    summary=value['summary'];bound=bounds['verified'][b]
    loss={k:Q(v) for k,v in value['exact_loss'].items()}
    eq=value['certificates']['no_self']['exact']
    counted=newer('counts/'+b+'.json')['summary']
    exact=counts[b]['exact']
    assert [int(r['dev_id']) for r in data]==list(range(65))
    assert len(fit)==65 and [r['fold'] for r in data]==[r['group'] for r in fit]
    assert list(Counter(r['fold'] for r in data).values())==[12,6,21,15,6,5]
    def action(i,t):
        z=fit[i]['zeros'];diff=z[1]-z[0]
        return int(diff>0) if not t or 10*abs(diff)>=126 else int(t>0)
    losses=[[binary(r['loss_'+k]) for k in 'NM'] for r in data]
    for k in ['rule','T0','T1','L0','L1']:
        assert mean(L[int(r[k])] for r,L in zip(data,losses,strict=True))==loss[k]
    assert mean(mean(L) for L in losses)==loss['coin']
    assert mean(L[action(i,fit[i]['centroid'])] for i,L in enumerate(losses))==loss['center']
    switches=[];off=[];moved=0
    for i,r in enumerate(fit):
        t=int(data[i]['T1']);base=int(data[i]['T0'])
        assert t==action(i,r['margin1']) and base==action(i,r['margin0'])
        moved+=int(t!=action(i,r['centroid']))
        assert set(map(int,r['replace']))=={j for j,a in enumerate(fit) if a['group']==r['group']}
        gains=[]
        for label,m in r['replace'].items():
            j=int(label);a=action(i,m)
            if i==j:assert a==t
            else:gains.append(losses[i][base]-losses[i][a])
            if t!=a:switches.append((i,j))
        off.append(mean(gains))
    assert mean(off)==Q(eq['mean'])
    assert len(switches)==bound['changed']==summary['action_changes']
    assert sum(len(r['replace']) for r in fit)==bound['substitutions']==907
    assert len({i for i,j in switches})==counts[b]['sensitive']
    assert counted['total']==counts[b]['total'] and exact==counted['ratios']
    assert Q(counted['nominal'],counted['scale'])==loss['T0']-loss['T1']
    assert all(counts[b][q]==eq[q] for q in ('min','max'))
    assert all(float(Q(eq[q]))==bound['no_self'][q] for q in eq)
    assert moved==summary['changed']['center']==len(bound['center_changes'])
    overall=loss['T0']-loss['T1'];constant=loss['T0']-loss['center'];restore=loss['center']-loss['T1']
    assert overall==constant+restore
    assert [float(x) for x in (overall,constant,restore)]==[bound[k] for k in ('gain','center','increment')]
    cols1.append([fmt(loss[k]) for k in ('reader_none','coin','rule','T0','center','T1','L0','L1')])
    cols3.append([str(counts[b]['sensitive']),str(len(switches)),*[fmt(Q(eq[k])) for k in ('min','mean','max')],
        fmt(100*Q(exact['same_actions']),2 if b=='main' else 4),fmt(100*Q(exact['positive']),0 if b=='main' else 2),
        fmt(100*Q(exact['at_least_matched']),2)])
    report['branches'][b]=dict(overall=str(overall),gain_with_mean=str(constant),gain_restoring_vectors=str(restore),
        matched_minus_uniform_gain=str(overall-mean(off)),changed_by_restoring=moved,changed_against_T0=summary['changed']['T0'],
        gains_complete_mismatch=eq,counts=counts[b],mean_losses=value['exact_loss'],changed_substitutions=len(switches),
        substitutions=842,absolute_difference_between_computations=summary['max_error'])
    if b=='main':
        assert switches==[(8,1),(11,1)] and summary['changed']['T0']==2
        assert [int(r['dev_id']) for r in data if r['T0']!=r['T1']]==[8,11]
        assert all((data[i]['T0'],data[i]['T1'])==('0','1') for i in (8,11))
        assert Counter(tuple({a['margin1']>0 for a in fit if a['group']==g}) for g in set(x['group'] for x in fit))=={(False,):4,(True,):2}
        savings=[losses[i][0]-losses[i][1] for i in (8,11)]
        assert min(savings)/65==Q(eq['min']) and sum(savings)/65==Q(eq['max'])==overall
        assert Q(eq['mean'])==overall*Q(10,11) and Q(exact['same_actions'])==Q(9,11)
        report['main_savings']=list(map(str,savings))
        for i in (8,11):
            v=fit[i]['replace']
            tables['conflict'].append([str(i),fmt(v[str(i)]),fmt(v['1']),fmt(min(x for j,x in v.items() if j!='1'))])
        report['primary_diagnostics']=dict(random_profile=str(loss['reader_none']-loss['coin']),
            composed_increase=str(loss['composed5_cg']-loss['composed5']),row39=list(map(fmt,losses[39])))
tables['outcomes']=list(map(list,zip(*cols1,strict=True)))
tables['stress']=list(map(list,zip(*cols3,strict=True)))
controls=get('study/main/controls.json')
assert controls[1]['mode']=='empty_block' and controls[1]['vs_base']==[8] and controls[1]['changed']==[11]
report['controls']=dict(unchanged=dict(Counter(x['mode'] for x in controls if not x['changed'])),zero_block=controls[1]['T1'])
radii=get('study/main/stress/radii.json');stress=get('study/main/stress/summary.json')
def rad(i,t):
    r=radii[i*2+t];assert r['t']==[i,t]
    return r['radius']
env=get('envelope.json')
assert [t['right'] for t in env]==[rad(8,0),rad(11,0),rad(39,1),'3/25']
assert all(t['right_included'] and t['left_included']==(i==0) and t['left']==('0' if not i else env[i-1]['right']) for i,t in enumerate(env))
assert Q(rad(52,1))>Q(3,25) and thresholds['change_at_1p4']==[[8,0],[11,0]]
assert [r['row'] for r in qc['concordant'][:2]]==[39,52]
report['residual_laws']=dict(intervals=env,initial_switches={i:[rad(i,0),rad(i,1),stress['opposite'+str(i)]['at']] for i in (8,11)},second_agreeing=rad(52,1))
tables['steps']=[[fmt(Q(t['mean'])) if Q(t['mean']) else '0'] for t in env]
scores=get('calculation/scores.json')
prices={}
for fold in sorted({r['fold'] for r in scores}):
    for j,c,den,*ranks in get('calculation/'+fold+'.ranking.json'):
        prices[fold,j]=Q(c[0])/den
assert len(prices)==6*344 and qc['open']==57 and qc['unique_problems']==81796
for key in ('uniform','crt','min','avg','exact'):
    group=[s for s in scores if key=='uniform' or s[key]<=40]
    total=sum(2*s['n'] for s in group)
    bound=sum(2*s['n']*prices[s['fold'],s['index']] for s in group)/total
    actual=qc['widths'][key]
    assert total==actual['intervals'] and sum(s['stable'] for s in group)==actual['stable']
    tables['verify'].append([fmt(bound),fmt(Q(actual['exact'])),fmt(Q(100*actual['stable'],total),2)])
report['widths']=qc['widths']
p=rows('partial.csv')
assert len(p)==len({(r['query'],r['side']) for r in p})==114
report['projection']=[sum(binary(r['catmech'])!=binary(r['projected']) for r in p)]+[fmt(mean(abs(binary(r[k])-binary(r['margin'])) for r in p)) for k in ('catmech','projected')]
# Verify every numeric data column of the typeset tables. Row labels and interval witnesses are inspected separately.
tex=read(root,'CellGemma_matching_preprint.tex').decode()
def check(text):
    for name,expected in tables.items():
        tag=r'\label{tab:'+name+'}'
        assert text.count(tag)==1
        body=text.split(tag)[1].split(r'\midrule',1)[1].split(r'\bottomrule',1)[0]
        cells=[]
        for line in body.strip().splitlines():
            assert line.endswith(r'\\')
            values=[v.strip().strip('$') for v in line[:-2].split('&')]
            cells.append(values[1:2] if name=='steps' else values if name=='conflict' else values[1:])
        if cells!=expected:raise ValueError((name,cells,expected))
check(tex)
try:check(tex.replace('0.577080 &','0.577081 &',1))
except ValueError as e:assert e.args[0][0]=='outcomes'
else:raise ValueError('failed to detect an altered table cell')
out('RESULTS.json',report)
out('trace.json',dict(files=used,command=sys.argv,python=sys.version,wrong_table_rejected=True))
print('Five numerical tables agree. A one-digit change was rejected.')

