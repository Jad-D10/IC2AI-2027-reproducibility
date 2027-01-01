"""Verify selection seal, all role-to-gain mappings, case IDs and call accounting."""
import sys
from pathlib import Path
from collections import Counter,defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import csv, gzip, json, hashlib
from reference.analyze import FIELDS
DATA = Path(__file__).resolve().parents[1]/'evidence'

def file_digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(name):return json.loads((DATA/name).read_text())
def key(r):return (r['training'],int(r['split']),r['law'],int(r['seed']))
def receipt():
    lock,test,train,base=[read(k+'.json') for k in ('lock','test','train','replay_E')]
    for name,h in lock['hashes'].items():
        if name.startswith('evidence/'):
            assert file_digest(DATA.parent/name)==h,name
    assert test['lock_hash']==file_digest(DATA/'lock.json')
    assert test['attempts_hash']==file_digest(DATA/'attempts.csv.gz')
    assert test['cases_hash']==file_digest(DATA/'cases.csv')
    assert test['build']==train['build']==base['build']
    assert base['mismatches']==0 and train['end']<=lock['frozen']<=test['start']<=test['end']
    with (DATA/'cases.csv').open() as f:
        cases=list(csv.DictReader(f))
    assert [(r['panel'],int(r['case'])) for r in cases]==[(p,i) for p in ('T1','T2') for i in range(96)]
    assert len({r['input_hash'] for r in cases})==192
    roles=[tuple(k) for k in read('selected.json')['roles']]
    assert sorted(set(roles))==roles
    starts={key(r):r for r in read('starts.json')}
    gain={}
    for k in roles:
        digest=k[2],starts[k]['gain_hash']
        gain.setdefault(digest,len(gain))
    assert len(gain)==lock['unique_gains']
    ctr=Counter()
    with gzip.open(DATA/'attempts.csv.gz','rt') as f:
        rows=iter(csv.DictReader(f))
        for sc in cases:
            distinct={}
            for role in roles:
                r=next(rows)
                assert key(r)==role and (r['panel'],r['case'])==(sc['panel'],sc['case'])
                assert r['gain_hash']==starts[role]['gain_hash']
                ix=int(r['physical_index'])
                assert ix==gain[role[2],r['gain_hash']]
                metrics=[r[k] for k in ('stop','end_s','checked','kkt','at_stop',*FIELDS)]
                assert distinct.setdefault(ix,metrics)==metrics
                ctr['role_attempts']+=1
                ctr['role_stops']+=bool(r['stop'])
            ctr['calls']+=len(distinct)
            ctr['stops']+=sum(bool(v[0]) for v in distinct.values())
            ctr['decisions']+=sum(int(v[2]) for v in distinct.values())
            assert len(distinct)==len(gain)
        assert next(rows,None) is None
    assert all(test[k]==v for k,v in ctr.items())
    assert ctr['calls']==lock['planned_test_calls'] and ctr['role_attempts']==lock['role_attempts']
    cost={}
    for arm in ('E','T'):
        sub=[r for k,r in starts.items() if k[0]==arm]
        cost[arm]=dict(starts=len(sub),proposals=161*len(sub),train=644*len(sub),validation=16*len(sub),
            train_stops=sum(r['train_stops'] for r in sub),validation_stops=sum(r['validation_stops'] for r in sub),
            at_boundary=sum(r['boundary_proposals'] for r in sub))
        assert len(sub)==420
        with gzip.open(DATA/f'validation_{arm}.csv.gz','rt') as f:
            guards=Counter(r['stop'] for r in csv.DictReader(f) if r['stop'])
        assert guards.total()==cost[arm]['validation_stops']
        cost[arm]['validation_guards']=guards
    calls=base['training_winner_attempts']+base['validation_attempts']+train['simulations_T']+train['validation_T']+ctr['calls']
    seconds=sum(r['training_cpu_s']+r['validation_cpu_s'] for r in (base,train))+test['worker_cpu_s']
    return dict(status='pass',cost=cost,simulated_this_study=calls,measured_worker_cpu_s=seconds,
                measured_worker_core_h=seconds/3600,assessment=ctr,roles_by_training=Counter(k[0] for k in roles))
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Assertions required")
    print(json.dumps(receipt(),indent=2,sort_keys=True))
