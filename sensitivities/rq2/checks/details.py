"""Additional bookkeeping from frozen records. No fits, filters or inferential tests."""
import argparse, csv, gzip, json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))

def save(path,rows):
    with path.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

def main(paths,out):
    guards=defaultdict(Counter)
    arms=defaultdict(Counter)
    stable=[]
    nearest=[]
    costs=[]
    for d in paths:
        for phase in ('fit','test'):
            r=json.loads((d/(phase+'.json')).read_text())
            costs.append(dict(block=d.name,phase=phase,wall_s=r['wall_s'],worker_cpu_s=r['worker_cpu_s'],
                              face_cpu_s=sum(row['cpu_s'] for row in r.get('face_checks',[])),
                              max_face_error=max((row['max_err'] for row in r.get('face_checks',[])),default=None),
                              faces=sum(row['n'] for row in r.get('face_checks',[])),decisions=r.get('decisions'),
                              solver_error=r.get('max_errors',{}).get('solver_err'),
                              queue_error=r.get('max_errors',{}).get('queue_err'),
                              trace_error=r.get('max_errors',{}).get('trace_err'),
                              attempts=r.get('attempts'),stops=r.get('stops'),start=r['start'],end=r['end']))
        stable.extend(read(d/'exact.csv'))
        for p in sorted((d/'training').glob('*.npz')):
            with np.load(p) as a:
                for key in a.files:
                    if not key.startswith('screened.') or not key.endswith('.radii'):
                        continue
                    tag=key.rsplit('.',1)[0]
                    radii=a[key]
                    good=a[tag+'.admitted']
                    assert np.array_equal(good,(radii<1).all(1))
                    if not np.isfinite(radii).any():
                        continue
                    for j in (0,1):
                        z=int(np.nanargmin(abs(radii[:,j]-1)))
                        nearest.append(dict(tag=tag,delay_ms=8*j,evaluation=z+1,radius=radii[z,j],
                                            abs_gap=abs(radii[z,j]-1),admitted=int(good[z])))
        with gzip.open(d/'attempts.csv.gz','rt') as f:
            for r in csv.DictReader(f):
                arm=r['arm']; allocator=r['allocator']
                fail=int(r['fail'])
                key=(arm,int(r['delay'])*2,allocator,r['policy'],r['panel'],r['law'])
                arms[key].update(attempts=1,stops=fail,decisions=int(r['decisions']))
                if fail:
                    assert r['guard'] and 'nonfinite' not in r['guard']
                    guards[key][r['guard']]+=1
                else:
                    assert r['guard']==''
    fields=['arm','delay_ms','allocator','training','panel','law']
    records=[dict(zip(fields,k))|dict(c)|dict(guard_counts=json.dumps(guards[k],sort_keys=True))
             for k,c in sorted(arms.items())]
    save(out/'guard_counts.csv',records)
    save(out/'run_counts.csv',costs)
    save(out/'near_unit.csv',nearest)
    results=[]
    for arm in ('baseline','screened'):
        sel=[r for r in stable if r['arm']==arm and int(r['feasible'])]
        for law in ('all','PID','LQI-F','ABS-S','ABS-M','SMC-S','SMC-M'):
            group=[r for r in sel if law in ('all',r['law'])]
            for ms in ('0','8'):
                val=[float(r['rho'+ms]) for r in group]
                results.append(dict(arm=arm,law=law,ms=ms,feasible=len(val),
                                 unique_gains=len({(r['law'],r['gain_hash']) for r in group}),
                                 stable=sum(int(r['exact'+ms]) for r in group),
                                 mismatch=sum(int(r['mismatch'+ms]) for r in group),
                                 minimum=min(val,default=None),maximum=max(val,default=None),
                                 median=np.median(val) if val else None))
    save(out/'stability.csv',results)
    print('Nearest screened proposal to 1 at each endpoint')
    for ms in (0,8):
        print(min((z for z in nearest if z['delay_ms']==ms),key=lambda x:x['abs_gap']))
    for arm in ('baseline','screened'):
        for ms in (0,8):
            for test in ('PIS','LEX','RLS'):
                x=arm,ms,test
                print(*x,sum((v for k,v in arms.items() if k[:3]==x),Counter()),
                      sum((v for k,v in guards.items() if k[:3]==x),Counter()))
    print('Total',sum(arms.values(),Counter()))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('dirs',nargs='+',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    main(a.dirs,a.out)
