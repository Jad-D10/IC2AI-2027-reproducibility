"""Read-back audit of both budget ledgers and frozen choices. No simulation."""
import csv,gzip,json,argparse,sys
from pathlib import Path
from collections import defaultdict,Counter

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE))
import baseline
import numpy as np

def csvrows(f):
    with f.open() as stream:
        return list(csv.DictReader(stream))

def audit(paths,out):
    out.mkdir(exist_ok=True)
    totals=defaultdict(Counter)
    counters=Counter()
    # Summarize all roles and each law, marginal and grouped by fit policy.
    def bump(r,counts):
        for l in ('all',r['law']):
            for p in ('all',r['policy']):
                totals[r['arm'],l,p].update(counts)
    for path in paths:
        lock=json.loads((path/'fit.json').read_text())
        for f,sha in lock['files'].items():
            assert baseline.sha((BASE/f).read_bytes())==sha
        starts=csvrows(path/'starts.csv')
        chosen=csvrows(path/'selection.csv')
        exact=csvrows(path/'exact.csv')
        assert len(starts)==len(chosen)*3==len(exact)*3
        by_fit=defaultdict(list)
        group=lambda r:tuple(r[k] for k in ('arm','split','law','policy'))
        for r in starts:
            by_fit[group(r)].append(r)
        for i in sorted(set(int(r['split']) for r in starts)):
            train=path/'training'/f'{i:02}'
            guards=json.loads(gzip.decompress(train.with_suffix('.json.gz').read_bytes()))
            reasons=Counter((r['job'],r['phase']) for r in guards)
            with np.load(train.with_suffix('.npz')) as a:
                for r in (r for r in starts if int(r['split'])==i):
                    k='.'.join((*group(r),r['seed']))
                    scores,ok,rho,v,t=(a[k+'.'+j] for j in ('scores','admitted','radii','validation','train'))
                    assert len(scores)==161 and len(v)==16 and np.isfinite(scores).all()
                    designs=baseline.proposal_matrix(np.zeros(baseline.DIMS[r['law']]),scores,int(r['seed']),.16)
                    assert baseline.array_hash(designs)==r['design_hash']
                    if r['arm']=='screened':
                        assert np.array_equal(ok,np.all(rho<1,axis=1))
                        assert int(r['rejected'])==np.any(rho>=1,axis=1).sum()
                    assert int(r['accepted'])==ok.sum() and int(r['train_calls'])==4*ok.sum()
                    assert int(r['accepted'])+int(r['rejected'])+int(r['invalid'])==161
                    assert (scores[~ok]==100).all() and np.isnan(t[~ok]).all()
                    assert (t[ok,:,0].mean(axis=1)==scores[ok]).all()
                    stop=t[ok,:,1].astype(bool)
                    assert np.array_equal(t[ok,:,0],np.where(stop,100-50*t[ok,:,2]/12,t[ok,:,3]+t[ok,:,4]/5000))
                    assert int(r['train_stops'])==reasons[k,'train']==stop.sum()
                    assert int(r['validation_stops'])==reasons[k,'main']==np.nansum(v[:,4])
                    assert bool(int(r['feasible']))==ok.any()
                    if ok.any():
                        j=int(np.argmin(np.where(ok,scores,np.inf)))
                        assert j+1==int(r['best_at']) and scores[j]==float(r['training'])
                        assert designs[j].tolist()==json.loads(r['x'])
                        assert v[:,0].mean()==float(r['validation']) and int(r['validation_calls'])==16
                    else:
                        assert np.isnan(v).all() and not r['gain'] and int(r['validation_calls'])==0
                    z={j:int(r[j]) for j in ('proposals','rejected','outside0','outside8','invalid','accepted',
                                    'train_calls','train_stops','validation_calls','validation_stops')}
                    z.update(starts=1,missing_starts=int(not ok.any()),
                             train_cpu_s=float(r['train_cpu_s']),validation_cpu_s=float(r['validation_cpu_s']))
                    bump(r,z)
                    counters.update(starts=1,proposals=len(ok),conditions=4*int(ok.sum()))
        for r,check in zip(chosen,exact,strict=True):
            k=group(r)
            assert k==group(check) and check['gain_hash']==r['gain_hash'] and not check['error']
            pool=by_fit.pop(k)
            assert sorted(int(z['seed']) for z in pool)==[17,34,51]
            candidates=[z for z in pool if z['feasible']=='1']
            z=dict(fits=1,infeasible=int(not candidates),unstable0=0,unstable8=0,selected_validation_stops=0)
            if candidates:
                assert r==min(candidates,key=lambda z:(float(z['validation']),int(z['seed'])))
                z.update(unstable0=1-int(check['exact0']),unstable8=1-int(check['exact8']),
                         selected_validation_stops=int(r['validation_stops']))
                if r['arm']=='screened':
                    assert not z['unstable0'] and not z['unstable8']
            else:
                assert r['feasible']=='0' and not r['gain']
            bump(r,z)
            counters.update(fits=1,infeasible=z['infeasible'])
        assert not by_fit
    keys=['arm','law','policy']
    with (out/'budget.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=keys+list(next(iter(totals.values()))),lineterminator='\n')
        w.writeheader()
        for g,z in sorted(totals.items()):
            assert z['proposals']==483*z['fits']
            w.writerow(dict(zip(keys,g))|z)
    print(json.dumps(counters))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('dirs',nargs='+',type=Path)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    audit(a.dirs,a.out)
