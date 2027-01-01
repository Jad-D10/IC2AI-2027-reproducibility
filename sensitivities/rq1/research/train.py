"""Run all 420 scale-aligned starts and retain the original 420 in a separate pool."""
import experiment as e
from experiment import np,time,json,DATA,SEEDS,DIMS
from collections import Counter
import multiprocessing as mp
import itertools
import archive
import verify_e

def fit(job):
    i,law,seed=job
    plan=e.PLAN[i-1]
    cases=[(k,e.q.scenario(k),d) for k in plan['train'] for d in (0,4)]
    center=e.centers[law]
    scores=np.empty(161)
    records=np.full((161,4,10),np.nan)
    stops=[]
    clock=time.process_time()
    def score(j,x):
        # C8 positive, bounded gain decode, checked at every proposal.
        _,g,_=e.t.decode(e.DISPATCH.get(law,law),x)
        if not (np.array_equal(g,center*10**x) and (g>0).all() and np.isfinite(g).all()):
            scores[j]=100.
            raise ValueError(f'Invalid decode at {job}, proposal {j+1}')
        total=0.
        for a,(k,sc,d) in enumerate(cases):
            values,guard=e.train_score(sc,law,g,d,'T')
            if guard:
                stops.append(dict(split=i,law=law,seed=seed,proposal=j+1,id=k,delay=d,**guard))
            records[j,a]=values
            total+=.25*values[0]
        scores[j]=total
    X=e.proposal_matrix(np.zeros(DIMS[law]),scores,seed,.16,score)
    train_cpu=time.process_time()-clock
    assert np.isfinite(scores).all() and np.max(abs(X))<=1 and not X[0].any()
    assert int(records[:,:,1].sum())==len(stops)
    assert np.array_equal(scores,sum(.25*records[:,a,0] for a in range(4)))
    assert np.array_equal(X,e.proposal_matrix(np.zeros(DIMS[law]),scores,seed,.16))
    best=int(np.argmin(scores))
    g=center*10**X[best]
    clock=time.process_time()
    validation=e.validate('T',i,law,seed,g)
    val_cpu=time.process_time()-clock
    row=dict(training='T',split=i,law=law,seed=seed,best_at=best+1,
             loss=float(scores[best]),x=X[best].tolist(),g=g.tolist(),train_stops=len(stops),
             validation_stops=sum(bool(r['stop']) for r in validation),
             boundary_proposals=int((abs(X)==1).any(1).sum()),design_hash=archive.npy_hash(X),
             gain_hash=e.study.hash_array(g),train_cpu_s=train_cpu,validation_cpu_s=val_cpu)
    return row,{'x':X,'scores':scores,'conditions':records},stops,validation

def main():
    start=e.now()
    tick=time.monotonic()
    build=e.setup()
    print(start,'aligned search, four workers, 20 splits',flush=True)
    original=verify_e.original()
    path=DATA/'training'
    path.mkdir()
    starts=[]; valid=[]; allstops=[]
    with mp.get_context('fork').Pool(4) as pool:
        for i in range(1,21):
            packed={}; block=[]
            jobs=list(itertools.product([i],DIMS,SEEDS))
            for job,(row,arrays,stops,validation) in zip(jobs,pool.map(fit,jobs,chunksize=1),strict=True):
                _,law,seed=job
                ref=original['E',*job]
                X=e.proposal_matrix(np.zeros(DIMS[law]),ref['losses'],seed,.16)
                assert archive.npy_hash(X)==ref['hash']
                old=dict(training='E',split=i,law=law,seed=seed,best_at=ref['best_at'],loss=ref['training'],
                         x=ref['x'],g=ref['g'],train_stops=len(ref['train_stops']),
                         validation_stops=int(ref['validation'][:,4].sum()),
                         boundary_proposals=int((abs(X)==1).any(1).sum()),design_hash=ref['hash'],
                         gain_hash=ref['gain_hash'],train_cpu_s=None,validation_cpu_s=None)
                block.extend([old,row])
                tag=f'{law}.{seed}.'
                packed.update({'T.'+tag+k:v for k,v in arrays.items()})
                packed.update({'E.'+tag+'x':X,'E.'+tag+'scores':ref['losses']})
                allstops.extend(stops)
                valid.extend(validation)
            np.savez_compressed(path/f'{i:02}.npz',**packed)
            e.dump(path/f'{i:02}.json',block)
            starts+=block
            print(e.now(),'sealed',i,'of 20, elapsed seconds',round(time.monotonic()-tick,2),flush=True)
    assert len(valid)==6720 and len(starts)==840
    e.makecsv(DATA/'validation_T.csv.gz',valid)
    e.dump(DATA/'train_stops_T.json',allstops)
    e.dump(DATA/'starts.json',starts)
    summary=dict(start=start,end=e.now(),build=build,wall_s=time.monotonic()-tick,workers=4,
      per_arm_proposals=67620,simulations_T=270480,validation_T=len(valid),train_stops_T=len(allstops),
      validation_stops_T=sum(bool(r['stop']) for r in valid),max_validation_kkt=max(r['kkt'] for r in valid),
      training_cpu_s=sum(r['train_cpu_s'] or 0 for r in starts),
      validation_cpu_s=sum(r['validation_cpu_s'] or 0 for r in starts))
    e.dump(DATA/'train.json',summary)
    print({k:v for k,v in summary.items() if k!='build'},flush=True)
if __name__=='__main__':
    main()
