"""Verify every saved E endpoint on the physical development scenarios."""
import experiment as e
from experiment import np, time, json
import multiprocessing as mp

def replay(job):
    i,law,seed=job
    row=old[e.key(*job)]
    gain=np.array(row['gains'])
    assert len(gain)==e.DIMS[law]
    t0=time.process_time()
    conditions=[]
    for index in e.PLAN[i-1]['train']:
        for d in (0,4):
            z,stop=e.train_score(e.q.scenario(index),law,gain,d,'E')
            conditions.append(z)
    train_s=time.process_time()-t0
    assert sum(.25*z[0] for z in conditions)==row['training'],job
    t0=time.process_time()
    v=e.validate('E',i,law,seed,gain)
    val_s=time.process_time()-t0
    for a,b in zip(v,row['validation'],strict=True):
        assert bool(a['stop'])==(b is None),job
        if b:
            assert [a[k] for k in ('Je','V','X')]==b,job
    return conditions,v,train_s,val_s

def main():
    global old
    start=time.perf_counter()
    build=e.setup()
    old=json.loads((e.C8/'comparison/pretest/short.json').read_text())['candidates']
    jobs=[(i,l,s) for i in range(1,21) for l in e.DIMS for s in e.SEEDS]
    tick=time.perf_counter()
    with mp.get_context('fork').Pool(4) as pool:
        results=pool.map(replay,jobs,chunksize=1)
    elapsed=time.perf_counter()-tick
    cond,rows,train,val=zip(*results)
    records=sum(rows,[])
    assert len(records)==6720
    path=e.DATA
    path.mkdir(exist_ok=True)
    e.makecsv(path/'validation_E.csv.gz',records)
    np.savez_compressed(path/'incumbents_E.npz',**{e.key(*j):a for j,a in zip(jobs,cond)})
    report=dict(start_count=len(jobs),validation_attempts=len(records),validation_stops=sum(bool(r['stop']) for r in records),
        training_winner_attempts=4*len(jobs),training_stops=int(np.array(cond)[:,:,1].sum()),
        max_kkt=max(r['kkt'] for r in records),mismatches=0,procs=4,training_cpu_s=sum(train),validation_cpu_s=sum(val),
        worker_wall_s=elapsed,wall_s=time.perf_counter()-start,build=build,
        projection_aligned_train_s=sum(train)*161/4,projection_validation_s=sum(val)/4,
        projection_test_s_per_100_gains=sum(val)/6720*192*100/4)
    e.dump(path/'replay_E.json',report)
    print(e.now(),{k:v for k,v in report.items() if k!='build'},flush=True)

if __name__=='__main__':
    main()
