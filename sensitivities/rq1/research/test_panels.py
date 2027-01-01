"""Require sealed choices before any new panel dispatch. All roles, both panels."""
import experiment as e
from experiment import DATA,json,np,time
import archive,freeze
from collections import defaultdict,Counter
import multiprocessing as mp
import sys
sys.path.append(str(e.C8/'protocol'))
import panels

def one(job):
    tick=time.process_time()
    panel,j=job
    sc=panels.case(e.t,panel,j)
    digest=panels.case_hash(sc)
    assert digest==case_hashes[j+96*(panel=='T2')]
    for x in sc:
        x.setflags(write=False)
    result=[]
    for law,g in unique:
        r=e.metrics.reduce_trace(e.t,sc,e.trace(sc,law,g,0),0)
        assert 'nonfinite' not in r['stop'] and r['kkt']<=1e-8
        result.append(r)
    assert digest==panels.case_hash(sc)
    return result,time.process_time()-tick,panels.strata(sc)

def main():
    global unique,case_hashes
    start=e.now(); tick=time.perf_counter()
    lock=json.loads((DATA/'lock.json').read_text())
    assert lock['hashes']==freeze.hashes()
    build=e.setup()
    assert build==json.loads((DATA/'train.json').read_text())['build']
    table={(r['training'],r['split'],r['law'],r['seed']):r for r in json.loads((DATA/'starts.json').read_text())}
    selection=json.loads((DATA/'selected.json').read_text())
    roles=[tuple(r) for r in selection['roles']]
    ee=[tuple(r) for r in selection['historical']]
    index={}; unique=[]; mapping={}
    for key in roles:
        r=table[key]; law=r['law']
        g=np.array(r['g'])
        assert e.study.hash_array(g)==r['gain_hash'] and np.array_equal(g,e.centers[law]*10**np.array(r['x']))
        pid=(law,r['gain_hash'])
        if pid not in index:
            index[pid]=len(unique)
            unique.append((law,g))
        mapping[key]=index[pid]
    assert len(unique)==lock['unique_gains'] and len(mapping)==len(roles)==lock['selected_roles']
    assert len(ee)==lock['historical_roles']
    print(start,'frozen roles',len(roles),'unique pairs',len(unique),'baseline overlap',len(ee),flush=True)
    # Read archived case hashes and reference responses only for the native EE overlap.
    archived=list(archive.test_records(ee))
    jobs=[(p,i) for p in ('T1','T2') for i in range(96)]
    assert [(p,j) for p,j,_,_ in archived]==jobs
    case_hashes=[h for _,_,h,_ in archived]
    assert len(set(case_hashes))==192
    stats=Counter(stops=0,role_stops=0)
    cases=[]; max_error=0.; role_stops=Counter()
    out=DATA/'attempts.csv.gz'
    with mp.get_context('fork').Pool(4) as pool,e.gzip.open(out,'xt',compresslevel=4) as f:
        writer=None
        for pos,(rows,cpu,strata) in enumerate(pool.imap(one,jobs,chunksize=1)):
            p,j=jobs[pos]
            assert len(rows)==len(unique)
            stats['worker_cpu_s']+=cpu
            stats['calls']+=len(rows)
            stats['stops']+=sum(bool(r['stop']) for r in rows)
            stats['decisions']+=sum(r['checked'] for r in rows)
            max_error=max(max_error,max(r['kkt'] for r in rows))
            for k,ref in archived[pos][3].items():
                observed=rows[mapping['E',*k]]
                for name in ['stop','end_s','checked','kkt','at_stop',*e.FIELDS]:
                    assert observed.get(name)==ref.get(name),(p,j,k,name,observed.get(name),ref.get(name))
                stats['exact_ee_records']+=1
            for key in roles:
                a,i,l,s=key
                ix=mapping[key]
                r=rows[ix]
                row=dict(training=a,split=i,law=l,seed=s,panel=p,case=j,physical_index=ix,
                         gain_hash=table[key]['gain_hash'],**({'at_stop':None}|r))
                if writer is None:
                    writer=e.csv.DictWriter(f,fieldnames=list(row),lineterminator='\n')
                    writer.writeheader()
                writer.writerow(row)
                stats['role_attempts']+=1
                if r['stop']:
                    stats['role_stops']+=1
                    role_stops[a,p,l,r['stop']]+=1
            cases.append(dict(panel=p,case=j,input_hash=case_hashes[pos],**strata))
            if (j+1)%16==0:
                f.flush()
                print(e.now(),p,j+1,'/96',stats['calls'],'total physical calls',flush=True)
    assert stats['exact_ee_records']==192*len(ee)
    assert stats['role_attempts']==lock['role_attempts'] and stats['calls']==lock['planned_test_calls']
    e.makecsv(DATA/'cases.csv',cases)
    report=dict(start=start,end=e.now(),wall_s=time.perf_counter()-tick,build=build,
                **stats,max_kkt=max_error,lock_hash=e.digest(DATA/'lock.json'),attempts_hash=e.digest(out),
                cases_hash=e.digest(DATA/'cases.csv'),role_guards={'/'.join(k):v for k,v in role_stops.items()})
    e.dump(DATA/'test.json',report)
    print(e.now(),'assessment verified',stats,'max KKT',max_error,flush=True)
if __name__=='__main__':
    main()
