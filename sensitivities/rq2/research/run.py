"""Locked paired short-budget search and assessment. Run in a fresh process."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import argparse, csv, gzip, hashlib, itertools as it, json, multiprocessing as mp
import sys, time, subprocess, tempfile, io
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import scipy
import baseline, screen, cma

HERE=Path(__file__).resolve().parent
DEV=HERE.parent
C5=baseline.C5
sys.path.insert(0,str(DEV))
import benchmark
if not __debug__:
    raise ValueError('Run with assertions')
ARMS=('baseline','screened')
SEEDS=baseline.SEEDS
ROSTER=C5/'roster.json'
assert benchmark.digest(ROSTER)=='fe473370b65e908f821761ba671db8a5f7c9d97de424b623dcf6020fefab9d9d'
PLAN=json.loads(ROSTER.read_text())
PHASES={'pilot':list(range(1,4)), 'extension':list(range(4,21))}
DIMS=baseline.DIMS
def utc():
    return datetime.now(timezone.utc).isoformat()
def js(x):
    return json.dumps(x,allow_nan=False,separators=(',',':'))
def write_csv(path,rows):
    with path.open('x') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)
def checksum(paths):
    return {str(p.relative_to(HERE)):benchmark.digest(p) for p in sorted(paths)}
def manifest():
    return dict(base='2b31db2110eb9c764d3795d39f707652eb1675d6',
        arms=ARMS,phases=PHASES,dimensions=DIMS,seeds=SEEDS,
        scores_per_seed=161,sigma=.16,fit_policies=baseline.POLICIES,
        allocators=['PIS','LEX','RLS'],delay_ticks=[0,4],gamma=.01,
        roster_sha256=benchmark.digest(ROSTER),fits=PLAN['fits'],tests=PLAN['tests'],
        c5_sha256sums=baseline.INDEX,development_sha256sums=benchmark.digest(DEV/'SHA256SUMS'),
        files=checksum(list(HERE.glob('*.py'))+list(HERE.glob('screen_*.*'))+
                       [HERE/'baseline_audit.json',HERE/'DESIGN.md']))
def setup(test=False):
    global s,q,t,nu
    assert json.loads((HERE/'manifest.json').read_text())==json.loads(js(manifest()))
    assert (HERE/'screen_check.txt').read_text().endswith('PASS 1440/1440 exact sign agreements.\n')
    for line in (DEV/'SHA256SUMS').read_text().splitlines():
        h,name=line.split(maxsplit=1)
        if name.startswith(('benchmark.py','protocols/main/','protocols/historical/',
                            'simulator/','protocols/allocation/')):
            assert benchmark.digest(DEV/name)==h,name
    out=benchmark.outdir('rq2')
    s,q,t,*_=benchmark.main_setup(out,historical=False,lex=test)
    import numerics as nu
    os.chdir(HERE)
    assert s.ROSTER['fits']==PLAN['fits'] and s.POLICIES==baseline.POLICIES
    assert s.LAWS==tuple(DIMS) and s.STARTS['short']==SEEDS and t.dt==.002
    for law,n in DIMS.items():
        assert n==(87 if law=='LQI-F' else len(t.base[law]))
    return dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
                gcc=subprocess.check_output(['gcc','-dumpfullversion'],text=True).strip(),
                sources={p.name:benchmark.digest(p) for p in (out/'sim').glob('*.c')},
                binary={p.name:benchmark.digest(p) for p in (out/'sim').glob('*.so')},
                manifest_sha256=benchmark.digest(HERE/'manifest.json'))
def train(job):
    arm,i,law,policy,seed=job
    key=job[1:]
    start=time.process_time()
    plan=PLAN['fits'][i-1]
    trainset=[q.scenario(k) for k in plan['train']]
    scores=np.full(161,100.)
    rho=np.full((161,2),np.nan)
    records=np.full((161,4,len(s.TRAIN)),np.nan)
    passed=np.zeros(161,bool)
    stops=[]
    def score(j,x):
        try:
            c,g,_=t.decode(law,x)
        except (ValueError,np.linalg.LinAlgError,AssertionError):
            return
        if arm=='screened':
            rho[j]=screen.radii(law,g)
            if not (rho[j]<1).all():
                return
        passed[j]=True
        total=0.
        for pos,sc in enumerate(trainset):
            for d in (0,4):
                L,info=t.run(sc,c,policy,g=g,exact=1,delay=d,gamma=.01,trace=True)
                o=s.measure.score(t,sc,L,info,'base',d)
                records[j,2*pos+d//4]=[o[f] for f in s.TRAIN]
                if o['fail']:
                    stops.append(dict(phase='train',evaluation=j+1,id=plan['train'][pos],
                                      delay=d,arm=policy,**s.stop_info(o,L,info)))
                total+=.25*o['loss']
        scores[j]=total
    designs=cma.proposal_matrix(np.zeros(DIMS[law]),scores,seed,.16,score)
    assert np.isfinite(scores).all()
    assert np.array_equal(np.isfinite(records[:,:,0]).sum(1),passed.astype(int)*4)
    train_cpu=time.process_time()-start
    design_hash=baseline.array_hash(designs)
    records_hash=baseline.array_hash(records)
    ntrain=len(stops)
    rejected=(rho>=1).any(axis=1)
    eligible=np.flatnonzero(passed)
    valid=np.full((16,6),np.nan)
    r=dict(arm=arm,split=i,law=law,policy=policy,seed=seed,feasible=int(bool(eligible.size)),
           proposals=161,rejected=int(rejected.sum()),outside0=int((rho[:,0]>=1).sum()),
           outside8=int((rho[:,1]>=1).sum()),invalid=int((~(passed|rejected)).sum()),
           accepted=int(passed.sum()),train_calls=int(4*passed.sum()),train_stops=ntrain,
           train_cpu_s=train_cpu,design_hash=design_hash,records_hash=records_hash,
           best_at=None,training=None,validation=None,validation_calls=0,validation_stops=0,
           validation_cpu_s=0.,gain_hash=None,rho0=None,rho8=None,x=None,gain=None)
    if eligible.size:
        j=int(eligible[scores[eligible].argmin()])
        c,g,_=t.decode(law,designs[j])
        r0,r8=screen.radii(law,g)
        assert arm=='baseline' or (max(r0,r8)<1 and tuple(rho[j])==(r0,r8))
        valid,cpu=q.validate(plan['validation'],c,g,policy,'main',stops)
        r.update(best_at=j+1,training=float(scores[j]),validation=float(valid[:,0].mean()),
                 validation_calls=16,validation_stops=len(stops)-ntrain,validation_cpu_s=cpu,
                 gain_hash=s.hash_array(g),rho0=r0,rho8=r8,x=js(designs[j].tolist()),gain=js(g.tolist()))
    if arm=='baseline':
        old=archive[key]
        assert design_hash==old['hash'] and np.array_equal(scores,old['losses']),key
        assert records_hash==old['records_hash'] and stops[:ntrain]==old['train_stops'],key
        assert r['train_calls']==old['attempts'] and r['gain_hash']==old['gain_hash'],key
        assert r['training']==old['training'] and json.loads(r['x'])==old['x'],key
        assert np.array_equal(valid,old['validation'],equal_nan=True),key
    # Coordinates regenerate bitwise from the charged costs and original RNG.
    arrays=dict(scores=scores,admitted=passed,radii=rho,validation=valid,train=records[:,:,:5])
    return r,arrays,stops,time.process_time()-start
def fit():
    global archive
    archive=baseline.load()
    path=dest/'training'
    path.mkdir()
    starts=[]; picks=[]; cpu=0.
    with mp.get_context('fork').Pool(4) as pool:
        for i in splits:
            tic=time.monotonic()
            batch={}; guards=[]
            for arm in ARMS:
                jobs=list(it.product([arm],[i],DIMS,s.POLICIES,SEEDS))
                results=pool.map(train,jobs,chunksize=1)
                for job,(row,data,st,sec) in zip(jobs,results):
                    tag='.'.join(map(str,job))
                    cpu+=sec
                    starts.append(row)
                    batch.update({tag+'.'+k:v for k,v in data.items()})
                    guards.extend(dict(job=tag,**g) for g in st)
                for law,p in it.product(DIMS,s.POLICIES):
                    rows=[r for r,*_ in results if r['law']==law and r['policy']==p]
                    candidates=[r for r in rows if r['feasible']]
                    assert len(rows)==3 and sum(r['proposals'] for r in rows)==483
                    if candidates:
                        winner=min(candidates,key=lambda x:(x['validation'],x['seed']))
                        if arm=='baseline':
                            assert archive[i,law,p,winner['seed']]['winner']
                        picks.append(winner)
                    else:
                        assert arm=='screened'
                        picks.append(dict.fromkeys(rows[0]) | dict(arm=arm,split=i,law=law,policy=p,feasible=0))
                print(utc(),i,arm,'36 starts',round(time.monotonic()-tic,2),'s cumulative split wall',flush=True)
            np.savez_compressed(path/f'{i:02}.npz',**batch)
            (path/f'{i:02}.json.gz').write_bytes(gzip.compress(js(guards).encode(),mtime=0))
            write_csv(path/f'{i:02}.csv',starts[-72:])
    write_csv(dest/'selection.csv',picks)
    write_csv(dest/'starts.csv',starts)
    subprocess.run([sys.executable,'-B','screen_selected.py',str(dest)],check=True)
    return dict(worker_cpu_s=cpu,started=len(starts),fits=len(picks),
                infeasible=sum(not r['feasible'] for r in picks),
                baseline_archive_exact_starts=len(starts)//2,
                files=checksum([dest/x for x in ('starts.csv','selection.csv','exact.csv')]+list(path.iterdir())))

# C7-C sample.check_queue on the observed prefix.
HOVER=np.sqrt(2.1*9.81/(6*1.5e-5))
RHO=1-.1+.1**2/2-.1**3/6+.1**4/24
def queue(L,d):
    w,u=L[:,16:22],L[:,22:28]
    assert (w[0]==HOVER).all()
    applied=np.empty_like(w[:-1])
    applied[:d]=HOVER
    if len(applied)>d:
        applied[d:]=u[:len(applied)-d]
    err=float(np.max(abs(w[1:]-(RHO*w[:-1]+(1-RHO)*applied)),initial=0.))
    assert err<=1e-8
    return err

def flights(job):
    start=time.process_time()
    panel,pos,k=job
    sc=t.scenario('random',k)
    assert [s.hash_array(a) for a in sc]==case_hashes[96*(panel=='B')+pos]
    results=[]; sample={'RLS':[],'LEX':[]}
    for role,c,g in designs:
        for d,allocator in it.product((0,4),s.ARMS):
            o,guard,(err,n,ext),(L,info)=s.observe(t,sc,allocator,d,c,g)
            impossible=int((~nu.feasible(L[:n,8:12]@t.Ai.T)).sum())
            assert 0<=impossible<=ext<=n
            lag=queue(L[:n],d)
            check=None
            if pos==0 or guard:
                delta=nu.verify_trace(sc,L,info,o)
                check=float(max(delta)) if delta is not None else None
            if ext and allocator!='PIS':
                z=np.flatnonzero(L[:n,28])[ext//2]
                sample[allocator].append(np.r_[L[z,8:12],L[z,22:28]**2/1.3e6])
            if guard:
                assert 'nonfinite' not in guard['guard']
            results.append(dict(**role,panel=panel,case=pos,id=k,delay=d,allocator=allocator,
                fail=int(o['fail']),end_s=o['end_s'],guard=guard['guard'] if guard else '',
                state=js(guard['state']) if guard else '',decisions=n,exterior=ext,impossible=impossible,
                bound=0 if guard else round(6000*o['S']),solver_err=err,queue_err=lag,trace_err=check,
                **{field:o[field] for field in s.METRICS}))
    assert [s.hash_array(a) for a in sc]==case_hashes[96*(panel=='B')+pos]
    return results,sample,time.process_time()-start
def face_check(job):
    start=time.process_time()
    allocator,obs=job
    oracle=s.solver.oracle(t)
    ref=oracle(obs[:,:4],.01 if allocator=='RLS' else 0.)
    err=float(np.max(abs(ref-obs[:,4:])))
    assert err<=1e-8
    return dict(allocator=allocator,n=len(obs),max_err=err,cpu_s=time.process_time()-start)
def test():
    global designs,case_hashes
    receipt=s.read(dest/'fit.json')
    assert receipt['build']['manifest_sha256']==benchmark.digest(HERE/'manifest.json')
    for p,h in receipt['files'].items():
        assert benchmark.digest(HERE/p)==h,p
    with (dest/'selection.csv').open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==len(splits)*24
    designs=[]
    for row in rows:
        if row['feasible']=='0':
            continue
        role={k:row[k] for k in ('arm','split','law','policy','seed')}
        c,g,_=t.decode(role['law'],np.asarray(json.loads(row['x'])))
        assert s.hash_array(g)==row['gain_hash'] and g.tolist()==json.loads(row['gain'])
        assert role['arm']=='baseline' or max(screen.radii(role['law'],g))<1
        designs.append((role,c,g))
    # Only after the immutable fit receipt. Compare generated input hashes
    # against the C5-X seven-array records, independent of policy or law.
    block=(splits[0]-1)//4+1
    file=f'heldout/short/b{block}.json'
    hashes={p:h for h,p in [x.split(maxsplit=1) for x in (C5/'SHA256SUMS').read_text().splitlines()]}
    assert benchmark.digest(C5/file)==hashes[file]
    case_hashes=s.read(C5/file)['scenarios']
    jobs=[(p,i,k) for p,name in zip('AB',('primary','repeat')) for i,k in enumerate(PLAN['tests'][name])]
    cpu=0.; total=0; failed=0; decisions=0
    maximum=dict(solver_err=0.,queue_err=0.,trace_err=0.)
    path=dest/'attempts.csv.gz'
    samples={'RLS':[],'LEX':[]}
    with mp.get_context('fork').Pool(4) as pool:
        with gzip.open(path,'xt',compresslevel=4) as f:
            for a,(res,sample,sec) in enumerate(pool.imap(flights,jobs,chunksize=1)):
                assert len(res)==6*len(designs)
                cpu+=sec
                for k,v in sample.items():
                    samples[k].extend(v)
                if a==0:
                    out=csv.DictWriter(f,fieldnames=list(res[0]),lineterminator='\n')
                    out.writeheader()
                out.writerows(res)
                total+=len(res)
                failed+=sum(x['fail'] for x in res)
                decisions+=sum(x['decisions'] for x in res)
                for k in maximum:
                    maximum[k]=max(maximum[k],max(r[k] or 0. for r in res))
                if (a+1)%16==0:
                    f.flush()
                    print(utc(),'cases',a+1,'attempts',total,flush=True)
        assert total==192*6*len(designs)
        faces=pool.map(face_check,[(k,np.array(v[j:j+4096])) for k,v in samples.items()
                                  for j in range(0,len(v),4096)],chunksize=1)
    audit=baseline.verify_test(dest)
    assert audit['splits']==splits
    return dict(worker_cpu_s=cpu,attempts=total,stops=failed,decisions=decisions,
                max_errors=maximum,face_checks=faces,baseline_zero=audit,
                selection_receipt_sha256=benchmark.digest(dest/'fit.json'))
def main():
    global dest,splits
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=('manifest','check','fit','test'))
    ap.add_argument('phase',nargs='?',choices=PHASES)
    a=ap.parse_args()
    if a.action=='manifest':
        (HERE/'manifest.json').write_text(json.dumps(manifest(),indent=2)+'\n')
        return
    start=utc(); tic=time.monotonic()
    build=setup(a.action=='test')
    if a.action=='check':
        print(build)
        return
    assert a.phase
    splits=PHASES[a.phase]
    dest=HERE/a.phase
    if a.action=='fit':
        if a.phase=='extension':
            assert (HERE/'pilot'/'test.json').exists() and (HERE/'pilot'/'tables'/'interactions.csv').exists()
        dest.mkdir()
    print(start,a.action,a.phase,build,flush=True)
    r=fit() if a.action=='fit' else test()
    r.update(start=start,end=utc(),wall_s=time.monotonic()-tic,build=build,workers=4)
    s.save(dest/(a.action+'.json'),r)
    print(utc(),'PASS',a.action,a.phase,'wall_s',r['wall_s'],'worker_cpu_s',r['worker_cpu_s'],flush=True)
if __name__=='__main__':
    main()
