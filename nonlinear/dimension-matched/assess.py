"""Generate independent development inputs and score only locked choices."""
from an import *
from concurrent.futures import ProcessPoolExecutor
from types import FunctionType
import multiprocessing
import gzip

LOCK=HERE/'frozen'
FIELDS=('Jt','Je','z','roll','pitch','yaw','V','X','S','outside','peak','static','D')
N=96
PANELS=('D0','D1')

def stream(seed,*key):
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence(seed,spawn_key=key)))

def scenario(t,p,j):
    """C8 uniform substitution with a fresh namespace. No stored panels."""
    assert p in (0,1) and j in range(N)
    gen=stream(3026122901,p,j,0)
    count=0
    while True:
        u=gen.random(40)
        count+=1
        inertia=t.J*(.8+.5*u[9:12])
        if inertia.sum()-2*max(inertia)>=.001:
            break
    noise=stream(3026122901,p,j,1).random(960)
    assert noise[:480].min()>0
    draws=[(90037,40,u),(5001,960,noise)]
    def uniform(seed,n):
        a,b,v=draws.pop(0)
        assert (a,b)==(seed,n)
        return v
    f=t.scenario
    fn=FunctionType(f.__code__,dict(f.__globals__,uniform=uniform),f.__name__,f.__defaults__,f.__closure__)
    sc=fn('random',1)
    assert not draws and np.array_equal(sc[2][0],inertia)
    h=hashlib.sha256()
    for a in sc:
        h.update(np.ascontiguousarray(a,dtype='<f8'))
    return sc,dict(panel=PANELS[p],case=j,draws=count,vehicle=study.hash_array(u),
                   noise=study.hash_array(noise),exogenous=h.hexdigest())

def collect(folder):
    params={}
    jobs=[]
    for i in range(1,21):
        d=json.loads((folder/f'fit-{i:02d}.json').read_text())
        for a in d['offers']:
            key=a['gain_hash']
            assert study.hash_array(a['gains'])==key
            z=(a['law'],a['gains'])
            assert params.setdefault(key,z)==z
        for choice in d['choices']:
            for rule,pair in choice['pairs'].items():
                if pair is not None:
                    for key in pair['gains']:
                        assert key in params
                        jobs.append(key)
    return {key:params[key] for key in sorted(set(jobs))},len(jobs)

def row_job(job):
    p,j=job
    t0=time.process_time()
    sc,info=scenario(T,p,j)
    assert info==MANIFEST['cases'][p*N+j]
    dest=OUT/'assess'/f'{PANELS[p]}-{j:02d}.json.gz'
    rows=[]
    for index,(key,(law,g)) in enumerate(PARAMS.items()):
        if index%16==0:
            guard(10400)
        row=observe(T,sc,law,np.array(g))
        if row['stop'] is None:
            assert np.isfinite([row[k] for k in FIELDS]).all()
            assert all(row[k]>0 for k in METRICS)
        else:
            assert not set(FIELDS)&row.keys()
            row.pop('loss')  # no scoring stopped assessment attempts
        rows.append([key,row])
    with gzip.open(dest,'xt',compresslevel=6) as f:
        json.dump(dict(**info,rows=rows),f,separators=(',',':'),allow_nan=False)
    return dict(panel=PANELS[p],case=j,calls=len(rows),cpu=time.process_time()-t0,
                stops=sum(bool(r['stop']) for _,r in rows),hash=digest(dest))

if __name__=='__main__':
    MANIFEST=json.loads((LOCK/'lock.json').read_text())
    for name,h in MANIFEST['files'].items():
        assert digest(HERE/name)==h,name
    assert digest(SIM/'flight.so')==json.loads((LOCK/'preflight.json').read_text())['flight_so']
    T=engine()
    PARAMS,n=collect(LOCK)
    assert len(PARAMS)==MANIFEST['distinct'] and n==MANIFEST['roles']
    (OUT/'assess').mkdir()
    tic=time.time()
    receipts=[]
    print('Assessing',n,'roles and',len(PARAMS),'distinct gain vectors per case',flush=True)
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('fork')) as pool:
        for p in range(2):
            for r in pool.map(row_job,[(p,j) for j in range(N)]):
                receipts.append(r)
                if len(receipts)%24==0:
                    print('Cases',len(receipts),'elapsed',round(time.time()-tic,2),
                          'cgroup',round(cpu(),2),flush=True)
    write(OUT/'assessment.json',dict(receipts=receipts,elapsed=time.time()-tic,cgroup=cpu()))
