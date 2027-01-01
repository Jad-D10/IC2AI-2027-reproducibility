"""Commit the assessment lock first. One bounded case-parallel batch of missing gains."""
from ao import *
from collections import Counter

def freeze():
    certify_an()
    t,h=engines()
    plan=read(OUT/'choices.json')
    assert read(LOCK/'lock.json')['cases']==[scenario(t,p,j)[1] for p,j in product(range(2),range(N))]
    FROZEN.mkdir()
    for name in ['auth.json','choices.json']:
        shutil.copy(OUT/name,FROZEN/name)
    paths=[*BASE.glob('*.py'),BASE/'DESIGN.md',*FROZEN.glob('*.json')]
    source={str(p.relative_to(BASE)):digest(p) for p in paths}
    write(FROZEN/'lock.json',dict(base=PIN,files=source,an=digest(LOCK/'lock.json'),
          gains=dict(Counter(k.split('@')[0] for k in plan['needed'])),calls=len(plan['needed'])*192,
          reuse=len(plan['reused'])*192,cpu_before=cpu()))
    print('Locked',len(plan['records']),'split cells and',len(plan['needed']),'new gain vectors.')

def batch(task):
    p,j=task
    start=time.process_time()
    sc,meta=scenario(T,p,j)
    assert meta==INPUTS[p*N+j]
    rows=[]
    by_law=Counter()
    for idx,key in enumerate(PLAN['needed']):
        if idx%12==0:
            if cpu()>LIMIT or time.time()>DEADLINE:
                raise TimeoutError('AO cap')
        law,g=PLAN['params'][key]
        assert gid(law,g)==key
        tic=time.process_time()
        o=evaluate(T,H,sc,law,g)
        by_law[law]+=time.process_time()-tic
        o.pop('loss')
        if o['stop']:
            assert not set(FIELDS).intersection(o)
        else:
            assert all(o[k]>0 for k in METRICS)
        rows.append([key,o])
    f=OUT/'ao-cases'/f'{PANELS[p]}-{j:02d}.json.gz'
    with gzip.open(f,'xt',compresslevel=6) as fp:
        json.dump(dict(**meta,rows=rows),fp,allow_nan=False,separators=(',',':'))
    return dict(file=f.name,hash=digest(f),cpu=time.process_time()-start,law_cpu=dict(by_law),
                stops=sum(bool(o['stop']) for k,o in rows),calls=len(rows))

if __name__=='__main__':
    if sys.argv[1:] == ['freeze']:
        freeze()
    elif sys.argv[1:]==['assess']:
        lock=read(FROZEN/'lock.json')
        assert all(digest(BASE/k)==h for k,h in lock['files'].items())
        assert lock['an']==digest(LOCK/'lock.json')
        PLAN=read(FROZEN/'choices.json')
        INPUTS=read(LOCK/'lock.json')['cases']
        runtime=read(FROZEN/'auth.json')['runtime']
        assert digest(SIM/'flight.so')==runtime['flight_so']
        assert all(digest(SIM/k)==v for k,v in runtime['native'].items())
        LIMIT=float(os.environ.get('AO_CPU_LIMIT',str(cpu()+2260)))
        DEADLINE=float(os.environ.get('AO_DEADLINE',str(time.time()+6400)))
        T,H=engines()
        (OUT/'ao-cases').mkdir()
        tic=time.time()
        receipts=[]
        with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('fork')) as pool:
            for item in pool.map(batch,product(range(2),range(N))):
                receipts.append(item)
                if len(receipts)%24==0:
                    print('cases',len(receipts),'cgroup',round(cpu(),1),'elapsed',round(time.time()-tic,2),flush=True)
        write(OUT/'ao-receipts.json',dict(rows=receipts,cpu_after=cpu(),elapsed=time.time()-tic,
                                       lock=digest(FROZEN/'lock.json')))
    else:
        raise ValueError('freeze or assess')
