"""Continue or truncate authenticated optimizer streams. No assessment data."""
from replay import *
from concurrent.futures import ProcessPoolExecutor
import multiprocessing

def train(i,law,stage,seed,n,origin,scenarios,stored,arrays):
    r,old,Xold,_ = stored
    tic = time.process_time()
    same = np.array_equal(Xold[0],origin)
    keep = min(n,len(old)) if same else 0
    y = np.full(n,np.nan)
    y[:keep] = old[:keep]
    stops = [v for v in r['stops'] if v['phase']=='train' and v['evaluation']<=keep]
    calls = np.full((n-keep,4,3),np.nan)
    def fill(j,x):
        if j<keep:
            assert np.array_equal(x,Xold[j])
            return
        if j%10==0:
            guard()
        assert np.isfinite(x).all() and np.max(abs(x))<=1
        g=T.decode(law,x)[1]
        cost=0.
        for h,(key,sc,d) in enumerate(scenarios):
            L,info=T.run(sc,law,'RLS',g=g,exact=1,delay=d,gamma=.01,trace=True)
            o=study.measure.score(T,sc,L,info,'base',d)
            if o['fail']:
                stops.append(dict(phase='train',evaluation=j+1,id=key,delay=d,arm='RLS',
                                  **study.stop_info(o,L,info)))
            calls[j-keep,h]=[o['loss'],o['fail'],o['end_s']]
            cost+=.25*o['loss']
        y[j]=cost
    X=proposal_matrix(origin,y,seed,.08 if stage=='final' else .16,fill)
    assert np.isfinite(y).all() and np.isfinite(calls).all()
    assert np.array_equal(X[:keep],Xold[:keep])
    if n>keep:
        prefix=law+'_'+stage+'_'+str(seed)
        arrays[prefix+'_X']=X[keep:]
        arrays[prefix+'_calls']=calls
    return X,y,stops,keep,time.process_time()-tic

def work(i):
    guard()
    tic=time.process_time()
    plan=FITS[i-1]
    def cases(name):
        return [(k,sc,d) for k in plan[name] for sc in [T.scenario('random',k)] for d in (0,4)]
    tr,va=cases('train'),cases('validation')
    offers,streams,arrays,choices,newval={},[],{},[],{}
    for law,d in DIMS.items():
        cache={}
        family=law[:3]
        for st in STAGES:
            for s in SEEDS[st]:
                r,y,X,v=DATA[i,law,st,s]
                rows=[None if a[4] else a[1:4].tolist() for a in v]
                g=T.decode(law,np.asarray(r['x']))[1]
                key=r['gain_hash']
                if key in cache:
                    assert rows==cache[key][0]
                cache[key]=rows,f'C5/{st}/{s}'
                offers['equal',law,st,s]=dict(law=law,split=i,seed=s,gains=g.tolist(),x=r['x'],
                    validation=rows,source=f'C5/{st}/{s}',training=r['training'],at=r['best_at'],
                    gain_hash=key,cap_coordinates=int(np.sum(np.abs(r['x'])==1)))
                streams.append(dict(law=law,split=i,mode='equal',stage=st,seed=s,n=len(y),reused=len(y),
                    parent=r['parent'],replay_hash=r['hashes']['designs.npy'],loss_hash=r['hashes']['loss.npy'],
                    stops=[v for v in r['stops'] if v['phase']=='train'],cpu_train=r['train_cpu'],
                    cpu_validate=r['validation_cpu']['main'],cpu_rotated=r['validation_cpu']['rotated'],
                    cpu_extension=None,unique=len(set(a.tobytes() for a in X))))
        if law.endswith('S'):
            continue
        for st in ('first','final'):
            parent=None
            origin=np.zeros(d)
            if st=='final':
                parent=min([offers['scaled',law,'first',s] for s in SEEDS['first']],
                           key=lambda u:(u['training'],u['seed']))
                origin=np.asarray(parent['x'])
            for k,s in enumerate(SEEDS[st]):
                n=counts(law,st)[k]
                X,y,stops,keep,elapsed=train(i,law,st,s,n,origin,tr,DATA[i,law,st,s],arrays)
                if st=='final':
                    assert y[0]==parent['training'], (i,law,s,y[0],parent['training'])
                for label in (('short','first') if st=='first' else ('final',)):
                    end=counts(law,label)[k]
                    at=int(np.argmin(y[:end]))
                    x=X[at]
                    g=T.decode(law,x)[1]
                    key=study.hash_array(g)
                    if key not in cache:
                        t0=time.process_time()
                        rows=[observe(T,sc,law,g,delay) for _,sc,delay in va]
                        newval[key]=dict(law=law,cpu=time.process_time()-t0,rows=rows)
                        cache[key]=[cell(row) for row in rows],f'AN/{key}'
                    validation,source=cache[key]
                    offers['scaled',law,label,s]=dict(law=law,split=i,seed=s,gains=g.tolist(),x=x.tolist(),
                        validation=validation,source=source,training=float(y[at]),at=at+1,gain_hash=key,
                        cap_coordinates=int(np.sum(np.abs(x)==1)))
                    streams.append(dict(law=law,split=i,mode='scaled',stage=label,seed=s,n=end,reused=min(end,keep),
                        parent=parent['seed'] if parent else None,replay_hash=npy_hash(X[:end]),
                        loss_hash=npy_hash(y[:end]),stops=[v for v in stops if v['evaluation']<=end],
                        cpu_train=None,cpu_validate=None,cpu_rotated=None,
                        cpu_extension=None if label=='short' else elapsed,
                        unique=len(set(a.tobytes() for a in X[:end]))))
    for family in ('ABS','SMC'):
        for st in STAGES:
            cpu_costs=[]
            for a in 'MS':
                cpu_costs.append(sum((r['cpu_train']+r['cpu_validate'] if r['stage']==st else
                                  r['cpu_train'] if st=='final' and r['stage']=='first' else 0.)
                                  for r in streams if r['law']==family+'-'+a and r['mode']=='equal'))
            for mode in ('equal','scaled'):
                M=[offers[mode,family+'-M',st,s] for s in SEEDS[st]]
                S=[offers['equal',family+'-S',st,s] for s in SEEDS[st]]
                selected=locked.select(M,S)
                lookup={locked.key(a):a for a in M+S}
                pairs={}
                for rule in ('free','joint'):
                    if selected[rule] is None:
                        pairs[rule]=None
                        continue
                    p,q=(lookup[x] for x in selected[rule])
                    ratio=locked.validation(p)[:,1:]/locked.validation(q)[:,1:]
                    band=(ratio>=1/1.05)&(ratio<=1.05)
                    cap=ratio<=1.05
                    pairs[rule]=dict(gains=[p['gain_hash'],q['gain_hash']],seeds=[p['seed'],q['seed']],
                        val_stops=[p['validation'].count(None),q['validation'].count(None)],
                        val_band=[int(x) for x in (*band.sum(0),band.all(1).sum())],
                        val_cap=[int(x) for x in (*cap.sum(0),cap.all(1).sum())])
                    if rule=='joint':
                        assert pairs[rule]['val_band'][2]==selected['hits']>=8
                choices.append(dict(split=i,family=family,stage=st,mode=mode,pairs=pairs,**selected,
                    cpu_equal_MS=cpu_costs,cpu_match=1/1.05<=cpu_costs[0]/cpu_costs[1]<=1.05))
    assert len(offers)==len(streams)==54 and len(choices)==12
    path=OUT/f'fit-{i:02d}'
    with path.with_suffix('.npz').open('xb') as fh:
        np.savez_compressed(fh,**arrays)
    write(path.with_suffix('.json'),dict(split=i,streams=streams,newval=newval,choices=choices,
        offers=[dict(mode=mode,stage=st,**a) for (mode,law,st,s),a in offers.items()],
        arrays=digest(path.with_suffix('.npz')),cpu=time.process_time()-tic))
    return i,sum(len(a) for k,a in arrays.items() if k.endswith('_X')),len(newval),time.process_time()-tic

if __name__=='__main__':
    assert (OUT/'preflight.json').is_file()
    assert not any(OUT.glob('fit-*'))
    T=engine()
    DATA=recover(T)
    start=time.time()
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('fork')) as pool:
        for b in range(1,21,4):
            for item in pool.map(work,range(b,b+4)):
                print('split, new scores, new validation sets, cpu',item,'elapsed',round(time.time()-start,2),
                      'cgroup',round(cpu(),2),flush=True)
