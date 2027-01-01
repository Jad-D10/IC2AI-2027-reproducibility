"""Independent pre-assessment lock checks, including selection and restart accounting."""
from assess import *
from itertools import product
from replay import recover,npy_hash
from cma import proposal_matrix

def check(d,arrays,data):
    i=d['split']
    options={(a['mode'],a['law'],a['stage'],a['seed']):a for a in d['offers']}
    assert len(options)==54
    for r in d['streams']:
        m,l,st,s=[r[k] for k in ('mode','law','stage','seed')]
        a=options[m,l,st,s]
        expected=study.COUNTS[st] if m=='equal' else counts(l,st)[SEEDS[st].index(s)]
        assert r['n']==expected
        if m=='scaled':
            phase='first' if st=='short' else st
            z=phase=='final'
            origin=np.zeros(DIMS[l])
            if z:
                par=min([options[m,l,'first',u] for u in SEEDS['first']],key=lambda x:(x['training'],x['seed']))
                assert r['parent']==par['seed']
                origin=par['x']
            _,y0,X0,_=data[i,l,phase,s]
            keep=min(expected,len(y0)) if np.array_equal(origin,X0[0]) else 0
            assert r['reused']==keep
            y=y0[:keep]
            if keep<expected:
                name=f'{l}_{phase}_{s}'
                calls=arrays[name+'_calls'][:expected-keep]
                assert calls.shape==(expected-keep,4,3)
                tail=sum(.25*calls[:,k,0] for k in range(4))
                assert (calls[:,:,1].sum()==sum(o['evaluation']>keep for o in r['stops']))
                y=np.r_[y,tail]
            X=proposal_matrix(origin,y,s,.08 if z else .16)
            assert np.array_equal(X[:keep],X0[:keep])
            if keep<expected:
                assert np.array_equal(X[keep:],arrays[name+'_X'][:expected-keep])
            assert npy_hash(X)==r['replay_hash'] and npy_hash(y)==r['loss_hash']
        else:
            _,y,X,_=data[i,l,st,s]
        assert X[y.argmin()].tolist()==a['x'] and y.min()==a['training']
        assert T.decode(l,np.array(a['x']))[1].tolist()==a['gains']
        if a['source'].startswith('AN/'):
            v=d['newval'][a['gain_hash']]['rows']
            assert [cell(x) for x in v]==a['validation']
        else:
            _,source,seed=a['source'].split('/')
            source_row,_,_,v=data[i,l,source,int(seed)]
            assert a['gain_hash']==source_row['gain_hash']
            assert [None if x[4] else x[1:4].tolist() for x in v]==a['validation']
    for row in d['choices']:
        f,m,st=row['family'],row['mode'],row['stage']
        assert row['split']==i
        pools=[[options[mode,f+'-'+a,st,u] for u in SEEDS[st]] for a,mode in zip('MS',[m,'equal'])]
        def rank(r):
            vals=[x[0] for x in r['validation'] if x]
            return 16-len(vals),np.mean(vals) if vals else np.inf,r['seed']
        free=[min(p,key=rank)['seed'] for p in pools]
        assert free==row['pairs']['free']['seeds']
        eligible=[]
        for a,b in product(*pools):
            if any(rank(u)[0] for u in (a,b)):
                continue
            pairs=zip(a['validation'],b['validation'])
            hits=sum(all(1/1.05<=x[k]/y[k]<=1.05 for k in (1,2)) for x,y in pairs)
            if hits>=8:
                eligible.append((rank(a)[1]+rank(b)[1],a['seed'],b['seed']))
        assert row['eligible']==len(eligible)
        assert (row['joint'] is None)==(not eligible)
        if eligible:
            assert row['pairs']['joint']['seeds']==list(min(eligible)[1:])
        for rule,pair in row['pairs'].items():
            if pair:
                assert pair['gains']==[options[mode,f+'-'+a,st,u]['gain_hash']
                                        for mode,a,u in zip([m,'equal'],'MS',pair['seeds'])]

if __name__=='__main__':
    T=engine()
    data=recover(T)
    LOCK.mkdir()
    shutil.copy(OUT/'preflight.json',LOCK)
    inputs=json.loads((LOCK/'preflight.json').read_text())['inputs']
    assert all(digest(ROOT/k)==v for k,v in inputs.items())
    for i in range(1,21):
        d=json.loads((OUT/f'fit-{i:02d}.json').read_text())
        assert d['split']==i and digest(OUT/f'fit-{i:02d}.npz')==d['arrays']
        with np.load(OUT/f'fit-{i:02d}.npz') as arrays:
            check(d,arrays,data)
        for ext in ('json','npz'):
            shutil.copy(OUT/f'fit-{i:02d}.{ext}',LOCK)
    cases=[scenario(T,p,j)[1] for p in range(2) for j in range(N)]
    for k in ('vehicle','noise','exogenous'):
        assert len({c[k] for c in cases})==192
    params,n=collect(LOCK)
    files={str(p.relative_to(HERE)):digest(p) for p in
           [*LOCK.glob('fit-*'),LOCK/'preflight.json',HERE/'DESIGN.md',*HERE.glob('*.py')]}
    write(LOCK/'lock.json',dict(files=files,cases=cases,distinct=len(params),roles=n,
          base='2b31db2110eb9c764d3795d39f707652eb1675d6',cpu_to_lock=cpu()))
    print('Verified all streams, gains, selectors and case inputs. Distinct:',len(params),'roles:',n)
