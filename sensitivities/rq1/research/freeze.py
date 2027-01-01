"""Build the full paired lock, independently verifying costs, gains and selection."""
import experiment as e
from experiment import DATA,np,csv,json,time
from collections import Counter
import archive,selection,verify_e
import itertools,importlib.util

def original_selector():
    spec=importlib.util.spec_from_file_location('c8locked',e.C8/'protocol/locked.py')
    original=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(original)
    return original.select

def audit_grid(rows):
    assert len(rows)==840
    starts={(r['training'],r['split'],r['law'],r['seed']):r for r in rows}
    assert len(starts)==840
    values=verify_e.original()
    for arm in 'ET':
        with e.gzip.open(DATA/f'validation_{arm}.csv.gz','rt') as f:
            assert all(r['training']==arm for r in csv.DictReader(f))
    val=verify_e.validation(DATA/'validation_T.csv.gz')
    report=json.loads((DATA/'train.json').read_text())
    assert report['build']==json.loads((DATA/'replay_E.json').read_text())['build']
    centers=report['build']['centers']
    guards=json.loads((DATA/'train_stops_T.json').read_text())
    stops={(r['split'],r['law'],r['seed'],r['proposal'],r['id'],r['delay']):r for r in guards}
    assert len(stops)==len(guards)==report['train_stops_T']
    max_err=0.
    for i in range(1,21):
        path=DATA/'training'/f'{i:02}'
        assert json.loads(path.with_suffix('.json').read_text())==[r for r in rows if r['split']==i]
        with np.load(path.with_suffix('.npz')) as data:
            for arm,law,seed in itertools.product('ET',e.DIMS,e.SEEDS):
                key=arm,i,law,seed
                s=starts[key]
                tag=f'{arm}.{law}.{seed}.'
                X,scores=data[tag+'x'],data[tag+'scores']
                assert X.shape==(161,e.DIMS[law]) and np.max(abs(X))<=1
                assert archive.npy_hash(X)==s['design_hash']
                assert np.array_equal(X,e.proposal_matrix(np.zeros(e.DIMS[law]),scores,seed,.16))
                j=int(np.argmin(scores))
                assert j+1==s['best_at'] and s['loss']==scores[j] and s['x']==X[j].tolist()
                g=np.array(centers[law])*10**X[j]
                assert s['g']==g.tolist() and s['gain_hash']==archive.sha(g.astype('<f8').tobytes())
                if arm=='E':
                    assert np.array_equal(scores,values[key]['losses'])
                    assert s['gain_hash']==values[key]['gain_hash']
                    continue
                raw=data[tag+'conditions']
                assert raw.shape==(161,4,10)
                ok=raw[:,:,1]==0
                assert np.isfinite(raw[ok]).all() and np.isnan(raw[~ok,3:]).all()
                assert (~ok).sum()==s['train_stops']
                assert np.array_equal(scores,sum(.25*raw[:,pos,0] for pos in range(4)))
                for a,pos in np.argwhere(~ok):
                    r=stops.pop((i,law,seed,a+1,e.PLAN[i-1]['train'][pos//2],4*(pos%2)))
                    assert r['stop'] and raw[a,pos,2]==r['end_s'] and raw[a,pos,0]==100-50*r['end_s']/12
                complete=raw[ok]
                axes=complete[:,6:]
                je=(axes/[.41,.023,.026,.021]).mean(axis=1)
                jt=(axes/np.sqrt(12)/[.10,.02,.02,.03]).mean(axis=1)
                assert np.array_equal(je,complete[:,3]) and np.array_equal(jt,complete[:,4])
                loss=(e.AE/e.AT)*jt+complete[:,5]/5000
                err=float(np.max(abs(loss-complete[:,0]),initial=0))
                assert err==0
                max_err=max(max_err,err)
                v=val[i,law,seed]
                mask=v[:,4]==0
                assert int((~mask).sum())==s['validation_stops']
                jt=(v[mask,6:]/np.sqrt(12)/[.10,.02,.02,.03]).mean(1)
                assert np.array_equal(jt,v[mask,5])
                assert np.array_equal(v[mask,0],e.FACTOR*jt+v[mask,2]/5000)
                values[key]=dict(x=s['x'],g=s['g'],training=s['loss'],validation=v[:,:6])
    assert not stops
    print('Checked all proposal streams, training costs, validation axes, gains and guards. Max T loss error',max_err)
    return starts,values

def check_locks(data,tables):
    selector=original_selector()
    selected=set(); historical=set()
    def pool(arm,i,law,metric):
        result=[]
        for seed in e.SEEDS:
            d=data[arm,i,law,seed]
            v=d['validation']
            result.append(dict(split=i,law=law,seed=seed,gains=d['g'],
                           validation=[None if r[4] else [r[metric],r[2],r[3]] for r in v]))
        return result
    for r in tables['choices']:
        i,a,b,p,rule=(r[k] for k in ('split','first','base','procedure','rule'))
        args=[pool(p[0],i,law,1 if p[1]=='E' else 5) for law in (a,b)]
        native=selector(*args)
        assert bool(r['supported'])==(native[rule] is not None)
        if not r['supported']:
            continue
        for k,law,target in zip(('first','base'),(a,b),native[rule],strict=True):
            seed=r[k+'_seed']
            assert f'{law}/{i:02}/{seed}'==target
            g=np.array(data[p[0],i,law,seed]['g'],dtype='<f8')
            assert r[k+'_hash']==archive.sha(g.tobytes())
            selected.add((p[0],i,law,seed))
            if p=='EE':
                historical.add((i,law,seed))
        if rule=='joint':
            assert r['hits']==native['hits']
    return sorted(selected),sorted(historical)

def files():
    return [e.HERE/p for p in ('experiment.py','selection.py','archive.py','cma.py','train.py',
             'freeze.py','test_panels.py','analysis.py','secondary.py','verify_e.py','DESIGN.md','SUPPLEMENT.md','inputs.sha256')]+[
           DATA/p for p in ('train.json','replay_E.json','starts.json','choices.csv','support.csv',
                           'options.csv','endpoints.csv','validation_T.csv.gz','validation_E.csv.gz',
                           'selected.json','train_stops_T.json','incumbents_E.npz')]+sorted((DATA/'training').glob('*'))
def hashes():
    return {str(p.relative_to(e.HERE)):e.digest(p) for p in files()}

def main():
    rows=json.loads((DATA/'starts.json').read_text())
    starts,values=audit_grid(rows)
    tables=selection.select(values)
    ids=verify_e.compare(tables)
    roles,ee=check_locks(values,tables)
    assert len(tables['choices'])==1440
    for stem,items in tables.items():
        e.makecsv(DATA/(stem+'.csv'),items)
    e.dump(DATA/'selected.json',dict(roles=roles,historical=ee))
    n=len({(k[2],starts[k]['gain_hash']) for k in roles})
    print('Historical EE matched ABS-M/S:',ids)
    print('Actual C8 selector matches all 1,440 choices incl unsupported pairs.')
    print('Selected candidate roles',len(roles),'EE',len(ee),'unique law-gain',n,'simulator calls',n*192)
    e.dump(DATA/'lock.json',dict(frozen=e.now(),hashes=hashes(),historical_roles=len(ee),
            selected_roles=len(roles),unique_gains=n,planned_test_calls=192*n,role_attempts=len(roles)*192))

if __name__=='__main__':
    main()
