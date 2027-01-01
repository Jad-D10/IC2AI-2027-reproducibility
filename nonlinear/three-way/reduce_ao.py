"""AO paired summaries with AN's identical crossed bootstrap. No simulations."""
from ao import *
from analyze import summarize,change,ci,level
from collections import Counter

def load_data(plan):
    meta=read(LOCK/'lock.json')['cases']
    old=read(HERE/'evidence/assessment.json')['receipts']
    receipts=read(EVID/'ao-receipts.json')
    assert receipts['lock']==digest(FROZEN/'lock.json')
    assert len(old)==len(receipts['rows'])==192
    for p,panel in enumerate(PANELS):
        data={k:np.full((N,len(FIELDS)),np.nan) for k in plan['params']}
        guards=[]
        highest=0
        for j in range(N):
            idx=p*N+j
            name=f'{panel}-{j:02d}.json.gz'
            for reuse,folder,receipt in [(True,HERE/'evidence/assess',old[idx]),
                                         (False,EVID/'ao-cases',receipts['rows'][idx])]:
                f=folder/name
                assert digest(f)==receipt['hash']
                r=json.loads(gzip.decompress(f.read_bytes()))
                rows=r.pop('rows')
                assert r==meta[idx] and len(rows)==receipt['calls']
                assert sum(bool(x['stop']) for k,x in rows)==receipt['stops']
                if reuse:
                    lookup={k.split('@')[1]:k for k in plan['reused']}
                    assert len(lookup)==len(rows)
                else:
                    assert [k for k,x in rows]==plan['needed']
                seen=set()
                for raw,o in rows:
                    key=lookup[raw] if reuse else raw
                    assert key not in seen
                    seen.add(key)
                    assert o['residual']<=1e-8
                    highest=max(highest,o['residual'])
                    if o['stop']:
                        assert not set(o)&set(FIELDS)
                        guards.append(dict(panel=panel,case=j,key=key,reused=reuse,
                                           guard=o['stop']['guard'],time=o['stop']['end_s']))
                    else:
                        assert o['samples']==6000
                        data[key][j]=[o[k] for k in FIELDS]
                        e=np.array([o[k] for k in E])
                        assert np.isfinite(data[key][j]).all()
                        assert abs(o['Je']-np.mean(e/[.41,.023,.026,.021]))<1e-11
                        assert abs(o['Jt']-np.mean(e/np.sqrt(12)/[.10,.02,.02,.03]))<1e-11
        yield p,data,guards,highest

def panels(rows,rule,labels,data):
    x={a:np.full((20,N,len(FIELDS)),np.nan) for a in labels}
    submit=np.zeros((20,N),bool)
    for r in rows:
        selection=r['pair'][labels]['chosen'] if rule=='pair' else r[rule]
        if selection:
            i=r['split']-1
            assert not submit[i].any()
            submit[i]=True
            for a in labels:
                x[a][i]=data[selection[a]['id']]
    return x,submit

def support(rows):
    out=dict()
    for pair in ['KS','MS','MK','triple']:
        stats=[r['triple_stats'] if pair=='triple' else r['pair'][pair]['stats'] for r in rows]
        for k in ['pool','unique_pool','complete','eligible','unique_eligible']:
            out[pair+'_'+k]=sum(v[k] for v in stats)
        out[pair+'_splits']=sum(v['eligible']>0 for v in stats)
        out[pair+'_ids']=' '.join(str(r['split']) for r,v in zip(rows,stats) if v['eligible'])
    common=[r for r in rows if r['allpairs']]
    out['intersection']=len(common)
    out['intersection_ids']=' '.join(str(r['split']) for r in common)
    for a in ARMS:
        out['same_'+a]=sum(r['pair_identity'][a] for r in common)
    out['same_all']=sum(all(r['pair_identity'].values()) for r in common)
    return out

def common_summary(key,x,submit,p):
    good=np.stack([np.isfinite(x[a][:,:,0]) for a in ARMS]).all(0)
    activity=np.stack([x[a][:,:,6:8] for a in ARMS])
    hits=((activity.max(0)/activity.min(0))<=1.05).all(2)
    levels=dict(**key,splits=int(submit.any(1).sum()),contributing=int(good.any(1).sum()),
                attempts=int(submit.sum()),completed=int(good.sum()),joint_band=int(hits.sum()))
    means=[]
    for a,b in PAIRS:
        for j,k in enumerate(METRICS):
            z=change(np.where(good,np.log(x[a][:,:,j]/x[b][:,:,j]),np.nan),p,k)
            means.append(dict(**levels,contrast=a+b,metric=k,**ci(z),
                              numerator=level(x[a][:,:,j],good),denominator=level(x[b][:,:,j],good)))
    for k in METRICS:
        if good.any():
            ks,ms,mk=[r['point'] for r in means if r['metric']==k]
            assert abs((100+ks)*(100+mk)/100-(100+ms))<1e-9
    return means

def reduce(out):
    plan=read(FROZEN/'choices.json')
    activity,contrasts,sup,triples,guards=[],[],[],[],[]
    totals=[]
    for p,data,stops,resid in load_data(plan):
        guards+=stops
        totals.append(dict(panel=PANELS[p],max_residual=resid,stops=len(stops),
                           new_stops=sum(not r['reused'] for r in stops)))
        for law,st,mode in product(CODES,STAGES,MODES):
            rows=[r for r in plan['records'] if (r['law'],r['stage'],r['mode'])==(law,st,mode)]
            assert len(rows)==20
            key=dict(law=law,stage=st,mode=mode)
            if p==0:
                sup.append(dict(**key,**support(rows)))
            key.update(panel=PANELS[p])
            for rule in ('free','pair','triple'):
                if rule!='pair':
                    trio,mask=panels(rows,rule,'MKS',data)
                    triples+=common_summary(dict(**key,rule=rule),trio,mask,p)
                for a,b in PAIRS:
                    v,submit=panels(rows,rule,a+b,data)
                    z,est=summarize(dict(**key,rule=rule,contrast=a+b),v[a],v[b],submit,p)
                    activity.append(z)
                    for m in est:
                        m['numerator_mean']=m.pop('M_mean')
                        m['denominator_mean']=m.pop('S_mean')
                    contrasts+=est
    for r in activity:
        for orig,renamed in [('M','numerator'),('S','denominator')]:
            for name in ('only_stop','wins','completion_wins'):
                r[renamed+'_'+name]=r.pop(orig+'_'+name)
    out.mkdir()
    for name,records in [('estimates',contrasts),('attempts',activity),('common',triples),
                         ('support',sup),('guards',guards),('audit',totals)]:
        table(out/(name+'.csv'),records)
    print('Ledger checks',totals,flush=True)
    return contrasts

if __name__=='__main__':
    reduce(RES)
