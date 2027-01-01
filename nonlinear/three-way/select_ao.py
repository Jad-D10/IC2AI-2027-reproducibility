"""Fix every comparison without D0/D1 responses, using validation data only."""
from ao import *
from collections import Counter

def joint_triple(pools):
    feasible=[]
    complete=0
    for group in product(*(pools[a] for a in ARMS)):
        v=np.asarray([locked.validation(x) for x in group])
        if not np.isfinite(v).all():
            continue
        complete+=1
        hits=int(((v[:,:,1:].max(0)/v[:,:,1:].min(0))<=1.05).all(1).sum())
        if hits>=8:
            rank=(sum(a[:,0].mean() for a in v),*(x['seed'] for x in group))
            feasible.append((rank,hits,group))
    winner=min(feasible,key=lambda z:z[0]) if feasible else None
    return dict(pool=27,complete=complete,eligible=len(feasible),
                unique_pool=int(np.prod([len({x['gain_hash'] for x in p}) for p in pools.values()])),
                unique_eligible=len({tuple(x['gain_hash'] for x in z[2]) for z in feasible}),
                hits=winner[1] if winner else None),winner[2] if winner else None

def selected(a):
    return dict(id=gid(a['law'],a['gains']),seed=a['seed'],val_stops=a['validation'].count(None))

def compile_choices(auth):
    ks={(a['split'],a['law'],a['stage'],a['seed']):a for a in auth['offers']}
    prior={s:read(C8/f'pretest/{s}.json')['pairs'] for s in ['short','final']}
    records=[]
    params={}
    for i in range(1,21):
        d=read(LOCK/f'fit-{i:02d}.json')
        for law,st,mode in product(CODES,STAGES,MODES):
            family=law[:3]
            an,=[r for r in d['choices'] if (r['family'],r['stage'],r['mode'])==(family,st,mode)]
            pools={'K':[ks[i,law,st,s] for s in SEEDS[st]]}
            for a in 'MS':
                pools[a]=[r for r in d['offers'] if (r['stage'],r['mode'],r['law'])==
                          (st,mode if a=='M' else 'equal',family+'-'+a)]
            for p in pools.values():
                assert [a['seed'] for a in p]==list(SEEDS[st])
            lookup={locked.key(r):r for p in pools.values() for r in p}
            assert len(lookup)==9
            free={a:selected(locked.free(p)) for a,p in pools.items()}
            pairs={}
            for a,b in PAIRS:
                q=locked.select(pools[a],pools[b])
                assert [selected(lookup[k]) for k in q['free']]==[free[a],free[b]]
                if (a,b)==('M','S'):
                    assert all(q[k]==an[k] for k in q)
                if mode=='equal' and st in prior:
                    role=lambda x:CODES[law].split('-')[1] if x=='K' else x
                    old,=[r for r in prior[st] if (r['split'],r['family'],r['first'],r['base'])==
                          (i,family,role(a),role(b))]
                    for key in ('joint','free'):
                        assert old[key]==([k.replace(law,CODES[law]) for k in q[key]] if q[key] else None)
                    assert old['eligible']==q['eligible']
                pair={label:selected(lookup[k]) for label,k in zip([a,b],q['joint'])} if q['joint'] else None
                pairs[a+b]=dict(stats={k:v for k,v in q.items() if k not in ['free','joint']},chosen=pair)
            stats,triple=joint_triple(pools)
            tri={label:selected(r) for label,r in zip(ARMS,triple)} if triple else None
            same={}
            for label in ARMS:
                both=[r['chosen'] for k,r in pairs.items() if label in k]
                same[label]=both[0][label]['id']==both[1][label]['id'] if all(both) else None
            allpairs=all(z['chosen'] for z in pairs.values())
            if tri:
                assert allpairs
            row=dict(law=law,stage=st,mode=mode,split=i,free=free,pair=pairs,triple=tri,
                     triple_stats=stats,allpairs=allpairs,pair_identity=same)
            records.append(row)
            vectors={gid(r['law'],r['gains']):[r['law'],r['gains']] for r in lookup.values()}
            for chosen in [free,tri,*(r['chosen'] for r in pairs.values())]:
                if chosen:
                    for x in chosen.values():
                        key=x['id']
                        assert params.setdefault(key,vectors[key])==vectors[key]
    old={law+'@'+key for key,(law,g) in collect(LOCK)[0].items()}
    assert old<=params.keys() and len(old)==370
    needed=sorted(params.keys()-old)
    assert len(records)==360
    return dict(records=records,params=params,needed=needed,reused=sorted(old))

if __name__=='__main__':
    certify_an()
    auth=read(OUT/'auth.json')
    choices=compile_choices(auth)
    print('New physical gains by law',Counter(k.split('@')[0] for k in choices['needed']))
    print('AN reuse',len(choices['reused']))
    for law in CODES:
        for st,mode in product(STAGES,MODES):
            g=[x for x in choices['records'] if (x['law'],x['stage'],x['mode'])==(law,st,mode)]
            print(law,st,mode,*[sum(bool(x['pair'][a+b]['chosen']) for x in g) for a,b in PAIRS],
                  sum(x['allpairs'] for x in g),sum(bool(x['triple']) for x in g))
    write(OUT/'choices.json',choices)
