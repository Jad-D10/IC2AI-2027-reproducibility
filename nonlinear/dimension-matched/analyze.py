"""Recompute the prespecified comparison from the immutable locks and assessment."""
from assess import *
from itertools import product
from functools import cache
from collections import Counter

RESULTS=HERE/'results'
FAMILIES=('ABS','SMC')
RULES=('free','joint')
MODES=('equal','scaled','near_cpu')

@cache
def weights(key,n):
    w=stream(3026122902,key).integers(n,size=(5000,n))
    draws=np.bincount((w+np.arange(5000)[:,None]*n).ravel(),minlength=5000*n)
    return np.vstack((np.ones(n),draws.reshape(5000,n)))

def crossed(values,p):
    """values has split × case axes. First row is the unreweighted estimate."""
    support=np.isfinite(values)
    wf=weights(0,20)*support.any(1)
    wc=weights(p+1,N)
    count=wc@support.T
    num=wc@np.nan_to_num(values).T
    means=np.divide(num,count,out=np.zeros_like(num),where=count>0)
    denom=wf.sum(1)
    ans=np.divide((means*wf).sum(1),denom,out=np.full_like(denom,np.nan),
                  where=(denom>0)&~((wf>0)&(count==0)).any(1))
    return ans

def ci(z):
    valid=z[1:][np.isfinite(z[1:])]
    lo,hi=np.percentile(valid,[2.5,97.5]) if len(valid) else (None,None)
    return dict(point=z[0] if np.isfinite(z[0]) else None,lo=lo,hi=hi,undefined=5000-len(valid))

def check_read(folder,manifest,params):
    receipts=json.loads((folder/'assessment.json').read_text())['receipts']
    assert len(receipts)==192
    for p,panel in enumerate(PANELS):
        data={key:np.full((N,len(FIELDS)),np.nan) for key in params}
        max_residual=0.
        for j in range(N):
            path=folder/'assess'/f'{panel}-{j:02d}.json.gz'
            r=receipts[p*N+j]
            assert digest(path)==r['hash']
            entry=json.loads(gzip.decompress(path.read_bytes()))
            rows=entry.pop('rows')
            assert entry==manifest['cases'][p*N+j]
            assert r['calls']==len(rows)==len(params) and [k for k,o in rows]==list(params)
            assert sum(bool(o['stop']) for k,o in rows)==r['stops']
            for k,o in rows:
                assert 0<=o['residual']<=1e-8
                max_residual=max(max_residual,o['residual'])
                if o['stop']:
                    assert 0<=o['stop']['end_s']<=11.998 and not set(o).intersection(FIELDS)
                else:
                    assert o['samples']==6000
                    data[k][j]=[o[m] for m in FIELDS]
                    e=np.array([o[m] for m in E])
                    assert abs(o['Je']-np.mean(e/[.41,.023,.026,.021]))<1e-11
                    assert abs(o['Jt']-np.mean(e/np.sqrt(12)/[.10,.02,.02,.03]))<1e-11
                    assert np.isfinite(data[k][j]).all() and np.all(data[k][j,:8]>0)
        print(panel,'max RLS residual',max_residual)
        yield p,data

def group(choices,family,st,mode):
    return [r for r in choices if (r['family'],r['stage'],r['mode'])==
             (family,st,'equal' if mode=='near_cpu' else mode) and
             (mode!='near_cpu' or r['cpu_match'])]

def pairs(rows,rule,data):
    a=np.full((20,N,len(FIELDS)),np.nan)
    b=a.copy()
    submitted=np.zeros((20,N),bool)
    for row in rows:
        x=row['pairs'][rule]
        if not x:
            continue
        i=row['split']-1
        assert not submitted[i].any()
        submitted[i]=True
        a[i],b[i]=(data[k] for k in x['gains'])
    return a,b,submitted

def support_rows(choices):
    out=[]
    for f,st,m in product(FAMILIES,STAGES,MODES):
        g=group(choices,f,st,m)
        for rule in RULES:
            x=[r['pairs'][rule] for r in g if r['pairs'][rule]]
            sizes={k:sum(r[k] for r in g) for k in ('pool','complete','unique_pool','eligible','unique_eligible')}
            hits={k+'_'+h:sum(pair[k][j] for pair in x) for k in ('val_band','val_cap')
                  for j,h in enumerate(('V','X','both'))}
            out.append(dict(family=f,stage=st,mode=m,rule=rule,available_splits=len(g),
                            selected_splits=len(x),**sizes,selected_val_pairs=len(x)*16,
                            val_M_stops=sum(pair['val_stops'][0] for pair in x),
                            val_S_stops=sum(pair['val_stops'][1] for pair in x),**hits))
    return out

def ratios(a,b,both):
    for j,k in enumerate(FIELDS):
        v=np.where(both,a[:,:,j],np.nan)
        w=np.where(both,b[:,:,j],np.nan)
        yield k,np.log(v/w) if k in METRICS else v-w

def change(x,p,k):
    z=crossed(x,p)
    if k in METRICS:
        with np.errstate(invalid='ignore'):
            return 100*np.expm1(z)
    return z

def level(v,both):
    count=both.sum(1)
    if count.sum()==0:
        return None
    ok=count>0
    return (np.where(both,v,0.).sum(1)[ok]/count[ok]).mean()

def summarize(key,a,b,submitted,p):
    x,y=a[:,:,0],b[:,:,0]
    ca,cb=np.isfinite(x),np.isfinite(y)
    both=ca&cb
    activity=a[:,:,6:8]/b[:,:,6:8]
    band=(activity>=1/1.05)&(activity<=1.05)
    cap=activity<=1.05
    hits={name+'_'+label:int(z.sum()) for name,t in [('band',band),('cap',cap)]
          for label,z in zip(('V','X','both'),[t[:,:,0],t[:,:,1],t.all(2)])}
    coverage=band.all(2)
    stats=dict(supported=int(submitted.any(1).sum()),contributing=int(both.any(1).sum()),
               attempted=int(submitted.sum()),paired=int(both.sum()),M_only_stop=int((~ca&cb).sum()),
               S_only_stop=int((ca&~cb).sum()),both_stop=int((submitted&~ca&~cb).sum()),
               M_wins=int((x<y).sum()),S_wins=int((x>y).sum()),ties=int((both&(x==y)).sum()),
               M_completion_wins=int((x<y).sum()+(ca&~cb).sum()),
               S_completion_wins=int((x>y).sum()+(~ca&cb).sum()),**hits,
               half_band_splits=int((coverage.sum(1)>=48).sum()))
    assert stats['paired']==stats['ties']+stats['M_wins']+stats['S_wins']
    assert stats['attempted']==stats['paired']+stats['M_only_stop']+stats['S_only_stop']+stats['both_stop']
    measures=[]
    for j,(k,val) in enumerate(ratios(a,b,both)):
        z=change(val,p,k)
        measures.append(dict(**key,metric=k,**ci(z),M_mean=level(a[:,:,j],both),S_mean=level(b[:,:,j],both)))
    for k,v in [('band_all_pct',np.where(submitted,100.*coverage,np.nan)),
                ('stop_delta_pp',np.where(submitted,100.*(~ca)-100.*(~cb),np.nan))]:
        measures.append(dict(**key,metric=k,**ci(crossed(v,p)),M_mean=None,S_mean=None))
    return dict(**key,**stats),measures

def shifts(key,e,d,p):
    both=np.isfinite(np.stack([x[:,:,0] for x in (*e[:2],*d[:2])])).all(0)
    common=(e[2]&d[2]).any(1)
    for (k,x),(l,y) in zip(ratios(*e[:2],both),ratios(*d[:2],both),strict=True):
        assert k==l
        if k not in METRICS:
            continue
        v,w=change(x,p,k),change(y,p,k)
        yield dict(**key,metric=k,common_support=common.sum(),contributing=both.any(1).sum(),
                   pairs=both.sum(),equal_common=v[0] if common.any() else None,
                   scaled_common=w[0] if common.any() else None,**ci(w-v))

def reduce(folder):
    assert not RESULTS.exists()
    manifest=json.loads((LOCK/'lock.json').read_text())
    params,n=collect(LOCK)
    assert [len(params),n]==[manifest['distinct'],manifest['roles']]
    choices=[r for i in range(1,21) for r in json.loads((LOCK/f'fit-{i:02d}.json').read_text())['choices']]
    all_stats,all_metrics,delta=[],[],[]
    for p,data in check_read(folder,manifest,params):
        for f,st,rule in product(FAMILIES,STAGES,RULES):
            key=dict(panel=PANELS[p],family=f,stage=st,rule=rule)
            contrasts={}
            for m in MODES:
                contrasts[m]=pairs(group(choices,f,st,m),rule,data)
                stats,measures=summarize(dict(**key,mode=m),*contrasts[m],p)
                all_stats.append(stats)
                all_metrics+=measures
            delta+=list(shifts(key,contrasts['equal'],contrasts['scaled'],p))
    RESULTS.mkdir()
    table(RESULTS/'activity.csv',all_stats)
    table(RESULTS/'estimates.csv',all_metrics)
    table(RESULTS/'shift_pp.csv',delta)
    table(RESULTS/'support.csv',support_rows(choices))

if __name__=='__main__':
    reduce(OUT if (OUT/'assessment.json').exists() else HERE/'evidence')
