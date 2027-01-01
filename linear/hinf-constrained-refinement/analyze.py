"""Analyze fixed paired development assessments. No controller selection."""
from experiment import *
import pandas as pd
TABLES=ROOT/'tables'
SPLITS=list(range(12))
SAMPLES=96
SNAPS=['D','F','F4','D_cpu','F_cpu','D_wall','F_wall']
CONTRASTS=[('F','D'),('F4','D'),('F_cpu','D_cpu'),('F_wall','D_wall')]
CONTRASTS+=[(a,a+'_strip') for a in SNAPS if a.startswith('F')]
CONTRASTS+=[(a,b) for a in SNAPS for b in ('H','K0')]+[('H','K0')]
def save(name,rows):
    pd.DataFrame(rows).to_csv(TABLES/(name+'.csv'),index=False,float_format='%.15g')

def array(rows):
    return np.array([[r[m] for m in METRICS] if r and r['ok'] else [np.nan]*len(METRICS) for r in rows])

def delta_value(a,b,m):
    if m in ('outside','bounds'):
        return a-b
    return (a/b-1)*100 if b>0 else np.nan

def summarize(a,b):
    r=(a/b-1)*100
    for m in ('outside','bounds'):
        j=METRICS.index(m)
        r[...,j]=a[...,j]-b[...,j]
    return r

def bootstrap(a,b):
    # Splits and nested cases, the same draw for both sides and all endpoints.
    # Repeated identical splits get independent within-split draws.
    n=len(SPLITS)
    rng=np.random.default_rng(0x414C4253)
    s=rng.integers(n,size=(5000,n,1))
    j=rng.integers(SAMPLES,size=(5000,n,SAMPLES))
    ok=np.isfinite(a[:,:,0]+b[:,:,0])
    count=ok[s,j].sum(axis=(1,2))
    def summed(x):
        return np.where(ok[:,:,None],x,0.)[s,j].sum(axis=(1,2))/count[:,None]
    with np.errstate(invalid='ignore',divide='ignore'):
        draws=summarize(summed(a),summed(b))
    res=[]
    for col in draws.T:
        keep=col[np.isfinite(col)]
        res.append((len(keep),*(np.percentile(keep,[2.5,97.5]) if len(keep) else [np.nan]*2)))
    return res

def comparison(avail,first,base,paired,individual):
    a,b=[np.stack([array(avail[i].get(k,[None]*SAMPLES)) for i in SPLITS]) for k in (first,base)]
    vi,xi=map(METRICS.index,['V','X'])
    interval=bootstrap(a,b)
    for i in SPLITS+['all']:
        x,y=(a[i],b[i]) if i!='all' else (a.reshape(-1,len(METRICS)),b.reshape(-1,len(METRICS)))
        nx,ny=np.isfinite(x[:,0]),np.isfinite(y[:,0])
        exists=np.concatenate([np.full(SAMPLES,first in avail[j] and base in avail[j])
                              for j in (SPLITS if i=='all' else [i])])
        ok=nx&ny
        aa,bb=x[ok],y[ok]
        match=lambda t: (t>=1/1.05)&(t<=1.05)
        mv=match(aa[:,vi]/bb[:,vi])
        mx=match(aa[:,xi]/bb[:,xi])
        info=dict(first=first,base=base,split=i,planned=len(x),missing=(~exists).sum(),
                  attempted=exists.sum(),joint=ok.sum(),first_only=(nx&~ny&exists).sum(),
                  base_only=(~nx&ny&exists).sum(),neither=(~nx&~ny&exists).sum(),
                  match_V=mv.sum(),match_X=mx.sum(),match_both=(mv&mx).sum())
        if i!='all':
            for ix,case in enumerate(group(i,'evaluation')):
                item=dict(first=first,base=base,split=i,case=case,attempted=exists[ix],first_ok=nx[ix],base_ok=ny[ix])
                if ok[ix]:
                    for m,z,w in zip(METRICS,x[ix],y[ix]):
                        item['diff_'+m]=z-w
                        item['effect_'+m]=delta_value(z,w,m)
                    item['joint_match']=match(x[ix,vi]/y[ix,vi])&match(x[ix,xi]/y[ix,xi])
                individual.append(item)
        for j,m in enumerate(METRICS):
            r=dict(info,metric=m,unit='pp' if m in ('outside','bounds') else '%')
            if len(aa):
                xa,xb=aa[:,j],bb[:,j]
                diff=xa-xb
                r.update(mean_first=xa.mean(),mean_base=xb.mean(),paired_diff=diff.mean(),
                       ratio=xa.mean()/xb.mean() if xb.mean()>0 else np.nan,
                       effect=delta_value(xa.mean(),xb.mean(),m),lower=(diff<0).sum(),
                       equal=(diff==0).sum(),higher=(diff>0).sum())
            if i=='all':
                r['draws'],r['lo'],r['hi']=interval[j]
            paired.append(r)

def analyze():
    TABLES.mkdir(exist_ok=True)
    avail={}
    selection,nominal,slots,cases,metrics,usage=[],[],[],[],[],[]
    scale=np.tile([.41,.023,.026,.021],3)[None,:]/np.array([20.601,.5,.5,.1])[:,None]
    for i in SPLITS:
        folder=DATA/str(i)
        fr=read(folder/'freeze.json')
        ev=read(folder/'evaluation.json')
        assert ev['freeze_sha']==sha(folder/'freeze.json')
        avail[i]={}
        if fr.get('missing'):
            continue
        for label,obj in fr['designs'].items():
            k=np.array(obj['K'])
            y=k*scale
            cross=y.copy()
            cross[np.tile(np.eye(4,dtype=bool),3)]=0
            groups=np.linalg.norm(cross.reshape(4,3,4),axis=1)
            row=dict(split=i,design=label,key=obj['key'],admissible=obj['admissible'],
                   share=np.linalg.norm(cross)/np.linalg.norm(y),active=(groups>1e-10).sum(),
                   **{f'cross_{z}{w}':groups[z,w] for z,w in zip(*np.where(~np.eye(4,dtype=bool)))})
            au=obj['audit']
            if au:
                row.update({k:au.get(k) for k in ('load','noise','hard','abscissa','reason')})
                row.update(rho0=au['rho'][0],rho4=au['rho'][1],max_ss_diff=max(au.get('ss_max_errors',[np.nan])))
            nominal.append(row)
        k0=ev['evaluations']['K0']['avg']
        for label,evr in ev['evaluations'].items():
            assert [r['case'] for r in evr['rows']]==group(i,'evaluation')
            avail[i][label]=evr['rows']
            for row in evr['rows']:
                cases.append(dict(split=i,design=label,**{k:v for k,v in row.items() if k!='check'}))
        for label,z in fr['selections'].items():
            win=z['winner']
            pick=z['slots'][win] if win is not None else {}
            v=pick.get('avg',{})
            va=v.get('V')
            ve=(ev['evaluations'].get(label,{}).get('avg') or {}).get('V')
            selection.append(dict(split=i,design=label,charged=z['n'],actual_train=z['train_flights'],
                  actual_val=z['validation_flights'],cpu=z['train_cpu'],wall=z['train_wall'],
                  selection_cpu=z['cost']['cpu'],selection_wall=z['cost']['wall'],
                  **{j:z['counts'].get(j,0) for j in ('ok','soft','hard','stability','stop')},
                  slots=len(z['slots']),eligible=sum(a['reason']=='ok' for a in z['slots']),
                  winner=win,at=pick.get('at'),key=pick.get('key'),val_Je=v.get('Je'),val_V=va,
                  val_cap=fr['cap'],val_pass=va<=fr['cap'] if va is not None else None,
                  eval_V=ve,eval_K0=k0['V'] if k0 else None,
                  eval_vs_val_pass=ve<=fr['cap'] if ve is not None else None,
                  eval_vs_K0_pass=ve<=k0['V'] if ve is not None and k0 else None))
            for s in z['slots']:
                slots.append(dict(split=i,design=label,slot=s['slot'],at=s.get('at'),key=s.get('key'),
                            reason=s['reason'],**(s.get('avg') or {})))
        for z in read(folder/('train.json' if (folder/'train.json').exists() else 'equal.json'))['segments']:
            usage.append(dict(split=i,arm=z['arm'],stage=z['stage'],d=z['d'],charged=BUDGET[z['stage']],
                              actual=z['actual_flights'],cpu=z['cost']['cpu'],wall=z['cost']['wall']))
    for label in sorted(set().union(*[set(avail[i]) for i in SPLITS])):
        for i in SPLITS+['all']:
            rows=[r for j in (SPLITS if i=='all' else [i]) for r in avail[j].get(label,[])]
            ok=[r for r in rows if r['ok']]
            for m in METRICS:
                v=np.array([r[m] for r in ok])
                metrics.append(dict(design=label,split=i,planned=SAMPLES*(len(SPLITS) if i=='all' else 1),
                       attempted=len(rows),completed=len(ok),metric=m,mean=v.mean() if len(v) else None,
                       p95=np.percentile(v,95) if len(v) else None,maximum=v.max() if len(v) else None))
    paired,individual=[],[]
    for a,b in CONTRASTS:
        comparison(avail,a,b,paired,individual)
    for name,rows in [('selections',selection),('nominal',nominal),('validation',slots),('cases',cases),
                      ('metrics',metrics),('paired',paired),('case_deltas',individual),('stages',usage)]:
        save(name,rows)
    frame=pd.DataFrame(paired)
    gates=[]
    for arm in ('F','F4'):
        for b in ('D',arm+'_strip'):
            sl=frame[(frame['first']==arm)&(frame.base==b)]
            def passed(m):
                v=sl[(sl.split!='all')&(sl.metric==m)]
                return bool(len(v)==len(SPLITS) and (v.joint==SAMPLES).all() and
                          ((v.paired_diff<0) if m=='Je' else (v.paired_diff<=0)).all())
            pool=sl[(sl.metric=='Je')&(sl.split=='all')].iloc[0]
            checks=dict(complete=bool(pool.joint==len(SPLITS)*SAMPLES),pooled_tracking=bool(pool.joint and pool.effect<=-5),
                    support=bool((sl[sl.split!='all'].match_both>=SAMPLES//2).all()),
                    **{m:passed(m) for m in ['Je','Jt','V','X','peak','bounds']})
            gates.append(dict(first=arm,base=b,passed=all(checks.values()),**checks))
    save('gates',gates)

if __name__=='__main__':
    t=charges()
    analyze()
    print('analysis',delta(t))
