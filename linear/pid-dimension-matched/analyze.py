"""Reconstruct selections and account for every proposed and attempted pair, offline."""
from common import *
from lock import completed,STAGES,METRICS,evidence_files,pick,CODE
from inputs import stream
from collections import Counter,defaultdict
SPLITS=range(12)
PP=("outside","bounds")
CONTRASTS=[("F","D"),("F4","D"),("F4","F"),("F4all","D"),("F4all","F"),("F4all","F4"),
           ("F60","D60"),("F90","D90"),("F_joint","D_for_F"),("F4_joint","D_for_F4"),
           ("H","D"),("H","F"),("H","F4")]
def numeric(r):
    return {k:float(r[k]) for k in METRICS if r[k]!=""}

def load_tables():
    offers=defaultdict(lambda:defaultdict(list))
    summaries={}
    ready=defaultdict(dict)
    decisions=defaultdict(list)
    for a,s in STAGES:
        d=OUT/f"{s}-{a}"
        for row in records(d/"summary.csv"):
            summaries[int(row["i"]),a,s]=row
        for v in records(d/"offers.csv"):
            i,j=int(v["i"]),int(v["slot"])
            assert len(offers[i][a,s])==j
            offers[i][a,s].append(dict(key=v["key"],stage=s,arm=a,slot=j,active=int(v["active"]),
                                       valid=v["valid"]=="True",avg=numeric(v),rows=[]))
        for v in records(d/"validation.csv.gz"):
            i,j=int(v["i"]),int(v["slot"])
            rows=offers[i][a,s][j]["rows"]
            assert int(v["case"])==f.SETTINGS["ids"]["V"+str(i)][len(rows)]
            rows.append(dict(fail=int(v["fail"]),**numeric(v)))
        for i in completed(s):
            q=offers[i][a,s]
            assert len(q)==(6 if s else 3)
            for v in q:
                assert len(v["rows"])==16 and v["valid"]==all(not x["fail"] for x in v["rows"])
                if v["valid"]:
                    assert all(v["avg"][k]==np.mean([r[k] for r in v["rows"]]) for k in METRICS)
    for b in records(OUT/"decisions.csv"):
        i,a,s=int(b["i"]),b["arm"],int(b["stage"])
        decisions[i,a,s].append(b)
        for slot in range(int(b["first_slot"]),int(b["first_slot"])+int(b["slots"])):
            ready[i][a,s,slot]=float(b["ready"])
    return offers,summaries,ready,decisions

def chain(a,s):
    return [("D",0)]+[(a,h) for h in range(1,s+1)]

def reconstruct():
    verify()
    frozen=read(HERE/"lock.json")
    assert frozen["inputs"]==sha(HERE/"inputs.json")
    assert frozen["sources"]=={k:sha(HERE/k) for k in CODE}
    assert frozen["files"]==evidence_files()
    offers,summaries,ready,decisions=load_tables()
    choices,eligibility,pairs=[],[],[]
    for i in SPLITS:
        w,e,p=pick(i,offers[i],ready[i])
        choices.extend(w)
        eligibility.extend(e)
        pairs.extend(p)
        for a,s in STAGES:
            if i not in completed(s): continue
            opts=[]
            for arm,h in chain(a,s):
                for b in decisions[i,arm,h]:
                    j=int(b["first_slot"])
                    opts.extend(offers[i][arm,h][j:j+int(b["slots"])])
                    chosen=validate.choose(opts,1.)
                    assert chosen["key"]==b["winner"]
            assert summaries[i,a,s]["selected"]==chosen["key"]
    for r in read(OUT/"H_source.json")["selected"]:
        i=r["i"]
        cap=offers[i]["D",0][0]["avg"]["TV"]
        choices.append(dict(i=i,role="H",cap=cap,winner=dict(arm="H",stage=r["stage"],
                       slot=r["slot"],key=r["key"],active=0)))
    assert (choices,eligibility,pairs)==(frozen["selections"],frozen["eligibility"],frozen["pairs"])
    selected={(v["i"],v["role"]):v["winner"] for v in choices}
    assert len(selected)==len(choices)==156
    return selected,offers,summaries,decisions

def path_stats(summaries,decisions):
    history=defaultdict(list)
    for a,s in STAGES:
        folder=OUT/f"{s}-{a}"
        totals=defaultdict(Counter)
        with gzip.open(folder/"training.csv.gz","rt") as stream0:
            for r in csv.DictReader(stream0):
                i=int(r["i"])
                x=totals[i]
                x["n"]+=1
                x[r["status"]]+=1
                x["calls"]+=int(r["calls"])
                x["clip"]+=int(r["clip"])
                val=float(r["J"]) if r["J"] else np.inf
                assert np.isfinite(val)==(r["status"]=="ok")
                assert int(r["calls"])==4*(r["status"] in ("ok","stop"))
                history[i,a,s].append((val,float(r["cpu"]),int(r["calls"]),r["status"]))
        for i in completed(s):
            r=summaries[i,a,s]
            for k,k2 in (("n","proposals"),("calls","train_calls"),("clip","clipped"),("local","local"),
                          ("decode","decode"),("stop","stop")):
                assert totals[i][k]==int(r[k2])
    quality,resources,steps=[],[],[]
    for i in SPLITS:
        thresholds={"K0_minus_1pct":history[i,"D",0][0][0]*.99,"terminal_D":float(summaries[i,"D",3]["J"])}
        for role,a,s in (("D","D",3),("F","F",3),("F4","F",5)):
            if i not in completed(s): continue
            seq=chain(a,s)
            path0=[x for b,k in seq for x in history[i,b,k]]
            stats=[summaries[i,b,k] for b,k in seq]
            assert len(path0)==B[s]
            j,cpu0,calls,status=zip(*path0)
            assert np.all(np.diff(cpu0)>0)
            js=np.minimum.accumulate(j)
            cumulative=np.cumsum(calls)
            assert js[-1]==float(stats[-1]["J"])
            for target,threshold in thresholds.items():
                k=int(np.searchsorted(-js,-threshold))
                hit=k<len(js)
                quality.append(dict(i=i,role=role,target=target,threshold=threshold,hit=int(hit),
                                    proposal=k+1 if hit else None,calls=int(cumulative[k]) if hit else None,
                                    cpu=cpu0[k] if hit else None))
            if role!="F":
                for k in np.flatnonzero(np.r_[True,np.diff(js)<0]):
                    steps.append(dict(i=i,arm=a,proposal=k+1,J=js[k],calls=cumulative[k],cpu=cpu0[k]))
            bl=[row for b,k in seq for row in decisions[i,b,k]]
            terminal=float(bl[-1]["ready"])
            assert abs(sum(float(v["cpu"]) for v in stats)-terminal)<1e-9
            for t in ([None] if role=="F4" else [None,*TIMES]):
                n=len(j) if t is None else int(np.searchsorted(cpu0,t,side="right"))
                cnt=Counter(status[:n])
                available=[r for r in bl if t is None or float(r["ready"])<=t]
                slots=sum(int(b["slots"]) for b in available)
                resources.append(dict(i=i,role=role if t is None else role+str(t),proposals=n,
                    calls=int(cumulative[n-1]) if n else 0,decode=cnt["decode"],local=cnt["local"],
                    stop=cnt["stop"],slots_computed=slots,validation_calls_completed_blocks=16*slots,
                    slots_used=21 if role=="F4" else slots,train_J=js[n-1] if n else None,
                    cpu=min(t,terminal) if t else terminal,terminal_cpu=terminal,
                    exhausted=int(t is not None and t>=terminal),
                    last_ready=available[-1]["ready"] if available else None))
    table(OUT/"quality.csv",quality)
    table(OUT/"improvements.csv",steps)
    table(OUT/"resources.csv",resources)

def weights(panel):
    def counts(n,k):
        draws=stream(2,k).integers(n,size=(5000,n))
        return np.array([np.bincount(r,minlength=n) for r in draws],float)
    return counts(12,0),counts(96,1+panel)

def interval(x,pair_weights):
    w,v=pair_weights
    use=np.isfinite(x)
    c=w@use
    sums=w@np.where(use,x,0.)
    def stats(z):
        n=(c*z).sum(axis=1)
        b=(sums*z).sum(axis=1)
        y=b[n>0]/n[n>0]
        return (*map(float,np.percentile(y,[2.5,97.5])),len(y)) if len(y) else (None,None,0)
    return (float(x[use].mean()) if use.any() else None,*stats(1.),*stats(v))

def support(u,v,threshold):
    valid=[(a,b) for a,b in zip(u,v) if not a["fail"] and not b["fail"]]
    counts=np.array([match(a,b) for a,b in valid],int).reshape(-1,3).sum(axis=0)
    stats=dict(joint=len(valid),V=counts[0],X=counts[1],both=counts[2],
               V_supported=int(counts[0]>=threshold),X_supported=int(counts[1]>=threshold),
               supported=int(counts[2]>=threshold),ratio_V=None,ratio_X=None,means_supported=None)
    if len(valid)==2*threshold:
        means=[{k:np.mean([r[k] for r in side]) for k in ("TV","X")} for side in (u,v)]
        stats.update(ratio_V=means[0]["TV"]/means[1]["TV"],ratio_X=means[0]["X"]/means[1]["X"],
                     means_supported=int(match(*means)[2]))
    return stats

def analyze(panel,selected,offers):
    raw=json.loads(gzip.decompress((OUT/f"P{panel}.json.gz").read_bytes()))
    h=read(OUT/"H_diagnostic.json")
    assert raw["panel"]==panel and raw["lock"]==h["lock"]==sha(HERE/"lock.json")
    assays={r["key"]:r["rows"] for r in raw["results"]}
    assert set(assays)=={v["key"] for v in selected.values() if v}
    assert raw["calls"]==96*len(assays) and all(len(a)==96 for a in assays.values())
    assert h["calls"]==len(h["rows"])==192
    def data(i,w,where):
        if w is None: return []
        if where=="val":
            if w["arm"]=="H":
                a=[r for r in h["rows"] if r["i"]==i]
                assert [r["case"] for r in a]==f.SETTINGS["ids"]["V"+str(i)] and all(r["key"]==w["key"] for r in a)
                return a
            q=offers[i][w["arm"],w["stage"]][w["slot"]]
            assert q["key"]==w["key"]
            return q["rows"]
        return assays[w["key"]]
    armstats=[]
    for (i,role),w in selected.items():
        rows=data(i,w,"assessment")
        cap=offers[i]["D",0][0]["avg"]["TV"]
        passed=[r for r in rows if not r["fail"]]
        means={m:float(np.mean([r[m] for r in passed])) if passed else None for m in METRICS}
        armstats.append(dict(panel=panel,i=i,role=role,key=w["key"] if w else None,
                             active=w["active"] if w else None,attempted=len(rows),completed=len(passed),
                             stops=len(rows)-len(passed),case_cap=sum(r["TV"]<=cap for r in passed),
                             mean_cap=int(means["TV"]<=cap) if len(passed)==96 else None,cap=cap,
                             peak_max=max((r["peak"] for r in passed),default=None),**means))
    boot=weights(panel)
    results,splits,matching=[],[],[]
    for left,right in CONTRASTS:
        label=left+"/"+right
        diff=np.full((len(METRICS),12,96),np.nan)
        first=diff.copy()
        ref=diff.copy()
        split_counts=[]
        for i in SPLITS:
            a,b=selected[i,left],selected[i,right]
            info=dict(panel=panel,comparison=label,i=i)
            u,v=data(i,a,"assessment"),data(i,b,"assessment")
            stats={}
            for where,threshold in (("val",8),("assessment",48)):
                vals=support(data(i,a,where),data(i,b,where),threshold)
                stats.update({f"{where}_{k}":z for k,z in vals.items()})
            matching.append(dict(**info,same=int(a["key"]==b["key"]) if a and b else None,
                                 first_active=a["active"] if a else None,ref_active=b["active"] if b else None,**stats))
            cnt=dict(expected=96,missing=96-min(len(u),len(v)),first_only=0,reference_only=0,both_stop=0,joint=0)
            for c,(p,q) in enumerate(zip(u,v)):
                if p["fail"] or q["fail"]:
                    cnt["both_stop" if p["fail"] and q["fail"] else "first_only" if p["fail"] else "reference_only"]+=1
                    continue
                cnt["joint"]+=1
                for j,m in enumerate(METRICS):
                    if m not in PP and q[m]<=0: continue
                    first[j,i,c]=p[m]
                    ref[j,i,c]=q[m]
                    diff[j,i,c]=p[m]-q[m] if m in PP else 100*(p[m]/q[m]-1)
            assert sum(cnt.values())==192
            split_counts.append(cnt)
            splits.append(dict(**info,**cnt,**{m:float(np.nanmean(d)) if np.isfinite(d).any() else None
                                             for m,d in zip(METRICS,diff[:,i])}))
        total={k:sum(r[k] for r in split_counts) for k in split_counts[0]}
        for j,(metric,z) in enumerate(zip(METRICS,diff)):
            est,sl,sh,sd,low,high,draws=interval(z,boot)
            use=np.isfinite(z)
            rows=[np.nanmean(d) for d in z if np.isfinite(d).any()]
            results.append(dict(panel=panel,comparison=label,first=left,reference=right,
                                metric=metric,unit="pp" if metric in PP else "percent",
                                estimate=est,split_lo=sl,split_hi=sh,split_draws=sd,
                                crossed_lo=low,crossed_hi=high,crossed_draws=draws,**total,
                                first_mean=float(first[j][use].mean()) if use.any() else None,
                                ref_mean=float(ref[j][use].mean()) if use.any() else None,
                                exclusions=total["joint"]-int(use.sum()),negative=int((z<0).sum()),
                                tied=int((z==0).sum()),positive=int((z>0).sum()),split_low=min(rows,default=None),
                                split_high=max(rows,default=None),split_negative=sum(r<0 for r in rows),
                                split_zero=sum(r==0 for r in rows),split_positive=sum(r>0 for r in rows)))
    return armstats,results,splits,matching

if __name__=="__main__":
    selected,offers,summaries,decisions=reconstruct()
    path_stats(summaries,decisions)
    panels=[analyze(p,selected,offers) for p in (0,1)]
    for name,rows in zip(("arm_splits","comparisons","split_effects","support"),zip(*panels)):
        table(OUT/f"{name}.csv",rows[0]+rows[1])
    for row in records(OUT/"comparisons.csv"):
        if row["metric"]=="Je":
            print(row["panel"],row["comparison"],row["joint"],row["estimate"],row["crossed_lo"],row["crossed_hi"])
