"""Offline analysis from committed numeric records. No optimizer or simulator calls."""
from common import *
from collections import defaultdict
METRICS=("Je","Jt","z","roll","pitch","yaw","TV","X","peak","outside","bounds","J")
PP=("outside","bounds")
SPLITS=range(12)
def key(o):
    return o["i"],o["arm"],o["tag"]
def numeric(r,keys):
    return {k:float(r[k]) for k in keys if r.get(k) not in (None,"")}
def read_tables():
    offers=defaultdict(list)
    decisions=defaultdict(list)
    validation=defaultdict(list)
    summaries={}
    for s in range(len(B)):
        for arm in D:
            d=OUT/f"{s}-{arm}"
            if not (d/"summary.csv").is_file(): continue
            for r in records(d/"summary.csv"):
                summaries[int(r["i"]),arm,s]=r
            for v in records(d/"offers.csv"):
                i,j=int(v["i"]),int(v["slot"])
                assert len(offers[i,arm,s])==j
                offers[i,arm,s].append(dict(key=v["key"],stage=s,arm=arm,slot=j,active=int(v["active"]),
                                                valid=v["valid"]=="True",avg=numeric(v,METRICS)))
            for v in records(d/"validation.csv.gz"):
                i,j=int(v["i"]),int(v["slot"])
                row=validation[i,arm,s,j]
                assert int(v["case"])==f.SETTINGS["ids"]["V"+str(i)][len(row)]
                row.append(dict(fail=int(v["fail"]),**numeric(v,METRICS)))
    for row in records(OUT/"decisions.csv"):
        i,a,s=int(row["i"]),row["arm"],int(row["stage"])
        decisions[i,a,s].append(row)
    return offers,decisions,validation,summaries

def stage_chain(arm,s):
    return [("CD",0)]+[(arm,h) for h in range(1,s+1)]

def reconstruct():
    frozen=read(HERE/"lock.json")
    assert frozen["manifest"]==sha(HERE/"inputs.json")
    offers,decisions,validation,summaries=read_tables()
    windows=[key(v) for v in frozen["selections"]]
    assert len(windows)==len(set(windows))
    receipts={key(v):v for v in frozen["selections"]}
    limits={arm:max(s for i,a,s in summaries if a==arm) for arm in D}
    cap_diag=[]
    checkpoints=[]
    selected={}
    for i in SPLITS:
        for arm in D:
            pending=[b for a,s in stage_chain(arm,limits[arm]) for b in decisions[i,a,s]]
            alloffers=[v for a,s in stage_chain(arm,limits[arm]) for v in offers[i,a,s]]
            assert len(pending)==1+2*limits[arm]
            assert all(float(v["ready"])<float(w["ready"]) for v,w in zip(pending,pending[1:]))
            for tag in [f"p{n}" for n in B[:limits[arm]+1]]+[f"t{t}" for t in TIMES]:
                q=receipts[i,arm,tag]
                if tag[0]=="p":
                    s=B.index(int(tag[1:]))
                    available=[b for b in pending if int(b["stage"])<=s]
                    assert np.isclose(float(available[-1]["ready"]),q["limit"],atol=1e-9,rtol=0)
                else:
                    assert q["limit"]==int(tag[1:])
                    available=[b for b in pending if float(b["ready"])<=q["limit"]]
                slots=sum(int(b["slots"]) for b in available)
                opts=alloffers[:slots]
                assert slots==q["slots"]
                assert q["ready"]==(float(available[-1]["ready"]) if available else None)
                assert q["cap"]==(opts[0]["avg"]["TV"] if opts else None)
                for factor in (1.,.975,1.05):
                    win=validate.choose(opts,factor) if opts else None
                    eligible=[v for v in opts if v["valid"] and v["avg"]["TV"]<=factor*q["cap"]]
                    if factor==1.:
                        assert (win is None)==(q["winner"] is None)
                        assert win is None or all(win[k]==q["winner"][k] for k in q["winner"]), (i,arm,tag)
                        if win: assert available[-1]["winner"]==win["key"]
                        selected[i,arm,tag]=win
                    cap_diag.append(dict(i=i,arm=arm,tag=tag,multiplier=factor,slots=slots,eligible=len(eligible),
                                         eligible_keys=len({v["key"] for v in eligible}),eligible_cross=sum(v["active"]>0 for v in eligible),
                                         key=win["key"] if win else None,Je=win["avg"]["Je"] if win else None,
                                         V=win["avg"]["TV"] if win else None))
    assert set(selected)==set(receipts)
    table(OUT/"cap_diagnostics.csv",cap_diag)
    return selected,receipts,limits,validation,summaries

def progress(selected,receipts,limits,summaries):
    # Track every completed proposal, including work in an unfinished start at a CPU deadline.
    from collections import Counter
    partial=defaultdict(Counter)
    traces=[]
    for s in range(len(B)):
        for a in D:
            folder=OUT/f"{s}-{a}"
            if not (folder/"training.csv.gz").exists(): continue
            totals=defaultdict(Counter)
            with gzip.open(folder/"training.csv.gz","rt") as stream:
                for r in csv.DictReader(stream):
                    i=int(r["i"])
                    x=totals[i]
                    x["n"]+=1
                    x[r["status"]]+=1
                    x["calls"]+=int(r["calls"])
                    x["clip"]+=int(r["clip"])
                    val=float(r["J"]) if r["J"] else np.inf
                    assert float(r["cpu"])>x["cpu"]
                    x["cpu"]=float(r["cpu"])
                    if val<x.get("best",np.inf):
                        x["best"]=val
                        traces.append(dict(i=i,arm=a,stage=s,proposals=x["n"]+(B[s-1] if s else 0),
                                           J=val,cpu=x["cpu"]))
                    for t in TIMES:
                        if float(r["cpu"])<=t:
                            z=partial[i,a,s,t]
                            z["n"]+=1
                            z["calls"]+=int(r["calls"])
                            z[r["status"]]+=1
                            z["best"]=min(val,z.get("best",np.inf))
            for i in SPLITS:
                r=summaries[i,a,s]
                for k,k2 in (("n","proposals"),("calls","train_calls"),("clip","clipped"),("local","local"),
                              ("decode","decode"),("stop","stop")):
                    assert totals[i][k]==int(r[k2])
    table(OUT/"training_improvements.csv",traces)
    rows=[]
    for (i,a,tag),opt in selected.items():
        q=receipts[i,a,tag]
        if tag[0]=="p":
            s=B.index(int(tag[1:]))
            stats=[summaries[i,b,k] for b,k in stage_chain(a,s)]
            n,calls,local,decode,stop=[sum(int(z[key]) for z in stats) for key in
                                       ("proposals","train_calls","local","decode","stop")]
            assert n==B[s]
            j=float(stats[-1]["J"])
        else:
            parts=[partial[i,b,s,int(tag[1:])] for b,s in stage_chain(a,limits[a])]
            n,calls,local,decode,stop=[sum(z[key] for z in parts) for key in ("n","calls","local","decode","stop")]
            j=min((z["best"] for z in parts if "best" in z),default=None)
        final=receipts[i,a,f"p{B[limits[a]]}"]["limit"]
        assert calls==4*(n-local-decode)
        rows.append(dict(i=i,arm=a,tag=tag,proposals=n,per_dim=n/D[a],diagonal_prefix=min(n,B[0]),
                         after_prefix_per_dim=max(0,n-B[0])/D[a],train_calls=calls,local=local,decode=decode,
                         stop=stop,best_train_J=j,slots=q["slots"],validated_calls=q["slots"]*16,
                         cap=q["cap"],budget_cpu=q["limit"],consumed=min(final,q["limit"]),
                         exhausted=int(q["limit"]>final),ready=q["ready"],active=opt["active"] if opt else None,
                         Je=opt["avg"]["Je"] if opt else None,V=opt["avg"]["TV"] if opt else None,
                         X=opt["avg"]["X"] if opt else None))
    table(OUT/"resources.csv",rows)
    return rows

def bootstrap_weights():
    rng=study.rng(526203,20261229,413)
    return tuple(np.array([np.bincount(row,minlength=n) for row in rng.integers(n,size=(5000,n))],float)
                 for n in (12,96))
def interval(x,weights):
    valid=np.isfinite(x)
    w,v=weights
    count=((w@valid)*v).sum(axis=1)
    total=((w@np.where(valid,x,0.))*v).sum(axis=1)
    b=total[count>0]/count[count>0]
    return [float(np.mean(x[valid])),*map(float,np.percentile(b,[2.5,97.5])),len(b)] if len(b) else [None,None,None,0]
def comparisons(limits):
    pairs=[]
    for n in B[:min(limits.values())+1]:
        pairs.append((f"equal_{n}",("CF",f"p{n}"),("CD",f"p{n}")))
    for t in TIMES:
        pairs.append((f"cpu_{t}",("CF",f"t{t}"),("CD",f"t{t}")))
    for n in B[4:limits["CF"]+1]:
        pairs.append((f"extra_{n}",("CF",f"p{n}"),("CD","p7206")))
    for arm in ("CF","CD"):
        if limits[arm]==6:
            pairs.append((f"change_{arm}",(arm,"p52244"),(arm,"p7206")))
    return pairs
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
def analyze(selected,receipts,limits,validation):
    raw=json.loads(gzip.decompress((OUT/"assessment.json.gz").read_bytes()))
    assert raw["lock"]==sha(HERE/"lock.json")
    assays={r["key"]:r["rows"] for r in raw["results"]}
    assert set(assays)=={v["key"] for v in selected.values() if v}
    assert raw["calls"]==96*len(assays) and all(len(a)==96 for a in assays.values())
    def data(i,w,where):
        if w is None: return []
        return validation[i,w["arm"],w["stage"],w["slot"]] if where=="val" else assays[w["key"]]
    armstats=[]
    for (i,a,tag),w in selected.items():
        rows=data(i,w,"test")
        cap=receipts[i,a,tag]["cap"]
        passed=[r for r in rows if not r["fail"]]
        means={m:float(np.mean([r[m] for r in passed])) if passed else None for m in METRICS}
        armstats.append(dict(i=i,arm=a,tag=tag,key=w["key"] if w else None,
                             active=w["active"] if w else None,attempted=len(rows),completed=len(passed),
                             stops=len(rows)-len(passed),case_cap=sum(r["TV"]<=cap for r in passed),
                             mean_cap=int(means["TV"]<=cap) if len(passed)==96 else None,cap=cap,
                             peak_max=max((r["peak"] for r in passed),default=None),**means))
    table(OUT/"arm_splits.csv",armstats)
    weights=bootstrap_weights()
    results,splits,matching=[],[],[]
    for label,left,right in comparisons(limits):
        diff=np.full((len(METRICS),12,96),np.nan)
        first=diff.copy()
        ref=diff.copy()
        split_counts=[]
        for i in SPLITS:
            a,b=selected[i,*left],selected[i,*right]
            info=dict(comparison=label,i=i)
            u,v=data(i,a,"test"),data(i,b,"test")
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
            est,low,high,draws=interval(z,weights)
            use=np.isfinite(z)
            rows=[np.nanmean(d) for d in z if np.isfinite(d).any()]
            results.append(dict(comparison=label,first="-".join(left),reference="-".join(right),
                                metric=metric,unit="pp" if metric in PP else "percent",
                                estimate=est,low=low,high=high,usable_draws=draws,**total,
                                first_mean=float(first[j][use].mean()) if use.any() else None,
                                ref_mean=float(ref[j][use].mean()) if use.any() else None,
                                exclusions=total["joint"]-int(use.sum()),negative=int((z<0).sum()),
                                tied=int((z==0).sum()),positive=int((z>0).sum()),split_low=min(rows,default=None),
                                split_high=max(rows,default=None),split_negative=sum(r<0 for r in rows),
                                split_zero=sum(r==0 for r in rows),split_positive=sum(r>0 for r in rows)))
    table(OUT/"comparisons.csv",results)
    table(OUT/"split_effects.csv",splits)
    table(OUT/"support.csv",matching)
    return results
if __name__=="__main__":
    verify()
    selected,receipts,limits,validation,summaries=reconstruct()
    progress(selected,receipts,limits,summaries)
    for r in analyze(selected,receipts,limits,validation):
        if r["metric"]=="Je": print(r["comparison"],r["joint"],r["estimate"],r["low"],r["high"])
