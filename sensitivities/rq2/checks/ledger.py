"""Cross-check each saved trial's role, mask, guard, and numerical reductions."""
from collections import Counter
import csv
import gzip
from itertools import product
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FIELDS = ("Je","V","z","roll","pitch","yaw","S","outside","static","D","X","peak")
ROLES = ("arm","split","law","policy","seed")
AXES = ("z","roll","pitch","yaw")
SCALES = (.41,.023,.026,.021)


def flags(state):
    return "+".join(name for x,name,limit in zip(state,("roll","pitch","altitude"),(1.4,1.4,10),strict=True)
                    if abs(x)>limit)


def development(directory):
    import numpy as np
    plan = json.loads((ROOT/"manifest.json").read_text())
    for i in plan["phases"][directory.name]:
        path = directory/"training"/f"{i:02}"
        conditions = plan["fits"][i-1]
        guards = json.loads(gzip.decompress(path.with_suffix(".json.gz").read_bytes()))
        stops = {(r["job"],r["phase"],r.get("evaluation"),r["id"],r["delay"]):r for r in guards}
        assert len(stops)==len(guards)
        for g in guards:
            assert g["guard"] and g["guard"]==flags(g["state"])
        with path.with_suffix(".csv").open() as f,np.load(path.with_suffix(".npz")) as a:
            for r in csv.DictReader(f):
                job = ".".join(r[field] for field in ROLES)
                assert int(r["split"])==i
                v,t,ok,rho = [a[job+"."+k] for k in ("validation","train","admitted","radii")]
                assert t.shape==(161,4,5) and v.shape==(16,6) and rho.shape==(161,2)
                assert int(r["invalid"])==0
                if r["arm"]=="baseline":
                    assert ok.all() and np.isnan(rho).all()
                else:
                    assert np.isfinite(rho).all() and np.all(rho>=0)
                for j,k in enumerate(("outside0","outside8")):
                    assert int(r[k])==(rho[:,j]>=1).sum()
                assert np.isin(t[ok,:,1],[0.,1.]).all()
                for ev,j in np.argwhere(t[:,:,1]==1):
                    stop = stops.pop((job,"train",ev+1,conditions["train"][j//2],4*(j%2)))
                    assert stop["end_s"]==t[ev,j,2] and np.isnan(t[ev,j,3:]).all()
                if not ok.any():
                    assert np.isnan(v).all()
                    continue
                assert np.isin(v[:,4],[0.,1.]).all() and np.all((v[:,5]>=0)&(v[:,5]<=1e-8))
                done = v[:,4]==0
                assert np.isfinite(v[done]).all() and np.isnan(v[~done,1:4]).all()
                assert np.array_equal(v[done,0],v[done,1]+v[done,2]/5000)
                for j in np.flatnonzero(~done):
                    stop = stops.pop((job,"main",None,conditions["validation"][j//2],4*(j%2)))
                    assert v[j,0]==100-50*stop["end_s"]/12
        assert not stops
    print(directory.name,"per-condition costs and guard records passed",flush=True)


def check(directory):
    plan = json.loads((ROOT/"manifest.json").read_text())
    test = json.loads((directory/"test.json").read_text())
    with (directory/"selection.csv").open() as f:
        roles = [tuple(row[k] for k in ROLES) for row in csv.DictReader(f) if int(row["feasible"])]
    cases = [(ab,i,k) for ab,panel in zip("AB",("primary","repeat"))
             for i,k in enumerate(plan["tests"][panel])]
    order = product(cases,roles,plan["delay_ticks"],plan["allocators"])
    stats = Counter()
    maxima = dict(queue_err=0.,solver_err=0.,trace_err=0.)
    faces = Counter()
    with gzip.open(directory/"attempts.csv.gz","rt") as f:
        for row,((panel,i,k),role,d,allocator) in zip(csv.DictReader(f),order,strict=True):
            assert (row["panel"],int(row["case"]),int(row["id"]))==(panel,i,k)
            assert tuple(row[key] for key in ROLES)==role
            assert int(row["delay"])==d and row["allocator"]==allocator
            n,ext,bound,stop = [int(row[key]) for key in ("decisions","exterior","bound","fail")]
            assert stop in (0,1) and 1<=n<=6000 and 0<=int(row["impossible"])<=ext<=n
            assert 0<=bound<=n and abs(float(row["end_s"])-.002*(n-1))<1e-10
            if ext and allocator!="PIS":
                faces[allocator]+=1
            for key in maxima:
                if not row[key]:
                    assert key=="trace_err" and (i!=0 or stop)
                    continue
                err = float(row[key])
                assert 0<=err<=(1e-9 if key=="trace_err" else 1e-8)
                maxima[key] = max(maxima[key],err)
            if stop:
                assert row["guard"] and row["guard"]==flags(json.loads(row["state"]))
                assert all(math.isnan(float(row[name])) for name in FIELDS) and bound==0
            else:
                assert n==6000 and not row["guard"] and not row["state"]
                assert all(0<=float(row[name])<math.inf for name in FIELDS)
                je = sum(float(row[name])/scale for name,scale in zip(AXES,SCALES))/4
                assert abs(je-float(row["Je"]))<1e-10
                assert float(row["S"])==bound/n and float(row["outside"])==ext/n
            stats["attempts"]+=1
            stats["stops"]+=stop
            stats["decisions"]+=n
    assert all(stats[k]==test[k] for k in ("attempts","stops","decisions"))
    assert maxima==test["max_errors"]
    for batch in test["face_checks"]:
        assert 0<=batch["max_err"]<=1e-8
        faces[batch["allocator"]]-=batch["n"]
    assert not any(faces.values())
    print(directory.name,dict(stats),"ordered role, guard and score checks passed",flush=True)


if __name__=="__main__":
    for block in ("pilot","extension"):
        development(ROOT/block)
        check(ROOT/block)
