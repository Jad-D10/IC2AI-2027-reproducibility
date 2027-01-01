"""Recompute selected manuscript point estimates from archived split and case observations.
No simulator, optimizer, or uncertainty resampling. Python 3 standard library;
NumPy is used only for an optional exact archive-block integrity check.
"""
from pathlib import Path
import csv
import gzip
import hashlib
import json
import math
from statistics import mean

ROOT = Path(__file__).resolve().parent
def csvrows(path):
    p=ROOT/path
    opener=gzip.open if p.suffix==".gz" else open
    with opener(p,"rt",newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))
def load(path):
    p=ROOT/path
    opener=gzip.open if p.suffix==".gz" else open
    with opener(p,"rt",encoding="utf-8-sig") as f:
        return json.load(f)
def one(rows, **where):
    out=[x for x in rows if all(str(x[k])==str(v) for k,v in where.items())]
    assert len(out)==1,(where,len(out))
    return out[0]
def close(x,y,label,tol=1e-9):
    assert math.isclose(float(x),float(y),rel_tol=0,abs_tol=tol),(label,x,y)
    print(label,format(float(x),".9f"))
def ratio_pct(a,b):
    return 100*(float(a)/float(b)-1)
def grouped(rows,keys):
    out={}
    for r in rows:
        k=tuple(r[a] for a in keys)
        assert k not in out,k
        out[k]=r
    return out

# RQ1 nonlinear: same selected support, equal weight per contributing split;
# log-geometric averaging of the paired ratios within split and then across splits.
split=csvrows("nonlinear/historical-comparison/by-split.csv")
nlin=csvrows("paper-results/nonlinear-contrasts.csv")
for panel in ("T1","T2"):
    rows=[r for r in split if (r["stage"],r["panel"],r["family"],r["first"],r["base"],r["rule"])==("short",panel,"ABS","M","S","joint")]
    ref=one(nlin,source="C8",panel=panel,family="ABS",stage="short",mode="equal",selection="joint",ratio="M/S")
    assert len(rows)==int(ref["contributing"])==14
    assert sum(int(r["paired"]) for r in rows)==int(ref["paired"])==1344
    assert sum(int(r["hits"]) for r in rows)==int(ref["joint_hits"])
    point=100*math.expm1(mean(math.log1p(float(r["Jt_pct"])/100) for r in rows))
    close(point,ref["Jt"],"ABS M/S "+panel)

# RQ2: equal mean of within-split differences (not difference of pooled flight means).
split=csvrows("allocation/split-results/zero-delay-by-split.csv")
ref=csvrows("paper-results/interaction.csv")
for stage in ("short","final"):
    for batch in ("primary","repeat"):
        rows=[r for r in split if (r["stage"],r["batch"],r["contrast"])==(stage,batch,"main")]
        assert len(rows)==20
        for r in rows:
            assert int(r["pairs_P"])==int(r["pairs_R"])
        target=one(ref,stage=stage,batch=batch,contrast="main")
        assert sum(int(r["pairs_P"]) for r in rows)==int(target["pairs_P"])
        close(mean(float(r["delta"]) for r in rows),target["point"],f"allocation {stage} {batch}")
split=csvrows("allocation/split-results/delay-by-split.csv")
ref=csvrows("paper-results/delay-interaction.csv")
for delay in (0,8):
    for batch in ("primary","repeat"):
        rows=[r for r in split if (r["delay_ms"],r["batch"],r["contrast"])==(str(delay),batch,"main")]
        assert len(rows)==20
        target=one(ref,delay_ms=delay,batch=batch,contrast="main")
        close(mean(float(r["point"]) for r in rows),target["point"],f"allocation delay {delay} {batch}")

# Original restricted direct PID and LQI panels: original case metrics and frozen
# stage-3 choices, cap 1.0. Compare per matched split-case, not pooled means.
base="linear/restricted/archived-tests/"
roster=load(base+"roster.json")["ids"]
choices=csvrows(base+"choices.csv")
linear=csvrows("paper-results/linear-effects.csv")
for data_panel,paper_panel in (("B1","N1"),("B2","N2")):
    p=ROOT/(base+data_panel+".csv.gz")
    receipt=load(base+data_panel+".json")
    assert hashlib.sha256(p.read_bytes()).hexdigest()==receipt["sha256"]
    rows=csvrows(base+data_panel+".csv.gz")
    assert len(rows)==receipt["calls"]
    idx=grouped(rows,("index","case"))
    for first,reference in (("F","D"),("CF","CD")):
        effects=[]
        for s in range(12):
            x=one(choices,stage=3,i=s,arm=first,cap="1.0")["index"]
            y=one(choices,stage=3,i=s,arm=reference,cap="1.0")["index"]
            for case in roster[data_panel]:
                a,b=idx[(x,str(case))],idx[(y,str(case))]
                assert a["failed"]==b["failed"]=="0"
                for q in (a,b):
                    je=mean(float(q[k])/v for k,v in zip(("z","roll","pitch","yaw"),(.41,.023,.026,.021)))
                    assert math.isclose(je,float(q["Je"]),rel_tol=0,abs_tol=1e-12)
                effects.append(ratio_pct(a["Je"],b["Je"]))
        target=one(linear,source="C5",panel=paper_panel,first=first,reference=reference,metric="Je")
        assert len(effects)==int(target["pairs"])==1152
        close(mean(effects),target["effect"],f"restricted {paper_panel} {first}/{reference}")

# Separate retrospective H design cohort, same frozen N panels. This is not
# full nested multivariable H-infinity synthesis.
hrows=csvrows("linear/hinf-retrospective/evidence/attempts.csv")
hidx=grouped(hrows,("panel","split","index","arm"))
direct=csvrows("paper-results/direct-contrasts.csv")
for panel in ("N1","N2"):
    for refarm in ("CD","CF"):
        paired=[]
        for x in hrows:
            if x["panel"]!=panel or x["arm"]!="H": continue
            y=hidx[(x["panel"],x["split"],x["index"],refarm)]
            assert x["status"]==y["status"]=="complete"
            paired.append(ratio_pct(x["Je"],y["Je"]))
        target=one(direct,panel=panel,first="H",reference=refarm,metric="Je")
        assert len(paired)==int(target["joint"])==1152
        close(mean(paired),target["estimate"],f"retrospective H/{refarm} {panel}")

# Dimension-matched LQI: stored test case ordering and locked winner key.
base="linear/lqi-dimension-matched/"
lock=load(base+"lock.json")["selections"]
cases={r["key"]:r["rows"] for r in load(base+"evidence/assessment.json.gz")["results"]}
targets=csvrows(base+"evidence/comparisons.csv")
for label in ("equal_7206","extra_52244","cpu_90"):
    target=one(targets,comparison=label,metric="Je")
    effects=[]
    for s in range(12):
        first,ftag=target["first"].split("-",1)
        ref,rtag=target["reference"].split("-",1)
        a=cases[one(lock,i=s,arm=first,tag=ftag)["winner"]["key"]]
        b=cases[one(lock,i=s,arm=ref,tag=rtag)["winner"]["key"]]
        assert len(a)==len(b)==96
        assert all(x["fail"]==y["fail"]==0 for x,y in zip(a,b))
        effects.extend(ratio_pct(x["Je"],y["Je"]) for x,y in zip(a,b))
    assert len(effects)==int(target["joint"])
    close(mean(effects),target["estimate"],f"LQI {label}")

# Dimension-matched direct PID: report the actual available completed fits,
# with the frozen H comparison kept distinct from the direct SISO vs MIMO fit.
base="linear/pid-dimension-matched/"
lock=load(base+"lock.json")["selections"]
targets=csvrows(base+"evidence/comparisons.csv")
for panel in (0,1):
    cases={r["key"]:r["rows"] for r in load(base+f"evidence/P{panel}.json.gz")["results"]}
    for label in ("F/D","H/D"):
        target=one(targets,panel=panel,comparison=label,metric="Je")
        effects=[]
        for s in range(12):
            a=cases[one(lock,i=s,role=target["first"])["winner"]["key"]]
            b=cases[one(lock,i=s,role=target["reference"])["winner"]["key"]]
            assert len(a)==len(b)==96
            assert all(x["fail"]==y["fail"]==0 for x,y in zip(a,b))
            effects.extend(ratio_pct(x["Je"],y["Je"]) for x,y in zip(a,b))
        assert len(effects)==int(target["joint"])
        close(mean(effects),target["estimate"],f"direct {label} P{panel}")

# H-constraint direct refinement uses a pooled-mean ratio, not per-case
# percentage averaging. Match same case and split for all design comparisons.
base="linear/hinf-constrained-refinement/"
cases=csvrows(base+"tables/cases.csv")
idx=grouped(cases,("split","case","design"))
paired=csvrows(base+"tables/paired.csv")
for first,ref in (("F","D"),("F4","D"),("D","H")):
    a,b=[],[]
    for x in cases:
        if x["design"]!=first: continue
        y=idx[(x["split"],x["case"],ref)]
        assert x["ok"]==y["ok"]=="True"
        a.append(float(x["Je"])); b.append(float(y["Je"]))
    target=one(paired,first=first,base=ref,split="all",metric="Je")
    assert len(a)==len(b)==int(target["joint"])==1152
    close(ratio_pct(mean(a),mean(b)),target["effect"],f"H-constrained {first}/{ref}")

# One original allocation block retained as an illustrative full raw block,
# not the entire allocation dataset. Verify the actual receipt and pointwise Je.
p=ROOT/"allocation/archived-tests/final/b1.npz"
receipt=load("allocation/archived-tests/final/b1.json")
assert hashlib.sha256(p.read_bytes()).hexdigest()==receipt["ledger"]
try:
    import numpy as np
except ImportError:
    print("NumPy unavailable; allocation block hash passed; metric check skipped")
else:
    with np.load(p,allow_pickle=False) as archive:
        values=np.moveaxis(archive["metrics"],0,-1)
        failed=archive["counts"][-1].astype(bool)
    assert failed.sum()==len(receipt["stops"])
    assert np.isnan(values[failed]).all() and np.isfinite(values[~failed]).all()
    good=values[~failed]
    np.testing.assert_allclose(good[:,0],(good[:,2:6]/[.41,.023,.026,.021]).mean(1),rtol=0,atol=1e-13)
    print("Representative allocation block integrity:",len(good),"complete records")
print("PASS: selected point estimates from archived split/case records; no new fits or uncertainty draws.")
