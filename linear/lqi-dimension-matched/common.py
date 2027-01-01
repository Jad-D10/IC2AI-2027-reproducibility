"""AM experiment. Use absolute paths because pilot.initialize changes cwd."""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key]="1"
import csv, gzip, hashlib, json, sys, time
from pathlib import Path
from functools import lru_cache
HERE=Path(__file__).resolve().parent
REPO=HERE.parents[1]
DEV=REPO/"development"
ARCH=REPO/"ic2ai/campaign5/mimo/v4"
ROOT=REPO/".runs"/"AM"
WORK=ROOT/"sim"
OUT=HERE/"evidence"
sys.path.insert(0,str(DEV/"protocols/linear"))
import fit as f, fixture as fx, study, validate
from study import read, put, np, sha
B=(322,966,3006,7206,14412,28824,52244)
LEN=((161,), (161,161),(510,510),(1050,1050),(1801,1802),(3603,3603),(5855,5855))
TIMES=(30,60,90,120)
D={"CD":12,"CF":87}
assert np.array_equal(np.cumsum([2*sum(row) for row in LEN]),B)
assert tuple(f.BUDGET)==B[:4]
def save(path,data):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text(json.dumps(data,indent=2,sort_keys=True,allow_nan=False)+"\n")
def table(path,rows):
    path.parent.mkdir(exist_ok=True,parents=True)
    with path.open("w") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
def records(path):
    with (gzip.open if path.suffix==".gz" else open)(path,"rt") as stream:
        return list(csv.DictReader(stream))
def cpu():
    return int(Path("/sys/fs/cgroup/cpu.stat").read_text().split()[1])/1e6
def init():
    fx.p.initialize(WORK)
def score(g,case):
    log,info=fx.trajectory(g,case)
    row=fx.score_trace(log,info)
    if row is None:
        return dict(fail=1,end=float(info[1]))
    r=dict(zip(fx.VARS,map(float,row)))
    x=log[:,22:28]**2/1.3e6-2.1*9.81/(6*1.5e-5*1.3e6)
    r.update(Jt=float((row[3:7]/np.sqrt(12)/[.1,.02,.02,.03]).mean()),
             X=float(np.sqrt(np.mean(np.sum(x*x,axis=1)))))
    assert np.isfinite(list(r.values())).all()
    return dict(fail=0,end=float(info[1]),**r)
def gain(offer):
    g=f.decode(offer["arm"],np.array(offer["x"]))
    assert f.fingerprint(g)==offer["key"]
    return g
def path(i,arm,stage):
    return ROOT/"fit"/f"{i:02}-{arm}-{stage}.json"
def sequence(i,arm,stage):
    return [read(path(i,arm if h else "CD",h)) for h in range(stage+1)]
def blocks(history):
    return [b for stage in history for b in stage["blocks"]]
def pool(history):
    return [v for b in blocks(history) for v in b["offers"]]
def match(a,b):
    if a.get("fail") or b.get("fail"):
        return False,False,False
    v,x=[b[k]>0 and 1/1.05<=a[k]/b[k]<=1.05 for k in ("TV","X")]
    return v,x,v and x
def pin_files():
    files=[p for sub in (DEV/"simulator",DEV/"protocols/linear") for p in sub.rglob("*")
           if p.is_file() and "__pycache__" not in p.parts]
    files += [ARCH/"choices.csv", ARCH/"development.csv",
              *[p for s in range(4) for p in (ARCH/f"stage{s}").glob("*")]]
    return {str(p.relative_to(REPO)):sha(p) for p in sorted(files)}
def verify():
    assert pin_files()==read(HERE/"inputs.json")["pins"]
    for name,digest in read(HERE/"inputs.json")["source"].items():
        assert sha(HERE/name)==digest,name
def digest(sc):
    return hashlib.sha256(b"".join(np.asarray(a,dtype="<f8").tobytes() for a in sc)).hexdigest()
def panel():
    for entry in read(HERE/"inputs.json")["panel"]:
        sc=fx.p.v4.scenario("random",entry["label"])
        assert digest(sc)==entry["sha256"]
        yield sc
