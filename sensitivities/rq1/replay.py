"""Reconstruct RQ1 selections and analysis from saved arrays, without running a plant or optimizer."""
from collections import defaultdict
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import time

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import analysis
import secondary
import selection
from checks import readback, receipt
from reference import locked

HERE = Path(__file__).resolve().parent
DATA = HERE/"evidence"
REF = HERE/"reference"
SCALE = 1.267424062366226 / 0.588104395027724
OLD = {"ABS-K":"ABS-R", "SMC-K-":"SMC-R", "SMC-K+":"SMC-Rc"}
INPUTS = {
    "evidence.sha256":"445b75233924bb0d2a777b083d54225a2f388b282cda4f2d183ef28e0203618b",
    "reference/roster.json":"67fdaf21a4ff4035b6053381beba8661998337f25415833824eadcb61f70a483",
    "reference/short.json":"1d62a3711b2115e39b10a3d24601e39913b08089b87be1558820b500a15d706e",
    "reference/sequence_C5.csv":"a96f21df0380b4fe7cca9b8d2b272691c9759619bd7d5420da9aea809b4b0b3d",
    "reference/sequence_C8.csv":"004644ffaa10097e6c7da0fe86b4e28e16d37270b845e1d4f001c4b07f719e65",
    "reference/manifest.json":"3d0015aa97a242b12719048eb73a7563cc2da62578549dabd51a0e37dbf18203",
}


def read(path):
    return json.loads(path.read_bytes())


def check_inputs():
    for name,h in INPUTS.items():
        assert receipt.file_digest(HERE/name)==h, name
    files = (HERE/"evidence.sha256").read_text().splitlines()
    for line in files:
        h,name = line.split(maxsplit=1)
        assert receipt.file_digest(HERE/name)==h, name
    lock = read(DATA/"lock.json")
    # Two documents have editorial changes. The release manifest covers local
    # documents and adapted scripts, separate from the study's frozen identity.
    for name,h in lock["hashes"].items():
        if name in ("DESIGN.md","SUPPLEMENT.md"):
            continue
        path = HERE/name if name.startswith("evidence/") else HERE/"research"/name
        assert receipt.file_digest(path)==h, path.name
    assert receipt.file_digest(HERE/"selection.py")==lock["hashes"]["selection.py"]
    assert receipt.file_digest(HERE/"cma.py")==lock["hashes"]["cma.py"]
    print(f"Verified {len(files)} preserved files and {len(lock['hashes'])-2} original lock entries.",flush=True)
    return lock


def compare(table, rows):
    """Compare every row, label, missing value, count and numerical estimate."""
    largest = 0.
    with table.open(newline="") as source:
        original = csv.DictReader(source)
        for i,(want,actual) in enumerate(zip(original,rows,strict=True)):
            assert want.keys()==actual.keys(),(table.name,i)
            for key,value in actual.items():
                if value is None or (isinstance(value,(float,np.floating)) and np.isnan(value)):
                    assert want[key]=="",(table.name,i,key,"expected missing")
                elif isinstance(value,(float,np.floating)):
                    x = float(want[key])
                    assert math.isfinite(x) and math.isclose(x,value,rel_tol=1e-12,abs_tol=1e-10),(
                        table.name,i,key,x,value)
                    largest = max(largest,abs(x-float(value)))
                else:
                    assert want[key]==str(value),(table.name,i,key,want[key],value)
    return largest


def formulas(arm,axes,variation):
    je = np.mean(axes/[.41,.023,.026,.021],axis=-1)
    jt = np.mean(axes/np.sqrt(12)/[.10,.02,.02,.03],axis=-1)
    return je,jt,(je if arm=="E" else SCALE*jt)+variation/5000


def validation(roster):
    groups = defaultdict(list)
    for arm in "ET":
        with gzip.open(DATA/f"validation_{arm}.csv.gz","rt") as f:
            for row in csv.DictReader(f):
                key = receipt.key(row)
                fit,i,law,seed = key
                block = groups[key]
                case = roster[i-1]["validation"][len(block)//2]
                assert fit==arm and (int(row["id"]),int(row["delay"]))==(case,4*(len(block)%2))
                assert 0<=float(row["kkt"])<=1e-8
                loss = float(row["loss"])
                if row["stop"]:
                    assert loss==100-50*float(row["end_s"])/12
                    assert all(row[k]=="" for k in analysis.FIELDS)
                    block.append([loss,np.nan,np.nan,np.nan,1,np.nan])
                else:
                    assert int(row["checked"])==6000
                    axes = np.array([float(row[k]) for k in ("z","roll","pitch","yaw")])
                    v,x = float(row["V"]),float(row["X"])
                    je,jt,expected = formulas(arm,axes,v)
                    np.testing.assert_allclose([je,jt,expected],[float(row["Je"]),float(row["Jt"]),loss],
                                               rtol=1e-13,atol=1e-14)
                    block.append([loss,float(row["Je"]),v,x,0,float(row["Jt"])])
    assert len(groups)==840 and all(len(block)==16 for block in groups.values())
    return {k:np.array(v) for k,v in groups.items()}


def array_digest(a):
    b = io.BytesIO()
    np.save(b,a,allow_pickle=False)
    return hashlib.sha256(b.getvalue()).hexdigest()


def conditions(arm,raw,scores):
    # Ten columns: loss, guard, end time, Je, Jt, V and four integrated errors.
    assert raw.shape==(len(scores),4,10)
    ok = raw[:,:,1]==0
    assert np.isin(raw[:,:,1],[0,1]).all()
    assert np.isfinite(raw[ok]).all() and np.isnan(raw[~ok,3:]).all()
    assert np.array_equal(raw[~ok,0],100-50*raw[~ok,2]/12)
    done = raw[ok]
    values = formulas(arm,done[:,6:],done[:,5])
    np.testing.assert_allclose(np.stack(values,axis=1),done[:,[3,4,0]],rtol=1e-13,atol=1e-14)
    assert np.array_equal(scores,sum(.25*raw[:,j,0] for j in range(4)))
    return ~ok


def candidates(baseline):
    roster = read(REF/"roster.json")["fits"]
    assert [p["split"] for p in roster]==list(range(1,21))
    val = validation(roster)
    training = read(DATA/"train.json")
    centers = training["build"]["centers"]
    ends = read(DATA/"starts.json")
    assert len(ends)==840
    proofs = {}
    for source in ("C5","C8"):
        with (REF/f"sequence_{source}.csv").open() as f:
            for row in csv.DictReader(f):
                if row["stage"]=="short":
                    proofs[row["law"],int(row["split"]),int(row["seed"])] = row
    assert len(proofs)==420
    guards = {tuple(r[k] for k in ("split","law","seed","proposal","id","delay")):r
              for r in read(DATA/"train_stops_T.json")}
    assert len(guards)==training["train_stops_T"]
    out = {}
    with np.load(DATA/"incumbents_E.npz",allow_pickle=False) as incumbents:
        assert len(incumbents.files)==420
        for i in range(1,21):
            path = DATA/f"training/{i:02}"
            block = read(path.with_suffix(".json"))
            assert block==[r for r in ends if r["split"]==i]
            with np.load(path.with_suffix(".npz"),allow_pickle=False) as z:
                assert len(z.files)==105
                for r in block:
                    k = receipt.key(r)
                    arm,_,law,seed = k
                    tag = f"{arm}.{law}.{seed}."
                    x,scores = z[tag+"x"],z[tag+"scores"]
                    assert scores.shape==(161,) and np.isfinite(scores).all()
                    assert x.shape==(161,selection.DIMS[law]) and not x[0].any() and abs(x).max()<=1
                    assert int(np.any(abs(x)==1,axis=1).sum())==r["boundary_proposals"]
                    assert array_digest(x)==r["design_hash"]
                    win = int(np.argmin(scores))
                    assert win+1==r["best_at"] and scores[win]==r["loss"] and x[win].tolist()==r["x"]
                    g = np.asarray(r["g"],dtype="<f8")
                    np.testing.assert_allclose(g,np.array(centers[law])*10**x[win],atol=0,rtol=1e-13)
                    assert hashlib.sha256(g.tobytes()).hexdigest()==r["gain_hash"]
                    v = val.pop(k)
                    assert int(v[:,4].sum())==r["validation_stops"]
                    if arm=="E":
                        old = OLD.get(law,law)
                        ck = f"{old}/{i:02}/{seed}"
                        proof = proofs.pop((old,i,seed))
                        assert proof["designs_sha256"]==r["design_hash"]
                        assert proof["loss_sha256"]==array_digest(scores)
                        saved = baseline["candidates"][ck]
                        assert saved["gains"]==r["g"] and saved["training"]==r["loss"]
                        assert saved["train_stops"]==r["train_stops"]
                        assert saved["validation"]==[None if a[4] else a[1:4].tolist() for a in v]
                        conditions(arm,incumbents[ck][None,:,:],scores[win:win+1])
                    else:
                        raw = z[tag+"conditions"]
                        stopped = conditions(arm,raw,scores)
                        assert int(stopped.sum())==r["train_stops"]
                        for j,col in np.argwhere(stopped):
                            case = roster[i-1]["train"][col//2]
                            event = guards.pop((i,law,seed,j+1,case,4*(col%2)))
                            assert event["stop"] and event["end_s"]==raw[j,col,2]
                    out[k] = dict(g=r["g"],validation=v)
    assert len(out)==840 and not guards and not val and not proofs
    print("Verified 840 starts, 135,240 saved proposals, 13,440 validation conditions and both loss definitions.",flush=True)
    return out


def verify_choices(grid,baseline,lock):
    tables = selection.select(grid)
    for name,rows in tables.items():
        compare(DATA/(name+".csv"),rows)
    original = {(p["split"],p["family"]+"-"+p["first"],p["family"]+"-"+p["base"]):p
                for p in baseline["pairs"]}
    selected,ee = set(),set()
    for row in tables["choices"]:
        p,rule,i = row["procedure"],row["rule"],row["split"]
        laws = row["first"],row["base"]
        def pool(law):
            for seed in selection.SEEDS:
                item = grid[p[0],i,law,seed]
                score = 1 if p[1]=="E" else 5
                v = [None if r[4] else [r[score],r[2],r[3]] for r in item["validation"]]
                yield dict(split=i,law=law,seed=seed,gains=item["g"],validation=v)
        ref = locked.select(*(list(pool(law)) for law in laws))
        expected = None
        if row["supported"]:
            expected = []
            for prefix,law in zip(("first","base"),laws):
                seed = row[prefix+"_seed"]
                selected.add((p[0],i,law,seed))
                expected.append(f"{law}/{i:02}/{seed}")
                if p=="EE":
                    ee.add((i,law,seed))
        assert ref[rule]==expected
        if p=="EE":
            archived = original[i,*(OLD.get(l,l) for l in laws)]
            ids = [OLD.get(l,l)+"/"+v.split("/",1)[1] for v,l in zip(expected,laws)] if expected else None
            assert archived[rule]==ids
    roles = read(DATA/"selected.json")
    assert sorted(selected)==list(map(tuple,roles["roles"])) and len(selected)==lock["selected_roles"]
    assert sorted(ee)==list(map(tuple,roles["historical"])) and len(ee)==lock["historical_roles"]
    print(f"Verified {len(tables['choices'])} choices and {len(selected)} selected roles, including {len(ee)} EE roles.",flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,help="Optionally save recomputed CSVs to a new directory")
    args = cli.parse_args()
    if args.output and args.output.exists():
        cli.error("--output must name a new directory")
    t0 = time.perf_counter()
    lock = check_inputs()
    baseline = read(REF/"short.json")
    grid = candidates(baseline)
    verify_choices(grid,baseline,lock)
    audit = receipt.receipt()["assessment"]
    print("Verified assessment receipt",json.dumps(audit,sort_keys=True),flush=True)
    inputs = analysis.load(DATA)
    print("Recomputing 5,000 crossed draws for each panel, with common and separate support.",flush=True)
    tables = {"tables":analysis.calculate(*inputs),"ancillary":secondary.calculate(DATA,*inputs)}
    for folder,result in tables.items():
        for name,rows in result.items():
            difference = compare(DATA/folder/(name+".csv"),rows)
            print(f"Verified {folder}/{name}.csv ({len(rows)} rows, max absolute difference {difference:.3g}).",flush=True)
    readback.main(DATA)
    if args.output:
        args.output.mkdir(parents=True,exist_ok=False)
        for folder,result in tables.items():
            analysis.original.save(args.output/folder,result)
    print(f"PASS. Archive-only replay took {time.perf_counter()-t0:.1f} s. No simulations or fits.")


if __name__=="__main__":
    main()
