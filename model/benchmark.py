"""Standalone I/O for archived academic simulation code. Use a fresh process per command."""
from pathlib import Path
import os, sys, subprocess, tempfile, shutil, argparse, json, hashlib

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
if not __debug__:
    raise RuntimeError("Run without -O. The archived checks require assertions.")
import numpy as np

ROOT = Path(__file__).resolve().parent
SIM = ROOT / "simulator"
MATCH = ROOT / "protocols/main"
LINEAR = ROOT / "protocols/linear"
PROTO = ROOT / "protocols/historical"
MAIN_LAWS = ("PID","LQI-F","ABS-S","ABS-M","SMC-S","SMC-M")
K_LAWS = ("ABS-R","SMC-R","SMC-Rc")

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def outdir(name):
    work = ROOT / ".runs"
    work.mkdir(exist_ok=True)
    out = Path(tempfile.mkdtemp(dir=work, prefix=name+"-"))
    print("New local work folder",out,flush=True)
    return out

def check_main(s):
    plan = s.ROSTER
    skip = {(d["slot"],d["id"]) for d in plan["skipped_for_overlap"]}
    used = set()
    for h in range(40):
        row = plan["fits"][h%20]
        keys = row["train" if h<20 else "validation"]
        assert len(keys)==(2 if h<20 else 8) and row["split"]==h%20+1
        got = []
        for j in np.random.default_rng([plan["seed"],h]).permutation(25000):
            key = 32000000+25000*h+int(j)
            if not s.roster.valid(key) or (h,key) in skip:
                continue
            states = set(s.roster.states(key))
            assert len(states)==1000 and states.isdisjoint(used)
            used.update(states)
            got.append(key)
            if len(got)==len(keys):
                break
        assert got==keys
    assert len(used)==200000

def check_linear(f):
    ids = f.SETTINGS["ids"]
    import study
    found = []
    for h in range(24):
        key = ("V" if h%2 else "T")+str(h//2)
        target = 16 if h%2 else 4
        got = []
        for j in study.rng(526201,h).permutation(100000):
            k = 11000000+100000*h+int(j)
            if study.ordinary(k):
                got.append(k)
                if len(got)==target:
                    break
        assert got==ids[key]
        found += got
    assert len(set(found))==240

def linear_setup(out):
    sys.path.insert(0,str(LINEAR))
    import fit as f, validate as val
    check_linear(f)
    fx = f.fx
    fx.p.build(out/"sim")
    fx.p.initialize(out/"sim")
    assert fx.XD.shape==(12,) and fx.D0.shape==(4,12)
    return f,val,fx

def main_setup(out,historical=False,lex=False):
    os.environ["IC2AI_RUN"] = str(out)
    sys.path[:0]=[str(MATCH),str(PROTO)]
    import study as s, search as q, metrics, locked
    check_main(s)
    assert s.LAWS==MAIN_LAWS
    runtime = s.c4.RUNTIME
    shutil.copytree(SIM,runtime,ignore=shutil.ignore_patterns("*.pyc","__pycache__"))
    subprocess.run([sys.executable,"-B","build.py"],cwd=runtime,check=True)
    os.chdir(runtime)
    s.solver.build()
    pre = s.read(MATCH/"source_hashes.json")
    assert digest(runtime/"cross.c")==pre["preflight"]["cross_c"]
    adapter = None
    if historical:
        import bridge, khanafer, historical as hist
        bridge.build(runtime)
        centers = {hist.LAWS[n]:s.c4.engine().base[v] for n,v in locked.CONFIG["centers"].items()}
        t = bridge.enable(s,centers=centers)
        adapter = hist.Historical(t,khanafer)
    else:
        t = s.c4.engine()
        if lex:
            s.solver.enable()
    q.t = t
    q.raw_run,q.raw_decode,q.raw_training = t.run,t.decode,t.training
    q.development = {k for row in s.ROSTER["fits"] for k in row["train"]+row["validation"]}
    q.code = {"manifest":digest(ROOT.parent/"SHA256SUMS")}
    return s,q,t,metrics,locked,adapter

def smoke_linear():
    f,val,fx = linear_setup(outdir("smoke-linear"))
    g = f.decode("CD",f.base("CD"))
    np.testing.assert_allclose(g,fx.D0,rtol=1e-9,atol=1e-10)
    rho = fx.radii(g)
    assert max(rho)<1
    np.testing.assert_allclose(rho,[fx.reduced_radius(g,d) for d in (0,4)],rtol=0,atol=1e-9)
    sc = next(iter(f.inputs(0).values()))
    log,info = fx.trajectory(g,sc)
    assert fx.score_trace(log,info) is not None
    fx.verify_request(g,sc,log)
    print("PASS linear. 240 development IDs, build, diagonal center, local checks and one training trace.")

def smoke_main():
    s,q,t,metrics,locked,adapter = main_setup(outdir("smoke-main"),historical=True)
    import fit as historical_fit, numerics
    c,g,_ = t.decode("LQI-F",np.zeros(87))
    sc = q.scenario(s.ROSTER["fits"][0]["train"][0])
    for arm,delay in (("PIS",0),("RLS",4),("LEX",0)):
        o,guard,_,trace = s.observe(t,sc,arm,delay,c,g)
        numerics.verify_trace(sc,*trace,o)
        assert guard is None
        if arm=="RLS":
            r = metrics.reduce_trace(t,sc,trace,delay)
            assert not r["stop"] and abs(o["Je"]-r["Je"])<1e-12
    assert len(adapter.base("ABS-R"))==12 and callable(historical_fit.fit_stage)
    s.solver.oracle(t)
    print("PASS main. 200 development IDs, V4, LEX and historical builds, training traces, scoring.")

def read_matrix(path):
    g = np.loadtxt(path,delimiter=",",ndmin=2)
    if g.shape!=(4,12) or not np.isfinite(g).all():
        raise ValueError("Expected a real, finite, headerless 4 by 12 CSV")
    return g

def linear_score(a):
    g = read_matrix(a.csv.resolve())
    out = outdir("score-linear")
    f,val,fx = linear_setup(out)
    rho = fx.radii(g)
    admitted = bool(np.isfinite(rho).all() and max(rho)<1)
    if not admitted:
        print("Local rejection. Training cost 100. Ineligible.")
        return
    train = f.inputs(a.split)
    keys = f.SETTINGS["ids"]["V"+str(a.split)]
    baseline = f.decode("CD" if a.anchor=="CD" else "D",f.base(a.anchor))
    def rows(K,cases):
        out = []
        for k,sc in cases.items():
            log,info=fx.trajectory(K,sc)
            scores=fx.score_trace(log,info)
            out.append(dict(id=k,end_s=float(info[1]),metrics=None if scores is None
                            else dict(zip(fx.VARS,scores.tolist()))))
        return out
    dev = rows(g,train)
    valid = all(x["metrics"] is not None for x in dev)
    loss = 100.
    report = dict(split=a.split,rho=rho,anchor=a.anchor,train=dev,eligible=False)
    if valid:
        loss = float(np.mean([x["metrics"]["Je"] for x in dev])+
                     np.mean([x["metrics"]["TV"] for x in dev])/5000)
        if a.validation:
            v = fx.inputs(keys)
            reference = rows(baseline,v)
            cap = float(np.mean([x["metrics"]["TV"] for x in reference]))
            selection = rows(g,v)
            report.update(validation=selection,cap=cap)
            if all(x["metrics"] is not None for x in selection):
                tv = float(np.mean([x["metrics"]["TV"] for x in selection]))
                je = float(np.mean([x["metrics"]["Je"] for x in selection]))
                report.update(eligible=tv<=cap,validation_Je=je,validation_TV=tv)
    report.update(training_loss=loss,training_complete=valid)
    if not a.validation:
        report.pop("eligible")
    (out/"development.json").write_text(json.dumps(report,allow_nan=False,indent=2)+"\n")
    print("Saved development.json. No test panel accessed.")

def fit_linear(a):
    out = outdir("fit-linear")
    f,val,fx = linear_setup(out)
    for i,arm,stage in val.chain(a.split,a.arm,a.stage):
        f.development(out,i,arm,stage)
        val.evaluate(out,i,arm,stage)
        selected = val.selected(out,i,a.arm,stage,cap=1.)
        f.put(out/f"choice-{stage}.json",selected,indent=2)
        print("Validated through",f.BUDGET[stage],"proposals",flush=True)

def fit_main(a):
    historic = a.law in K_LAWS
    if historic and a.policy!="RLS":
        raise ValueError("Historical refits use RLS")
    out = outdir("fit-main")
    s,q,t,metrics,locked,adapter = main_setup(out,historical=historic)
    import fit as refit
    plan = s.ROSTER["fits"][a.split-1]
    for stage in (("short",) if a.budget==483 else ("short","first","final")):
        if historic:
            pool = refit.fit_stage(t,adapter,out,plan,a.law,stage,SIM/"results/selected.txt")
        else:
            pool,receipts = [],[]
            for seed in s.STARTS[stage]:
                job = stage,a.split,a.law,a.policy,seed
                base,d = q.folders(*job)
                if stage=="final":
                    shutil.copyfile(SIM/"results/selected.txt",base/"results/selected.txt")
                r,_ = q.fit(job)
                receipts.append(r)
                v = np.load(d/"validation.npy")[0]
                _,g,_ = t.decode(a.law,np.array(r["x"]))
                pool.append(dict(law=a.law,split=a.split,seed=seed,gains=g.ravel().tolist(),
                                 validation=[None if row[4] else row[1:4].tolist() for row in v]))
            best = min(receipts,key=lambda r:(r["validation"]["main"],r["seed"]))
            s.save(out/f"allocation-{stage}.json",dict(seed=best["seed"],x=best["x"]))
        s.save(out/f"pool-{stage}.json",dict(law=a.law,policy=a.policy,stage=stage,split=a.split,pool=pool))
        if a.policy=="RLS" and a.law.startswith(("ABS","SMC")):
            print(stage,"unrestricted RQ1 seed",locked.free(pool)["seed"])
        print("Completed",stage,flush=True)

def pair(a):
    sys.path.insert(0,str(PROTO))
    import locked
    records = [json.loads(p.read_text()) for p in (a.first,a.baseline)]
    assert all(r["policy"]=="RLS" for r in records)
    assert len({r["law"].split("-")[0] for r in records})==1
    assert records[0]["law"].split("-")[0] in ("ABS","SMC")
    assert records[0]["law"]!=records[1]["law"] and records[0]["stage"]==records[1]["stage"]
    pools = [r["pool"] for r in records]
    assert a.first.name==a.baseline.name and a.first.name in ("pool-short.json","pool-final.json")
    assert len({r["split"] for p in pools for r in p})==1
    for p in pools:
        assert len(p)==3 and len({r["law"] for r in p})==1
    print(json.dumps(locked.select(*pools),indent=2))

def run():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="command",required=True)
    for mode,fn in (("smoke-linear",smoke_linear),("smoke-main",smoke_main)):
        sub.add_parser(mode).set_defaults(fn=lambda a,fn=fn:fn())
    for mode,fn in (("score-linear",linear_score),("fit-linear",fit_linear),("fit-main",fit_main)):
        p = sub.add_parser(mode)
        p.set_defaults(fn=fn)
        p.add_argument("--split",type=int,required=True,choices=range(1,21) if mode=="fit-main" else range(12))
        if mode=="fit-linear":
            p.add_argument("--arm",required=True,choices=("D","F","CD","CF"))
            p.add_argument("--stage",required=True,type=int,choices=range(4))
        elif mode=="score-linear":
            p.add_argument("csv",type=Path)
            p.add_argument("--anchor",choices=("D","CD"),default="CD")
            p.add_argument("--validation",action="store_true",help="Only for a frozen development offer")
        else:
            p.add_argument("--law",required=True,choices=MAIN_LAWS+K_LAWS)
            p.add_argument("--policy",required=True,choices=("PIS","RLS"))
            p.add_argument("--budget",required=True,type=int,choices=(483,7206))
    p = sub.add_parser("pair-rq1")
    p.add_argument("first",type=Path)
    p.add_argument("baseline",type=Path)
    p.set_defaults(fn=pair)
    a = cli.parse_args()
    a.fn(a)

if __name__=="__main__":
    run()
