"""Simulate one flight per unique locked gain and new case after verifying freeze."""
from common import *
from inputs import fresh
from lock import from_private
from concurrent.futures import ProcessPoolExecutor
import multiprocessing as mp

def evaluate(key):
    t=time.process_time()
    rows=[score(models[key],case) for case in cases]
    assert len(rows)==96
    return dict(key=key,rows=rows,cpu=time.process_time()-t)

def run():
    global models,cases
    verify()
    init()
    obj,models=from_private()
    assert obj==read(HERE/"lock.json")
    assert all(f.fingerprint(g)==key for key,g in models.items())
    manifest=read(HERE/"inputs.json")
    locked=sha(HERE/"lock.json")
    assert all(not (OUT/f"P{p}.json.gz").exists() for p in range(2))
    put(ROOT/"assessment-start.json",dict(lock=locked,t=time.time(),cpu=cpu()))
    begin=time.process_time()
    diagnostic=[]
    for r in read(OUT/"H_source.json")["selected"]:
        v=fx.inputs(f.SETTINGS["ids"]["V"+str(r["i"])])
        for (case,sc),old in zip(v.items(),r["rows"],strict=True):
            result=score(models[r["key"]],sc)
            delta=None if result["fail"] else max(abs(result[k]-x) for k,x in zip(fx.VARS,old))
            diagnostic.append(dict(i=r["i"],case=case,key=r["key"],max_abs_delta=delta,**result))
    put(OUT/"H_diagnostic.json",dict(lock=locked,calls=len(diagnostic),cpu=time.process_time()-begin,rows=diagnostic))
    for p in range(2):
        cases=[]
        for j in range(96):
            sc,row=fresh(p,j)
            assert row==manifest["panels"][96*p+j]
            cases.append(sc)
        begin=cpu()
        elapsed=time.monotonic()
        with ProcessPoolExecutor(4,mp_context=mp.get_context("fork")) as workers:
            rows=list(workers.map(evaluate,sorted(models)))
        result=dict(panel=p,lock=locked,calls=len(rows)*96,results=rows,
                    cpu=sum(r["cpu"] for r in rows),start=begin,end=cpu(),wall=time.monotonic()-elapsed)
        with (OUT/f"P{p}.json.gz").open("xb") as output:
            output.write(gzip.compress((json.dumps(result,allow_nan=False)+"\n").encode(),mtime=0))
        print(p,len(rows),result["calls"],result["cpu"],flush=True)
if __name__=="__main__": run()
