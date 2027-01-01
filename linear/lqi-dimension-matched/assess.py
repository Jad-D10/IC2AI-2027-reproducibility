"""One development assessment per distinct frozen gain and scenario."""
from common import *
import lock
from concurrent.futures import ProcessPoolExecutor
def evaluate(key):
    t=time.process_time()
    g=gain(models[key])
    results=[score(g,sc) for sc in cases]
    assert len(results)==96
    return dict(key=key,rows=results,cpu=time.process_time()-t)
def main():
    global models,cases
    verify()
    init()
    frozen=read(HERE/"lock.json")
    assert lock.compute()==frozen
    want={v["winner"]["key"] for v in frozen["selections"] if v["winner"]}
    models={v["key"]:v for _,_,hist in lock.all_history() for v in pool(hist) if v["key"] in want}
    assert set(models)==want
    cases=list(panel())
    assert len(cases)==96
    output=OUT/"assessment.json.gz"
    assert not output.exists()
    start=cpu()
    with ProcessPoolExecutor(4) as workers:
        rows=list(workers.map(evaluate,sorted(want)))
    data=dict(lock=sha(HERE/"lock.json"),calls=96*len(rows),cpu=sum(r["cpu"] for r in rows),
              start=start,end=cpu(),results=rows)
    OUT.mkdir(parents=True,exist_ok=True)
    output.write_bytes(gzip.compress((json.dumps(data,allow_nan=False)+"\n").encode(),mtime=0))
    print(len(rows),data["calls"],data["cpu"])
if __name__=="__main__": main()
