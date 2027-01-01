"""Authenticate inherited C8 short fits and replay the archived ABS-M/S result.

load() is development-only. test_records(keys) and --panels access C8 test records.
No simulator, proposal scoring or new holdout evaluation is performed here.
"""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import io
import itertools
import json
import os
from pathlib import Path
import tarfile

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np
from scipy.io import loadmat
from cma import proposal_matrix

HERE = Path(__file__).resolve().parent
IC = HERE.parents[1]/"ic2ai"
C5 = IC/"campaign5/matched"
C8 = IC/"campaign8/comparison"
C5_INDEX = "d47c96bae88e47e3a4d785e8d8f216ef191067ab4a30bea565051551bd3c98e4"
C8_INDEX = "d2527da510e1dc83e4a22a0caf2d71a767fd10222cda7b99ed0f07fd040b3363"
SPLITS = range(1,21)
SEEDS = (17,34,51)
SM = ("ABS-S","ABS-M","SMC-S","SMC-M")
HISTORY = {"ABS-R":"ABS-K", "SMC-R":"SMC-K-", "SMC-Rc":"SMC-K+"}
NAMES = {**dict(zip(SM,SM)), **HISTORY}
AXES = ("z","roll","pitch","yaw")
METRICS = ("Jt","Je",*AXES,"V","X")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def npy_hash(a):
    data = io.BytesIO()
    np.save(data,a,allow_pickle=False)
    return sha(data.getvalue())


def digest_file(path, expected):
    data = path.read_bytes()
    assert sha(data) == expected, path
    return data


def manifest(data):
    return {str(Path(f)):h for h,f in (line.split(maxsplit=1) for line in data.decode().splitlines())}


def reader(root, digest):
    if not __debug__:
        raise RuntimeError("Audit requires Python assertions")
    hashes = manifest(digest_file(root/"SHA256SUMS", digest))
    return lambda name: digest_file(root/name, hashes[name])


def pack(read, label):
    """Read checksummed C8 bundle in memory without extracting files to disk."""
    hashes = manifest(read(f"raw/{label}.sha256"))
    buf = io.BytesIO(read(f"raw/{label}.tar.gz"))
    with tarfile.open(fileobj=buf,mode="r:gz") as tar:
        for obj in tar:
            assert obj.isfile()
            data = tar.extractfile(obj).read()
            assert sha(data) == hashes.pop(obj.name), obj.name
            yield obj.name, data
    assert not hashes


def centers():
    checks = {
        "ABS":"db64c674d0dd259733d9f70e6f63de7e9f0158a31a161a45e02c71724faabd8c",
        "SMC":"3383a5aef6d0c674c5f76fb44b5baa0c9323b9f042f2ca54949f77290dc4456e",
        "USMC":"98fb20b6e43e5e34eb46ac8fdbce64fcb324e854f66074937d6d06d7c1e8d7d0"}
    g = {}
    for tag,h in checks.items():
        b = digest_file(HERE.parent/f"simulator/inputs/tuned_{tag}.mat",h)
        g[tag] = loadmat(io.BytesIO(b),simplify_cells=True)["res"]["g"]
    return {"ABS-S":g["ABS"],"ABS-M":np.r_[g["ABS"],.002],"SMC-S":g["SMC"],
            "SMC-M":g["USMC"],"ABS-R":g["ABS"],"SMC-R":g["SMC"],"SMC-Rc":g["SMC"]}


def c5_starts(read, replay):
    # C5 saved only aggregate proposal losses, with hashes of original NPY matrices.
    for block in range(1,6):
        stem = f"locks/short/b{block}"
        doc = json.loads(gzip.decompress(read(stem+".json.gz")))
        buf = read(stem+".npz")
        assert doc["stage"] == "short" and doc["block"] == block and sha(buf) == doc["arrays"]
        with np.load(io.BytesIO(buf)) as z:
            costs,v = z["loss"],z["validate"]
        assert costs.shape == (144,161) and v.shape == (360,16,6)
        jobs = itertools.product(range(4*block-3,4*block+1),("PID","LQI-F",*SM),("PIS","RLS"),SEEDS)
        p = 0
        for (i,law,policy,seed),r,loss in zip(jobs,doc["starts"],costs,strict=True):
            assert (i,law,policy,seed) == (r["split"],r["law"],r["policy"],r["seed"])
            n = 3 if policy == "PIS" else 2
            val = v[p:p+n]
            p += n
            if policy != "RLS" or law not in SM:
                continue
            assert r["n"] == 161 and r["attempts"] == 644 and not r["invalid"]
            assert r["stage"]=="short" and r["parent"] is None and r["incumbent"]==loss[0]
            assert r["best_at"]==np.argmin(loss)+1 and r["training"]==min(loss)
            assert npy_hash(loss)==r["hashes"]["loss.npy"]
            assert npy_hash(val)==r["hashes"]["validation.npy"]
            assert val[0,:,0].mean()==r["validation"]["main"] and val[0,:,5].max()<=1e-8
            key = f"{law}/{i:02}/{seed}"
            yield key,dict(source="C5", losses=loss.copy(), x=r["x"], hash=r["hashes"]["designs.npy"],
                           gain_hash=r["gain_hash"], validation=val[0,:,:5].copy(),
                           train_stops=[s for s in r["stops"] if s["phase"]=="train"],
                           train_cpu=r["train_cpu"], records=replay.pop(key))
        assert p == len(v)
    assert not replay


def historical_starts(read, base, locked):
    # Only inherited-center development/.../short files. Never pool handbox starts.
    for block in range(1,6):
        files = {k:v for k,v in pack(read,f"short-{block:02}") if k.startswith("development/")}
        for i,law in itertools.product(range(4*block-3,4*block+1),HISTORY):
            folder = f"development/{i:02}/{law}/short/"
            endpoints = json.loads(files[folder+"endpoints.json"])
            assert endpoints["center"] == base[law].tolist()
            for seed,endpoint in zip(SEEDS,endpoints["starts"],strict=True):
                key = f"{law}/{i:02}/{seed}"
                assert endpoint == locked[key]
                meta = json.loads(files[folder+f"initial/{law}_{seed}.json"])
                assert (meta["name"],meta["seed"],meta["allocator"],meta["gamma"]) == (law,seed,"RLS",.01)
                with np.load(io.BytesIO(files[folder+f"{seed}.npz"])) as z:
                    x,a = z["x"],z["attempts"]
                assert x.shape==(161,12) and a.shape==(161,4,3) and np.isfinite(a).all()
                assert set(a[:,:,2].flat) <= {0.,1.}
                stops = json.loads(files[folder+f"{seed}-stops.json"])
                assert [s["call"] for s in stops]==np.flatnonzero(a[:,:,2]).tolist()
                for s in stops:
                    loss,t,fail = a.reshape(-1,3)[s["call"]]
                    assert fail and s["stop"] and t==s["end_s"] and loss==100-50*t/12
                losses = sum(.25*a[:,j,0] for j in range(4))
                assert meta["history"] == np.minimum.accumulate(losses).tolist()
                assert meta["start"]==losses[0] and meta["best"]==min(losses)==endpoint["training"]
                assert meta["x"]==x[losses.argmin()].tolist() and not x[0].any()
                yield key,dict(source="C8",losses=losses,x=meta["x"],hash=npy_hash(x),
                               train_stops=stops,train_cpu=meta["cpu"],
                               records=json.loads(files[folder+f"{seed}-validation.json"]))


def validation(records, candidate, plan):
    # S/M use the original C8 replay, K uses C8's stored validation traces reduced per case.
    val, jt, axes = np.full((16,5),np.nan), np.full(16,np.nan), np.full((16,4),np.nan)
    for j,(r,triple) in enumerate(zip(records,candidate["validation"],strict=True)):
        if "case" in r:
            assert int(r["case"])==plan["validation"][j//2] and int(r["delay"])==4*(j%2)
        assert (int(r["checked"])==0 and r["kkt"] is None) or 0<=float(r["kkt"])<=1e-8
        if r["stop"]:
            assert triple is None and all(r[k] in (None,"") for k in METRICS)
            val[j,0],val[j,4] = 100-50*float(r["end_s"])/12,1
        else:
            assert int(r["checked"])==6000
            je,v,x = (float(r[k]) for k in ("Je","V","X"))
            assert triple==[je,v,x] and min(triple)>0
            val[j] = [je+v/5000,je,v,x,0]
            axes[j] = [float(r[k]) for k in AXES]
            jt[j] = float(r["Jt"])
            assert np.isclose(je,np.mean(axes[j]/[.41,.023,.026,.021]),rtol=1e-13,atol=1e-14)
            assert np.isclose(jt[j],np.mean(axes[j]/np.sqrt(12)/[.1,.02,.02,.03]),rtol=1e-13,atol=1e-14)
    assert len(records)==16 and np.isfinite(val[:,0]).all()
    return val,jt,axes


def load():
    """Return 420 records keyed by (one-based split, current law name, seed)."""
    read5,read8 = reader(C5,C5_INDEX),reader(C8,C8_INDEX)
    fits = json.loads(read5("roster.json"))["fits"]
    assert fits == json.loads((HERE.parent/"protocols/main/roster.json").read_bytes())["fits"]
    doc = json.loads(read8("pretest/short.json"))
    assert doc["stage"]=="short" and doc["corrected"]
    for name,file in [("adapter","historical.py"),("manifest","manifest.json"),("panels","panels.json")]:
        digest_file(C8.parent/"protocol"/file,doc["lineage"][name])
    candidates = doc["candidates"]
    base = centers()
    replay = defaultdict(list)
    for r in csv.DictReader(io.StringIO(gzip.decompress(read8("pretest/replay.csv.gz")).decode())):
        if r["stage"]=="short":
            replay[r["key"]].append(r)
    proofs = {}
    for source in ("C5","C8"):
        for r in csv.DictReader(io.StringIO(read8(f"verification/sequence_{source}.csv").decode())):
            if r["stage"]=="short":
                assert r["source"]==source and int(r["proposals"])==161
                proofs[f'{r["law"]}/{int(r["split"]):02}/{r["seed"]}'] = r
    assert len(proofs)==420 and len(replay)==240
    rows = {}
    for key,r in itertools.chain(c5_starts(read5,replay),historical_starts(read8,base,candidates)):
        endpoint,proof = candidates[key],proofs.pop(key)
        i,law,seed = endpoint["split"],endpoint["law"],endpoint["seed"]
        assert key==f"{law}/{i:02}/{seed}" and proof["source"]==r["source"]
        losses = r["losses"]
        x = proposal_matrix(np.zeros(len(base[law])),losses,seed,.16)
        assert npy_hash(x)==proof["designs_sha256"]==r["hash"],key
        assert npy_hash(losses)==proof["loss_sha256"] and np.isfinite(losses).all()
        at = int(losses.argmin())
        assert r["x"]==x[at].tolist() and endpoint["training"]==losses[at]
        g = base[law]*10**x[at]
        gain_hash = sha(g.astype("<f8").tobytes())
        assert g.tolist()==endpoint["gains"] and r.get("gain_hash",gain_hash)==gain_hash
        assert len(r["train_stops"])==endpoint["train_stops"]
        val,jt,axes = validation(r.pop("records"),endpoint,fits[i-1])
        if "validation" in r:
            assert np.array_equal(val,r["validation"],equal_nan=True),key
        r.update(training=float(losses[at]),g=g.tolist(),gain_hash=gain_hash,validation=val,
                 jt=jt,axes=axes,best_at=at+1,original_id=key,attempts=644)
        rows[i,NAMES[law],seed] = r
    assert not proofs and rows.keys()==set(itertools.product(SPLITS,NAMES.values(),SEEDS))
    return rows


def verify_choices(rows):
    """Independently reconstruct native E locks for every fitted/fitted comparison."""
    short = json.loads(reader(C8,C8_INDEX)("pretest/short.json"))
    pairs = {}
    for original in short["pairs"]:
        i = original["split"]
        a,b = (original["family"]+"-"+original[k] for k in ("first","base"))
        if a not in NAMES or b not in NAMES:
            continue
        pools = [[rows[i,NAMES[law],seed] for seed in SEEDS] for law in (a,b)]

        def free(pool):
            ranks = []
            for seed,r in zip(SEEDS,pool):
                v = r["validation"]
                done = v[:,4] == 0
                ranks.append((int((~done).sum()),np.mean(v[done,1]) if done.any() else np.inf,
                              seed,r["original_id"]))
            return min(ranks)[-1]

        free_pair = [free(p) for p in pools]
        assert free_pair == original["free"]
        complete = []
        options = []
        distinct,eligible = set(),set()
        for (s,x),(t,y) in itertools.product(zip(SEEDS,pools[0]),zip(SEEDS,pools[1])):
            gains = (x["gain_hash"],y["gain_hash"])
            distinct.add(gains)
            u,v = x["validation"],y["validation"]
            if u[:,4].any() or v[:,4].any():
                continue
            ratio = u[:,2:4]/v[:,2:4]
            hits = int(np.count_nonzero(((ratio>=1/1.05) & (ratio<=1.05)).all(axis=1)))
            complete.append(float(np.partition(np.maximum(ratio,1/ratio).max(axis=1),7)[7]))
            if hits>=8:
                options.append((u[:,1].mean()+v[:,1].mean(),s,t,[x["original_id"],y["original_id"]],hits))
                eligible.add(gains)
        best = min(options,default=None)
        assert original["joint"] == (best[3] if best else None)
        assert original["hits"] == (best[4] if best else None)
        assert original["closest_factor"] == min(complete,default=None)
        assert original["pool"] == 9 and original["unique_pool"] == len(distinct)
        assert original["complete"] == len(complete) and original["eligible"] == len(options)
        assert original["unique_eligible"] == len(eligible)
        pairs[i,NAMES[a],NAMES[b]] = dict(
            free=free_pair, joint=best[3] if best else None,
            hits=best[4] if best else None, eligible=len(options))
    assert len(pairs) == 180
    return pairs


def encode(x):
    return json.dumps(x,sort_keys=True,separators=(",",":"),allow_nan=False).encode()


def test_records(keys):
    """Yield (panel, case index, digest, by_key) for supplied E (split,law,seed) keys.

    The combined C8 lock includes additional procedures. Only requested inherited
    short endpoint rows are returned. Exhaust the generator to verify coverage.
    """
    read = reader(C8,C8_INDEX)
    receipt = json.loads(read("raw/receipt.json"))
    locks = [json.loads(read(f"pretest/{name}.json")) for name in ("short","handbox","final")]
    assert sha(encode(locks)) == receipt["lock"] and len(receipt["files"])==192
    assert receipt["calls"] == 192*receipt["unique"]
    original = {v:k for k,v in NAMES.items()}
    ids = {}
    for key in sorted(keys):
        split,law,seed = key
        assert seed in SEEDS and split in SPLITS
        tag = original[law]
        r = locks[0]["candidates"][f"{tag}/{split:02}/{seed}"]
        ids[key] = tag+"-"+sha(encode(r["gains"]))
    assert ids
    seen = set()
    for p,panel in enumerate(("T1","T2")):
        for b in range(6):
            for j,(path,data) in enumerate(pack(read,f"{panel}-{b+1:02}")):
                i = 16*b+j
                assert path==f"test/{panel}/{i:02}.json" and sha(data)==receipt["files"][96*p+i]
                case = json.loads(data)
                assert (case["panel"],case["index"],case["lock"])==(panel,i,receipt["lock"])
                assert case["case"] not in seen and len(case["rows"])==receipt["unique"]
                seen.add(case["case"])
                yield panel,i,case["case"],{key:case["rows"][tag] for key,tag in ids.items()}
    assert len(seen)==192


def counts(n,stream):
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence(820261228,spawn_key=(stream,))))
    return np.array([np.bincount(indices,minlength=n) for indices in rng.integers(n,size=(5000,n))])


def paired_interval(logs, split_counts, case_counts):
    """Reweight all 20 original splits and 96 cases, then apply eligibility."""
    ok = np.isfinite(logs)
    supported = ok.any(axis=1)
    center = np.nanmean(logs[supported],axis=1).mean()
    den = case_counts @ ok.T
    levels = (case_counts @ np.nan_to_num(logs).T)/den.clip(min=1)
    weights = split_counts*supported
    omitted = (weights.sum(axis=1)==0) | ((weights>0) & (den==0)).any(axis=1)
    estimates = (weights*levels).sum(axis=1)/weights.sum(axis=1).clip(min=1)
    lo,hi = np.percentile(100*np.expm1(estimates[~omitted]),[2.5,97.5],method="linear")
    return dict(point=float(100*np.expm1(center)),lo=float(lo),hi=float(hi),
                fits=int(supported.sum()),undefined=int(omitted.sum()))


def check_panels(matched):
    """Recalculate only the original short, matched ABS-M/S contrast."""
    ids = {i:tuple((i,law,int(key.split("/")[-1])) for law,key in zip(("ABS-M","ABS-S"),r["joint"]))
           for i,r in matched.items()}
    read = reader(C8,C8_INDEX)
    panels = ("T1","T2")
    a = np.full((2,2,20,96,len(METRICS)),np.nan)
    for panel,j,_,by_key in test_records(set(itertools.chain.from_iterable(ids.values()))):
        for split,keys in ids.items():
            for k,key in enumerate(keys):
                r = by_key[key]
                assert (r["checked"]==0 and r["kkt"] is None) or 0<=r["kkt"]<=1e-8
                if r["stop"]:
                    assert all(r[m] is None for m in METRICS)
                else:
                    cell = a[panels.index(panel),k,split-1,j]
                    cell[:] = [r[m] for m in METRICS]
                    assert r["checked"]==6000 and np.isfinite(cell).all() and np.all(cell>0)
                    assert r["Jt"]==np.mean(cell[2:6]/np.sqrt(12)/[.1,.02,.02,.03])
                    assert r["Je"]==np.mean(cell[2:6]/[.41,.023,.026,.021])
    def reference(file):
        return [r for r in csv.DictReader(io.StringIO(read(f"analysis/{file}.csv").decode()))
                if (r["stage"],r["family"],r["first"],r["base"],r["rule"])==("short","ABS","M","S","joint")]

    for r in reference("by_split"):
        assert matched[int(r["split"])]["joint"] == [r["first_key"],r["base_key"]]
    ref = {(r["panel"],r["metric"]):r for r in reference("paired")}
    wf = counts(20,0)
    result = {}
    for p,panel in enumerate(panels):
        wc = counts(96,p+1)
        u,v = a[p]
        ok,w = np.isfinite(u[:,:,0]),np.isfinite(v[:,:,0])
        supported = np.array([i in ids for i in SPLITS])[:,None]
        ratio = u/v
        hits = ((ratio[:,:,-2:]>=1/1.05)&(ratio[:,:,-2:]<=1.05)).all(axis=-1)
        stats = dict(attempts=len(ids)*96,paired=int((ok&w).sum()),hits=int(hits.sum()),
                     first_stop=int((~ok&w).sum()),base_stop=int((ok&~w).sum()),
                     both_stop=int((~ok&~w&supported).sum()))
        delta = []
        intervals = {}
        for k,m in enumerate(METRICS):
            z = paired_interval(np.log(ratio[:,:,k]),wf,wc)
            r = ref[panel,m]
            assert all(int(r[k])==x for k,x in {**stats,"fits":z["fits"],"undefined":z["undefined"]}.items())
            delta.extend(abs(z[k]-float(r[k])) for k in ("point","lo","hi"))
            intervals[m] = z
        assert max(delta)<1e-12, (panel,max(delta))
        result[panel] = dict(**stats,metrics=intervals,max_abs_difference_pp=max(delta))
    return result


def audit(panels=False):
    rows = load()
    pairs = verify_choices(rows)
    matched = {i:pairs[i,"ABS-M","ABS-S"] for i in SPLITS if pairs[i,"ABS-M","ABS-S"]["joint"]}
    assert len(matched)==14
    report = dict(c5_sha256sums=C5_INDEX,c8_sha256sums=C8_INDEX, numpy=np.__version__,
                  method="Archived losses and CMA proposal replay, no new simulation",
                  historical_laws=HISTORY,seeds=SEEDS,starts=len(rows),proposals=161*len(rows),
                  validation=16*len(rows),training_attempts=sum(r["attempts"] for r in rows.values()),
                  training_stops=sum(len(r["train_stops"]) for r in rows.values()),
                  validation_stops=sum(int(r["validation"][:,4].sum()) for r in rows.values()),
                  free_and_joint_locks_verified=len(pairs),matched_ABS_MS_ids=list(matched),
                  matched_ABS_MS=matched)
    if panels:
        report.update(bootstrap=dict(draws=5000,seed=820261228,streams=["splits","T1","T2"]),
                      panels=check_panels(matched))
    return report


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels",action="store_true",help="Verify the historical matched ABS-M/S contrast")
    print(json.dumps(audit(parser.parse_args().panels),indent=2,allow_nan=False))
