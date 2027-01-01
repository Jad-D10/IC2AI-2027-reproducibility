"""Authenticate C5 short development locks. Only verify_test opens assessment outcomes."""
import csv
import gzip
import hashlib
import io
import itertools
import json
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
# replay.py sets this to the verified, temporary extraction.
C5 = Path(os.environ["RQ2_C5"]) if "RQ2_C5" in os.environ else None
INDEX = "d47c96bae88e47e3a4d785e8d8f216ef191067ab4a30bea565051551bd3c98e4"
DIMS = {"PID":12, "LQI-F":87, "ABS-S":12, "ABS-M":13, "SMC-S":12, "SMC-M":9}
POLICIES = ("PIS", "RLS")
SEEDS = (17,34,51)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def array_hash(a):
    buf = io.BytesIO()
    np.save(buf, a, allow_pickle=False)
    return sha(buf.getvalue())


def proposal_matrix(x0, scores, seed, sigma):
    """Replay CMA using only saved scores, preserving expression order."""
    n = len(x0)
    size = 9 + int(3*np.log(n))
    keep = size // 2
    weights = np.log((keep + 0.5)/np.arange(1, keep+1))
    weights /= sum(weights)
    eff = 1 / sum(weights*weights)
    cc = (4 + eff/n)/(n + 4 + 2*eff/n)
    cs = (eff + 2)/(n + eff + 5)
    one = 2/((n + 1.3)**2 + eff)
    many = min(1-one, 2*(eff - 2 + 1/eff)/((n+2)**2 + eff))
    damp = 1 + 2*max(0, np.sqrt((eff-1)/(n+1))-1) + cs
    chi = np.sqrt(n)*(1 - 1/(4*n) + 1/(21*n*n))
    covariance = np.eye(n)
    path, whitened = np.zeros(n), np.zeros(n)
    rng = np.random.default_rng(seed)
    mean = np.array(x0, float)
    out = np.empty((len(scores), n))
    out[0] = mean
    for i in range(1, len(out), size):
        j = min(i+size, len(out))
        eigen, basis = np.linalg.eigh(covariance)
        z = rng.normal(size=(n, size))
        steps = basis @ (np.sqrt(eigen.clip(1e-20))[:, None]*z)
        raw = mean[:, None] + sigma*steps
        out[i:j] = raw[:, :j-i].T.clip(-1, 1)
        if j == len(out):
            break
        penalized = scores[i:j] + 10*np.sum((out[i:j]-raw.T)**2, axis=1)
        order = np.argsort(penalized)[:keep]
        step = steps[:, order] @ weights
        mean += sigma*step
        whitened = (1-cs)*whitened + np.sqrt(cs*(2-cs)*eff)*basis @ (z[:, order] @ weights)
        h = np.linalg.norm(whitened)/np.sqrt(1-(1-cs)**(2*(j-1)/size))/chi < 1.4+2/(n+1)
        path = (1-cc)*path + h*np.sqrt(cc*(2-cc)*eff)*step
        covariance = ((1-one-many)*covariance +
                      one*(np.outer(path, path) + (1-int(h))*cc*(2-cc)*covariance) +
                      many*(steps[:, order]*weights) @ steps[:, order].T)
        covariance = (covariance+covariance.T)/2
        sigma *= np.exp(cs/damp*(np.linalg.norm(whitened)/chi-1))
    return out


def load():
    if not __debug__:
        raise RuntimeError("Authentication requires Python assertions")
    idx = (C5/"SHA256SUMS").read_bytes()
    assert sha(idx) == INDEX
    hashes = {f:h for h,f in (s.split(maxsplit=1) for s in idx.decode().splitlines())}

    def checked(f):
        path = C5/f
        assert sha(path.read_bytes()) == hashes[f], f
        return path

    fits = json.loads((HERE/"manifest.json").read_bytes())["fits"]
    assert len(fits) == 20 and fits == json.loads(checked("roster.json").read_bytes())["fits"]
    def short(file):
        with checked("development/"+file).open() as f:
            return [r for r in csv.DictReader(f) if r["stage"] == "short"]

    sel = {(int(r["split"]),r["law"]):r for r in short("selection.csv")}
    ledger = {(int(r["split"]),r["law"],r["policy"],int(r["seed"])):r for r in short("starts.csv")}
    assert len(sel) == 120 and len(ledger) == 720
    results = {}
    for b in range(1,6):
        sub = f"locks/short/b{b}"
        raw = json.loads(gzip.decompress(checked(sub+".json.gz").read_bytes()))
        assert raw["block"] == b and raw["stage"] == "short"
        assert raw["code"]["roster.json"] == hashes["roster.json"]
        assert raw["arrays"] == hashes[sub+".npz"]
        with np.load(checked(sub+".npz")) as z:
            costs, vals = z["loss"], z["validate"]
        assert costs.shape == (144,161) and vals.shape == (360,16,6)
        splits = range(4*b-3,4*b+1)
        expected = itertools.product(splits,DIMS,POLICIES,SEEDS)
        p = 0
        for key, r, losses in zip(expected, raw["starts"], costs, strict=True):
            split, law, policy, seed = key
            entry = ledger[key]
            assert key == (r["split"],r["law"],r["policy"],r["seed"])
            assert r["stage"] == "short" and r["n"] == 161 and r["parent"] is None
            assert r["attempts"] == 4*(161-len(r["invalid"])) == int(entry["calls"])
            assert np.isfinite(losses).all() and all(losses[j-1]==100 for j in r["invalid"])
            designs = proposal_matrix(np.zeros(DIMS[law]),losses,seed,.16)
            names = ["main","rotated"] + (["cross"] if policy=="PIS" else [])
            values = vals[p:p+len(names)]
            p += len(names)
            for name, a in [("designs",designs),("loss",losses),("validation",values)]:
                assert array_hash(a) == r["hashes"][name+".npy"], (key,name)
            for mode, a in zip(names,values):
                assert a[:,0].mean() == r["validation"][mode] == float(entry[mode+"_loss"])
                ok = a[:,4] == 0
                assert set(a[:,4]) <= {0.,1.} and np.max(a[:,5]) <= 1e-8
                assert np.array_equal(a[ok,1] + a[ok,2]/5000, a[ok,0])
                ids = fits[split%20 if mode=="rotated" else split-1]["validation"]
                stop = {(s["id"],s["delay"]):s["end_s"] for s in r["stops"] if s["phase"] == mode}
                assert len(stop) == (~ok).sum()
                for j in np.flatnonzero(~ok):
                    assert a[j,0] == 100-50*stop[ids[j//2],4*(j%2)]/12
            history = np.minimum.accumulate(losses)
            assert [[j+1,losses[j]] for j in np.flatnonzero(np.r_[True,np.diff(history)<0])] == r["history"]
            best = int(np.argmin(losses))
            assert best+1 == r["best_at"] == int(entry["best_at"])
            assert designs[best].tolist() == r["x"] and len(r["x"]) == int(entry["dimension"])
            assert losses[best] == r["training"] == float(entry["lowest_loss"])
            assert r["gain_hash"] == entry["gain_hash"] and r["train_cpu"] == float(entry["train_cpu_s"])
            train_stops = [s for s in r["stops"] if s["phase"] == "train"]
            assert len(train_stops) == int(entry["train_stops"])
            assert len(r["invalid"]) == int(entry["invalid"])
            results[key] = dict(x=r["x"], training=r["training"], losses=losses.copy(),
                                validation=values[0].copy(), winner=bool(int(entry["selected"])),
                                gain_hash=r["gain_hash"], records_hash=r["hashes"]["records.npy"],
                                train_stops=train_stops, invalid=r["invalid"], attempts=r["attempts"],
                                hash=r["hashes"]["designs.npy"], train_cpu=r["train_cpu"])
        assert p == len(vals)
        locked = {(g["split"],q["law"],q["policy"]):q["main"] for g in raw["locks"] for q in g["selected"]}
        assert len(locked) == 48
        for key in itertools.product(splits,DIMS,POLICIES):
            winner = min((results[key+(s,)]["validation"][:,0].mean(),s) for s in SEEDS)[1]
            assert winner == locked[key] == int(sel[key[:2]][key[2]+"_main"])
            assert [s for s in SEEDS if results[key+(s,)]["winner"]] == [winner]
    assert len(results) == 720
    return results


def verify_test(directory):
    """After selection freeze and testing only. Compare baseline 0-tick rows to C5.

    The C5 short arrays contain all three starts. Address only the main validation
    selection. Verify coverage of every split represented in this attempt file.
    """
    if not __debug__:
        raise RuntimeError("Authentication requires Python assertions")
    idx = (C5/"SHA256SUMS").read_bytes()
    assert sha(idx) == INDEX
    hashes = {f:h for h,f in (s.split(maxsplit=1) for s in idx.decode().splitlines())}
    sources = {}

    def checked(f):
        path = C5/f
        sources[f] = sha(path.read_bytes())
        assert sources[f] == hashes[f], f
        return path

    tests = json.loads(checked("roster.json").read_bytes())["tests"]
    with checked("development/selection.csv").open() as f:
        selected = {(int(r["split"]),r["law"],policy):int(r[policy+"_main"])
                    for r in csv.DictReader(f) if r["stage"]=="short" for policy in POLICIES}
    assert len(selected) == 240
    panels = {"A":"primary","B":"repeat"}
    arms = ["PIS","LEX","RLS"]
    fields = ["Je","V","z","roll","pitch","yaw","static","D","X","peak"]
    counts = ["decisions","exterior","impossible","bound","failed"]
    blocks = {}

    def archive(b):
        sub = f"heldout/short/b{b}"
        meta = json.loads(checked(sub+".json").read_bytes())
        assert meta["launch"]["stage"] == "short" and meta["launch"]["block"] == b
        for ext in (".json.gz",".npz"):
            key = f"short/b{b}"+ext
            assert meta["launch"]["locks"][key] == hashes["locks/"+key]
        assert meta["ledger"] == hashes[sub+".npz"]
        assert meta["columns"] == counts and meta["metrics"] == fields
        assert meta["batch_order"] == list(panels.values()) and meta["arms"] == arms
        expected = itertools.product(range(4*b-3,4*b+1),DIMS,POLICIES,SEEDS)
        pos = {}
        for j,(key,label) in enumerate(zip(expected,meta["labels"],strict=True)):
            assert tuple(label[:4]) == key and label[4] == (selected[key[:3]] == key[3])
            if label[4]:
                pos[key] = j
        assert len(pos) == 48
        stops = {(r["split"],r["law"],r["policy"],r["start"],r["batch"],r["id"],r["arm"]): r
                 for r in meta["stops"] if r["selected"]}
        with np.load(checked(sub+".npz")) as z:
            m,n = z["metrics"],z["counts"]
        assert m.shape == (len(fields),192,144,3) and n.shape == (len(counts),192,144,3)
        return pos,stops,m,n

    path = directory/"attempts.csv.gz"
    splits,seen = set(),set()
    failed = decisions = 0
    with gzip.open(path,"rt") as f:
        for r in csv.DictReader(f):
            split = int(r["split"])
            assert 1 <= split <= 20
            splits.add(split)
            if r["arm"] != "baseline" or int(r["delay"]) != 0:
                continue
            b = 1+(split-1)//4
            if b not in blocks:
                blocks[b] = archive(b)
            pos,stops,m,n = blocks[b]
            design = split,r["law"],r["policy"],int(r["seed"])
            panel,case,allocator = panels[r["panel"]],int(r["case"]),r["allocator"]
            assert 0 <= case < 96 and int(r["id"]) == tests[panel][case]
            key = (*design,panel,int(r["id"]),allocator)
            assert key not in seen and design in pos, key
            seen.add(key)
            i = case + (96 if panel=="repeat" else 0)
            j,a = pos[design],arms.index(allocator)
            ref = [int(v) for v in n[:,i,j,a]]
            assert [int(r[k]) for k in counts[:-1]+["fail"]] == ref, (key,"counts")
            ticks,exterior,_,bound,fail = ref
            assert fail == int(key in stops), (key,"stop")
            assert r["guard"] == (stops[key]["guard"] if fail else ""), (key,"guard")
            assert float(r["end_s"]) == (stops[key]["end_s"] if fail else 5999*.002), (key,"end_s")
            target = [*m[:,i,j,a],bound/6000,exterior/6000]
            if fail:
                target[-2:] = [np.nan,np.nan]
            for field,value in zip(fields+["S","outside"],target,strict=True):
                obtained = float(r[field])
                assert (np.isnan(obtained) and np.isnan(value)) if fail else (
                    np.isfinite(value) and obtained == value), (key,field,obtained,value)
            decisions += ticks
            failed += fail
    assert splits and len(seen) == len(splits)*12*192*3, (splits,len(seen))
    return dict(splits=sorted(splits),arm="baseline",delay_ticks=0,attempts=len(seen),
                stops=failed,decisions=decisions,metrics_per_attempt=len(fields)+2,
                attempts_sha256=sha(path.read_bytes()),c5_sha256sums=INDEX,c5_sha256=sources)


if __name__ == "__main__":
    rows = load()
    print(json.dumps(dict(c5_sha256sums=INDEX, numpy=np.__version__, splits=20,
        seeds=SEEDS, laws=DIMS, policies=POLICIES, starts=len(rows),
        design_hash_matches=len(rows), loss_hash_matches=len(rows), validation_hash_matches=len(rows),
        proposals=sum(len(r["losses"]) for r in rows.values()),
        selections_verified=sum(r["winner"] for r in rows.values()),
        method="CMA replay using archived training losses, checked against original NPY hashes and development ledgers. No simulator calls."),indent=2))
