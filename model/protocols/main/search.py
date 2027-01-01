"""Preserve the original search and development validation per start."""
import os
import time
from functools import lru_cache
from study import (COUNTS, LAWS, OUT, POLICIES, ROSTER, SPLITS, TRAIN, digest,
                   hash_array, measure, np, observe, read, save, stop_info)

@lru_cache(maxsize=50)
def scenario(k):
    assert k in development and t.valid(k)
    return t.scenario("random", k)


def folders(stage, i, law, p, seed):
    base = OUT / "runs" / ("tiny" if stage=="short" else "long") / f"{i:02d}" / law / p
    return base, base / str(seed)


def validate(ids, law_c, g, arm, mode, stops):
    tick = time.process_time()
    rows = []
    for k in ids:
        for delay in (0,4):
            o, guard, (residual,n,ext), _ = observe(t, scenario(k), arm, delay, law_c, g)
            if guard:
                stops.append(dict(phase=mode, id=k, delay=delay, arm=arm, **guard))
            rows.append([o[f] for f in ("loss","Je","V","X","fail")] + [residual])
    a = np.array(rows)
    assert a.shape == (16,6) and np.isfinite(a[:,0]).all()
    return a, time.process_time()-tick


def fit(job):
    stage, i, law, policy, seed = job
    n = COUNTS[stage]
    base, d = folders(*job)
    receipt = d / "receipt.json"
    if receipt.exists():
        r = read(receipt)
        assert r["code"] == code
        for name, h in r["hashes"].items():
            assert digest(d/name) == h
        return r, True
    (base / "initial").mkdir(parents=True, exist_ok=True)
    (base / "results").mkdir(exist_ok=True)
    d.mkdir(exist_ok=True)
    os.chdir(base)
    plan = ROSTER["fits"][i-1]
    assert plan["split"] == i
    ids = plan["train"]
    train = [scenario(k) for k in ids]
    by_id = {id(sc):j for j,sc in enumerate(train)}
    records = np.full((n,4,len(TRAIN)), np.nan)
    designs, stops = [], []
    tic = time.process_time()

    def decode(name, x):
        assert name == law
        designs.append(x.copy())
        return raw_decode(name, x)

    def evaluate(sc, c, al, exact, delay, g, gamma):
        assert al=="RLS" and gamma==.01 and exact==1 and delay in (0,4)
        pos = by_id[id(sc)]
        a = len(designs)-1
        b = 2*pos + delay//4
        assert np.isnan(records[a,b,0])
        L, info = raw_run(sc, c, policy, g=g, exact=exact, delay=delay, gamma=gamma, trace=True)
        o = measure.score(t, sc, L, info, "base", delay)
        records[a,b] = [o[h] for h in TRAIN]
        if o["fail"]:
            stops.append(dict(phase="train", evaluation=a+1, id=ids[pos], delay=delay,
                              arm=policy, **stop_info(o, L, info)))
        # V4 charges a stopped condition itself. Count the activity term exactly once.
        return dict(fail=o["fail"], end_s=o["end_s"], Je=o["loss"], tv=0.)

    try:
        t.run, t.decode, t.training = evaluate, decode, lambda: train
        t.tune((law, seed, n))
    finally:
        t.run, t.decode, t.training = raw_run, raw_decode, raw_training
    cpu_train = time.process_time()-tic
    log = base / ("results" if stage=="final" else "initial") / f"{law}_{seed}.json"
    z = read(log)
    z.update(allocator=policy, gamma=.01 if policy=="RLS" else 0.)
    save(log, z)
    designs = np.array(designs)
    if stage=="final":
        parent = t.first(law)
        assert parent["allocator"] == policy and designs[0].tolist() == parent["x"]
    else:
        assert np.all(designs[0] == 0)
    assert len(designs) == len(z["history"]) == n and np.max(abs(designs)) <= 1
    valid = np.isfinite(records[:,:,0])
    assert np.array_equal(valid.any(1), valid.all(1))
    loss = np.zeros(n)
    for j in range(4):
        loss += .25*records[:,j,0]
    loss[~valid.any(1)] = 100.
    at = int(np.argmin(loss))
    assert np.minimum.accumulate(loss).tolist() == z["history"]
    assert z["x"] == designs[at].tolist() and z["best"] == loss[at]
    assert int(np.nansum(records[:,:,1])) == len(stops)
    if stage=="first":
        _, prior = folders("short", i, law, policy, seed)
        for key, data in (("designs",designs), ("records",records), ("loss",loss)):
            assert np.array_equal(np.load(prior/(key+".npy")), data[:161], equal_nan=True)
    for key, data in (("designs", designs), ("records",records), ("loss",loss)):
        np.save(d/(key+".npy"), data)
    c, g, _ = raw_decode(law, designs[at])
    validation, clocks = {}, {}
    modes = [("main", plan["validation"], policy), ("rotated", ROSTER["fits"][i%SPLITS]["validation"], policy)]
    if policy=="PIS":
        modes.append(("cross", plan["validation"], "RLS"))
    for mode, val_ids, arm in modes:
        validation[mode], clocks[mode] = validate(val_ids, c, g, arm, mode, stops)
    np.save(d/"validation.npy", np.stack(list(validation.values())))
    h = np.array(z["history"])
    changes = np.flatnonzero(np.r_[True, np.diff(h)<0])
    r = dict(stage=stage, split=i, law=law, policy=policy, seed=seed, n=n,
             attempts=int(valid.sum()), invalid=(np.flatnonzero(~valid.any(1))+1).tolist(),
             parent=parent["seed"] if stage=="final" else None, incumbent=z["start"],
             training=z["best"], best_at=at+1, x=z["x"], gain_hash=hash_array(g),
             train_cpu=cpu_train, validation_cpu=clocks, code=code,
             validation={k:float(a[:,0].mean()) for k,a in validation.items()},
             history=[[int(j)+1,h[j]] for j in changes], stops=stops,
             hashes={s:digest(d/s) for s in ("designs.npy","records.npy","loss.npy","validation.npy")})
    save(receipt,r)
    return r, False


def choose(starts):
    """Lock main, perturbed-validation, training-only and activity-supported diagnostics."""
    picked, paired = [], []
    for law in LAWS:
        pool = {}
        for p in POLICIES:
            rows = [r for r in starts if (r["law"],r["policy"]) == (law,p)]
            assert len(rows)==3
            pool[p] = rows
            def argmin(k):
                return min(rows, key=lambda r:(r["training"] if k=="training" else r["validation"][k],
                                               r["seed"]))["seed"]
            picked.append(dict(law=law, policy=p, **{k:argmin(k) for k in ("main","rotated","training")}))
        options = []
        for a in pool["PIS"]:
            for b in pool["RLS"]:
                x, y = a["fixed_r"], b["fixed_r"]
                if np.any(x[:,4]+y[:,4]):
                    continue
                v, u = np.median(100*(y[:,2:4]/x[:,2:4]-1), axis=0)
                if abs(v)<=5 and abs(u)<=5:
                    options.append((a["validation"]["cross"]+b["validation"]["main"],
                                    a["seed"],b["seed"],float(v),float(u)))
        paired.append(dict(law=law, feasible=len(options), choice=min(options) if options else None))
    return dict(split=starts[0]["split"], selected=picked, fixed_R=paired)


