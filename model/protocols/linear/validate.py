"""Evaluate and choose prespecified offers on validation data only."""
from time import perf_counter, process_time
import fit as f
import fixture as fx
from study import HERE, np, put, read, sha

VERSION = sha(HERE / "validate.py")
CAPS = (1., .975, 1.05)
PORTFOLIOS = {"DF": ("D", "F"), "DPAF": ("D", "P", "A", "F"), "GG": ("G0", "G2")}


def checked_fit(root, i, arm, stage):
    r = f.receipt(root, i, arm, stage)
    dest = f.directory(root, i, arm, stage)
    assert all(sha(dest / k) == h for k, h in r["hashes"].items())
    assert r["n"] == f.BUDGET[stage] - (f.BUDGET[stage-1] if stage else 0)
    assert r["best"]["J"] <= r["previous"]
    return r


def location(root, i, arm, stage):
    return root / "validation" / str(stage) / f"{i:02}_{arm}.json"


def load(root, i, arm, stage):
    data = read(location(root, i, arm, stage))
    assert data["code"] == VERSION
    assert data["fit"] == sha(f.directory(root, i, arm, stage) / "receipt.json")
    return data


def evaluate(root, i, arm, stage):
    path = location(root, i, arm, stage)
    if path.exists():
        return load(root, i, arm, stage)["wall"]
    r = checked_fit(root, i, arm, stage)
    cases = fx.inputs(f.SETTINGS["ids"]["V"+str(i)])
    cpu, wall = process_time(), perf_counter()
    data, failures = [], []
    for j, offer in enumerate(r["offers"]):
        g = f.decode(arm, np.array(offer["x"]))
        assert f.fingerprint(g) == offer["key"]
        reduced = [fx.reduced_radius(g, d) for d in (0,4)]
        np.testing.assert_allclose(reduced, offer["rho"], rtol=0, atol=1e-9)
        assert max(reduced) < 1
        rows = []
        for case, sc in cases.items():
            log, info = fx.trajectory(g, sc)
            scores = fx.score_trace(log, info)
            if scores is None:
                failures.append(dict(slot=j, case=case, end_s=float(info[1])))
            rows.append(None if scores is None else scores.tolist())
        valid = all(row is not None for row in rows)
        avg = dict(zip(fx.VARS, np.mean(rows, axis=0).tolist())) if valid else {}
        assert valid or stage or j > 0, "Failed validation anchor"
        data.append(dict(i=i, arm=arm, stage=stage, slot=j, key=offer["key"],
                         active=len(offer["active"].split()), valid=valid, avg=avg,
                         reduced=reduced, rows=rows))
    result = dict(offers=data, failures=failures, code=VERSION, cpu=process_time()-cpu,
                  wall=perf_counter()-wall, fit=sha(f.directory(root,i,arm,stage)/"receipt.json"))
    put(path, result)
    return result["wall"]


def chain(i, name, stage):
    arms = PORTFOLIOS.get(name, (name,))
    yield (i, f.parent(arms[0]), 0)
    for h in range(1, stage+1):
        for arm in arms:
            yield (i, arm, h)


def choose(candidates, cap):
    assert candidates[0]["valid"] and candidates[0]["stage"] == 0 and candidates[0]["slot"] == 0
    threshold = candidates[0]["avg"]["TV"] * cap
    eligible = [v for v in candidates if v["valid"] and v["avg"]["TV"] <= threshold]
    if not eligible:
        assert cap < 1
        return None
    return min(eligible, key=lambda v: (v["avg"]["Je"], v["avg"]["TV"], v["active"]))


def selected(root, i, name, stage, cap=1.):
    offers = [o for args in chain(i, name, stage) for o in load(root, *args)["offers"]]
    return choose(offers, cap)


