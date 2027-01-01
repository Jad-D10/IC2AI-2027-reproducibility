"""Train unmodified V4 CMA-ES on a law exposed by a Campaign 8 adapter."""
import os
import json
import shutil
import time
from types import FunctionType
import numpy as np
from locked import SEEDS, CONFIG, require, new
from metrics import training, reduce_trace


def conditions(t, plan, phase):
    return [(t.scenario("random", k), d) for k in plan[phase] for d in CONFIG["delay_ticks"]]


def validation(t, run, law, gains, cases):
    records = [reduce_trace(t, sc, run(sc, law, gains, d), d) for sc, d in cases]
    return [None if r["stop"] else [r[m] for m in ("Je","V","X")] for r in records], records


def fit_stage(t, adapter, out, plan, law, stage, selected):
    """One (split, law, stage) per process at a time. Return the three starts."""
    split = plan["split"]
    tic = time.process_time()
    work = out / f"{split:02d}" / law / stage
    work.mkdir(parents=True)
    (work/"initial").mkdir()
    (work/"results").mkdir()
    shutil.copyfile(selected, work/"results/selected.txt")
    if stage == "final":
        for seed in SEEDS["first"]:
            name = f"{law}_{seed}.json"
            shutil.copyfile(work.parent/"first/initial"/name, work/"initial"/name)
    center = np.asarray(adapter.base(law), float)
    require(center.ndim == 1 and np.isfinite(center).all() and min(center)>0, "tuning center")
    require(law not in t.base, "reserved V4 name")
    train = [t.scenario("random", k) for k in plan["train"]]
    valid = conditions(t, plan, "validation")
    # Keep t.run available to adapters. Local copies use V4's unchanged code objects.
    globals_ = dict(t.tune.__globals__, base={**t.base, law:center}, training=lambda: train)
    raw_decode = FunctionType(t.decode.__code__, globals_, t.decode.__name__, t.decode.__defaults__)
    optimize = FunctionType(t.tune.__code__, globals_, t.tune.__name__, t.tune.__defaults__)
    wd = os.getcwd()
    n = CONFIG["calls_per_start"][stage]
    endpoints = []
    try:
        os.chdir(work)
        for seed in SEEDS[stage]:
            designs, history, failures = [], [], []

            def decode(name, x):
                require(name == law, "wrong law")
                designs.append(x.copy())
                return raw_decode(name, x)

            def evaluate(sc, c, al, exact, delay, g, gamma):
                k = len(history)
                require(c == law and al == "RLS" and exact == 1 and gamma == .01
                        and sc is train[(k//2)%2] and delay == (k%2)*4, "training contract")
                trace = adapter.run(sc, c, g, delay)
                score = training(t, sc, trace, delay)
                if score["fail"]:
                    r = reduce_trace(t, sc, trace, delay)
                    failures.append(dict(call=k, **r))
                history.append([float(score["loss"]), float(score["end_s"]), int(score["fail"])])
                # Preserve the C5 wrapper's exact loss arithmetic and avoid charging V twice.
                return dict(fail=score["fail"], end_s=score["end_s"], Je=score["loss"], tv=0.)

            globals_.update(run=evaluate, decode=decode)
            optimize((law, seed, n))
            record = work / ("results" if stage == "final" else "initial") / f"{law}_{seed}.json"
            result = json.loads(record.read_text())
            require(len(designs) == n and len(history) == n*4, "invalid or missing proposal")
            x, attempts = np.array(designs), np.array(history).reshape(n, 4, 3)
            loss = sum(.25*attempts[:,j,0] for j in range(4))
            at = int(np.argmin(loss))
            require(np.isfinite(loss).all() and abs(x).max() <= 1 and
                    result["history"] == np.minimum.accumulate(loss).tolist()
                    and result["x"] == designs[at].tolist(), "optimizer mismatch")
            if stage == "first":
                with np.load(work.parent / "short" / f"{seed}.npz") as before:
                    require(np.array_equal(before["x"], x[:161]) and
                            np.array_equal(before["attempts"], attempts[:161]), "short prefix differs")
            if stage == "final":
                require(designs[0].tolist() == t.first(law)["x"], "restart parent mismatch")
            else:
                require(not designs[0].any(), "initial point mismatch")
            np.savez_compressed(work/f"{seed}.npz", x=x, attempts=attempts)
            new(work/f"{seed}-stops.json", failures)
            _, gains, _ = raw_decode(law, x[at])
            val, rows = validation(t, adapter.run, law, gains, valid)
            new(work/f"{seed}-validation.json", rows)
            endpoints.append(dict(law=law, split=split, seed=seed, gains=gains.tolist(),
                                  training=result["best"], validation=val, train_stops=len(failures)))
    finally:
        os.chdir(wd)
    new(work / "endpoints.json", dict(center=center.tolist(), starts=endpoints,
                                     cpu_s=time.process_time()-tic))
    return endpoints
