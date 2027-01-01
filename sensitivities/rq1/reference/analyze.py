"""Paired analysis of a complete, locked ledger. Never simulate controllers."""
import os
for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import csv
from functools import cache
import math
import numpy as np

from .locked import CONFIG, FACTOR, N, require
from .metrics import AXES, RATIOS, LEVELS

FIELDS = RATIOS + LEVELS
J, V, X = [FIELDS.index(k) for k in ("Jt","V","X")]


@cache
def weights(n, stream):
    seed = np.random.SeedSequence(CONFIG["bootstrap_seed"], spawn_key=(stream,))
    rng = np.random.Generator(np.random.PCG64(seed))
    reps = CONFIG["bootstrap_replicates"]
    idx = rng.integers(n, size=(reps, n)) + n*np.arange(reps)[:,None]
    return np.vstack((np.ones(n), np.bincount(idx.ravel(), minlength=n*reps).reshape(reps,n)))


def divide(num, den):
    return np.divide(num, den, out=np.full_like(num, np.nan, dtype=float), where=den > 0)


def crossed(a, wf, wc):
    """Weighted split means. Keep original support when a draw loses a denominator."""
    count = wc @ np.isfinite(a).T
    by_fit = divide(wc @ np.nan_to_num(a).T, count)
    keep = count[0] > 0
    active = wf * keep
    z = divide((active*np.nan_to_num(by_fit)).sum(1), active.sum(1))
    z[((active > 0) & (count == 0)).any(1)] = np.nan
    return z, int(keep.sum())


def interval(z, n):
    draws = z[1:][np.isfinite(z[1:])]
    lo, hi = np.percentile(draws, [2.5,97.5], method="linear") if len(draws) else (np.nan,np.nan)
    return dict(fits=n, point=z[0], lo=lo, hi=hi, undefined=len(z)-1-len(draws))


def pct(z):
    return 100*np.expm1(z)


def count_pairs(a, b):
    pa, pb = np.isfinite(a[...,J]), np.isfinite(b[...,J])
    both = pa & pb
    ratio = divide(a[...,[V,X]], b[...,[V,X]])
    joint = ((ratio >= 1/FACTOR) & (ratio <= FACTOR)).all(axis=-1) & both
    return both, joint, dict(attempts=both.size, paired=int(both.sum()), hits=int(joint.sum()),
        first_stop=int((~pa & pb).sum()), base_stop=int((pa & ~pb).sum()),
        both_stop=int((~pa & ~pb).sum()), first_wins=int((a[...,J]<b[...,J]).sum()),
        base_wins=int((a[...,J]>b[...,J]).sum()), ties=int((both & (a[...,J]==b[...,J])).sum()),
        first_completion_wins=int((pa & ~pb).sum() + (a[...,J]<b[...,J]).sum()),
        base_completion_wins=int((~pa & pb).sum() + (a[...,J]>b[...,J]).sum()))


def summaries(a, b, idx, panel):
    both, joint, counts = count_pairs(a,b)
    wf = weights(20, 0)[:,idx]
    wc = weights(N, 1+CONFIG["panels"].index(panel))
    obs = {"stop_difference_pp":100*(np.isnan(a[...,J]).astype(float)-np.isnan(b[...,J])),
           "joint_all_pct":100.*joint, "joint_paired_pct":np.where(both, 100.*joint, np.nan)}
    for i, name in enumerate(FIELDS):
        y, x = a[...,i], b[...,i]
        if name in RATIOS:
            require(not ((x[both] <= 0) | (y[both] <= 0)).any(), "nonpositive ratio input")
            obs[name] = np.log(y/x)
        else:
            obs[name] = y-x
    for name, data in obs.items():
        z, n = crossed(data, wf, wc)
        stats = interval(pct(z) if name in RATIOS else z, n)
        means = {"first_paired_mean":None, "base_paired_mean":None}
        if name in FIELDS:
            for k, values in zip(means,(a,b)):
                v = values[...,FIELDS.index(name)]
                valid = both.any(1)
                means[k] = divide(np.where(both,v,0).sum(1), both.sum(1))[valid].mean() if valid.any() else None
        yield dict(metric=name, **stats, **counts, **means)


def common_gap(s,r,m,panel):
    """Accounting on the same unrestricted triplet of complete roles."""
    ok = np.isfinite(s+r+m)
    wf, wc = weights(20,0), weights(N, 1+CONFIG["panels"].index(panel))
    components = {}
    for title,a,b in (("S_over_M",s,m),("S_over_retuned",s,r),("retuned_over_M",r,m)):
        z, n = crossed(np.where(ok, np.log(a/b), np.nan), wf, wc)
        components[title] = z
        yield dict(term=title, unit="log", complete=int(ok.sum()), **interval(z, n))
    total, part, residual = components.values()
    require(np.allclose(total, part+residual, equal_nan=True, atol=1e-12), "nonadditive gap")
    ci = interval(total, n)
    supported = (n == 20 and not ci["undefined"] and ci["lo"] > math.log(1.05))
    ratio = divide(100*part, total) if supported else np.full_like(total,np.nan)
    yield dict(term="captured", unit="percent_of_log_gap", complete=int(ok.sum()), **interval(ratio, n))


def check_row(r):
    vals = [r[k] for k in FIELDS]
    if r["stop"]:
        require(all(v is None for v in vals) and 0 <= r["end_s"] <= 5999*CONFIG["step_s"], "stop with score")
    else:
        require(np.isfinite(vals).all() and min(vals) >= 0 and r["checked"] == 6000,
                "incomplete test record")
        e = np.array([r[k] for k in AXES])
        require(np.isclose(r["Je"], np.mean(e/CONFIG["integrated_scales"]), rtol=1e-12, atol=1e-13)
                and np.isclose(r["Jt"], np.mean(e/CONFIG["rms_scales"])/np.sqrt(12),
                               rtol=1e-12, atol=1e-13), "wrong tracking normalization")
    require((r["checked"] == 0 and r["kkt"] is None) or 0 <= r["kkt"] <= 1e-8, "RLS check")



def save(folder, tables):
    folder.mkdir()
    for name, rows in tables.items():
        with (folder/(name+".csv")).open("x",newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            for r in rows:
                writer.writerow({k:None if isinstance(v,float) and not np.isfinite(v) else v
                                 for k,v in r.items()})
