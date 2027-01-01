"""Synthetic tests only. Run python -B analysis_test.py."""
from collections import defaultdict
import numpy as np

from analysis import (FIELDS, J, V, X, N, Pair, PROCEDURES, FACTORIAL, analyze_group,
                      coverage, original, weights, interval, PAIRS, PANELS, RULES)
import selection


def fixture():
    # Every row is synthetic. The artificial ratios need not come from a plant.
    rng = np.random.default_rng(27300)
    y = rng.uniform(.4,1.5,size=(20,N,len(FIELDS)))
    x = y*rng.uniform(.7,1.2,size=y.shape)
    x[:,0] = np.nan
    y[:,1] = np.nan
    x[:,2] = y[:,2] = np.nan
    x[6,3:] = np.nan
    y[6,0] = np.nan
    x[6,1] = 1.
    x[6,9] = 1.   # A single jointly completed case can disappear in a bootstrap draw.
    eligible = np.arange(20)%3==0
    return Pair(x,y,eligible)


def c8_parity():
    pair = fixture()
    idx = pair.eligible
    summaries = list(original.summaries(pair.a[idx],pair.b[idx],np.flatnonzero(idx),"T1"))
    estimates = pair.estimate(idx,pair.paired,weights(20,0),weights(N,1))
    counts = pair.counts(idx,pair.paired)
    for row in summaries:
        metric = row["metric"]
        z,s,n = estimates[metric]
        for k,v in interval(z,n).items():
            np.testing.assert_allclose(v,row[k],rtol=1e-12,atol=1e-12,equal_nan=True)
        for name,arr in counts.items():
            if name in row:
                assert row[name]==arr.sum()
        assert np.isnan(s[~idx]).all()
    assert summaries[3]["undefined"]>0
    print("C8 parity for 23 estimates, intervals, stop and activity counts")


def groups(unsupported):
    wf = weights(20,0)[:120]
    wc = weights(N,1)[:120]
    rows,halves = defaultdict(list),defaultdict(dict)
    for panel in PANELS:
        pairs = {}
        for p,ratio in zip(PROCEDURES,(.9,.7,.8,.4)):
            # TE and TT share eligibility. One split loses all common completions.
            eligible = np.arange(20)<(19 if p[0]=="E" else 16)
            if unsupported:
                eligible[:] = False
            a = np.ones((20,N,len(FIELDS)))
            b = a.copy()
            a[...,J] = ratio
            a[:,48:,V] = 2.
            a[:,47,X] = 1.05
            if p=="TT":
                a[0] = np.nan
                a[2,0] = np.nan
            if p=="TE":
                b[3,1] = np.nan
            if p=="EE":
                a[3,1,J] = 100.   # Unshared completion must not enter common results.
            if panel=="T2":
                a[5,0,X] = 2.
            pairs[p] = Pair(a,b,eligible)
        key = dict(family="ABS",first="ABS-M",base="ABS-S",rule="joint",panel=panel)
        analyze_group(rows,halves,key,pairs,wf,wc)
    coverage(rows,halves)
    def one(table,**kwargs):
        found = [r for r in rows[table] if all(r[k]==v for k,v in kwargs.items())]
        assert len(found)==1
        return found[0]
    if unsupported:
        for r in rows["paired"]+rows["changes"]:
            assert r["splits"]==r["fits"]==r["attempts"]==0
            assert np.isnan(r["point"]) and r["undefined"]==119
        assert all(r["historical_first"] is None for r in rows["coverage"])
        print("Unsupported choices preserved with empty counts and undefined intervals")
        return
    ee = one("paired",scope="common",panel="T1",procedure="EE",metric="Jt")
    assert (ee["splits"],ee["fits"],ee["paired"],ee["scored"])==(16,15,16*96,15*96-2)
    assert np.isclose(ee["point"],-10.)
    assert np.isclose(ee["first_paired_mean"],.9)
    assert one("paired",scope="own",panel="T1",procedure="EE",metric="Jt")["point"]>-10.
    inter = one("changes",scope="common",change=FACTORIAL,panel="T1",metric="Jt")
    np.testing.assert_allclose([inter[k] for k in ("point","lo","hi")],[-20.]*3,atol=1e-10)
    raw = one("changes",scope="overlap",change="TT-EE",panel="T1",metric="Jt")
    assert raw["scored"]==15*96-1 and raw["point"] < -50.
    c = one("coverage",scope="own",procedure="EE")
    assert (c["half_T1"],c["half_T2"],c["half_both"])==(19,18,18)
    assert one("paired",scope="common",procedure="TT",panel="T1",metric="stop_difference_pp")["fits"]==16
    print("Paired changes, shared completions, activity coverage and distinct split masks passed")


if __name__=="__main__":
    assert (PAIRS,PROCEDURES,RULES)==(selection.PAIRS,selection.PROCEDURES,selection.RULES)
    c8_parity()
    groups(False)
    groups(True)
