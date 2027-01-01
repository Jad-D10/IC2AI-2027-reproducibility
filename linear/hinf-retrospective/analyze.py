"""Frozen summaries. No simulations. Indices follow the original roster order."""
from pathlib import Path
import csv
import hashlib
import json
import os
import sys

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

ARMS = ("H", "CD", "CF")
PANELS = ("N1", "N2")
METRICS = ("Je", "Jt", "z", "roll", "pitch", "yaw", "V", "X", "outside", "bounds", "peak", "J")
TIME = ("outside", "bounds")
N = 12 * 96


def save(file, rows):
    with file.open("x", newline="") as out:
        wr = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def read(file, gains):
    data = np.full((2, 3, len(METRICS), 12, 96), np.nan)
    stopped = np.zeros((2, 3, 12, 96), dtype=bool)
    with file.open() as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 6*N
    for i, r in enumerate(rows):
        b, a, s, j = (PANELS.index(r["panel"]), ARMS.index(r["arm"]),
                      int(r["split"]), int(r["index"]))
        assert (b, j, s, a) == tuple(int(k) for k in np.unravel_index(i, (2,96,12,3)))
        assert r["sha256"] == gains[f"split{s:02}_{ARMS[a]}.csv"]["sha256"]
        assert r["allocator"] == "RLS" and 0 <= float(r["end_s"]) <= 11.99800001
        if r["status"] == "stop":
            assert r["reason"] and all(not r[k] for k in METRICS)
            stopped[b,a,s,j] = True
            continue
        assert r["status"] == "complete" and not r["reason"] and abs(float(r["end_s"])-11.998)<1e-12
        v = [float(r[k]) for k in METRICS]
        assert np.isfinite(v).all() and min(v) >= 0
        e = np.array(v[2:6])
        np.testing.assert_allclose([v[0], v[1], v[-1]],
            [(e/[.41,.023,.026,.021]).mean(), (e/np.sqrt(12)/[.10,.02,.02,.03]).mean(),
             v[0]+v[6]/5000], rtol=1e-12, atol=0)
        data[b,a,:,s,j] = v
    return data, stopped


def avg(x):
    return float(np.nanmean(x)) if np.isfinite(x).any() else None


def analyze(source, ledger, manifest, out):
    sys.path.insert(0, str(source/"ic2ai/campaign5/mimo"))
    import results, study
    assert Path(results.__file__).resolve().parent == source/"ic2ai/campaign5/mimo"
    assert study.HERE == source/"ic2ai/campaign5/mimo"
    data, stopped = read(ledger, json.loads(manifest.read_text())["gains"])
    out.mkdir(exist_ok=False)
    levels, contrasts, counts, support, split_rows, design = [], [], [], [], [], []
    for b, panel in enumerate(PANELS):
        weights = study.draws(study.rng(526203, b+1), (12,96), 5000)
        design.append(dict(panel=panel, seed=f"526203,{b+1}",
                           weight_sha256=hashlib.sha256(b"".join(w.astype("<f8").tobytes()
                                                               for w in weights)).hexdigest()))
        def estimate(x):
            both, _ = results.boot(x, weights)
            lo, hi = (np.percentile(both, [2.5,97.5]) if len(both) else [None,None])
            return dict(mean=avg(x), lo=lo, hi=hi, draws=len(both))
        for a, arm in enumerate(ARMS):
            st = stopped[b,a]
            for k, metric in enumerate(METRICS):
                levels.append(dict(panel=panel, arm=arm, metric=metric, attempts=N,
                                   stops=int(st.sum()), complete=int((~st).sum()),
                                   **estimate(data[b,a,k])))
        for a, ref in enumerate(ARMS[1:], 1):
            key = dict(panel=panel, reference=ref)
            hs, rs = stopped[b,0], stopped[b,a]
            joint = ~(hs | rs)
            pair_n = int(joint.sum())
            counts.append(dict(**key, attempts=N, joint=pair_n, H_only_stop=int((hs&~rs).sum()),
                               ref_only_stop=int((rs&~hs).sum()), both_stop=int((hs&rs).sum()),
                               **estimate(100*(hs.astype(float)-rs))))
            band = {}
            changes = {}
            for k, metric in enumerate(METRICS):
                h, r = data[b,0,k], data[b,a,k]
                pct = metric not in TIME
                ok = joint & (r>0) if pct else joint
                d = np.full((12,96), np.nan)
                d[ok] = 100*(h[ok]/r[ok]-1) if pct else h[ok]-r[ok]
                changes[metric] = d
                if metric in ("V","X"):
                    band[metric] = ok & (h >= r/1.05) & (h <= 1.05*r)
                contrasts.append(dict(**key, metric=metric, unit="%" if pct else "pp",
                    attempts=N, joint=pair_n, defined=int(ok.sum()), zero_ref=int((joint&~ok).sum()),
                    H_mean=avg(h[joint]), ref_mean=avg(r[joint]),
                    lower=int((h[joint] < r[joint]).sum()), equal=int((h[joint] == r[joint]).sum()),
                    higher=int((h[joint] > r[joint]).sum()), **estimate(d)))
            band["both"] = band["V"] & band["X"]
            for name, hit in band.items():
                support.append(dict(**key, activity=name, attempts=N, joint=pair_n,
                                    within=int(hit.sum()), **estimate(np.where(joint, 100.*hit, np.nan))))
            for s in range(12):
                split_rows.append(dict(**key, split=s, attempts=96, joint=int(joint[s].sum()),
                    H_stop=int(hs[s].sum()), ref_stop=int(rs[s].sum()), both_stop=int((hs[s]&rs[s]).sum()),
                    **{f"within_{k}":int(v[s].sum()) for k,v in band.items()},
                    **{k:avg(v[s]) for k,v in changes.items()}))
    for name, rows in (("arms",levels),("pairs",contrasts),("stops",counts),
                       ("support",support),("splits",split_rows),("draws",design)):
        save(out/(name+".csv"), rows)


if __name__ == "__main__":
    if len(sys.argv) != 5 or not __debug__:
        raise SystemExit("python -B analyze.py HANDOFF ATTEMPTS.csv FREEZE.json NEW_SUMMARY_DIR")
    analyze(*(Path(arg).resolve() for arg in sys.argv[1:]))
