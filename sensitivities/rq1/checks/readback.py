"""Post-assessment readback. Run python -B checks/readback.py evidence.

Check the EE tables against C8 and independently reduce the ABS-M/S attempts.
No imports from the fitting, selection, archive, or primary analysis modules.
"""
import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import os
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

C8 = Path(__file__).resolve().parents[1]/"reference"
PANELS = ("T1","T2")
RULES = ("free","joint")
PROCEDURES = ("EE","ET","TE","TT")
PRIMARY = ("ABS-M","ABS-S")
PAIRS = (PRIMARY, ("ABS-M","ABS-K"), ("ABS-K","ABS-S"), ("SMC-M","SMC-S"),
         ("SMC-M","SMC-K-"), ("SMC-M","SMC-K+"), ("SMC-K-","SMC-S"),
         ("SMC-K+","SMC-S"), ("SMC-K+","SMC-K-"))
METRICS = ("Jt","Je","z","roll","pitch","yaw","V","X")
C8_FIELDS = (*METRICS,"S","lower","upper","outside","static","D","peak","speed_rms",
             "thrust_rms","Mx_rms","My_rms","Mz_rms","stop_difference_pp",
             "joint_all_pct","joint_paired_pct")
C8_COUNTS = ("splits","fits","undefined","attempts","paired","hits","first_stop",
             "base_stop","both_stop","first_wins","base_wins","ties",
             "first_completion_wins","base_completion_wins")
LABELS = {"ABS-K":"ABS-R","SMC-K-":"SMC-R","SMC-K+":"SMC-Rc"}
N,CASES,DRAWS = 20,96,5000


def number(value):
    return float(value) if value not in ("",None) else math.nan


def check(row, expected):
    """Exact integer counts and missingness. Return largest absolute numeric gap."""
    worst = 0.
    for key,val in expected.items():
        if isinstance(val,(int,np.integer)):
            assert int(row[key]) == val, (key,row[key],val,row)
        else:
            got = number(row[key])
            if math.isnan(val):
                assert math.isnan(got), (key,got,row)
            else:
                assert math.isfinite(val) and math.isclose(got,val,rel_tol=1e-12,abs_tol=1e-11), (
                    key,got,val,row)
                worst = max(worst,abs(got-val))
    return float(worst)


def table(path, fields, keep):
    rows = {}
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            if keep(r):
                key = tuple(r[k] for k in fields)
                assert key not in rows, key
                rows[key] = r
    return rows


def c8_tables():
    """Read only the two checksummed original summaries required for EE parity."""
    hashes = {
        "support.csv":"66ab67c9be84738cbe5560755afa982feb804a22ae84b6a8228f7b70e9098d31",
        "paired.csv":"6b42c46150ccefff4ab244d59c451cfc7e9a81d852b4a23498baf1eb4e9cbf98"}
    for file in ("support","paired"):
        name = file+".csv"
        content = (C8/name).read_bytes()
        assert hashlib.sha256(content).hexdigest()==hashes[name]
        rows = {}
        for r in csv.DictReader(io.StringIO(content.decode())):
            if r["stage"]!="short":
                continue
            label = tuple(r["family"]+"-"+r[k] for k in ("first","base"))
            key = (*label,r["rule"],r["panel"],r.get("metric"))
            assert key not in rows
            rows[key] = r
        yield rows


def ee_parity(paired):
    support,ref = c8_tables()
    groups = empty = rows = 0
    worst = 0.
    for (a,b),rule,panel in itertools.product(PAIRS,RULES,PANELS):
        key = LABELS.get(a,a),LABELS.get(b,b),rule,panel
        n = int(support[(*key,None)]["splits"])
        groups += 1
        empty += int(n==0)
        for metric in C8_FIELDS:
            row = paired[a,b,rule,panel,"EE","own",metric]
            assert int(row["splits"])==n and int(row["attempts"])==n*CASES
            assert int(row["scored"])==int(row["paired"]) and int(row["scored_hits"])==int(row["hits"])
            old = ref.get((*key,metric))
            if not n:
                # C8 emits support but no estimates in this case.
                assert old is None
                counts = {k:0 for k in C8_COUNTS}
                counts.update(undefined=DRAWS)
                values = dict.fromkeys(("point","lo","hi","first_paired_mean","base_paired_mean"),math.nan)
            else:
                counts = {k:int(old[k]) for k in C8_COUNTS}
                values = {k:number(old[k]) for k in ("point","lo","hi","first_paired_mean","base_paired_mean")}
                rows += 1
            worst = max(worst,check(row,{**counts,**values}))
    return dict(pair_rule_panel_cells=groups,unsupported_cells=empty,archived_rows=rows,
                max_abs_difference=worst)


def primary_inputs(path):
    """Resolve the selected roles by exact keys. Guarded trajectories carry no scores."""
    choices,needed = {},set()
    with (path/"choices.csv").open() as f:
        for row in csv.DictReader(f):
            if (row["first"],row["base"])!=PRIMARY:
                continue
            p,rule,i = row["procedure"],row["rule"],int(row["split"])
            k = p,rule,i
            assert k not in choices
            if row["supported"]=="1":
                ids = tuple((p[0],i,law,int(row[name])) for law,name in
                            zip(PRIMARY,("first_seed","base_seed")))
                assert all(t[-1] in (17,34,51) for t in ids)
                needed.update(ids)
                choices[k] = ids
            else:
                assert row["supported"]=="0" and rule=="joint" and not row["first_seed"] and not row["base_seed"]
                choices[k] = None
    assert choices.keys()==set(itertools.product(PROCEDURES,RULES,range(1,N+1)))
    data = {k:np.full((2,CASES,len(METRICS)),np.nan) for k in needed}
    seen = set()
    with gzip.open(path/"attempts.csv.gz","rt") as f:
        for r in csv.DictReader(f):
            k = (r["training"],int(r["split"]),r["law"],int(r["seed"]))
            if k not in needed:
                continue
            j,c = PANELS.index(r["panel"]),int(r["case"])
            assert 0<=c<CASES and (k,j,c) not in seen
            seen.add((k,j,c))
            vals = np.array([number(r[m]) for m in METRICS])
            if r["stop"]:
                assert np.isnan(vals).all()
            else:
                assert np.isfinite(vals).all() and np.min(vals)>0
                assert math.isclose(vals[0],np.mean(vals[2:6]/[.10,.02,.02,.03])/math.sqrt(12),rel_tol=1e-12)
                assert math.isclose(vals[1],np.mean(vals[2:6]/[.41,.023,.026,.021]),rel_tol=1e-12)
            data[k][j,c] = vals
    assert len(seen)==len(needed)*2*CASES
    return choices,data


def assemble(choices,data,panel,rule,proc):
    ids = [choices[proc,rule,i] for i in range(1,N+1)]
    u = np.full((N,CASES,len(METRICS)),np.nan)
    v = u.copy()
    for i,pair in enumerate(ids):
        if pair:
            u[i],v[i] = (data[key][panel] for key in pair)
    return np.array([x is not None for x in ids]),u,v


def sample_counts(n,stream):
    """Row 0 is observed. The other rows are multiplicities for complete crossed draws."""
    rs = np.random.Generator(np.random.PCG64(np.random.SeedSequence(820261228,spawn_key=(stream,))))
    positions = rs.integers(n,size=(DRAWS,n))
    weights = np.zeros((DRAWS+1,n))
    weights[0] = 1
    np.add.at(weights[1:],(np.arange(DRAWS)[:,None],positions),1)
    assert np.all(weights.sum(axis=1)==n)
    return weights


def estimate(u,v,scored,sw,cw):
    """Paired log ratios reduced split by split for all metrics simultaneously."""
    total = np.zeros((len(sw),len(METRICS)))
    mass = np.zeros(len(sw))
    missing = np.zeros(len(sw),dtype=bool)
    for i in np.flatnonzero(scored.any(axis=1)):
        cases = scored[i]
        logs = np.log(u[i,cases]/v[i,cases])
        assert np.isfinite(logs).all()
        weight = cw[:,cases]
        count = weight.sum(axis=1)
        missing |= (count==0)&(sw[:,i]>0)
        total += (weight @ logs) * (sw[:,i]/np.maximum(count,1))[:,None]
        mass += sw[:,i]
    result = np.full_like(total,np.nan)
    ok = (mass>0)&~missing
    result[ok] = 100*np.expm1(total[ok]/mass[ok,None])
    return result


def interval(draws):
    rows = draws[1:][np.isfinite(draws[1:])]
    lo,hi = (np.quantile(rows,[.025,.975],method="linear") if len(rows) else (math.nan,math.nan))
    return dict(point=draws[0],lo=lo,hi=hi,undefined=len(draws)-1-len(rows))


def sizes(eligible,scored):
    n = int(eligible.sum())
    assert not scored[~eligible].any()
    return dict(planned_splits=N,splits=n,missing_splits=N-n,attempts=n*CASES,
                scored=int(scored.sum()),fits=int(scored.any(axis=1).sum()))


def diagnostics(u,v,eligible,scored):
    live = eligible[:,None]
    first,base = np.isfinite(u[:,:,0]),np.isfinite(v[:,:,0])
    complete = live&first&base
    assert not (scored&~complete).any()
    activity = u[:,:,-2:]/v[:,:,-2:]
    hits = complete & ((activity>=1/1.05)&(activity<=1.05)).all(axis=2)
    return dict(**sizes(eligible,scored),paired=int(complete.sum()),hits=int(hits.sum()),
                scored_hits=int((scored&hits).sum()),first_stop=int((live&~first&base).sum()),
                base_stop=int((live&first&~base).sum()),both_stop=int((live&~first&~base).sum()))


def means(values,scored):
    splits = [values[i,keep].mean(axis=0) for i,keep in enumerate(scored) if keep.any()]
    return np.mean(splits,axis=0) if splits else np.full(len(METRICS),np.nan)


def primary_parity(choices,data,paired,changes):
    sw = sample_counts(N,0)
    worst_pair = worst_change = 0.
    n_pairs = n_changes = 0
    for j,panel in enumerate(PANELS):
        cw = sample_counts(CASES,j+1)
        for rule in RULES:
            arms = {p:assemble(choices,data,j,rule,p) for p in PROCEDURES}
            assert np.array_equal(arms["EE"][0],arms["ET"][0])
            assert np.array_equal(arms["TT"][0],arms["TE"][0])

            def support(group):
                eligible = np.ones(N,bool)
                scored = np.ones((N,CASES),bool)
                for p in group:
                    ok,x,y = arms[p]
                    eligible &= ok
                    scored &= np.isfinite(x[:,:,0]) & np.isfinite(y[:,:,0])
                return eligible,scored

            all_e,all_s = support(PROCEDURES)
            common = {}
            for p,(_,u,v) in arms.items():
                for scope,(eligible,scored) in (("own",support((p,))),("common",(all_e,all_s))):
                    result = estimate(u,v,scored,sw,cw)
                    if scope=="common":
                        common[p] = result
                    counts = diagnostics(u,v,eligible,scored)
                    a,b = means(u,scored),means(v,scored)
                    for k,m in enumerate(METRICS):
                        row = paired[(*PRIMARY,rule,panel,p,scope,m)]
                        assert row["unit"]=="geometric_pct"
                        values = dict(**counts,**interval(result[:,k]),
                                      first_paired_mean=a[k],base_paired_mean=b[k])
                        worst_pair = max(worst_pair,check(row,values))
                        n_pairs += 1

            # TT vs EE overlap requires four completions. The four-procedure
            # common contrast separately requires all eight to share a score.
            overlap = ("TT","EE")
            for scope,(eligible,scored) in (("overlap",support(overlap)),("common",(all_e,all_s))):
                d = [common[p] if scope=="common" else estimate(*arms[p][1:],scored,sw,cw)
                     for p in overlap]
                delta = d[0]-d[1]
                counts = sizes(eligible,scored)
                counts["scored_splits"] = counts["fits"]
                for k,m in enumerate(METRICS):
                    row = changes[(*PRIMARY,rule,panel,"TT-EE",scope,m)]
                    assert (row["unit"],row["left"],row["right"])==("pp","TT","EE")
                    values = dict(**counts,**interval(delta[:,k]))
                    for side,series in zip(("left","right"),d):
                        for name,value in interval(series[:,k]).items():
                            if name!="undefined":
                                values[side+"_"+name] = value
                    worst_change = max(worst_change,check(row,values))
                    n_changes += 1
    return dict(selected_roles=len(data),attempts=len(data)*2*CASES,
                paired_rows=n_pairs,tt_minus_ee_rows=n_changes,
                max_abs_difference_paired=worst_pair,max_abs_difference_change_pp=worst_change)


def main(directory):
    if not __debug__:
        raise RuntimeError("Readback requires assertions")
    common = ("first","base","rule","panel")
    paired = table(directory/"tables/paired.csv",(*common,"procedure","scope","metric"),
                   lambda r:(r["procedure"]=="EE" and r["scope"]=="own") or
                   ((r["first"],r["base"])==PRIMARY and r["metric"] in METRICS))
    changes = table(directory/"tables/changes.csv",(*common,"change","scope","metric"),
                    lambda r:(r["first"],r["base"])==PRIMARY and r["change"]=="TT-EE"
                    and r["metric"] in METRICS)
    historical = ee_parity(paired)
    independent = primary_parity(*primary_inputs(directory),paired,changes)
    print(json.dumps(dict(status="pass",draws=DRAWS,EE_C8=historical,
                          ABS_MS=independent),allow_nan=False,sort_keys=True))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    main(parser.parse_args().directory)
