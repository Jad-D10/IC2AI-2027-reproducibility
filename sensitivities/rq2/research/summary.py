"""C5 / C7 paired estimands for the exploratory short-budget stability experiment.

Every table retains planned and achieved support. B = 100*(1-Je_new/Je_base).
Positive V, X and axis changes mean increases. A fit without a selectable gain
has no test attempts. Its missing outcomes are never counted as stops.
"""
import argparse
import multiprocessing as mp
import os
import csv
import ctypes as ct
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import defaultdict

for name in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[name] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
IC = HERE.parents[1] / "ic2ai"
sys.path.insert(0, str(IC/"campaign5/matched"))
from confidence import Crossed, Estimates, middle

METRICS = ("Je", "V", "X", "z", "roll", "pitch", "yaw")
LAWS = ("PID", "LQI-F", "ABS-S", "ABS-M", "SMC-S", "SMC-M")
TRAINS = ("P", "R")
TESTS = ("P", "L", "R")


def kernel():
    # Same integer-multiplicity median as C7. No repository binaries required.
    with tempfile.TemporaryDirectory() as td:
        so = Path(td)/"rank.so"
        subprocess.run(["gcc", "-O3", "-fPIC", "-shared", str(IC/"campaign7/delay/rank.c"),
                        "-o", str(so)], check=True)
        f = ct.CDLL(str(so)).medians
    ptr = np.ctypeslib.ndpointer
    f.argtypes = [ct.c_int]*3 + [ptr(dtype=k, ndim=d, flags="C_CONTIGUOUS")
                                  for k,d in [(np.float64,1),(np.int32,1),(np.int16,2),(np.float64,1)]]
    f.restype = None
    return f


class Draws(Crossed):
    def __init__(self, panel, n, f, draws=5000):
        super().__init__({"A":"primary","B":"repeat"}[panel], n, 96, draws)
        self.medians = f

    def estimate(self, x):
        assert x.shape[:2] == (self.n_fits, self.n_ids)
        flat = x.reshape(self.n_fits, -1)
        width = flat.shape[1]//self.n_ids
        result = np.empty((self.n_fits, self.n_draws+1))
        result[:,0] = middle(flat, axis=1)
        for i, row in enumerate(flat):
            valid = np.flatnonzero(np.isfinite(row))
            idx = valid[np.argsort(row[valid])]
            self.medians(len(idx), self.n_draws, self.n_ids, row[idx].astype(float),
                         (idx//width).astype(np.int32), self.cases, result[i,1:])
        return Estimates(result)

    def rate(self, x, support):
        num = np.where(support, x, 0.).sum(axis=2)
        den = support.sum(axis=2)
        return Estimates(np.column_stack((ratio(num.sum(1), den.sum(1)),
                                          ratio(num@self.cases.T, den@self.cases.T))))


def ratio(a,b):
    return np.divide(a, b, out=np.full(a.shape, np.nan), where=b>0)


def counts(masks, i):
    return {name:int(mask[i].sum()) for name,mask in masks.items()}


def ranks(b):
    # If a central rank is unidentified, a bound may be infinite.
    return tuple(np.median(np.where(np.isfinite(b), b, limit).reshape(len(b),-1), axis=1)
                 for limit in (-np.inf, np.inf))


class Tables:
    def __init__(self, sampler, rows, panel, law):
        self.b, self.rows, self.panel, self.law = sampler, rows, panel, law

    def add(self, table, arm, ms, label, masks, metrics, bounds=None):
        key = dict(panel=self.panel, arm=arm, delay_ms=ms, law=self.law, contrast=label)
        row = dict(**key, **counts(masks, slice(None)))
        split = [dict(**key, split=i+1, **counts(masks,i)) for i in range(self.b.n_fits)]
        for k,z in metrics.items():
            info = self.b.summarize(z)
            self.rows["intervals"].append(dict(**key,metric=k,**info))
            row.update({k:info["point"], k+"_lo":info["crossed_lo"], k+"_hi":info["crossed_hi"],
                        k+"_n":info["fits"], k+"_undef":info["crossed_undefined"]})
            for r,v in zip(split,z.points):
                r[k] = v
        if bounds is not None:
            for k,v in zip(("rank_lower","rank_upper"),bounds):
                row[k] = v.mean()
                for r,u in zip(split,v):
                    r[k] = u
        self.rows[table].append(row)
        self.rows[table+"_splits"].extend(split)
        return row

    def direct(self, arm, ms, label, new, base):
        # Final field marks a test attempt, even if no metrics are available.
        x,y = new[...,0], base[...,0]
        a,b = new[...,7].astype(bool), base[...,7].astype(bool)
        tried = a & b
        ok = tried & np.isfinite(x) & np.isfinite(y)
        u,v = tried & np.isnan(x), tried & np.isnan(y)
        change = 100*(ratio(new[...,:7],base[...,:7])-1)
        change[...,0] *= -1
        overlap = ok & (np.abs(change[...,1:3])<=5).all(-1)
        benefit = change[...,0]
        win,loss = (ok & (x<y)) | (v & ~u), (ok & (x>y)) | (u & ~v)
        masks = dict(planned=np.ones_like(ok), attempts=tried, absent_new=~a, absent_base=~b,
                     absent_both=~a & ~b, joint=ok, new_stop=u, base_stop=v, new_only=u&~v,
                     base_only=v&~u, both_stopped=u&v, wins=ok&(x<y), ties=ok&(x==y),
                     losses=ok&(x>y), net_wins=win, net_losses=loss, net_ties=tried&~(win|loss),
                     VX_5=overlap, B_5=ok&(benefit>=5), B_VX_5=overlap&(benefit>=5),
                     V_X_cap_5=ok&(change[...,1:3]<=5).all(-1))
        assert np.array_equal(ok | u | v,tried)
        metrics = {k:self.b.estimate(change[...,j]) for j,k in enumerate(("B",*METRICS[1:]))}
        metrics.update(stop_pp=self.b.rate(100.*u-100.*v,tried),
                       net_win_pp=self.b.rate(100.*win-100.*loss,tried),
                       VX_pct=self.b.rate(100.*overlap,ok))
        self.add("contrasts",arm,ms,label,masks,metrics,ranks(benefit))
        return metrics

    def levels(self, arm, ms, x):
        for p,t in enumerate(TRAINS):
            for j,z in enumerate(TESTS):
                v = x[...,p,j,:]
                attempt = v[...,7].astype(bool)
                alive = np.isfinite(v[...,0])
                row = dict(panel=self.panel,arm=arm,delay_ms=ms,law=self.law,train=t,test=z,
                           planned=attempt.size,attempts=int(attempt.sum()),complete=int(alive.sum()),
                           stops=int((attempt & ~alive).sum()),absent=int((~attempt).sum()))
                for k,name in enumerate(METRICS):
                    m = middle(v[...,k].reshape(len(x),-1),axis=1)
                    row[name] = np.nanmean(m) if np.isfinite(m).any() else np.nan
                row["n"] = int(np.isfinite(m).sum())
                self.rows["levels"].append(row)

    def analyze(self, cells):
        # cells[arm, ms] is split x case x law x tuning x allocator x field.
        def benefits(x,j):
            return 100*(1-ratio(x[...,j,0],x[...,0,0]))

        def estimate(values,mask):
            p,r = [self.b.estimate(np.where(mask,values[...,i],np.nan)) for i in range(2)]
            return p,r,r-p

        def support(x, j):
            return x[..., [0,j],7].astype(bool).all((-2,-1))

        def masks(tried, mask):
            return dict(planned=np.ones_like(mask),attempts=tried,complete=mask,
                        absent=~tried,any_stop=tried&~mask)

        for (arm,ms),x in cells.items():
            self.levels(arm,ms,x)
            for i,t in enumerate(TRAINS):
                for j,k in ((2,0),(1,0),(2,1)):
                    label = f"{t}:{TESTS[j]}/{TESTS[k]}"
                    self.direct(arm,ms,label,x[...,i,j,:],x[...,i,k,:])
            for j,z in enumerate(TESTS):
                self.direct(arm,ms,"fit:"+z,x[...,1,j,:],x[...,0,j,:])
            all6 = np.isfinite(x[...,0]).all((-1,-2))
            six = {}
            for j in (2,1):
                b = benefits(x,j)
                mask = np.isfinite(b).all(-1)
                tried = support(x,j)
                p,r,interaction = estimate(b,mask)
                pl,ph = ranks(b[...,0])
                rl,rh = ranks(b[...,1])
                # Stop and completion-first interactions use a common four-attempt
                # denominator, including stopped outcomes even on asymmetric support.
                rates = {}
                for i in range(2):
                    u,v = x[...,i,j,0],x[...,i,0,0]
                    stop_change = 100.*np.isnan(u)-100.*np.isnan(v)
                    net = np.where(np.isfinite(u+v),100*np.sign(v-u),-stop_change)
                    rates[i] = self.b.rate(stop_change,tried),self.b.rate(net,tried)
                self.add("interactions",arm,ms,"I_"+TESTS[j],masks(tried,mask),
                         dict(P_B=p,R_B=r,I=interaction,stop_pp=rates[1][0]-rates[0][0],
                              net_win_pp=rates[1][1]-rates[0][1]), (rl-ph,rh-pl))
                six[j] = estimate(b,all6)[2]
            self.add("differences",arm,ms,"I_R-I_L",masks(support(x,2),all6),
                     dict(left=six[1],right=six[2],delta=six[2]-six[1]))
            if arm=="screened":
                for i,t in enumerate(TRAINS):
                    for j,z in enumerate(TESTS):
                        self.direct("screened-baseline", ms, t+":"+z, x[...,i,j,:],
                                    cells["baseline",ms][...,i,j,:])
            # Each difference of interactions below uses identical eight cells.
            for name,reference in (("8-0",(arm,0)),("screened-baseline",("baseline",ms))):
                if reference==(arm,ms):
                    continue
                y = cells[reference]
                b,c = benefits(x,2), benefits(y,2)
                mask = (np.isfinite(b) & np.isfinite(c)).all(-1)
                left,right = estimate(c,mask)[2],estimate(b,mask)[2]
                self.add("differences",arm,ms,"I_R:"+name,masks(support(x,2)&support(y,2),mask),
                         dict(left=left,right=right,delta=right-left))


def analyze_scope(job):
    i,panel,j,law = job
    scope = slice(None) if j==0 else slice(j-1,j)
    cells = {(a,d):_data[:,i,:,scope,k,h] for k,a in enumerate(("baseline","screened"))
             for h,d in enumerate((0,8))}
    s = Draws(panel,len(_data),_kernel,_draws)
    rows = defaultdict(list)
    Tables(s,rows,panel,law).analyze(cells)
    print("Computed",panel,law,len(_data),"splits",flush=True)
    return rows


def summarize(data,out,draws=5000,workers=1):
    # The simulator is never imported. Fork immutable arrays once on Linux.
    global _data,_kernel,_draws
    _data,_kernel,_draws = data,kernel(),draws
    jobs = [(i,panel,j,law) for j,law in enumerate(("all",*LAWS))
            for i,panel in enumerate(("A","B"))]
    if workers==1:
        partials = map(analyze_scope,jobs)
    else:
        with mp.get_context("fork").Pool(workers) as pool:
            partials = pool.map(analyze_scope,jobs,chunksize=1)
    rows = defaultdict(list)
    for partial in partials:
        for key,values in partial.items():
            rows[key].extend(values)
    out.mkdir(exist_ok=True,parents=True)
    for name,values in rows.items():
        with (out/(name+".csv")).open("w",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(values[0]))
            writer.writeheader()
            writer.writerows(values)


def load(dirs):
    import gzip
    import json
    arms = ("baseline","screened")
    policies = ("PIS","RLS")
    allocators = ("PIS","LEX","RLS")

    def key(r):
        return int(r["split"])-1, LAWS.index(r["law"]), arms.index(r["arm"]), policies.index(r["policy"])

    selected = {}
    for d in dirs:
        with (d/"selection.csv").open() as f:
            for r in csv.DictReader(f):
                k = key(r)
                assert k not in selected and r["feasible"] in ("0","1")
                selected[k] = int(r["feasible"])
                if k[2]==1 and selected[k]:
                    assert all(0 <= float(r[field]) < 1 for field in ("rho0","rho8"))
    n = max(k[0] for k in selected)+1
    assert n in (3,20) and len(selected)==n*24
    expected = np.empty((n,6,2,2),dtype=np.int8)
    for k in np.ndindex(expected.shape):
        expected[k] = selected[k]
    # split, panel, case, law, screen, delay, training, test, field
    data = np.full((n,2,96,6,2,2,2,3,8), np.nan)
    data[...,7] = 0
    roster = json.loads((IC/"campaign5/matched/roster.json").read_text())
    for d in dirs:
        with gzip.open(d/"attempts.csv.gz","rt") as f:
            for r in csv.DictReader(f):
                s,l,a,t = key(r)
                p = ("A","B").index(r["panel"])
                c = int(r["case"])
                assert 0<=c<96 and 0<=s<n
                assert int(r["id"])==roster["tests"][("primary","repeat")[p]][c]
                h = (0,4).index(int(r["delay"]))
                j = allocators.index(r["allocator"])
                v = data[s,p,c,l,a,h,t,j]
                assert v[7]==0 and expected[s,l,a,t]
                v[7] = 1
                v[:7] = [float(r[k]) for k in METRICS]
                if int(r["fail"]):
                    assert np.isnan(v[:7]).all()
                else:
                    assert np.isfinite(v[:7]).all() and v[0]>0 and (v[:7]>=0).all()
    assert (data[...,7]==expected[:,None,None,:,:,None,:,None]).all()
    return data


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dirs",nargs="+",type=Path)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--workers",type=int,default=1)
    args = parser.parse_args()
    summarize(load(args.dirs),args.out,workers=args.workers)
