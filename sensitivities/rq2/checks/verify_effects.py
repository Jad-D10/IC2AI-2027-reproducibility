"""Independent read-back of the prespecified pooled comparisons.

Run python3 checks/verify_effects.py pilot [extension] --tables DIR.
Only the original C5 confidence module is shared with the production analysis.
This verifier uses recorded failure flags, Python CSV parsing, direct medians
and C5's NumPy bootstrap. It never imports the simulator or the summary code.
"""
import argparse
from collections import Counter
import csv
import gzip
from itertools import product
import json
import math
from pathlib import Path
from statistics import median, fmean
import sys

sys.dont_write_bytecode = True
import numpy as np

C5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(C5))
from confidence import Crossed

LAWS = ("PID", "LQI-F", "ABS-S", "ABS-M", "SMC-S", "SMC-M")
ARMS = ("baseline", "screened")
PANELS = {"A": "primary", "B": "repeat"}
NAMES = {"PIS": "P", "LEX": "L", "RLS": "R"}
FIELDS = ("Je", "V", "X", "z", "roll", "pitch", "yaw")
TOL = 1e-10


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def data(paths):
    """Keep rows indexed by their named roles. -1 absent, 0 complete, 1 stopped."""
    feasible = {}
    roster = json.loads((C5/"manifest.json").read_text())["tests"]
    for path in paths:
        with (path/"selection.csv").open() as f:
            for row in csv.DictReader(f):
                fit = int(row["split"]), row["law"], row["arm"], NAMES[row["policy"]]
                require(fit not in feasible and row["feasible"] in ("0","1"), fit)
                feasible[fit] = row["feasible"] == "1"
    n = max(key[0] for key in feasible)
    keys = set(product(range(1,n+1), LAWS, ARMS, "PR"))
    require(n in (3,20) and feasible.keys()==keys, "Fit roster mismatch")
    shape = (n,96,len(LAWS))
    roles = {role: (np.full(shape,-1,dtype=np.int8),np.full((len(FIELDS),*shape),np.nan))
             for role in product(PANELS, (0,8), ARMS, "PR", "PLR")}
    attempts = 0
    for path in paths:
        with gzip.open(path/"attempts.csv.gz","rt") as f:
            for row in csv.DictReader(f):
                split,law,panel,case = int(row["split"]),row["law"],row["panel"],int(row["case"])
                arm,train,test = row["arm"],NAMES[row["policy"]],NAMES[row["allocator"]]
                role = panel,2*int(row["delay"]),arm,train,test
                ix = split-1,case,LAWS.index(law)
                status,scores = roles[role]
                require(feasible[split,law,arm,train] and status[ix]==-1, (role,ix))
                require(0<=case<96 and int(row["id"])==roster[PANELS[panel]][case], (panel,case))
                vals = [float(row[k]) for k in FIELDS]
                if row["fail"]=="1":
                    require(all(map(math.isnan, vals)), (role,ix,"scored stop"))
                else:
                    require(row["fail"]=="0" and all(map(math.isfinite, vals)) and vals[0]>0,
                            (role,ix,"invalid completion"))
                status[ix] = int(row["fail"])
                scores[(slice(None),*ix)] = vals
                attempts += 1
    require(attempts==sum(feasible.values())*192*2*3, "Incomplete attempts")
    return n,attempts,roles


def read_tables(path):
    by_key = {}
    for table in ("contrasts","interactions","differences","levels","intervals"):
        with (path/(table+".csv")).open() as f:
            for r in csv.DictReader(f):
                if r["law"]!="all":
                    continue
                label = r["train"]+r["test"] if table=="levels" else r["contrast"]
                key = (table,r["panel"],int(r["delay_ms"]),r["arm"],label,r.get("metric",""))
                require(key not in by_key, ("Duplicate",key))
                by_key[key] = r
    return by_key


class Audit:
    def __init__(self,tables):
        self.tables = tables
        self.count = Counter()
        self.worst = 0.

    def compare(self,key,fields):
        row = self.tables[key]
        for k,expected in fields.items():
            value = float(row[k])
            if isinstance(expected,(int,np.integer)):
                require(value==expected,(key,k,value,expected))
                self.count["counts"] += 1
            else:
                if math.isnan(expected):
                    require(math.isnan(value),(key,k,value,expected))
                else:
                    error = abs(value-expected)
                    require(error<=TOL,(key,k,value,expected,error))
                    self.worst = max(self.worst,error)
                self.count["numeric_fields"] += 1

    def pair(self,key,new,base):
        a,x = new
        b,y = base
        paired = (a>=0)&(b>=0)
        both = (a==0)&(b==0)
        u,v = (a==1)&paired,(b==1)&paired
        win,tie,loss = (both & cmp(x[0],y[0]) for cmp in (np.less,np.equal,np.greater))
        counts = dict(planned=a.size,attempts=paired.sum(),joint=both.sum(),
                      absent_new=(a<0).sum(),absent_base=(b<0).sum(),absent_both=((a<0)&(b<0)).sum(),
                      new_stop=u.sum(),base_stop=v.sum(),new_only=(u&(b==0)).sum(),
                      base_only=(v&(a==0)).sum(),both_stopped=(u&v).sum(),
                      wins=win.sum(),losses=loss.sum(),ties=tie.sum())
        counts.update(net_wins=counts["wins"]+counts["base_only"],
                      net_losses=counts["losses"]+counts["new_only"],
                      net_ties=counts["ties"]+counts["both_stopped"])
        values = {}
        changes = []
        for col,k in enumerate(("B",*FIELDS[1:])):
            points = []
            for good,left,right in zip(both,x[col],y[col]):
                ids = good & (right>0)
                if ids.any():
                    z = [(1-float(l)/float(r))*(100 if col==0 else -100)
                         for l,r in zip(left[ids],right[ids])]
                    points.append(median(z))
            values[k] = fmean(points) if points else math.nan
            counts[k+"_n"] = len(points)
            if col<3:
                d = np.full(a.shape,np.nan)
                ok = both & (y[col]>0)
                d[ok] = (1-x[col][ok]/y[col][ok])*(100 if col==0 else -100)
                changes.append(d)
        benefit,activity,displacement = changes
        vx = (abs(activity)<=5)&(abs(displacement)<=5)
        counts.update(VX_5=vx.sum(),B_5=(benefit>=5).sum(),B_VX_5=(vx&(benefit>=5)).sum(),
                      V_X_cap_5=((activity<=5)&(displacement<=5)).sum())
        for k,good,delta in (("stop_pp",paired,u.astype(int)-v.astype(int)),
                             ("net_win_pp",paired,win.astype(int)-loss.astype(int)+v.astype(int)-u.astype(int)),
                             ("VX_pct",both,vx)):
            rates = [100*float(z[mask].mean()) for z,mask in zip(delta,good) if mask.any()]
            values[k] = fmean(rates) if rates else math.nan
        self.compare(("contrasts",*key,""),{**counts,**values})
        self.count["pair_rows"] += 1

    def interaction(self,sampler,table,key,attempted,common,stats):
        support = dict(planned=attempted.size,attempts=attempted.sum(),complete=common.sum(),
                       absent=(~attempted).sum(),any_stop=(attempted&~common).sum())
        self.compare((table,*key,""),support)
        for metric,e in stats.items():
            ref = sampler.summarize(e)
            self.compare((table,*key,""),{
                metric:ref["point"],metric+"_lo":ref["crossed_lo"],metric+"_hi":ref["crossed_hi"],
                metric+"_n":ref["fits"],metric+"_undef":ref["crossed_undefined"]})
            self.compare(("intervals",*key,metric),ref)
            self.count["crossed_intervals"] += 1
        self.count[table+"_rows"] += 1


def calculate(sampler,cells,mask):
    result = []
    for t in "PR":
        base,new = [cells[t,z][1][0] for z in "PR"]
        values = np.full(mask.shape,np.nan)
        values[mask] = 100*(1-new[mask]/base[mask])
        result.append(sampler.estimate(values))
    return dict(P_B=result[0],R_B=result[1],I=result[1]-result[0])


def verify(n,roles,audit):
    for panel,source in PANELS.items():
        sampler = Crossed(source,n,96,5000)
        for ms in (0,8):
            cells,tries,complete,stats = {},{},{},{}
            for arm in ARMS:
                q = cells[arm] = {(t,z):roles[panel,ms,arm,t,z] for t,z in product("PR","PLR")}
                for (t,z),(flags,_) in q.items():
                    audit.compare(("levels",panel,ms,arm,t+z,""),
                                  dict(planned=flags.size,attempts=(flags>=0).sum(),
                                       complete=(flags==0).sum(),stops=(flags==1).sum(),
                                       absent=(flags<0).sum()))
                    audit.count["level_rows"] += 1
                for t,(u,v) in product("PR",("RP","LP","RL")):
                    audit.pair((panel,ms,arm,f"{t}:{u}/{v}"),q[t,u],q[t,v])
                for z in "PLR":
                    audit.pair((panel,ms,arm,"fit:"+z),q["R",z],q["P",z])
                flags = np.stack([q[t,z][0] for t,z in product("PR","PR")])
                tries[arm] = (flags>=0).all(0)
                complete[arm] = (flags==0).all(0)
                stats[arm] = calculate(sampler,q,complete[arm])
                audit.interaction(sampler,"interactions",(panel,ms,arm,"I_R"),
                                  tries[arm],complete[arm],stats[arm])
            for t,z in product("PR","PLR"):
                audit.pair((panel,ms,"screened-baseline",t+":"+z),
                           cells["screened"][t,z],cells["baseline"][t,z])
            attempted = tries["baseline"] & tries["screened"]
            shared = complete["baseline"] & complete["screened"]
            left,right = [(stats[arm] if np.array_equal(shared,complete[arm]) else
                           calculate(sampler,cells[arm],shared))["I"] for arm in ARMS]
            audit.interaction(sampler,"differences",(panel,ms,"screened","I_R:screened-baseline"),
                              attempted,shared,dict(left=left,right=right,delta=right-left))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths",nargs="+",type=Path)
    parser.add_argument("--tables",type=Path,required=True)
    args = parser.parse_args()
    n,attempts,roles = data(args.paths)
    audit = Audit(read_tables(args.tables))
    verify(n,roles,audit)
    print(json.dumps(dict(status="pass",splits=n,attempts=attempts,draws=5000,atol=TOL,
                          max_abs_error=audit.worst,**audit.count),sort_keys=True,allow_nan=False))


if __name__=="__main__":
    main()
