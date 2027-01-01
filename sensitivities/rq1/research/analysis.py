"""Paired exploratory analysis of the C8 objective/validation alignment study.

Run python analysis.py DIR on frozen choices.csv and attempts.csv.gz. Cases are
never selected by assessed activity. Negative ratio changes favor the first law
for lower-is-better outcomes. Unit-level differences are first minus base.
"""
import argparse
from collections import defaultdict
import csv
import gzip
from itertools import product
from pathlib import Path
import sys

sys.dont_write_bytecode = True
C8 = Path(__file__).resolve().parents[2]/"ic2ai/campaign8/protocol"
sys.path.insert(0,str(C8))
import analyze as original
from analyze import FIELDS, RATIOS, J, V, X, N, CONFIG, crossed, weights, interval, pct, divide, np
from locked import require
from decision import screen
sys.path.pop(0)

PROCEDURES = ("EE","ET","TE","TT")
RULES = ("free","joint")
PANELS = tuple(CONFIG["panels"])
PAIRS = (("ABS-M","ABS-S"),("ABS-M","ABS-K"),("ABS-K","ABS-S"),
         ("SMC-M","SMC-S"),("SMC-M","SMC-K-"),("SMC-M","SMC-K+"),
         ("SMC-K-","SMC-S"),("SMC-K+","SMC-S"),("SMC-K+","SMC-K-"))
# First letter training, second letter validation. Hold one fixed for each
# off-diagonal contrast. Never subtract raw Je from raw Jt.
CHANGES = (("TT","EE"),("TE","EE"),("TT","ET"),("ET","EE"),("TT","TE"))
FACTORIAL = "TT-TE-ET+EE"
RATES = ("stop_difference_pp","joint_all_pct","joint_paired_pct")
PAIR_COLS = tuple(FIELDS)+RATES


def load(path):
    """Bind every selected candidate to exactly one record per case and panel."""
    choices, roles = {}, set()
    with (path/"choices.csv").open() as f:
        for r in csv.DictReader(f):
            first,base = r["first"],r["base"]
            p,rule,split = r["procedure"],r["rule"],int(r["split"])
            k = first,base,rule,p,split
            require(k not in choices and r["family"]==first.split("-")[0],"duplicate or wrong family")
            require(r["supported"] in ("0","1"),"invalid selection status")
            if r["supported"]=="1":
                ids = tuple((p[0],split,law,int(r[key])) for law,key in
                            ((first,"first_seed"),(base,"base_seed")))
                require(all(role[-1] in (17,34,51) for role in ids),"unknown training stream")
                roles.update(ids)
                choices[k] = ids
            else:
                require(rule=="joint" and not r["first_seed"] and not r["base_seed"],
                        "unsupported choice must be an empty joint match")
                choices[k] = None
    n = max(k[-1] for k in choices)
    require(n==CONFIG["splits"],"expected all 20 original development splits")
    expected = {(a,b,r,p,i) for (a,b),r,p,i in product(PAIRS,RULES,PROCEDURES,range(1,n+1))}
    require(choices.keys()==expected,"incomplete or unexpected procedure/split roster")
    records = {key:np.full((len(PANELS),N,len(FIELDS)),np.nan) for key in roles}
    seen = {key:np.zeros((len(PANELS),N),bool) for key in roles}
    with gzip.open(path/"attempts.csv.gz","rt") as f:
        for r in csv.DictReader(f):
            key = r["training"],int(r["split"]),r["law"],int(r["seed"])
            panel,i = PANELS.index(r["panel"]),int(r["case"])
            require(key in roles and 0<=i<N and not seen[key][panel,i],"unknown or duplicate attempt")
            seen[key][panel,i] = True
            for name in (*FIELDS,"end_s","kkt"):
                r[name] = float(r[name]) if r[name] else None
            r["checked"] = int(r["checked"])
            original.check_row(r)
            if not r["stop"]:
                records[key][panel,i] = [r[name] for name in FIELDS]
    require(all(v.all() for v in seen.values()),"missing selected candidate attempts")
    return n,choices,records


def selected(n,choices,records,first,base,rule,p,panel):
    pair = np.full((2,n,N,len(FIELDS)),np.nan)
    eligible = np.zeros(n,bool)
    for i in range(n):
        ids = choices[first,base,rule,p,i+1]
        if ids:
            eligible[i] = True
            for j,role in enumerate(ids):
                pair[j,i] = records[role][panel]
    return Pair(*pair,eligible)


class Pair:
    """All eligible rows remain in stopped/completion and activity denominators."""
    def __init__(self,a,b,eligible):
        self.eligible = eligible
        self.a,self.b = a,b
        self.paired,self.hits,_ = original.count_pairs(a,b)
        self.paired &= eligible[:,None]
        self.hits &= self.paired
        self.stop = 100.*np.isnan(a[...,J])-100.*np.isnan(b[...,J])
        self.stats = {}
        for j,name in enumerate(FIELDS):
            u,v = a[...,j],b[...,j]
            if name in RATIOS:
                require(np.all((u[self.paired]>0)&(v[self.paired]>0)),"nonpositive ratio")
                self.stats[name] = np.log(divide(u,v))
            else:
                self.stats[name] = u-v

    def counts(self,eligible,complete):
        """C8 discordant stops and wins cover actual eligible attempts on both scopes."""
        require(not (eligible & ~self.eligible).any(),"ineligible split")
        require(not (complete & ~(self.paired & eligible[:,None])).any(),"invalid completion mask")
        a,b = self.a[...,J],self.b[...,J]
        u,v = np.isnan(a)&eligible[:,None],np.isnan(b)&eligible[:,None]
        joint = self.paired & eligible[:,None]
        win,tie,loss = joint&(a<b),joint&(a==b),joint&(a>b)
        hits = self.hits & joint
        d = dict(attempts=eligible.astype(int)*N,paired=joint.sum(1),hits=hits.sum(1),
                 scored=complete.sum(1),scored_hits=(hits&complete).sum(1),
                 first_stop=(u&~v).sum(1),base_stop=(~u&v).sum(1),both_stop=(u&v).sum(1),
                 first_wins=win.sum(1),base_wins=loss.sum(1),ties=tie.sum(1),
                 first_completion_wins=(win|(~u&v)).sum(1),
                 base_completion_wins=(loss|(u&~v)).sum(1),completion_ties=(tie|(u&v)).sum(1))
        require(np.array_equal(d["paired"]+d["first_stop"]+d["base_stop"]+d["both_stop"],
                               d["attempts"]),"stop accounting")
        require(np.array_equal(d["first_completion_wins"]+d["base_completion_wins"]+d["completion_ties"],
                               d["attempts"]),"win accounting")
        return d

    def estimate(self,eligible,complete,wf,wc):
        # Split counts are always drawn over the entire original index set.
        # Ineligible rows are masked before C8's original crossed reduction.
        def data():
            for name,val in self.stats.items():
                yield name,np.where(complete,val,np.nan)
            yield "stop_difference_pp",np.where(eligible[:,None],self.stop,np.nan)
            yield "joint_all_pct",np.where(eligible[:,None],100.*self.hits,np.nan)
            yield "joint_paired_pct",np.where(complete,100.*self.hits,np.nan)
        out = {}
        for name,values in data():
            draws,fit_count = crossed(values,wf,wc)
            per_split = divide(np.nansum(values,axis=1),np.isfinite(values).sum(1))
            if name in RATIOS:
                with np.errstate(invalid="ignore"):
                    draws,per_split = pct(draws),pct(per_split)
            require(fit_count==np.isfinite(per_split).sum(),"split support mismatch")
            out[name] = (draws,per_split,fit_count)
        return out


def paired_mean(values,complete):
    supported = complete.any(1)
    if not supported.any():
        return np.nan
    return divide(np.where(complete,values,0).sum(1),complete.sum(1))[supported].mean()


def signed(x):
    return dict(negative=int((x<0).sum()),zero=int((x==0).sum()),positive=int((x>0).sum()))


def units(name):
    return "geometric_pct" if name in RATIOS else ("pp" if name==RATES[0] else
                                                 "pct" if name in RATES else "difference")


def paired(rows,key,pair,estimate,eligible,complete,halves):
    counts = pair.counts(eligible,complete)
    tag = dict(**key,planned_splits=len(eligible),splits=int(eligible.sum()),
               missing_splits=int((~eligible).sum()),**{k:int(v.sum()) for k,v in counts.items()})
    half = counts["hits"]>=N//2
    half_key = tuple((k,v) for k,v in key.items() if k!="panel")
    halves[half_key][key["panel"]] = half
    rows["support"].append(dict(**tag,scored_splits=int(complete.any(1).sum()),
                                half=int(half.sum())))
    for i in range(len(eligible)):
        rows["by_split"].append(dict(**key,split=i+1,supported=int(eligible[i]),
                                **{k:int(v[i]) for k,v in counts.items()},
                                **{name:estimate[name][1][i] for name in PAIR_COLS}))
    for name,(draws,split,n) in estimate.items():
        if name in FIELDS:
            j = FIELDS.index(name)
            a,b = [paired_mean(z[...,j],complete) for z in (pair.a,pair.b)]
        else:
            a,b = None,None
        rows["paired"].append(dict(**tag,metric=name,unit=units(name),**interval(draws,n),
                                 **signed(split),first_paired_mean=a,base_paired_mean=b))


def changes(rows,key,label,est,eligible,complete):
    """Compare reported contrasts within each metric. All components share draws."""
    common = dict(**key,change=label)
    tag = dict(**common,planned_splits=len(eligible),splits=int(eligible.sum()),
               missing_splits=int((~eligible).sum()),attempts=N*int(eligible.sum()),
               scored=int(complete.sum()),scored_splits=int(complete.any(1).sum()))
    by_split = [dict(**common,split=i+1,supported=int(eligible[i]),scored=int(complete[i].sum()))
                for i in range(len(eligible))]
    if label==FACTORIAL:
        left,right = ("TT","TE"),("ET","EE")
    else:
        a,b = label.split("-")
        left,right = (a,),(b,)
    for name in PAIR_COLS:
        def component(ids):
            d,s,n = est[ids[0]][name]
            if len(ids)==1:
                return d,s,n
            x,y,m = est[ids[1]][name]
            require(n==m and np.array_equal(np.isnan(x),np.isnan(d)),"interaction support")
            return d-x,s-y,n
        d,s,n = component(left)
        x,y,m = component(right)
        require(n==m and np.array_equal(np.isnan(x),np.isnan(d)) and
                np.array_equal(np.isnan(s),np.isnan(y)),"comparison support")
        dl,dr = interval(d,n),interval(x,n)
        delta = d-x
        diff = s-y
        rows["changes"].append(dict(**tag,metric=name,unit="pp" if name in RATIOS or name in RATES
                                     else "difference",left="-".join(left),right="-".join(right),
                                     left_point=dl["point"],left_lo=dl["lo"],left_hi=dl["hi"],
                                     right_point=dr["point"],right_lo=dr["lo"],right_hi=dr["hi"],
                                     **interval(delta,n),**signed(diff)))
        for r,z in zip(by_split,diff):
            r[name] = z
    rows["change_splits"].extend(by_split)


def analyze_group(rows,halves,key,pairs,wf,wc):
    """Own-support and same-row contrasts for one panel, one pair and one rule."""
    cache = {}

    def group(ids):
        eligible = np.logical_and.reduce([pairs[p].eligible for p in ids])
        complete = np.logical_and.reduce([pairs[p].paired for p in ids])
        ref = {}
        for p in ids:
            k = p,eligible.tobytes(),complete.tobytes()
            if k not in cache:
                cache[k] = pairs[p].estimate(eligible,complete,wf,wc)
            ref[p] = cache[k]
        return ref,eligible,complete

    common,all_e,all_c = group(PROCEDURES)
    for p in PROCEDURES:
        est,e,c = group([p])
        for scope,z,eligible,complete in (("own",est,e,c),("common",common,all_e,all_c)):
            paired(rows,dict(**key,procedure=p,scope=scope),pairs[p],z[p],eligible,complete,halves)
    for left,right in CHANGES:
        label = left+"-"+right
        changes(rows,dict(**key,scope="overlap"),label,*group([left,right]))
        changes(rows,dict(**key,scope="common"),label,common,all_e,all_c)
    changes(rows,dict(**key,scope="common"),FACTORIAL,common,all_e,all_c)


def coverage(rows,halves):
    # Reproduce the C8 historical screen for the actual joint choices only.
    # It is a diagnostic. No entry is dropped for failing it.
    own = defaultdict(dict)
    for row in rows["paired"]:
        if row["rule"]=="joint" and row["scope"]=="own":
            own[row["first"],row["base"],row["procedure"],row["panel"]][row["metric"]] = row
    for k,flags in halves.items():
        key = dict(k)
        x,y = [flags[p] for p in PANELS]
        swap_results = [None,None]
        if key["scope"]=="own" and key["rule"]=="joint":
            group = [own[key["first"],key["base"],key["procedure"],panel] for panel in PANELS]
            if group[0]["Jt"]["splits"]:
                swap_results = [int(all(screen(scores,swap) for scores in group)) for swap in (False,True)]
        rows["coverage"].append(dict(**key,half_T1=int(x.sum()),half_T2=int(y.sum()),
                                  half_both=int((x&y).sum()),historical_first=swap_results[0],
                                  historical_base=swap_results[1]))


def calculate(n,choices,records):
    rows,halves = defaultdict(list),defaultdict(dict)
    wf = weights(n,0)
    for j,panel in enumerate(PANELS):
        wc = weights(N,j+1)
        for (a,b),rule in product(PAIRS,RULES):
            key = dict(family=a.split("-")[0],first=a,base=b,rule=rule,panel=panel)
            pairs = {p:selected(n,choices,records,a,b,rule,p,j) for p in PROCEDURES}
            analyze_group(rows,halves,key,pairs,wf,wc)
    coverage(rows,halves)
    return rows


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory",type=Path)
    path = cli.parse_args().directory
    rows = calculate(*load(path))
    original.save(path/"tables",rows)
    print({k:len(v) for k,v in rows.items()})


if __name__=="__main__":
    main()
