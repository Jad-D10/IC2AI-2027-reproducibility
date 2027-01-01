"""Regenerate the allocation comparison from archived estimates and intervals."""
import argparse
import csv
import re
from pathlib import Path
import math

ROOT=Path(__file__).resolve().parents[1]
LAWS=("PID","LQI-F","ABS-S","ABS-M","SMC-S","SMC-M")
FITS=("PIS","RLS")
PANELS=("A","B")

def source():
    with (ROOT/"paper-results/allocation.csv").open(newline="",encoding="utf-8") as f:
        rows=list(csv.DictReader(f))
    data={}
    for r in rows:
        if r["stage"]=="final" and r["panel"] in PANELS and r["law"] in LAWS and r["contrast"] in ("PIS:RLS/PIS","RLS:RLS/PIS"):
            k=(r["panel"],r["law"],r["contrast"].split(":")[0])
            assert k not in data
            data[k]=[float(r[n]) for n in ("Je_benefit_lo","Je_benefit","Je_benefit_hi")]
    assert len(data)==24
    return data

def check_coordinates(data):
    panel=None
    n=0
    for line in (ROOT/"paper-tables/points.tex").read_text(encoding="utf-8").splitlines():
        if line.startswith("% Panel "):
            panel=line.split()[-1]
        if line.startswith("\\barpoint"):
            cells=re.findall(r"\{([^}]+)\}",line)
            law,fit=line.split("%",1)[1].strip().split(", ")
            assert panel in PANELS and len(cells)==6
            exp=data[panel,law,fit]
            assert all(math.isclose(float(x),y,abs_tol=1e-7) for x,y in zip(cells[1:4],exp))
            n+=1
    assert n==24
    print("PASS: all 24 manuscript figure coordinates match archived estimates.")

def plot(data,out):
    import matplotlib.pyplot as plt
    import numpy as np
    y=np.arange(len(LAWS))
    f,axes=plt.subplots(1,2,figsize=(7.0,3.5),sharey=True)
    for ax,panel in zip(axes,PANELS):
        for i,fit in enumerate(FITS):
            triples=np.array([data[panel,law,fit] for law in LAWS])
            lo,c,hi=triples.T
            offset=(-.14 if i==0 else .14)
            ax.errorbar(c,y+offset,xerr=[c-lo,hi-c],fmt="o",capsize=2,
                        color=("#247b8d" if i==0 else "#a64c2c"),
                        label=("Gains tuned with P" if i==0 else "Gains tuned with R"))
        ax.set_title("Test panel "+panel)
        ax.set_yticks(y,LAWS)
        ax.grid(axis="x",alpha=.22)
        ax.set_xlim(0,21)
    axes[0].invert_yaxis()
    axes[0].legend(fontsize=8,loc="lower right")
    f.supxlabel("Reduction in normalized tracking error (%) when replacing P by R")
    f.tight_layout()
    if out.exists():raise FileExistsError(out)
    f.savefig(out,bbox_inches="tight")
    plt.close(f)

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,help="Optional new figure file, e.g. allocation.pdf.")
    a=ap.parse_args()
    d=source()
    check_coordinates(d)
    if a.output:plot(d,a.output)

