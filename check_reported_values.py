"""Verify several manuscript headline estimates using saved summaries only."""
from pathlib import Path
import csv
import math

ROOT=Path(__file__).resolve().parent/"paper-results"
def rows(file):
    with (ROOT/file).open(newline="",encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))
def one(file, **keys):
    matches=[r for r in rows(file) if all(r[k]==str(v) for k,v in keys.items())]
    assert len(matches)==1, (file,keys,len(matches))
    return matches[0]
def near(actual, expected, tol=.005):
    assert math.isclose(float(actual),expected,rel_tol=0,abs_tol=tol),(actual,expected)

for panel,expected in [("T1",-5.60),("T2",-5.61)]:
    r=one("nonlinear-contrasts.csv",source="C8",panel=panel,family="ABS",stage="short",mode="equal",selection="joint",ratio="M/S")
    near(r["Jt"],expected)
    assert (int(r["splits"]),int(r["attempts"]),int(r["paired"]))==(14,1344,1344)
    assert float(r["Jt_hi"])<0
    print("ABS M/S",panel,r["Jt"],r["Jt_lo"],r["Jt_hi"])

for stage,batch,expected in [("short","primary",2.61),("short","repeat",2.71),("final","primary",2.54),("final","repeat",2.59)]:
    r=one("interaction.csv",stage=stage,batch=batch,contrast="main")
    near(r["point"],expected)
    near(float(r["R"])-float(r["P"]),float(r["point"]),1e-9)
    assert float(r["crossed_lo"])>0
    print("Allocator interaction",stage,batch,r["point"])

for delay,stops in [(0,[447,1,1]),(8,[811,17,16])]:
    for allocator,count in zip(["P","L","R"],stops):
        r=one("delay-stop-totals.csv",delay_ms=delay,test=allocator)
        assert int(r["trials"])==46080 and int(r["stopped"])==count
        assert int(r["complete"])+count==46080
        print("Stops",delay,allocator,count)

r=one("delay-stop-totals.csv",delay_ms=0,test="P")
assert int(r["SMC-M"])==417
a=[r for r in rows("allocation.csv") if r["stage"]=="final" and r["contrast"] in {"PIS:RLS/PIS","RLS:RLS/PIS"} and r["law"]!="all"]
assert len(a)==24
near(min(float(r["Je_benefit"]) for r in a),7.59)
near(max(float(r["Je_benefit"]) for r in a),16.42)
print("PASS: archived headline estimates and counts, not independent simulation")
