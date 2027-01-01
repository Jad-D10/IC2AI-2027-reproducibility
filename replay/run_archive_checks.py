"""Recompute paper-related statistics from the frozen numerical evidence.

All executions take place under a fresh restoration. No simulation or fitting is invoked.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

from restore import restore

HERE = Path(__file__).resolve().parent

def compare(reference, generated):
    a, b = Path(reference), Path(generated)
    with a.open(newline="", encoding="utf-8") as f, b.open(newline="", encoding="utf-8") as g:
        left, right = list(csv.DictReader(f)), list(csv.DictReader(g))
    if len(left) != len(right):
        raise ValueError(f"Row count differs: {a.name}")
    for j, (x, y) in enumerate(zip(left, right)):
        if x.keys() != y.keys():
            raise ValueError(f"Columns differ: {a.name}")
        for k, v in x.items():
            w = y[k]
            if v == w:
                continue
            try:
                ok = math.isclose(float(v), float(w), abs_tol=1e-10, rel_tol=1e-10)
            except (ValueError, TypeError):
                ok = False
            if not ok:
                raise ValueError(f"Different numeric record: {a.name}, row {j}, key {k}")
    print(f"PASS: {a.name}, {len(left)} rows", flush=True)

# Only the explicitly listed redacted document/source identities may be translated
# for a historical receipt check, and only after checking their actual release bytes.
# The original private historical source was checked earlier; this is NOT a claim
# that sanitized source is byte-identical. All other hashes are computed normally.
HASH_BRIDGE = r'''
from pathlib import Path
import hashlib,json,os
root=Path(os.environ["PAPER_REPLAY_ROOT"])
manifest=json.loads(Path(os.environ["PAPER_RELEASE_MANIFEST"]).read_text(encoding="utf-8"))["files"]
allow={
"research/flux-budget-AM-lqi-dimension-match/PROTOCOL.md",
"research/flux-budget-AP-direct-gain-dimension-match/PROTOCOL.md",
"ic2ai/campaign5/mimo/PROTOCOL.md",
"ic2ai/campaign5/mimo/study.py",
"research/flux-budget-AP-direct-gain-dimension-match/ADDENDUM.md",
"ic2ai/campaign7/delay/PROTOCOL.md",
"ic2ai/campaign7/delay/evidence/preflight.json"}
allow.update("ic2ai/campaign7/delay/evidence/d%d_b%d.json"%(d,b) for d in range(1,5) for b in range(1,6))
def historical_digest(p):
    p=Path(p).resolve()
    actual=hashlib.sha256(p.read_bytes()).hexdigest()
    rel=p.relative_to(root).as_posix()
    if rel in allow:
        r=manifest[rel]
        assert r["redacted"] and actual==r["sha256"]
        return r["original_sha256"]
    return actual
'''
NORMALIZE = r'''
import common
orig=common.pin_files
def norm(d):return {k.replace(chr(92),"/"):v for k,v in d.items()}
common.pin_files=lambda:norm(orig())
'''
CASES = ("allocation", "restricted-linear", "structured-pid", "pid-budget", "lqi-budget",
         "nonlinear", "nonlinear-budget", "nonlinear-three-way", "constrained-pid", "delay")

def run_all(destination, studies):
    destination = destination.resolve()
    destination.mkdir(parents=True, exist_ok=False)
    workspace = destination / "workspace"
    restore(workspace)
    logs = destination / "logs"
    logs.mkdir()
    (workspace / ".runs").mkdir()
    env = dict(os.environ, PAPER_REPLAY_ROOT=str(workspace),
               PAPER_RELEASE_MANIFEST=str(HERE / "manifest.json"),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1")
    def run(label, cwd, args):
        with (logs / (label + ".log")).open("wb") as f:
            p = subprocess.run([sys.executable, "-B", *args], cwd=workspace / cwd,
                               env=env, stdout=f, stderr=subprocess.STDOUT)
        if p.returncode:
            raise RuntimeError(f"{label} failed; see {logs / (label + '.log')}")
        print(f"PASS: {label}", flush=True)

    def cmp_dir(reference, generated):
        for f in sorted((workspace / generated).glob("*.csv")):
            p = workspace / reference / f.name
            if p.is_file():
                compare(p, f)

    def budget(which):
        d = "research/flux-budget-" + ("AM-lqi-dimension-match" if which=="lqi-budget" else "AP-direct-gain-dimension-match")
        folder=workspace/d/"evidence"
        ref=destination/(which+"-references")
        ref.mkdir()
        names=["arm_splits.csv","comparisons.csv","resources.csv","split_effects.csv","support.csv"]
        if which=="lqi-budget":
            names+=["cap_diagnostics.csv","training_improvements.csv"]
            code=HASH_BRIDGE+NORMALIZE+"\ncommon.sha=historical_digest\nimport runpy; runpy.run_path('analyze.py',run_name='__main__')"
        else:
            names+=["improvements.csv","quality.csv"]
            code=HASH_BRIDGE+NORMALIZE+r'''
import lock,runpy
orig_lock=lock.evidence_files
lock.evidence_files=lambda:norm(orig_lock())
common.sha=historical_digest
runpy.run_path("analyze.py",run_name="__main__")
'''
        for n in names: shutil.copyfile(folder/n,ref/n)
        run(which,d,["-c",code])
        for n in names: compare(ref/n,folder/n)

    for study in studies:
        print("\n==",study,"==",flush=True)
        if study=="allocation":
            run("allocation-intervals","",["ic2ai/campaign5/matched/readback.py"])
            run("allocation-support","",["ic2ai/campaign5/matched/support_check.py"])
        elif study=="restricted-linear":
            code=HASH_BRIDGE+r'''
import check_development,check_lock,check_results
check_development.checksum=historical_digest
check_lock.checksum=historical_digest
check_results.checksum=historical_digest
check_results.verify(check_results.V,("B1","B2"))
'''
            run(study,"ic2ai/campaign5/mimo",["-c",code])
        elif study=="structured-pid":
            d="hinf/evaluation-N1N2"
            run(study,d,["analyze.py",str(workspace/"handoff"),"results/attempts.csv",
                "../6_linear_study_run_of_record/runs/freeze/FREEZE.json",
                str(workspace/".runs/structured-pid")])
            cmp_dir(d+"/results/summary",".runs/structured-pid")
        elif study in ("pid-budget","lqi-budget"):
            budget(study)
        elif study=="nonlinear":
            run("nonlinear-unpack","",["ic2ai/campaign8/comparison/tools/bundle.py","restore",".runs/paper-nonlinear"])
            run("nonlinear-analysis","",["ic2ai/campaign8/protocol/analyze.py",".runs/paper-nonlinear",".runs/paper-nonlinear-output"])
            cmp_dir("ic2ai/campaign8/comparison/analysis",".runs/paper-nonlinear-output")
        elif study=="nonlinear-budget":
            code=r'''import analyze as a
a.RESULTS=a.OUT/"paper-budget-output"
a.RESULTS.parent.mkdir(exist_ok=True,parents=True)
a.reduce(a.HERE/"evidence")
'''
            run(study,"development/flux-budget-AN",["-c",code])
            cmp_dir("development/flux-budget-AN/results","development/.runs/an/paper-budget-output")
        elif study=="nonlinear-three-way":
            code=r'''from pathlib import Path
import sys
sys.path.insert(0,str(Path.cwd().parent/"flux-budget-AN"))
import analyze
sys.path.insert(0,str(Path.cwd()))
import reduce_ao as a
a.OUT.mkdir(parents=True,exist_ok=True)
a.reduce(a.OUT/"paper-three-way-output")
'''
            run(study,"development/flux-budget-AO",["-c",code])
            cmp_dir("development/flux-budget-AO/results","development/.runs/an/paper-three-way-output")
        elif study=="constrained-pid":
            code=r'''import sys,types
if sys.platform=="win32":sys.modules.setdefault("resource",types.ModuleType("resource"))
import analyze as a
a.TABLES=a.ROOT/"paper-output"
a.analyze()
'''
            d="hinf/followup/full-scenario-tuned-mimo"
            run(study,d,["-c",code])
            cmp_dir(d+"/tables",d+"/paper-output")
        elif study=="delay":
            code=HASH_BRIDGE+r'''
import sys,os,json
from pathlib import Path
os.environ["C7C"]=".runs/paper-delay-serial"
p=Path("ic2ai/campaign7/delay/readback.py").resolve()
sys.path.insert(0,str(p.parent))
import readback as m
m.sha=historical_digest
m.TABLES=m.HERE/"tables"
m.DATA,guards,receipts=m.extract(m.HERE/"evidence")
m.check_guard_table(m.TABLES,m.DATA,guards)
m.GROUPS=m.read_groups(m.TABLES)
assert len(m.GROUPS)==966
total=m.TALLY.copy()
for level in ("interaction",*m.DELAYS):
    for panel in m.BATCHES:
        total.update(m.check_job((panel,level)))
assert total["attempts"]==691200 and total["verified_delay_panels"]==10
assert total["activity_screens"]==966*21 and total["pair_rows"]==966
names=["levels.csv","stops.csv","interaction.csv","by_split.csv","attribution.csv",
       "contrasts.csv","fit_contrasts.csv.gz","uncertainty.csv.gz"]
report=dict(checker=m.sha(Path(m.__file__)),checks=dict(total),raw=receipts,
            tables={n:m.sha(m.TABLES/n) for n in names})
m.LOCAL.mkdir(exist_ok=True,parents=True)
(m.LOCAL/"readback.json").write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
print(dict(total))
'''
            run(study,"",["-c",code])
    print("Archived-result analysis complete. No new trajectories or optimizer calls.",flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("destination",type=Path)
    p.add_argument("--study",choices=CASES,action="append",help="May be repeated; defaults to all.")
    a=p.parse_args()
    run_all(a.destination,a.study or CASES)

