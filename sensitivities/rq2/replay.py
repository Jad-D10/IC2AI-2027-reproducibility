"""Read-only RQ2 replay. Run python -B replay.py from this directory.

Only archived costs, gains and trajectories' recorded statistics are read.
No simulator, fitting objective or prospective search is invoked.
"""
import argparse
import contextlib
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
sys.dont_write_bytecode = True
for variable in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from legacy import materialize
from checks import details, readout, ledger

BLOCKS = ("pilot","extension")
TABLES = ("contrasts","contrasts_splits","interactions","interactions_splits",
          "differences","differences_splits","levels","intervals","budget")
TOL = 1e-10


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def check_table(actual,expected):
    """Order and categories must match. Numerical fields use absolute tolerance."""
    worst = 0.
    count = 0
    with actual.open(newline="") as f, expected.open(newline="") as g:
        a,b = csv.reader(f),csv.reader(g)
        names = next(a)
        assert names==next(b),expected
        for count,(x,y) in enumerate(zip(a,b,strict=True),1):
            assert len(x)==len(y)==len(names), (expected,count)
            if x==y:
                continue
            for name,v,w in zip(names,x,y):
                if v==w:
                    continue
                try:
                    diff=abs(float(v)-float(w))
                except ValueError:
                    raise AssertionError((expected,count,name,v,w)) from None
                assert diff<=TOL,(expected,count,name,v,w)
                worst = max(worst,diff)
    assert count,(expected,"empty table")
    return count,worst


def extract(work):
    prefix = "ic2ai/campaign5/matched/"
    names = ["SHA256SUMS","roster.json","development/starts.csv","development/selection.csv",
             "locks/short/","heldout/short/"]
    names += [f"locks/{stage}/b{b}.json.gz" for stage in ("first","final") for b in range(1,6)]
    root = work/"inputs"
    count = materialize(root,[prefix+n for n in names])
    c5 = root/prefix
    os.environ["RQ2_C5"] = str(c5)
    manifest = read(HERE/"manifest.json")
    assert digest(c5/"SHA256SUMS")==manifest["c5_sha256sums"]
    index = {name:h for h,name in (line.split(maxsplit=1) for line in (c5/"SHA256SUMS").read_text().splitlines())}
    for path in c5.rglob("*"):
        if path.is_file() and path.name!="SHA256SUMS":
            assert digest(path)==index[path.relative_to(c5).as_posix()],path
    assert digest(c5/"roster.json")==manifest["roster_sha256"]
    roster = read(c5/"roster.json")
    assert all(roster[k]==manifest[k] for k in ("fits","tests"))
    assert manifest["phases"]==dict(pilot=[1,2,3],extension=list(range(4,21)))
    assert manifest["scores_per_seed"]==161 and manifest["seeds"]==[17,34,51]
    # The release design is edited. All other preflight entries have original bytes.
    for name,expected in manifest["files"].items():
        if name=="DESIGN.md":
            continue
        archived = HERE/"research"/name
        assert digest(archived if archived.exists() else HERE/name)==expected,name
    print(f"Verified {count} restored reference files and original plan parameters",flush=True)


def screens(work):
    import screen, screen_reference, screen_selected, screen_verify
    from checks import boundary
    screen_reference.rebuild(work)
    screen_verify.verify(screen.radii,work)
    for name in ("screen_reference.csv","screen_check.csv"):
        check_table(work/name,HERE/name)
    for block in BLOCKS:
        target = work/block
        target.mkdir()
        screen_selected.run(HERE/block,target)
        check_table(target/"exact.csv",HERE/block/"exact.csv")
    boundary.main(work)
    check_table(work/"boundary.csv",HERE/"full/boundary.csv")
    print("Verified archived screen, selected signs and boundary table",flush=True)


def authentication():
    """Tie both arms to their charges, the original baseline and the frozen gains."""
    import baseline, gains, screen
    archive = baseline.load()
    audit = read(HERE/"baseline_audit.json")
    assert len(archive)==audit["starts"]==720
    assert sum(x["winner"] for x in archive.values())==audit["selections_verified"]==240
    assert sum(len(x["losses"]) for x in archive.values())==audit["proposals"]==115920
    inherited = gains.centers()
    candidates = 0
    for block in BLOCKS:
        d = HERE/block
        fit,test = read(d/"fit.json"),read(d/"test.json")
        assert fit["build"]==test["build"]
        assert fit["build"]["manifest_sha256"]==digest(HERE/"manifest.json")
        assert test["selection_receipt_sha256"]==digest(d/"fit.json")
        assert test["baseline_zero"]["attempts_sha256"]==digest(d/"attempts.csv.gz")
        assert baseline.verify_test(d)==test["baseline_zero"]
        with (d/"starts.csv").open() as f:
            starts = list(csv.DictReader(f))
        with (d/"selection.csv").open() as f:
            choices = list(csv.DictReader(f))
        assert len(starts)==fit["started"]==3*len(choices)==3*fit["fits"]
        assert test["attempts"]==1152*(len(choices)-fit["infeasible"])
        assert fit["baseline_archive_exact_starts"]==len(starts)//2
        for r in choices:
            if r["arm"]=="baseline":
                assert archive[int(r["split"]),r["law"],r["policy"],int(r["seed"])]["winner"]
        for i in read(HERE/"manifest.json")["phases"][block]:
            path = d/"training"/f"{i:02d}"
            rows = [r for r in starts if int(r["split"])==i]
            with path.with_suffix(".csv").open() as f:
                assert rows==list(csv.DictReader(f)) and len(rows)==72
            with np.load(path.with_suffix(".npz"),allow_pickle=False) as arrays:
                for r in rows:
                    tag = ".".join(r[k] for k in ("arm","split","law","policy","seed"))
                    vals = arrays[tag+".validation"]
                    if r["arm"]=="baseline":
                        ref = archive[i,r["law"],r["policy"],int(r["seed"])]
                        assert np.array_equal(ref["losses"],arrays[tag+".scores"])
                        assert np.array_equal(ref["validation"],vals,equal_nan=True)
                        assert ref["hash"]==r["design_hash"] and ref["records_hash"]==r["records_hash"]
                        assert ref["gain_hash"]==r["gain_hash"]
                    if int(r["feasible"]):
                        g = np.array(json.loads(r["gain"]))
                        role = dict(law=r["law"],split=i,x=json.loads(r["x"]),gain_hash=r["gain_hash"])
                        rebuilt,_ = gains.checked_gain(role,inherited)
                        assert np.array_equal(rebuilt,g)
                        rho = screen.radii(r["law"],g)
                        assert max(abs(rho[j]-float(r["rho"+ms])) for j,ms in enumerate(("0","8")))<=TOL
                        if r["arm"]=="screened":
                            assert max(rho)<1 and np.array_equal(rho,arrays[tag+".radii"][int(r["best_at"])-1])
                        candidates += 1
        print(block,"zero-delay selected baseline matches C5 on",test["baseline_zero"]["attempts"],"attempts",flush=True)
    print("Verified 720 baseline starts and",candidates,"feasible candidate gains",flush=True)


def estimates(work,workers):
    import summary
    from checks import verify_fits
    for part in (1,2):
        paths = [HERE/n for n in BLOCKS[:part]]
        label = "pilot" if part==1 else "full"
        saved = HERE/"pilot/tables" if part==1 else HERE/"full"
        out = work/("summary_"+label)
        out.mkdir()
        msg=io.StringIO()
        with contextlib.redirect_stdout(msg):
            verify_fits.audit(paths,out)
        counts = json.loads(msg.getvalue())
        assert counts==json.loads((HERE/label/"fit_check.txt").read_text().splitlines()[0])
        print(label,"proposal and selection checks",counts,flush=True)
        summary.summarize(summary.load(paths),out,workers=workers)
        tables = list(TABLES)
        if part==2:
            with contextlib.redirect_stdout(io.StringIO()):
                details.main(paths,out)
            tables += ["guard_counts","near_unit","stability","run_counts"]
        comparisons = [check_table(out/(k+".csv"),saved/(k+".csv")) for k in tables]
        print(label,"tables",len(tables),"rows",sum(n for n,_ in comparisons),
              "maximum absolute difference",max(v for _,v in comparisons),flush=True)
        report=io.StringIO()
        with contextlib.redirect_stdout(report):
            readout.main(paths,out)
        assert report.getvalue()==(HERE/label/"EVIDENCE.md").read_text(),label
        audit = json.loads(subprocess.check_output(
            [sys.executable,"-B",str(HERE/"checks/verify_effects.py"),*map(str,paths),"--tables",str(saved)],
            text=True))
        expected=json.loads((HERE/label/"effect_check.txt").read_text().splitlines()[0])
        assert audit["max_abs_error"]<=TOL
        assert all(audit[k]==v for k,v in expected.items() if k!="max_abs_error")
        print(label,"independent pooled check",audit,flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,5),default=4,
                        help="parallel summary workers on Linux (default 4)")
    args = parser.parse_args()
    start=time.monotonic()
    with tempfile.TemporaryDirectory(prefix="rq2-") as td:
        work = Path(td)
        extract(work)
        authentication()
        for block in BLOCKS:
            ledger.development(HERE/block)
            ledger.check(HERE/block)
        screens(work)
        estimates(work,args.workers)
    print("PASS. RQ2 archive replay complete in %.1f s."%(time.monotonic()-start))


if __name__=="__main__":
    main()
