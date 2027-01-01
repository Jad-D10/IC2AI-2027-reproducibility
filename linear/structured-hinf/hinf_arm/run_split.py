"""Run one linear split end to end: reference D stage 0, CD 0-3, CF 1-3, H 0-3,
with validation after each stage, then the three selections.

Resumable: archived receipts in ROOT/splitNN are reused. The simulator is
compiled into a fresh temporary folder on every launch, because the archived
build refuses to reuse an existing one.

Run from IC2AI-tuning-handoff:  python -B ../hinf_arm/run_split.py ROOT SPLIT
"""
import json
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import h_arm

i = int(sys.argv[2])
root = Path(sys.argv[1]).resolve() / f"split{i:02}"
root.mkdir(parents=True, exist_ok=True)
if (root / "selection.json").exists():
    print("split", i, "already finished", flush=True)
    raise SystemExit(0)
f, val, fx = h_arm.setup(Path(tempfile.mkdtemp(prefix=f"hinf-build-{i:02}-")))
t0 = time.time()


def log(*a):
    print(time.strftime("%H:%M:%S"), f"split {i}", *a, "(%.0fs)" % (time.time() - t0), flush=True)


for arm in ("CD", "CF"):
    for args in val.chain(i, arm, 3):
        f.development(root, *args)
        val.evaluate(root, *args)
    log(arm, "done")
f.development(root, i, "D", 0)
val.evaluate(root, i, "D", 0)
log("D stage 0 (reference) done")
for st in range(4):
    f.development(root, i, h_arm.ARM, st)
    val.evaluate(root, i, h_arm.ARM, st)
    log("H stage", st, "done")

out = {}
for arm in ("CD", "CF"):
    s = val.selected(root, i, arm, 3, cap=1.)
    out[arm] = dict(stage=s["stage"], slot=s["slot"], arm=s["arm"], key=s["key"], avg=s["avg"])
ref = val.load(root, i, "D", 0)["offers"][0]
assert ref["stage"] == 0 and ref["slot"] == 0 and ref["valid"]
cands = [o for st in range(4) for o in val.load(root, i, h_arm.ARM, st)["offers"]]
cap = ref["avg"]["TV"]
ok = [v for v in cands if v["valid"] and v["avg"]["TV"] <= cap]
h = min(ok, key=lambda v: (v["avg"]["Je"], v["avg"]["TV"], v["stage"], v["slot"])) if ok else None
out["H"] = None if h is None else dict(stage=h["stage"], slot=h["slot"], key=h["key"], avg=h["avg"])
out["H_eligible"] = f"{len(ok)}/{len(cands)}"
out["cap_TV"] = cap
out["reference_avg"] = ref["avg"]
f.put(root / "selection.json", out, indent=2)
log("SELECTED")
