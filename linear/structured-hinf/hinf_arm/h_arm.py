"""H-infinity arm "H" for the 12-split restricted linear study (Layout B handoff).

Adds one arm to the archived C5-M linear study WITHOUT editing its files:
the archived fit/validate modules are imported unchanged and only the five
arm-dispatch helpers (family, parent, coordinates, base, decode) and mask()
are wrapped so that arm "H" is understood. Every other arm behaves exactly as
in the archive.

Arm H (pre-registered, see PREREG_H.md):
  free variables x in [-1,1]^8, (wb_i, kappa_i) = center * 10**x
  gains K = structured H-inf synthesis per axis (hinf_design.design, fast=True,
  tau=0.004, dg=0.2), exported as a diagonal 4x12 matrix on (xi, e, e_dot).
  A failed synthesis is a decode rejection (cost 100, zero flight calls).
  Seed family index 2. Search, budget, admission, accounting and validation
  are the archived ones. Selection uses the split's historical diagonal
  reference K0 (D stage 0 slot 0) as the validation activity cap.

Usage (from the handoff root, inside its venv):
  python -B ../hinf_arm/h_arm.py plumbing OUT
  python -B ../hinf_arm/h_arm.py fit OUT SPLIT STAGE
  python -B ../hinf_arm/h_arm.py select OUT SPLIT STAGE
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = Path.cwd()
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT))

import numpy as np
import hinf_design as HD
import benchmark as B

ARM = "H"
TAU_W3, DG = .004, .2
CENTER = json.loads((HERE / "center.json").read_text())
CWB, CKAP = np.array(CENTER["wb"]), np.array(CENTER["kappa"])


def synth(x):
    x = np.asarray(x, float)
    assert x.shape == (8,) and np.all(np.abs(x) <= 1)
    K, info = HD.design(CWB * 10**x[:4], CKAP * 10**x[4:], TAU_W3, DG, fast=True)
    if not all(i["ok"] for i in info) or max(i["hard"] for i in info) > 1.005:
        raise ValueError("synthesis failed")
    g = HD.to_lqid(K)
    if not np.all(np.isfinite(g)):
        raise ValueError("nonfinite gain")
    return g


def install(f, val):
    st = sys.modules["study"]
    old = dict(family=f.family, parent=f.parent, coordinates=f.coordinates,
               base=f.base, decode=f.decode, mask=f.mask)
    f.family = lambda arm: 2 if arm == ARM else old["family"](arm)
    f.parent = lambda arm: ARM if arm == ARM else old["parent"](arm)
    f.coordinates = lambda arm, support: np.arange(8) if arm == ARM else old["coordinates"](arm, support)
    f.base = lambda arm: np.zeros(8) if arm == ARM else old["base"](arm)
    f.decode = lambda arm, x: synth(x) if arm == ARM else old["decode"](arm, x)
    f.mask = lambda name: st.EYE.copy() if name == ARM else old["mask"](name)
    return f, val


def setup(out):
    f, val, fx = B.linear_setup(out)
    install(f, val)
    return f, val, fx


def plumbing(out):
    """Exercise decode, admission and one flight on NON-roster scenarios only."""
    f, val, fx = setup(out)
    import time
    from time import perf_counter
    t = perf_counter(); g = f.decode(ARM, np.zeros(8)); ts = perf_counter() - t
    t = perf_counter(); r = fx.radii(g); tr = perf_counter() - t
    sc = fx.p.v4.scenario("random", 7)          # label 7: not a development or panel ID
    t = perf_counter(); res = fx.p.v4.run(sc, "LQID", "RLS", exact=1, delay=0, g=g, gamma=.01); tf = perf_counter() - t
    print("center synthesis %.2fs radii %s (%.2fs) one flight %.3fs fail=%d" % (ts, np.round(r, 6), tr, tf, int(res["fail"])))
    rngl = np.random.default_rng(0); n = 0; tt = perf_counter(); bad = 0
    for _ in range(10):
        try:
            gg = f.decode(ARM, rngl.uniform(-1, 1, 8)); rr = fx.radii(gg); n += 1; bad += int(max(rr) >= 1)
        except ValueError:
            bad += 1
    print("10 random decodes: %.2fs each, %d rejected" % ((perf_counter() - tt) / 10, bad))


def fit(out, i, stage):
    f, val, fx = setup(out)
    for st in range(stage + 1):
        f.development(out, i, ARM, st)
        val.evaluate(out, i, ARM, st)
    print("fit done", i, stage)


def reference(out, i):
    """K0 reference validation record: stage 0 slot 0 of the archived D procedure."""
    f, val, fx = setup(out)
    f.development(out, i, "D", 0)
    val.evaluate(out, i, "D", 0)
    ref = val.load(out, i, "D", 0)["offers"][0]
    assert ref["stage"] == 0 and ref["slot"] == 0 and ref["valid"]
    return f, val, ref


def select(out, i, stage):
    f, val, ref = reference(out, i)
    cands = [o for st in range(stage + 1) for o in val.load(out, i, ARM, st)["offers"]]
    cap = ref["avg"]["TV"]
    ok = [v for v in cands if v["valid"] and v["avg"]["TV"] <= cap]
    choice = min(ok, key=lambda v: (v["avg"]["Je"], v["avg"]["TV"], v["stage"], v["slot"])) if ok else None
    rec = dict(split=i, stage=stage, arm=ARM, cap_TV=cap, n_offers=len(cands), n_eligible=len(ok),
               choice=choice)
    f.put(out / f"H-choice-{i:02}-{stage}.json", rec, indent=2)
    print(json.dumps({k: v for k, v in rec.items() if k != "choice"}),
          None if choice is None else (choice["stage"], choice["slot"], choice["avg"]["Je"], choice["avg"]["TV"]))


if __name__ == "__main__":
    cmd, out = sys.argv[1], Path(sys.argv[2]).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if cmd == "plumbing":
        plumbing(out)
    elif cmd == "fit":
        fit(out, int(sys.argv[3]), int(sys.argv[4]))
    elif cmd == "select":
        select(out, int(sys.argv[3]), int(sys.argv[4]))
    else:
        raise SystemExit(__doc__)
