"""Add the historical controllers to a private C5-X runtime, leaving archives intact."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np

if __package__:
    from .khanafer import LAWS, hand, triples
else:
    from khanafer import LAWS, hand, triples

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
C5 = ROOT / "protocols/main"
PINS = json.loads((C5 / "source_hashes.json").read_text())
OUTPUT = ("c8.c", "c8.so", "c8_engine.py")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def checked(runtime):
    r = Path(runtime).resolve()
    if not r.is_relative_to(ROOT / ".runs"):
        raise ValueError("Use a prepared runtime under .runs/")
    if digest(r / "cross.c") != PINS["preflight"]["cross_c"]:
        raise ValueError("Requires the C5-X version of cross.c")
    for name, value in PINS["sha256"].items():
        if name.startswith("sim/") and name.endswith((".py", ".h", ".mat")):
            if digest(r / name[4:]) != value:
                raise ValueError(f"Changed input {name}")
    return r


def replace(s, old, new, count=1):
    if s.count(old) != count:
        raise ValueError(f"Source context changed at {old!r}")
    return s.replace(old, new)


def source(runtime):
    """Keep the pin-checked Dec23 algebra. Change dispatch, gate, sign and logging."""
    c = (runtime / "cross.c").read_text()
    c = replace(c, "if(id>=7)", "if(id>=7 && id<=10)")
    # 11=ungated, 14=gated, 15=frozen. Both ABS initialization and dispatch.
    c = replace(c, "if (id == 2)", "if (id == 2 || id == 11 || id == 14 || id == 15)", 2)
    c = replace(c, "if (id==2) for", "if (id==2 || id==11 || id==14 || id==15) for")
    c = replace(c, "go = keep(-z2[i],", "go = id==11 ? 1. : id==15 ? 0. : keep(-z2[i],")
    c = replace(c, "if (id == 3)", "if (id == 3 || id == 12 || id == 13)")
    # The temporary negative coefficient is seen by inverse_dynamics only.
    # Never change the drag in dynamics or in the vertical channel.
    c = replace(c, "inverse_dynamics(acc, dy, cc, p, tau);\n    } else {",
                """Par inv = *p;
        if (id == 12) inv.kfa = -p->kfa;
        inverse_dynamics(acc, dy, cc, &inv, tau);
    } else {""")
    # All original signal column numbers retained. Save all 11 estimates + pad.
    marker = "        controller(id, vec,"
    c = replace(c, marker, """        if (id==11 || id==14 || id==15) {
            for(i=0;i<8;i++) L[k+N*(30+i)]=s[i];
            for(i=0;i<4;i++) L[k+N*(42+i)]=s[8+i];
        }
""" + marker)
    py = (runtime / "engine.py").read_text()
    py = replace(py, "Path('flight.so')", "Path('c8.so')")
    py = replace(py, "'CLSW','IDEAL']", "'CLSW','IDEAL','LEX']")
    py = replace(py, "'SMC-S','SMC-M']", "'SMC-S','SMC-M']+" + repr(list(LAWS)))
    py = replace(py, "12,13,12,9]", "12,13,12,9]+[12]*5")
    py = replace(py, "(N,42)", "(N,46)")
    return c, py


def build(runtime):
    r = checked(runtime)
    c, py = source(r)
    (r / "c8.c").write_text(c)
    (r / "c8_engine.py").write_text(py)
    subprocess.run(["gcc", "-O3", "-std=c99", "-fPIC", "-shared", "-ffp-contract=off",
                    "c8.c", "-lm", "-o", "c8.so"], cwd=r, check=True)
    hashes = {name: digest(r / name) for name in OUTPUT}
    (r / "c8.json").write_text(json.dumps(hashes, indent=2)+"\n")
    return hashes


def enable(study, *, centers=None):
    """Call once per process before capturing run/decode. Returns the V4 tune module.

    'study' is protocols/main/study.py imported as in README.
    No tuning center for the additional names is registered by default.
    """
    if not __debug__:
        raise RuntimeError("C5-X checks require Python assertions")
    r = checked(study.c4.RUNTIME)
    hashes = json.loads((r / "c8.json").read_text())
    if any(digest(r / name) != hashes[name] for name in OUTPUT):
        raise ValueError("C8 build mismatch")
    c, py = source(r)
    if (r / "c8.c").read_text() != c or (r / "c8_engine.py").read_text() != py:
        raise ValueError("Rebuild the runtime with the current bridge")
    t = study.c4.engine()  # changes cwd to runtime
    if getattr(t, "c8_enabled", False) or Path(t.__file__).resolve().parent != r:
        raise RuntimeError("Use one fresh C5-X runtime per interpreter")
    if "LEX" not in t.allocs:
        study.solver.enable()
    spec = importlib.util.spec_from_file_location("c8_engine", r / "c8_engine.py")
    extra = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(extra)
    old = t.run

    def run(sc, c, al="RLS", exact=1, gamma=None, delay=0, shape=0, init=1,
            g=None, priority=(1, 3, 3, 1), trace=False):
        if c not in LAWS:
            return old(sc, c, al, exact, gamma, delay, shape, init, g, priority, trace)
        if exact != 1 or shape != 0:
            raise ValueError("Use exact=1 and shape=0 for the common-plant adapter")
        if len(sc[0]) % 50 or len(sc[0]) == 0:
            raise ValueError("Expected a positive whole number of 50-tick noise holds")
        if gamma is None and al == "RLS":
            gamma = .01
        gains = hand(c) if g is None else triples(g).ravel()
        return extra.run(sc, c, al, exact, gamma, delay, shape, init, gains, priority, trace)

    for name, gains in (centers or {}).items():
        if name not in LAWS:
            raise ValueError(f"Not a reconstruction: {name}")
        t.base[name] = triples(gains).ravel().copy()
    t.run = run
    t.c8_enabled = True
    return t


