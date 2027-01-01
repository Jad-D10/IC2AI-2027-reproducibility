"""Build the lexicographic allocator and load its allocation check."""
import ast
import ctypes
import subprocess
from itertools import product
from pathlib import Path
import numpy as np
from common import RUNTIME, REF

def enable():
    import engine as e
    assert len(e.allocs) == 5
    e.allocs.append("LEX")
    f = ctypes.CDLL(str(RUNTIME / "cross.so")).flight
    f.argtypes, f.restype = e.f.argtypes, e.f.restype
    e.f = f


def build():
    text = Path("flight.c").read_text()
    # Same boxqp as V4 cold CLS for the first stage, only on exterior holds.
    # Nominal map has opposite moment columns and common thrust. Fixing the
    # three pair differences and total sum fixes the achieved wrench. Minimize
    # squared norm over the remaining pair sums via a common clipped level.
    inserts = [
        ("(al == 2 && sat)", "((al == 2 || al == 5) && sat)"),
        ("if (al == 1) { kb", "if (al == 1 || al == 5) { kb"),
        ("iter = boxqp(G, hh, kb, st);", """iter = boxqp(G, hh, kb, st);
            if (al == 5) {
                double total = 0, lo = 0, hi = 2, d[3];
                for (i=0; i<3; ++i) {
                    total += kb[i]+kb[i+3];
                    d[i] = kb[i]-kb[i+3];
                }
                /* Bisection for three bounded sums. */
                for (int step=0; step<55; ++step) {
                    double level = (lo+hi)*.5, sum = 0;
                    for (i=0; i<3; ++i)
                        sum += clip(level, fabs(d[i]), 2-fabs(d[i]));
                    if (sum < total) lo = level;
                    else hi = level;
                }
                for (i=0; i<3; ++i) {
                    double sum = clip((lo+hi)*.5, fabs(d[i]), 2-fabs(d[i]));
                    kb[i]   = clip((sum+d[i])*.5, 0, 1);
                    kb[i+3] = clip((sum-d[i])*.5, 0, 1);
                }
            }""")]
    for old, new in inserts:
        assert text.count(old) == 1
        text = text.replace(old, new)
    Path("cross.c").write_text(text)
    subprocess.run(["gcc", "-O3", "-std=c99", "-fPIC", "-shared", "-ffp-contract=off",
                    "cross.c", "-lm", "-o", "cross.so"], check=True)


def oracle(t):
    # Reuse only the two numerical functions from Job B. The legacy plant,
    # archived MATLAB interface and their import-time dependencies stay out.
    src = ast.parse(REF.read_text())
    funcs = [f for f in src.body if isinstance(f, ast.FunctionDef) and f.name in ("faces", "peak")]
    scope = dict(np=np, product=product, W=t.W, A=t.Ab, Ai=t.Ai)
    exec(compile(ast.Module(body=funcs, type_ignores=[]), str(REF), "exec"), scope)
    return scope["faces"]


