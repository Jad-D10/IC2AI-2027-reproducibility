"""One build directory per development run."""
import os
import sys
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REF = Path(__file__).with_name("reference.py")
OUT = Path(os.environ["IC2AI_RUN"]).resolve()
assert OUT.is_relative_to(ROOT / ".runs")
LAWS = ("PID", "LQI-F", "ABS-S", "ABS-M", "SMC-S", "SMC-M")
POLICIES = ("PIS", "RLS")
ARMS = ("PIS", "LEX", "RLS")
RUNTIME = OUT / "sim"


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def engine():
    os.chdir(RUNTIME)
    sys.path.insert(0, str(RUNTIME))
    import tune
    assert tune.selected() == .01
    return tune


