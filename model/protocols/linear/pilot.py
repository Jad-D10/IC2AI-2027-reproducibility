# Portable imports for the exact pilot helpers below.
import os, sys, shutil, json, subprocess
from pathlib import Path
import numpy as np
SIM = Path(__file__).resolve().parents[2] / "simulator"

def source(name):
    return SIM / name

def read(p):
    return json.loads(p.read_text())


def diagonal_coordinates():
    return np.array(read(source("inputs/cost_center.json"))["x"])


def build(work):
    work.mkdir()
    items = ["tune.py", "engine.py", "build.py", "v2.h", "inputs/hexa_sim_mex.c"]
    items.extend(f"inputs/tuned_{n}.mat" for n in ("ABS", "SMC", "LQID", "USMC", "PID"))
    for name in items:
        dst = work / name
        dst.parent.mkdir(exist_ok=True)
        shutil.copyfile(source(name), dst)
    # Extract only the nominal local matrix function. Avoid the archive's top-level runs.
    s = source("stability.py").read_text()
    part = s[s.index("H=np.r_"):s.index("rows=[]")]
    (work / "local_matrix.py").write_text("from engine import *\ncontrols = {}\n"+part)
    subprocess.run([sys.executable, "-B", "build.py"], cwd=work, check=True)


def initialize(work):
    global v4, linear
    os.chdir(work)
    sys.path.insert(0, str(work))
    import tune as v4
    import local_matrix as linear
    assert Path(v4.__file__).resolve() == work / "tune.py"
