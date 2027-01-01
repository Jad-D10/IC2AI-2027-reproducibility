"""Regenerate the six sensitivity graphics in scratch space and compare their bytes."""
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]/"sensitivities"


def compare(generated, original):
    data = generated.read_bytes()
    if data != original.read_bytes():
        raise ValueError(f"Different figure bytes for {original.name}. Check fonts and rendering dependencies.")
    print("Matched", original.relative_to(ROOT), hashlib.sha256(data).hexdigest())


def check(tmp):
    env = dict(os.environ, MPLCONFIGDIR=str(tmp/"mpl"), XDG_CACHE_HOME=str(tmp/"cache"),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    python = [sys.executable, "-B"]
    one, two = ROOT/"rq1", ROOT/"rq2"
    subprocess.run([*python, one/"checks/figure.py", one/"evidence"], cwd=tmp, env=env, check=True)
    for name in ("objective.pdf", "objective.png"):
        compare(tmp/name, one/name)
    for folder, splits in (("pilot/tables", 3), ("full", 20)):
        work = tmp/folder
        work.mkdir(parents=True)
        for name in ("interactions.csv", "contrasts.csv"):
            shutil.copyfile(two/folder/name, work/name)
        subprocess.run([*python, two/"checks/figure.py", work, "--splits", str(splits)],
                       cwd=tmp, env=env, check=True)
        for name in ("interaction.png", "paired.png"):
            compare(work/name, two/folder/name)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as td:
        check(Path(td))
