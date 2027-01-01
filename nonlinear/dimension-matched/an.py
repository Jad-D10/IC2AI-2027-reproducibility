"""Common paths, build and numerics for the AN task. Run Python with -B."""
import os
for env in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
    os.environ[env] = '1'
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time
import numpy as np

HERE = Path(__file__).resolve().parent
DEV, ROOT = HERE.parent, HERE.parents[1]
OUT = DEV / '.runs' / os.environ.get('AN_RUN','an')
assert __debug__ and OUT.parent.resolve() == DEV / '.runs' and OUT.name not in ('', '..')
os.environ['IC2AI_RUN'] = str(OUT)
sys.path[:0] = [str(DEV/'protocols/main'), str(ROOT/'ic2ai/campaign8/protocol')]
import study
import locked
SIM = OUT / 'sim'
FITS = study.ROSTER['fits']
STAGES = ('short','first','final')
DIMS = {'ABS-S':12, 'ABS-M':13, 'SMC-S':12, 'SMC-M':9}
SEEDS = study.STARTS
B = dict(short=483,first=3603,final=7206)
E = ('z','roll','pitch','yaw')
METRICS = ('Jt','Je',*E,'V','X')
def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def write(path, data):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('x') as out:
        json.dump(data, out, allow_nan=False, sort_keys=True, separators=(',',':'))
        out.write('\n')

def table(path, rows):
    with path.open('x') as out:
        w = csv.DictWriter(out, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def cpu():
    return int(Path('/sys/fs/cgroup/cpu.stat').read_text().split()[1])/1e6

def guard(limit=9000):
    if cpu() > limit or time.time() > float(os.getenv('AN_DEADLINE','inf')):
        raise TimeoutError('AN resource guard')

def prepare():
    OUT.mkdir(parents=True)
    shutil.copytree(DEV/'simulator',SIM)
    subprocess.run([sys.executable,'-B','build.py'], cwd=SIM,check=True)
    sys.path.insert(0,str(DEV))
    import benchmark
    benchmark.check_main(study)
    paths = [p for loc in [DEV/'simulator',DEV/'protocols/main',DEV/'protocols/allocation',
                           ROOT/'ic2ai/campaign8/protocol'] for p in loc.rglob('*')
             if p.is_file() and p.suffix in ('.py','.mat','.json','.c','.h','.txt')]
    return dict(inputs={str(p.relative_to(ROOT)):digest(p) for p in paths},
                flight_c=digest(SIM/'flight.c'),flight_so=digest(SIM/'flight.so'))

def engine():
    t = study.c4.engine()
    os.chdir(HERE)
    assert {k:len(t.base[k]) for k in DIMS} == DIMS
    return t

def observe(t,sc,law,g,delay=0):
    o,stop,(res,n,_),_ = study.observe(t,sc,'RLS',delay,law,g)
    row = dict(stop=stop,residual=res,samples=n,loss=o['loss'])
    if stop is None:
        row.update({k:o[k] for k in study.METRICS})
        row['Jt'] = np.mean([o[k] for k in E]/np.sqrt(12)/[.10,.02,.02,.03])
    return row

def cell(row):
    return None if row['stop'] else [row[k] for k in ('Je','V','X')]

def counts(law,stage):
    d = DIMS[law]
    n = (B[stage]*d+6)//12
    if stage == 'final':
        n -= (B['first']*d+6)//12
    return [n//3+int(k<n%3) for k in range(3)]
