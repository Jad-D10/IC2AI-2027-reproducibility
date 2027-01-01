"""I/O, resource accounting and the unchanged benchmark interface."""
import os, sys, hashlib, json, tempfile, time, platform, subprocess, resource
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
import numpy as np
import scipy
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'data'
DEV=ROOT.parents[2]/'development'
HROOT=ROOT.parents[1]/'6_linear_study_run_of_record'
sys.path[:0]=[str(DEV),str(HROOT/'hinf_arm')]
import benchmark
import hinf_design as hd
PIN='79576f3fa478a69f77ba8f3b82c92accfb327c8d'
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def key(k):
    return hashlib.sha256(np.where(k==0,0,k).astype('<f8').tobytes()).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def write(path,x):
    with path.open('x') as f:
        print(json.dumps(x,indent=1,allow_nan=False,sort_keys=True),file=f)
def setup():
    workspace=tempfile.TemporaryDirectory()
    f,_,fx=benchmark.linear_setup(Path(workspace.name))
    os.chdir(ROOT)
    return workspace,f,fx
def group(i,phase):
    g=next(g for g in read(ROOT/'roster.json')['groups'] if g['split']==i and g['phase']==phase)
    return [c['id'] for c in g['cases']]
def charges():
    return dict(cpu=time.process_time(),wall=time.perf_counter(),
       child=sum(os.times()[2:4]),cgroup_cpu=int(Path('/sys/fs/cgroup/cpu.stat').read_text().split()[1])/1e6,
       uptime=float(Path('/proc/uptime').read_text().split()[0]))
def delta(start):
    return {k:t-start[k] for k,t in charges().items()}
def guard(upper=9500):
    t=charges()
    # Conservative pre-AL reading from the final AK check, before resumption.
    baseline=read(ROOT/'baseline.json')
    if t['cgroup_cpu']-baseline['cpu']>upper or t['uptime']-baseline['uptime']>15700:
        raise TimeoutError(t)
def incumbent(i):
    folder=HROOT/'runs/freeze'
    p=folder/f'split{i:02}_H.csv'
    c=read(HROOT/'hinf_arm/center.json')
    g=read(folder/'FREEZE.json')['gains'][p.name]
    k=np.loadtxt(p,delimiter=',')
    assert sha(p)==g['sha256'] and key(k)==g['key']
    x=np.array(g['x'])
    b,q=(np.r_[c['wb'],c['kappa']]*10.**x).reshape(2,4)
    axis=np.array([hd.parts(k[j,j::4],j,b[j],q[j],.004,.2) for j in range(4)])
    scale=axis[:,:2].max(axis=1)
    return k,dict(g,wb=b.tolist(),kappa=q.tolist(),scale=scale.tolist(),original_axis_peaks=axis.tolist())
def physical(f,k0,x):
    assert x.shape==(4,12) and np.max(abs(x))<=1
    return np.where(f.ON,k0*1.5**x,f.CROSS*x)
