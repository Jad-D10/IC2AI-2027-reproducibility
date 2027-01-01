"""Shared C8 numerical contract. One runtime per launch. No test panel access here."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[k]='1'
import sys, csv, gzip, io, json, time, subprocess, hashlib
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import scipy
if not __debug__:
    raise RuntimeError('Assertions required')
HERE=Path(__file__).resolve().parent
DEV=HERE.parent
C8=DEV.parent/'ic2ai/campaign8'
DATA=HERE/'evidence'
sys.path.insert(0,str(DEV))
import benchmark
from cma import proposal_matrix

AE,AT=1.267424062366226,0.588104395027724
FACTOR=AE/AT
assert FACTOR==2.1551004771975526
DIMS={'ABS-S':12,'ABS-M':13,'ABS-K':12,'SMC-S':12,'SMC-M':9,'SMC-K-':12,'SMC-K+':12}
SEEDS=(17,34,51)
KMAP={'ABS-K':'ABS-R','SMC-K-':'SMC-R','SMC-K+':'SMC-Rc'}
DISPATCH={'ABS-K':'ABS-23','SMC-K-':'SMC-23-print','SMC-K+':'SMC-23-cancel'}
FIELDS=['Jt','Je','z','roll','pitch','yaw','V','X','S','lower','upper','outside','static','D','peak','speed_rms','thrust_rms','Mx_rms','My_rms','Mz_rms']
PLAN=json.loads((DEV/'protocols/main/roster.json').read_text())['fits']
assert PLAN==json.loads((C8.parent/'campaign5/matched/roster.json').read_text())['fits']
def now():
    return datetime.now(timezone.utc).isoformat()
def digest(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):
    p.write_text(json.dumps(x,sort_keys=True,allow_nan=False,indent=2)+'\n')
def key(i,law,seed):
    return f'{KMAP.get(law,law)}/{i:02}/{seed}'
def makecsv(p,rows):
    with (gzip.open(p,'xt',compresslevel=5) if p.suffix=='.gz' else p.open('x')) as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def setup():
    global study,q,t,metrics,adapter,centers
    subprocess.run(['sha256sum','--quiet','-c','inputs.sha256'],cwd=HERE,check=True)
    for line in (DEV/'SHA256SUMS').read_text().splitlines():
        h,name=line.split(maxsplit=1)
        if name.startswith(('benchmark.py','simulator/','protocols/main/','protocols/allocation/','protocols/historical/')):
            assert digest(DEV/name)==h,name
    out=benchmark.outdir('rq1')
    study,q,t,metrics,_,adapter=benchmark.main_setup(out,historical=True)
    os.chdir(HERE)
    centers={law:np.array(t.base[DISPATCH.get(law,law)]) for law in DIMS}
    for law,n in DIMS.items():
        assert centers[law].shape==(n,) and (centers[law]>0).all()
        if law in KMAP:
            assert np.array_equal(centers[law],centers[law[:3]+'-S'])
    assert t.dt==.002 and study.STARTS['short']==SEEDS
    assert metrics.RATIOS+metrics.LEVELS==FIELDS
    build=json.loads((out/'sim/c8.json').read_text())
    pre=json.loads((C8/'comparison/pretest/build.json').read_text())
    assert build['c8.c']==pre['native']['c8.c']
    return dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,
                gcc=subprocess.check_output(['gcc','-dumpfullversion'],text=True).strip(),
                native=build,agreement={k:v==pre['native'][k] for k,v in build.items()},
                centers={k:v.tolist() for k,v in centers.items()},input_digest=digest(HERE/'inputs.sha256'))
def trace(sc,law,g,d):
    return t.run(sc,DISPATCH.get(law,law),'RLS',exact=1,gamma=.01,delay=d,init=1.,shape=0,g=g,trace=True)
def loss(row,arm):
    if row['stop']:
        return 100.-50.*row['end_s']/12
    return (row['Je'] if arm=='E' else FACTOR*row['Jt'])+row['V']/5000.
def validate(arm,i,law,seed,g):
    rows=[]
    for k in PLAN[i-1]['validation']:
        sc=q.scenario(k)
        for d in (0,4):
            row=metrics.reduce_trace(t,sc,trace(sc,law,g,d),d)
            assert 'nonfinite' not in row['stop']
            rows.append(dict(training=arm,split=i,law=law,seed=seed,id=k,delay=d,
                loss=loss(row,arm),**({'at_stop':None}|row)))
    return rows
def train_score(sc,law,g,d,arm):
    z=trace(sc,law,g,d)
    o=metrics.training(t,sc,z,d)
    if o['fail']:
        r=metrics.reduce_trace(t,sc,z,d)
        assert r['stop'] and 'nonfinite' not in r['stop']
        assert o['loss']==loss(r,arm)
        return [o['loss'],1,r['end_s']]+[np.nan]*7,r
    axes=np.array([o[k] for k in metrics.AXES])
    jt=float(np.mean(axes/np.sqrt(12.)/metrics.CONFIG['rms_scales']))
    cost=(FACTOR*jt if arm=='T' else o['Je'])+o['V']/5000.
    return [cost,0,o['end_s'],o['Je'],jt,o['V'],*axes],None
