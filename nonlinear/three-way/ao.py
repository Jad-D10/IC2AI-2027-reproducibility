"""AO shared simulator, pinned AN code, data paths and guardrails."""
import os
import sys
from pathlib import Path
BASE=Path(__file__).resolve().parent
os.environ.setdefault('AN_RUN','ao')
sys.path.insert(0,str(BASE.parent/'flux-budget-AN'))
from assess import *
from cma import proposal_matrix
import importlib.util
from itertools import product
sys.path.insert(0,str(DEV/'protocols/historical'))
import bridge
import khanafer
from historical import LAWS

PIN='020aa5f1d580d0b1e523bdec02d6a2cf217332a1'
C8=ROOT/'ic2ai/campaign8/comparison'
CODES={'ABS-K':'ABS-R','SMC-K-':'SMC-R','SMC-K+':'SMC-Rc'}
DISPATCH={k:LAWS[v] for k,v in CODES.items()}
assert DISPATCH=={'ABS-K':'ABS-23','SMC-K-':'SMC-23-print','SMC-K+':'SMC-23-cancel'}
assert khanafer.LAWS[:3]==tuple(DISPATCH.values())
ARMS=['M','K','S']
PAIRS=[('K','S'),('M','S'),('M','K')]
MODES=('equal','scaled')
FROZEN=BASE/'frozen'
EVID=BASE/'evidence'
RES=BASE/'results'

def read(p):
    return json.loads(p.read_text())

def certify_an():
    assert digest(HERE/'SHA256SUMS')=='52d29987af2fe9460b7b5948d9224bebb8fedd9a3a69d65638bb2ea4a48e295c'
    for line in (HERE/'SHA256SUMS').read_text().splitlines():
        h,p=line.split()
        assert digest(HERE/p)==h,p
    pre=read(LOCK/'preflight.json')
    assert all(digest(ROOT/k)==h for k,h in pre['inputs'].items())

def build():
    inputs=prepare()
    assert inputs['flight_c']==read(LOCK/'preflight.json')['flight_c']
    os.chdir(SIM)
    study.solver.build()
    hashes=bridge.build(SIM)
    os.chdir(BASE)
    old=read(C8/'pretest/build.json')['native']
    print('C8 hashes',hashes,'C8 reference',old,flush=True)
    assert hashes['c8.c']==old['c8.c']
    return dict(native=hashes,reference=old,flight_c=inputs['flight_c'],flight_so=inputs['flight_so'],
                cross=digest(SIM/'cross.c'),python=sys.version,numpy=np.__version__)

def engines():
    t=engine()
    os.chdir(SIM)
    spec=importlib.util.spec_from_file_location('c8_engine',SIM/'c8_engine.py')
    historical=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(historical)
    os.chdir(BASE)
    for field in ('J','A','Ai','G','W','Ab','dt','m'):
        assert np.array_equal(getattr(t,field),getattr(historical,field))
    return t,historical

def evaluate(t,h,sc,law,g,d=0):
    if law in DISPATCH:
        return observe(h,sc,DISPATCH[law],np.asarray(g),d)
    return observe(t,sc,law,np.asarray(g),d)

def gid(law,g):
    return law+'@'+study.hash_array(g)
