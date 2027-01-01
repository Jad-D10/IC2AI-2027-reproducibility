"""Development-only search and measurement conventions."""
import hashlib
import json
import os
from pathlib import Path
import sys
import numpy as np
import roster

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = Path(os.environ["IC2AI_RUN"]).resolve()
assert __debug__ and OUT.is_relative_to(ROOT / ".runs") and OUT != ROOT / ".runs"
sys.path.insert(0, str(HERE.parent / "allocation"))
import common as c4
import measure
import solver

assert c4.OUT == OUT
LAWS, POLICIES, ARMS = c4.LAWS, c4.POLICIES, c4.ARMS
STARTS = dict(short=(17,34,51), first=(17,34,51), final=(68,85,102))
COUNTS = dict(short=161, first=1201, final=1201)
SPLITS = roster.N
BLOCK = 4
TRIM = 2.1*9.81/(6*1.5e-5*1.3e6)
QUALITY = ("Je", "V", "z", "roll", "pitch", "yaw", "S", "outside", "static", "D")
TRAIN = ("loss", "fail", "end_s", *QUALITY)
METRICS = (*QUALITY, "X", "peak")
ROSTER = json.loads((HERE / "roster.json").read_text())
digest = c4.digest


def read(path):
    return json.loads(path.read_text())


def save(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False)+"\n")
    tmp.replace(path)


def hash_array(a):
    return hashlib.sha256(np.asarray(a, dtype="<f8").tobytes()).hexdigest()


def stop_info(obs, L, info):
    """Verify the first crossing on the saved prefix. No trajectory score on a stop."""
    assert obs["fail"]
    n = round(obs["end_s"]/.002)+1
    phi, theta, ez = info[10:13]
    assert 1 <= n <= 6000
    flags = [abs(phi)>1.4, abs(theta)>1.4, abs(ez)>10]
    names = [s for s, f in zip(["roll", "pitch", "altitude"], flags) if f]
    if not info[0] or not np.isfinite(L[n-1, np.r_[0:30,38:42]]).all():
        names.append("nonfinite")
    assert names
    assert (np.abs(L[:n-1, 1:3]) <= 1.4).all()
    assert (np.abs(L[:n-1, 0]-L[:n-1, 4]) <= 10).all()
    assert all(np.isnan(obs[f]) for f in QUALITY)
    return dict(guard="+".join(names), end_s=obs["end_s"], state=[
        float(x) if np.isfinite(x) else None for x in (phi,theta,ez)])


def observe(t, sc, arm, delay, law_c, g):
    L, info = t.run(sc, law_c, arm, g=g, gamma=.01, exact=1, delay=delay, trace=True)
    o = measure.score(t, sc, L, info, "base", delay)
    err, n, ext = measure.check(t, arm, L, info)
    if o["fail"]:
        o.update(X=np.nan, peak=np.nan)
        guard = stop_info(o, L, info)
    else:
        assert n == 6000
        wc = L[:,22:28]
        o.update(X=np.sqrt(np.mean(np.sum((wc**2/1.3e6-TRIM)**2, axis=1))),
                 peak=np.max(abs(np.diff(wc, axis=0))))
        guard = None
        assert np.isfinite([o[k] for k in METRICS]).all()
    return o, guard, (err, n, ext), (L, info)


