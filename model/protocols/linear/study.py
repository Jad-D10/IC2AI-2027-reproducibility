"""Development-only linear indexing, masks and receipts."""
import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
PAIRS = dict(D=(), P=(12,), A=(12, 13, 23), Z=(1, 2, 12), T=(1, 12, 23),
             F=(1, 2, 3, 12, 13, 23))
EYE = np.eye(4, dtype=bool)
OFF = ~EYE


def mask(name):
    m = EYE.copy()
    for pair in PAIRS[name]:
        i, j = divmod(pair, 10)
        m[i, j] = m[j, i] = True
    return m


def expand(m):
    assert m.shape == (4, 4) and np.diag(m).all()
    return np.tile(m, 3)


def norms(k):
    return np.linalg.norm(k.reshape(4, 3, 4), axis=1)


def links(m):
    return " ".join(f"{i}{j}" for i, j in zip(*np.nonzero(m & OFF)))


def rng(*seed):
    return np.random.default_rng(list(seed))


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_text())


def put(p, obj, indent=None):
    p.parent.mkdir(parents=True, exist_ok=True)
    if p.exists():
        raise FileExistsError(p)
    partial = p.with_suffix(".partial")
    partial.write_text(json.dumps(obj, sort_keys=True, indent=indent, allow_nan=False) + "\n")
    partial.rename(p)


def variates(key):
    seed = 90000 + 37*key
    v = []
    for _ in range(40):
        seed = seed*16807 % 2147483647
        v.append(seed/2147483647)
    return np.array(v[7:])


def ordinary(key):
    v = variates(key)
    j = np.array([.031, .034, .064])*(.8+.5*v[2:5])
    return j.sum()-2*j.max() >= .001 and v[12:17].max() <= .5


