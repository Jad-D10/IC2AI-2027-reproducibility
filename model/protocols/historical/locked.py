"""Data contracts and validation-only selection. No simulator imports."""
from pathlib import Path
from itertools import product
import hashlib
import json
import math
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CONFIG = json.loads((HERE / "manifest.json").read_text())
SEEDS = CONFIG["stage_seeds"]
FACTOR = CONFIG["activity_factor"]
def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def encode(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":"), allow_nan=False)


def new(path, item):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("x") as f:
        f.write(encode(item) + "\n")


def key(row):
    return f"{row['law']}/{row['split']:02d}/{row['seed']}"


def validation(row):
    v = row["validation"]
    require(len(v) == 16, "validation count")
    require(all(x is None or (len(x) == 3 and np.isfinite(x).all() and min(x) > 0)
                for x in v), "validation must contain [Je,V,X] or null per stop")
    return np.array([x if x is not None else [np.nan]*3 for x in v])


def free(pool):
    # All-stop and partial-stop cases still get a fixed unrestricted comparison.
    def rank(r):
        a = validation(r)
        stopped = int(np.isnan(a[:, 0]).sum())
        cost = np.nanmean(a[:, 0]) if stopped < 16 else math.inf
        return stopped, cost, r["seed"]
    return min(pool, key=rank)


def select(left, right):
    """Return a pair lock in first/base order, with explicit empty support."""
    options = []
    limits = []
    unique = set()
    complete = 0
    for l, r in product(left, right):
        x, y = validation(l), validation(r)
        if np.isnan([x, y]).any():
            continue
        complete += 1
        ratio = x[:, 1:] / y[:, 1:]
        limits.append(float(np.sort(np.maximum(ratio, 1/ratio).max(axis=1))[7]))
        hits = int(((ratio >= 1/FACTOR) & (ratio <= FACTOR)).all(axis=1).sum())
        if hits >= CONFIG["min_joint_of_16"]:
            unique.add((tuple(l["gains"]), tuple(r["gains"])))
            options.append((x[:, 0].mean() + y[:, 0].mean(), l["seed"], r["seed"],
                            key(l), key(r), hits))
    win = min(options) if options else None
    return dict(pool=len(left)*len(right), complete=complete, eligible=len(options),
                unique_eligible=len(unique), closest_factor=min(limits) if limits else None,
                unique_pool=len({tuple(x["gains"]) for x in left})*len({tuple(x["gains"]) for x in right}),
                free=[key(free(left)), key(free(right))],
                joint=list(win[3:5]) if win else None, hits=win[-1] if win else None)


