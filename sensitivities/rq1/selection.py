"""Validation-only C8 short selection with crossed training and ranking metrics.

select(candidates) accepts a complete E archive or both complete E and T
archives. Keys are (fit, split, law, seed). Each record contains g and a
16-by-6 validation array [loss, Je, V, X, fail, Jt] in common case/delay
order. No training or held-out score enters a ranking. Values returned are
lists of CSV-ready rows keyed by filename stem. None denotes a missing value.

Choices identify candidates by (procedure[0], split, first/base, *_seed).
Counts of complete or eligible options always describe the joint rule's
3-by-3 pool, even on a free row. For either rule hits is the number of
joint V and X hits of the actual selected pair, blank if incomplete/absent.
"""
import hashlib
from itertools import product
import math

import numpy as np

PROCEDURES = ("EE", "ET", "TE", "TT")
RULES = ("free", "joint")
DIMS = {"ABS-S": 12, "ABS-M": 13, "ABS-K": 12,
        "SMC-S": 12, "SMC-M": 9, "SMC-K-": 12, "SMC-K+": 12}
LAWS = tuple(DIMS)
PAIRS = (("ABS-M", "ABS-S"), ("ABS-M", "ABS-K"), ("ABS-K", "ABS-S"),
         ("SMC-M", "SMC-S"), ("SMC-M", "SMC-K-"), ("SMC-M", "SMC-K+"),
         ("SMC-K-", "SMC-S"), ("SMC-K+", "SMC-S"), ("SMC-K+", "SMC-K-"))
SEEDS = (17, 34, 51)
SPLITS = tuple(range(1, 21))
FACTOR = 1.05
MIN_HITS = 8


def _endpoint(key, record):
    fit, split, law, seed = key
    g = np.asarray(record["g"], dtype="<f8")
    if g.shape != (DIMS[law],) or not np.isfinite(g).all() or not (g > 0).all():
        raise ValueError(f"Invalid physical gains at {key}")
    v = np.asarray(record["validation"], dtype=float)
    if v.shape != (16, 6) or not np.isin(v[:, 4], (0., 1.)).all():
        raise ValueError(f"Invalid validation array at {key}")
    ok = v[:, 4] == 0
    metrics = v[:, [1, 2, 3, 5]]
    if (not np.isfinite(metrics[ok]).all() or not (metrics[ok] > 0).all()
            or not np.isnan(metrics[~ok]).all()):
        raise ValueError(f"Invalid completion or scored stop at {key}")
    means = {name: float(np.nanmean(v[:, j])) if ok.any() else None
             for name, j in (("Je", 1), ("Jt", 5), ("V", 2), ("X", 3))}
    row = dict(fit=fit, split=split, law=law, seed=seed,
               gain_hash=hashlib.sha256(g.tobytes()).hexdigest(),
               stops=int((~ok).sum()), **means)
    return row, v


def _pair(left, right):
    """C8 locked.select arithmetic, including inclusive reciprocal bounds."""
    l, x = left
    r, y = right
    row = dict(first_seed=l["seed"], base_seed=r["seed"],
               first_stops=l["stops"], base_stops=r["stops"],
               first_hash=l["gain_hash"], base_hash=r["gain_hash"],
               complete=int(l["stops"] == r["stops"] == 0), eligible=0,
               hits=None, V_hits=None, X_hits=None, factor=None,
               sum_Je=None, sum_Jt=None)
    if row["complete"]:
        ratio = x[:, 2:4] / y[:, 2:4]
        hit = (ratio >= 1 / FACTOR) & (ratio <= FACTOR)
        hits = int(hit.all(axis=1).sum())
        # Eighth smallest per-condition factor. Only a diagnostic, never
        # substitute it for the two inclusive ratio tests at the boundary.
        factor = np.sort(np.maximum(ratio, 1 / ratio).max(axis=1))[MIN_HITS - 1]
        row.update(eligible=int(hits >= MIN_HITS), hits=hits, V_hits=int(hit[:, 0].sum()),
                   X_hits=int(hit[:, 1].sum()), factor=float(factor),
                   sum_Je=float(x[:, 1].mean() + y[:, 1].mean()),
                   sum_Jt=float(x[:, 5].mean() + y[:, 5].mean()))
    return row


def _free(pool, metric):
    def rank(endpoint):
        row = endpoint[0]
        return (row["stops"], row[metric] if row["stops"] < 16 else math.inf,
                row["seed"])
    return min(pool, key=rank)[0]["seed"]


def _counts(options):
    def unique(rows):
        return len({(r["first_hash"], r["base_hash"]) for r in rows})
    complete = [r for r in options if r["complete"]]
    eligible = [r for r in options if r["eligible"]]
    return dict(pool=len(options), complete=len(complete), eligible=len(eligible),
                unique_pool=unique(options), unique_complete=unique(complete),
                unique_eligible=unique(eligible),
                closest_factor=min((r["factor"] for r in complete), default=None))


def _support(choices, procedures):
    groups = {(a, b, rule, p): set() for (a, b), rule, p in
              product(PAIRS, RULES, procedures)}
    for r in choices:
        if r["supported"]:
            groups[r["first"], r["base"], r["rule"], r["procedure"]].add(r["split"])
    rows = []
    for (a, b), rule in product(PAIRS, RULES):
        sets = {p: groups[a, b, rule, p] for p in procedures}
        for fit in {p[0] for p in procedures}:
            if sets[fit+"E"] != sets[fit+"T"]:
                raise RuntimeError("Ranking changed eligibility within a fixed candidate pool")
        common = set.intersection(*sets.values())
        for p, ids in sets.items():
            rows.append(dict(procedure=p, rule=rule, family=a[:3], first=a, base=b,
                             splits=len(ids), split_ids=" ".join(map(str, sorted(ids))),
                             common_splits=len(common), common_ids=" ".join(map(str, sorted(common))),
                             common_procedures=" ".join(procedures)))
    return rows


def select(candidates):
    """Return choices, options, endpoints and support, sorted independently of input order."""
    fits = ("E", "T") if any(k[0] == "T" for k in candidates) else ("E",)
    expected = set(product(fits, SPLITS, LAWS, SEEDS))
    if candidates.keys() != expected:
        raise ValueError(f"Unexpected candidate grid: missing={len(expected-candidates.keys())}, "
                         f"extra={len(candidates.keys()-expected)}")
    procedures = tuple(p for p in PROCEDURES if p[0] in fits)
    endpoints, options, choices = [], [], []
    for fit, split in product(fits, SPLITS):
        pools = {}
        for law in LAWS:
            keys = [(fit, split, law, seed) for seed in SEEDS]
            pool = [_endpoint(k, candidates[k]) for k in keys]
            pools[law] = pool
            winners = {m: _free(pool, m) for m in ("Je", "Jt")}
            for row, _ in pool:
                endpoints.append(dict(**row, free_Je=int(row["seed"] == winners["Je"]),
                                      free_Jt=int(row["seed"] == winners["Jt"])))
        for first, base in PAIRS:
            key = dict(split=split, family=first[:3], first=first, base=base)
            left, right = pools[first], pools[base]
            pairs = [_pair(l, r) for l, r in product(left, right)]
            counts = _counts(pairs)
            for code, metric in (("E", "Je"), ("T", "Jt")):
                proc = fit + code
                seeds = _free(left, metric), _free(right, metric)
                free = next(r for r in pairs if (r["first_seed"], r["base_seed"]) == seeds)
                joint = min((r for r in pairs if r["eligible"]), default=None,
                            key=lambda r: (r["sum_"+metric], r["first_seed"], r["base_seed"]))
                for option in pairs:
                    options.append(dict(procedure=proc, **key, **option,
                                        free=int(option is free), joint=int(option is joint)))
                for rule, pick in (("free", free), ("joint", joint)):
                    fields = ("first_seed", "base_seed", "first_stops", "base_stops",
                              "first_hash", "base_hash", "hits", "factor")
                    selected = {f: pick[f] if pick is not None else None for f in fields}
                    choices.append(dict(procedure=proc, rule=rule, **key,
                                        supported=int(pick is not None), **selected, **counts))
    return dict(choices=choices, options=options, endpoints=endpoints,
                support=_support(choices, procedures))
