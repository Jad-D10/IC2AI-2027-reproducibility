"""Synthetic tests only, including parity against the frozen C8 selector.

Run python -B selection_test.py. No simulator, archive or panel is loaded.
"""
import importlib.util
from itertools import product
from pathlib import Path
import unittest

import numpy as np
import selection as s

# The original selection module reads just the protocol manifest at import.
spec = importlib.util.spec_from_file_location(
    "c8_selection_reference",
    Path(__file__).resolve().parent / "reference/locked.py")
c8 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c8)


def fixture(fits="ET"):
    return {(fit, split, law, seed): dict(
                x=[0.] * s.DIMS[law], g=[float(seed)] * s.DIMS[law], training=1.,
                validation=np.tile([1.1, 1., 1., 1., 0., 1.], (16, 1)))
            for fit, split, law, seed in product(fits, s.SPLITS, s.LAWS, s.SEEDS)}


def stop(v, n):
    v[:n] = [75., np.nan, np.nan, np.nan, 1., np.nan]


def row(table, **fields):
    hit, = [q for q in table if all(q[k] == value for k, value in fields.items())]
    return hit


def key(proc="EE", split=1, rule="joint"):
    return dict(procedure=proc, split=split, rule=rule, first="ABS-M", base="ABS-S")


class TestSelection(unittest.TestCase):
    def test_grid_crossing_and_distinct_counts(self):
        data = fixture()
        for code in "ET":
            for i, seed in enumerate(s.SEEDS):
                a = data[code, 1, "ABS-M", seed]["validation"]
                b = data[code, 1, "ABS-S", seed]["validation"]
                a[:, 1], a[:, 5] = 1+i, 3-i
                b[:, 1], b[:, 5] = 3-i, 1+i
                # Contradicting loss must not enter either validation ranking.
                a[:, 0] = b[:, 0] = [9, 1, 9][i]
        data["E", 2, "ABS-M", 34]["g"] = data["E", 2, "ABS-M", 17]["g"].copy()
        tables = s.select(dict(reversed(list(data.items()))))
        self.assertEqual({k:len(v) for k,v in tables.items()},
                         dict(choices=1440, options=6480, endpoints=840, support=72))
        for p, rule in product(s.PROCEDURES, s.RULES):
            r = row(tables["choices"], **key(p, 1, rule))
            self.assertEqual((r["first_seed"], r["base_seed"]),
                             (17, 51) if p[1] == "E" else (51, 17))
        r = row(tables["choices"], **key(split=2))
        self.assertEqual((r["first_seed"], r["base_seed"]), (17, 17))
        self.assertEqual([r[k] for k in ("pool", "complete", "eligible")], [9]*3)
        self.assertEqual([r[k] for k in ("unique_pool", "unique_complete", "unique_eligible")],
                         [6]*3)

    def test_coincidence_boundaries_and_common_support(self):
        data = fixture()
        for seed in s.SEEDS:
            # Eight V and eight X hits but no common hits.
            v = data["E", 1, "ABS-M", seed]["validation"]
            v[:8, 2], v[8:, 3] = 2., 2.
            # Both bounds included with exactly eight common hits.
            w = data["T", 1, "ABS-M", seed]["validation"]
            w[:8, 2], w[:8, 3], w[8:, 2] = 1.05, 1/1.05, 2.
            # Seven common hits, just beyond the upper boundary on row 8.
            z = data["T", 2, "ABS-M", seed]["validation"]
            z[7:, 2] = np.nextafter(1.05, np.inf)
        tables = s.select(data)
        for p in ("EE", "ET"):
            r = row(tables["choices"], **key(p))
            self.assertEqual((r["supported"], r["closest_factor"]), (0, 2.))
            self.assertIsNone(r["first_seed"])
            self.assertIsNone(r["base_seed"])
            self.assertEqual(row(tables["choices"], **key(p, 1, "free"))["hits"], 0)
        for p in ("TE", "TT"):
            r = row(tables["choices"], **key(p))
            self.assertEqual((r["supported"], r["hits"]), (1, 8))
            self.assertEqual(row(tables["choices"], **key(p, 2))["supported"], 0)
        for p in s.PROCEDURES:
            r = row(tables["support"], procedure=p, first="ABS-M", base="ABS-S", rule="joint")
            self.assertEqual((r["splits"], r["common_splits"]), (19, 18))
            self.assertEqual(list(map(int, r["common_ids"].split())), list(range(3, 21)))

    def test_completion_priority_and_missing_scores(self):
        data = fixture("E")
        for seed, n in zip(s.SEEDS, (2, 1, 1)):
            v = data["E", 1, "ABS-M", seed]["validation"]
            v[:, 1] = {17: .1, 34: 3., 51: 2.}[seed]
            v[:, 5] = {17: .1, 34: 2., 51: 3.}[seed]
            stop(v, n)
            stop(data["E", 1, "ABS-S", seed]["validation"], 16)
        tables = s.select(data)
        self.assertEqual(len(tables["choices"]), 720)
        for p, winner in (("EE", 51), ("ET", 34)):
            r = row(tables["choices"], **key(p, 1, "free"))
            self.assertEqual((r["first_seed"], r["base_seed"]), (winner, 17))
            self.assertEqual((r["first_stops"], r["base_stops"]), (1, 16))
            r = row(tables["choices"], **key(p))
            self.assertEqual((r["complete"], r["supported"]), (0, 0))
            self.assertIsNone(r["closest_factor"])

    def test_reference_selector(self):
        data = fixture("E")
        rng = np.random.default_rng(20261231)
        for rec in data.values():
            v = rec["validation"]
            v[:, [1, 5]] = rng.uniform(.1, 4, (16, 2))
            v[:, 2:4] = rng.uniform(.96, 1.04, (16, 2))
            if rng.random() < .25:
                stop(v, int(rng.integers(1, 17)))

        def pool(law, split, j):
            result = []
            for seed in s.SEEDS:
                rec = data["E", split, law, seed]
                val = [None if a[4] else [a[j], a[2], a[3]] for a in rec["validation"]]
                result.append(dict(law=law, split=split, seed=seed,
                                   gains=rec["g"], validation=val))
            return result

        choices = s.select(data)["choices"]
        by_key = {(r["procedure"], r["split"], r["first"], r["base"], r["rule"]): r
                  for r in choices}
        for (a,b), split, (p,j) in product(s.PAIRS, s.SPLITS, (("EE", 1), ("ET", 5))):
            reference = c8.select(pool(a, split, j), pool(b, split, j))
            for rule in s.RULES:
                r = by_key[p, split, a, b, rule]
                self.assertEqual(bool(r["supported"]), reference[rule] is not None)
                if r["supported"]:
                    self.assertEqual(reference[rule], [f"{a}/{split:02}/{r['first_seed']}",
                                                       f"{b}/{split:02}/{r['base_seed']}"])
                for field in ("pool", "complete", "eligible", "unique_pool",
                              "unique_eligible", "closest_factor"):
                    self.assertEqual(r[field], reference[field])
                if rule == "joint":
                    self.assertEqual(r["hits"], reference["hits"])

    def test_corrupted_record(self):
        data = fixture("E")
        v = data["E", 1, "ABS-S", 17]["validation"]
        v[0, 4] = 1.
        with self.assertRaisesRegex(ValueError, "scored stop"):
            s.select(data)
        del data["E", 1, "ABS-S", 17]
        with self.assertRaisesRegex(ValueError, "candidate grid"):
            s.select(data)


if __name__ == "__main__":
    unittest.main()
