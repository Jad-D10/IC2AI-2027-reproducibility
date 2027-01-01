"""Verify frozen C5-X winners independently, before any paired assessment.

Usage: OPENBLAS_NUM_THREADS=1 python -B screen_selected.py DIRECTORY OUTPUT
Read DIRECTORY/selection.csv only. Write OUTPUT/exact.csv in input order.
Each exact flag means strict Schur stability. Infeasible fits have no gain
and blank sign fields. A failing check exits nonzero, with rows preserved.
"""
import argparse
import csv
import json
import multiprocessing
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

import gains
import schur

KEYS = ("arm", "split", "law", "policy")
FIELDS = KEYS + ("seed", "feasible", "gain_hash", "rho0", "rho8")
SHAPE = {"PID": (12,), "LQI-F": (4, 12), "ABS-S": (12,), "ABS-M": (13,),
         "SMC-S": (12,), "SMC-M": (9,)}
TOL = 1e-10  # Only for auditing stored radii. Both sign tests are strict.


def verify(row):
    result = {k: row[k] for k in FIELDS}
    result.update(exact0="", exact8="", mismatch0="", mismatch8="",
                  abs_audit0="", abs_audit8="", error="")
    try:
        law = row["law"]
        gains.check(law in SHAPE and row["arm"] in ("baseline", "screened")
                    and row["policy"] in ("PIS", "RLS") and 1 <= int(row["split"]) <= 20,
                    "invalid role")
        gains.check(row["feasible"] in ("0", "1"), "invalid feasibility flag")
        if row["feasible"] == "0":
            return result
        g = np.array(json.loads(row["gain"]), dtype=float)
        gains.check(g.shape == SHAPE[law] and np.isfinite(g).all(), "invalid gain")
        gains.check(gains.digest(g) == row["gain_hash"], "gain hash discrepancy")
        rho = np.array([float(row["rho0"]), float(row["rho8"])])
        gains.check(np.isfinite(rho).all() and (rho >= 0).all(), "invalid radii")
        # C7 uses exact rationals and the gain's actual binary64 entries.
        exact = np.asarray(schur.classify(law, g), dtype=bool)
        gaps = abs(gains.transverse_radii(law, g) - rho)
        mismatch = exact != (rho < 1)
        for j, ms in enumerate(("0", "8")):
            result["exact"+ms] = int(exact[j])
            result["mismatch"+ms] = int(mismatch[j])
            result["abs_audit"+ms] = float(gaps[j])
        gains.check(not mismatch.any(), "integer sign discrepancy")
        gains.check((gaps <= TOL).all(), "radius discrepancy")
        gains.check(row["arm"] != "screened" or exact.all(), "screened winner failed")
    except Exception as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    return result


def run(directory, outdir):
    with (directory / "selection.csv").open() as f:
        rows = list(csv.DictReader(f))
    gains.check(rows, "empty selection file")
    keys = {tuple(r[k] for k in KEYS) for r in rows}
    gains.check(len(keys) == len(rows), "duplicate selection key")
    with multiprocessing.Pool(min(3, len(rows))) as pool:
        out = pool.map(verify, rows, chunksize=1)
    with (outdir / "exact.csv").open("x") as f:
        writer = csv.DictWriter(f, fieldnames=out[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    for arm in ("baseline", "screened"):
        subset = [r for r in out if r["arm"] == arm]
        feasible = [r for r in subset if r["feasible"] == "1"]
        print(arm, "roles", len(subset), "feasible", len(feasible),
              "infeasible", sum(r["feasible"] == "0" for r in subset))
        for ms in ("0", "8"):
            checked = [r for r in feasible if r["exact"+ms] != ""]
            print(ms, "ms checked", len(checked), "strict passes",
                  sum(r["exact"+ms] for r in checked), "sign mismatches",
                  sum(r["mismatch"+ms] for r in checked), "max abs radius gap",
                  max((r["abs_audit"+ms] for r in checked), default=None))
    errors = [r for r in out if r["error"]]
    for r in errors:
        print("FAIL", *(r[k] for k in KEYS), r["error"])
    if errors:
        raise SystemExit(f"STOP {len(errors)} selection verification error(s)")
    print("PASS all feasible winners verified. All feasible screened gains strict at both delays.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.directory, args.output)
