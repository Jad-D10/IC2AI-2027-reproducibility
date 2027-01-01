"""Compare the candidate screen against per-role C7 evidence and exact signs."""
import csv
import hashlib
from collections import Counter, defaultdict

import numpy as np

from screen_reference import HERE, FULL, jobs, gains

# Discrepancy limit for numerical verification only. No tolerance in the gate.
TOL = 1e-10


def verify(radii, destination):
    path = HERE / "screen_reference.csv"
    with path.open() as f:
        ref = {r["key"]: r for r in csv.DictReader(f)}
    results = []
    grouped = defaultdict(list)
    mismatches = Counter()
    for key, gain, row, c7b in jobs():
        r = ref[key]
        law = row["law"]
        gains.check(gains.digest(gain) == row["gain_hash"] == r["gain_sha256"] and
                    int(r["seed"]) == row["seed"] and r["c7b_rho0"] == c7b, key)
        r0, r8 = radii(law, gain)
        grouped[row["stage"], law, row["policy"]].append((r0, r8))
        gap0 = abs(r0 - float(r["audit_rho0"]))
        gap8 = abs(r8 - float(r["audit_rho8"]))
        gap_b = abs(r0 - float(c7b))
        miss0 = int((r0 < 1) != bool(int(r["exact0"])))
        miss8 = int((r8 < 1) != bool(int(r["exact8"])))
        mismatches.update(exact0=miss0, exact8=miss8, rho0=int(gap0>TOL),
                          rho8=int(gap8>TOL), c7b=int(gap_b>TOL))
        results.append(dict(key=key, rho0=r0, rho8=r8, abs_audit0=gap0, abs_audit8=gap8,
                            abs_c7b0=gap_b, mismatch_exact0=miss0, mismatch_exact8=miss8))
    gains.check(len(results) == len(ref) == 720, "selection coverage")
    # Compare archived nine-decimal min and max by law, policy and checkpoint.
    gaps = []
    for line in (FULL / "gains.txt").read_text().splitlines():
        cols = line.split()
        if len(cols) == 10 and cols[0] in gains.STAGES and cols[1] in gains.LAWS:
            rr = np.array(grouped[tuple(cols[:3])])
            counts = [len(rr), *(rr >= 1).sum(0)]
            mismatches["counts"] += int(counts != list(map(int, cols[3:6])))
            bounds = np.stack((rr.min(0), rr.max(0)), axis=1).ravel()
            gaps.extend(abs(bounds - np.array(cols[6:], float)))
    gains.check(len(gaps) == 144, "C7 strata")
    mismatches["bounds"] = int(max(gaps) > TOL+5e-10)
    with (destination / "screen_check.csv").open("x") as f:
        out = csv.DictWriter(f, fieldnames=results[0], lineterminator="\n")
        out.writeheader()
        out.writerows(results)
    print("C5-X archived validation winners. C7-B gain hashes verified against all 720 locks.")
    print("C7 audit integer Schur versus candidate screen, strict rho < 1 at both delays.")
    print("Absolute numerical verification tolerance", TOL, "plus 5e-10 for rounded bounds.")
    print("Reference SHA256", hashlib.sha256(path.read_bytes()).hexdigest())
    print("Mismatch counts", dict(mismatches))
    for metric in ("abs_audit0", "abs_audit8", "abs_c7b0"):
        print("Max", metric, max(r[metric] for r in results))
    print("Max absolute difference vs 144 printed bounds", float(max(gaps)))
    print("Min abs(rho - 1) by delay", *[min(abs(r[k] - 1) for r in results) for k in ("rho0","rho8")])
    print("stage train n outside0 outside8")
    for stage in gains.STAGES:
        for train in ("PIS", "RLS"):
            rows = np.vstack([grouped[stage,l,train] for l in gains.LAWS])
            print(stage, train, len(rows), *(rows >= 1).sum(0))
    gains.check(not any(mismatches.values()), "FAIL screen discrepancy")
    print("PASS 1440/1440 exact sign agreements.")


if __name__ == "__main__":
    from screen import radii
    from pathlib import Path
    import sys
    verify(radii, Path(sys.argv[1]))
