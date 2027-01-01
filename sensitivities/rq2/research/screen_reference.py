"""Regenerate the two-delay reference with the unchanged C7 audit implementation.

Run with one BLAS thread per process. Read only the C5-X development locks,
the C7-B exported gains and the C7 verification records. No test outcomes.
"""
import csv
import gzip
import hashlib
import json
import multiprocessing
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
IC = HERE.parents[1] / "ic2ai"
C7 = IC / "campaign7"
FULL = C7 / "stability/evidence/full"
sys.path.insert(0, str(C7 / "audit"))
import gains
import schur


def reference(job):
    key, gain, row, rho_arch = job
    law = row["law"]
    digest = gains.digest(gain)
    gains.check(digest == row["gain_hash"], (key, "gain hash"))
    r0, r8 = gains.transverse_radii(law, gain)
    e0, e8 = schur.classify(law, gain)
    return dict(key=key, stage=row["stage"], split=row["split"], law=law, train=row["policy"],
                seed=row["seed"], gain_sha256=digest, c7b_rho0=rho_arch,
                audit_rho0=r0, audit_rho8=r8, exact0=int(e0), exact8=int(e8))


def jobs():
    with (FULL / "screen_selected.csv").open() as f:
        ref = {r["key"]: r for r in csv.DictReader(f)}
    seen = set()
    with np.load(FULL / "gains.npz", allow_pickle=False) as arr:
        for stage in gains.STAGES:
            for block in range(1, 6):
                path = IC / f"campaign5/matched/locks/{stage}/b{block}.json.gz"
                with gzip.open(path, "rt") as f:
                    meta = json.load(f)
                for lock in meta["locks"]:
                    n = lock["split"]
                    for role in lock["selected"]:
                        law, p, seed = role["law"], role["policy"], role["main"]
                        key = f"{stage}_{n:02}_{law}_{p}"
                        row, = (x for x in meta["starts"] if
                                (x["split"], x["law"], x["policy"], x["seed"]) == (n, law, p, seed))
                        s = ref[key]
                        gains.check(key not in seen and row["stage"] == stage and
                                    (stage, n, law, p, seed, row["gain_hash"]) ==
                                    (s["stage"], int(s["split"]), s["law"], s["train"],
                                     int(s["start"]), s["gain_sha256"]), (key, "C5 lock"))
                        seen.add(key)
                        yield key, arr[key], row, s["rho"]
    gains.check(len(seen) == 720 and seen == set(ref), "C5 keys")


if __name__ == "__main__":
    # Dense LQI requires more integer arithmetic. Keep workers busy to the end.
    work = sorted(jobs(), key=lambda j: j[2]["law"] != "LQI-F")
    with multiprocessing.Pool(3) as pool:
        rows = sorted(pool.imap_unordered(reference, work), key=lambda r: r["key"])
    gains.check(len({r["gain_sha256"] for r in rows}) == 710, "distinct gains")
    dest = HERE / "screen_reference.csv"
    with dest.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("720 archived selections, 710 distinct gains. Exact signs and audit radii computed.")
    print(hashlib.sha256(dest.read_bytes()).hexdigest(), dest.name)
