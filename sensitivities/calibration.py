"""Verify the locked C9 tracking/activity normalization from C8 development only."""
import csv
import gzip
import hashlib
import io
import json
from tempfile import TemporaryDirectory
from legacy import materialize
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

SHORT_SHA = "1d62a3711b2115e39b10a3d24601e39913b08089b87be1558820b500a15d706e"
REPLAY_SHA = "890c53307062c1fa30b4813799bdfdc0805ccc27a50d46e8cc5e69188d6eb20a"
LAWS = ("ABS-S", "ABS-M", "SMC-S", "SMC-M")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, digest):
    data = path.read_bytes()
    check(hashlib.sha256(data).hexdigest() == digest, f"changed input {path}")
    return data


def calibrate(reference):
    rows = defaultdict(list)
    source = read(reference / "pretest/replay.csv.gz", REPLAY_SHA)
    for row in csv.DictReader(io.StringIO(gzip.decompress(source).decode())):
        if row["stage"] == "short":
            rows[row["key"]].append(row)
    locked = json.loads(read(reference / "pretest/short.json", SHORT_SHA))["candidates"]
    keys = {f"{law}/{s:02d}/{seed}" for law in LAWS for s in range(1, 21) for seed in (17, 34, 51)}
    check(rows.keys() == keys, "calibration roster")
    groups = defaultdict(dict)
    for key, block in rows.items():
        check(len(block) == 16 and not any(r["stop"] for r in block), "incomplete validation")
        check([int(r["delay"]) for r in block] == [0, 4]*8, "delay order")
        fields = ("Je", "Jt", "V", "X")
        candidate = locked[key]
        for r, triple in zip(block, candidate["validation"], strict=True):
            check([float(r[j]) for j in ("Je", "V", "X")] == triple, "short lock mismatch")
            e = [float(r[a]) for a in ("z", "roll", "pitch", "yaw")]
            for name, scale, k in [("Je", (.41, .023, .026, .021), 1),
                                   ("Jt", (.10, .02, .02, .03), math.sqrt(12))]:
                q = mean(val / k / a for val, a in zip(e, scale))
                check(math.isclose(q, float(r[name]), rel_tol=1e-12), "axis reduction")
        avg = tuple(mean(float(r[j]) for r in block) for j in fields)
        cell = groups[key.rsplit("/", 1)[0]]
        check(cell.setdefault(tuple(candidate["gains"]), avg) == avg, "duplicate inconsistency")
    check(len(groups) == 80 and sum(map(len, groups.values())) == 239, "distinct count")
    a, b, v, x = [mean(median(p[j] for p in g.values()) for g in groups.values()) for j in range(4)]
    return {"Je": a, "Jt": b, "V": v, "X": x, "Jt_to_Je": a/b, "lambda": v/(5000*a)}


def main():
    bundled = "ic2ai/campaign8/comparison/"
    with TemporaryDirectory() as tmp:
        materialize(tmp, [bundled + "pretest/" + name for name in ("replay.csv.gz", "short.json")])
        result = calibrate(Path(tmp)/bundled)
    expected = {"Je": 1.267424062366226, "Jt": 0.588104395027724, "V": 2800.126404328067,
                "X": 0.37521303143605833, "Jt_to_Je": 2.1551004771975526, "lambda": 0.44186101360587265}
    check(result == expected, "scale discrepancy")
    print("Verified development calibration on 3,840 conditions and 239 distinct within-cell offers", result)


if __name__ == "__main__":
    main()
