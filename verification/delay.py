"""Recheck the earlier delay study with all original draws and the archived rank kernel."""
import json
import os
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"replay"))
sys.path.insert(0, str(ROOT/"sensitivities/rq2"))
from run_archive_checks import HASH_BRIDGE, restore
from summary import kernel
import numpy as np


def checked_median():
    """Compute all draws, also sorting five fixed replicates of every matrix directly."""
    median = kernel()
    rows = np.array([0, 1, 127, 2499, 4999])
    cache = {}
    counts = [0, 0]

    def replicate(x, ids):
        assert x.shape[0] == 20 and x.shape[2] == 96 and ids.shape == (5000, 96)
        assert not np.isinf(x).any()
        k = id(ids)
        if k not in cache:
            weights = np.array([np.bincount(r, minlength=96) for r in ids], dtype=np.int16)
            assert weights.shape == (5000, 96) and (weights.sum(1) == 96).all()
            cache[k] = ids, weights
        key, weights = cache[k]
        assert key is ids
        values = np.empty((20, 5001))
        values[:, 0] = np.nanmedian(x, axis=(1, 2))
        for j, mat in enumerate(x):
            flat = mat.reshape(-1)
            valid = np.flatnonzero(np.isfinite(flat))
            ranks = valid[np.argsort(flat[valid])]
            median(len(ranks), len(ids), 96, flat[ranks], (ranks % 96).astype(np.int32),
                   weights, values[j, 1:])
            direct = mat.T[ids[rows]].reshape(len(rows), -1)
            direct.sort(axis=1)
            n = np.isfinite(direct).sum(axis=1)
            i = np.arange(len(rows))
            middle = (direct[i, n//2]+direct[i, (n-1)//2])/2
            middle[n == 0] = np.nan
            assert np.array_equal(values[j, rows+1], middle, equal_nan=True)
        counts[0] += x.shape[0]*len(ids)
        counts[1] += x.shape[0]*len(rows)
        return values.T.copy()

    return replicate, counts


def check(folder):
    restore(folder)
    os.environ.update(PAPER_REPLAY_ROOT=str(folder),
                      PAPER_RELEASE_MANIFEST=str(ROOT/"replay/manifest.json"))
    bridge = {}
    exec(HASH_BRIDGE, bridge)
    sys.path.insert(0, str(folder/"ic2ai/campaign7/delay"))
    import readback as m
    assert Path(m.__file__).resolve().is_relative_to(folder)
    m.sha = bridge["historical_digest"]
    m.replicate, counts = checked_median()
    m.TABLES = m.HERE/"tables"
    m.DATA, guards, raw = m.extract(m.HERE/"evidence")
    m.check_guard_table(m.TABLES, m.DATA, guards)
    m.GROUPS = m.read_groups(m.TABLES)
    assert len(m.GROUPS) == 966
    total = m.TALLY.copy()
    for level in ("interaction", *m.DELAYS):
        for panel in m.BATCHES:
            total.update(m.check_job((panel, level)))
    expected = json.loads((m.HERE/"checks/readback.json").read_text())
    tables = {n: m.sha(m.TABLES/n) for n in expected["tables"]}
    assert len(tables) == 8 and expected["checker"] == m.sha(Path(m.__file__))
    assert total["attempts"] == 691200 and total["interval_sets"] == 912
    assert expected["checks"] == dict(total) and expected["raw"] == raw and expected["tables"] == tables
    print("Verified delay checks, raw evidence and tables", dict(total))
    print("Rank-kernel resampled medians", counts[0], "also checked by direct sorting", counts[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    with tempfile.TemporaryDirectory() as d:
        check(Path(d)/"restored")
