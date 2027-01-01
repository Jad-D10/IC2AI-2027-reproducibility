"""Render the ABS-M/S objective alignment figure from frozen analysis tables.

Run from the experiment folder with python -B checks/figure.py evidence.
There is no experiment, simulator or test-panel import.
"""
import argparse
import csv
from dataclasses import dataclass
from itertools import product
import math
import os
from pathlib import Path
import tempfile

# A local cache keeps this stand-alone script usable on read-only home directories.
_cache = tempfile.TemporaryDirectory()
os.environ.setdefault("MPLCONFIGDIR", _cache.name)
os.environ.setdefault("XDG_CACHE_HOME", _cache.name)
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator


PROCS = ("EE", "ET", "TE", "TT")
METRICS = ("Jt", "Je")
PANELS = ("T1", "T2")
SCOPES = (("free", "own"), ("joint", "own"), ("joint", "common"))
HEADINGS = ("Unrestricted   /   Each procedure’s own splits",
            "Validation activity match   /   Each procedure’s own splits",
            "Validation activity match   /   Common splits and completions")
INK, DIM, PALE = "#162C3C", "#465D6D", "#EDF2F5"
COLORS = {"T1": "#126498", "T2": "#AD4A11"}
MARKERS = {"T1": "o", "T2": "D"}


@dataclass(frozen=True)
class Estimate:
    point: float
    lo: float
    hi: float
    fits: int
    splits: int

    @classmethod
    def read(cls, row):
        e = cls(*(float(row[k] or "nan") for k in ("point", "lo", "hi")),
                int(row["fits"]), int(row["splits"]))
        if not (0 <= e.fits <= e.splits <= 20):
            raise ValueError(f"Bad split counts {e}")
        if bool(e.fits) != math.isfinite(e.point):
            raise ValueError(f"Point estimate and support disagree {e}")
        if not ((math.isnan(e.lo) and math.isnan(e.hi)) or
                (e.fits and math.isfinite(e.lo) and math.isfinite(e.hi) and e.lo <= e.hi)):
            raise ValueError(f"Bad interval {e}")
        return e


def load(path):
    """Read published contrasts. Never derive uncertainty from marginal intervals."""
    pairs, changes = {}, {}
    for file, dest in (("paired.csv", pairs), ("changes.csv", changes)):
        with (path / "tables" / file).open(newline="") as f:
            for r in csv.DictReader(f):
                if (r["first"], r["base"]) != ("ABS-M", "ABS-S") or r["metric"] not in METRICS:
                    continue
                scope = (r["rule"], r["scope"])
                if dest is pairs:
                    if scope not in SCOPES:
                        continue
                    key = (scope, r["procedure"], r["panel"], r["metric"])
                    unit = "geometric_pct"
                else:
                    if scope != SCOPES[-1] or r["change"] != "TT-EE":
                        continue
                    key = (r["panel"], r["metric"])
                    unit = "pp"
                if key in dest or r["unit"] != unit:
                    raise ValueError(f"Duplicate or wrong unit for {key} in {file}")
                dest[key] = Estimate.read(r)
    if pairs.keys() != set(product(SCOPES, PROCS, PANELS, METRICS)):
        raise ValueError("Expected both panels and scores for every ABS-M/S procedure and scope")
    if changes.keys() != set(product(PANELS, METRICS)):
        raise ValueError("Missing common-support TT minus EE changes")
    for scope, proc, panel in product(SCOPES, PROCS, PANELS):
        if len({(pairs[scope, proc, panel, m].fits, pairs[scope, proc, panel, m].splits)
                for m in METRICS}) != 1:
            raise ValueError("Tracking scores require identical support")
    for (panel, metric), change in changes.items():
        common = {p: pairs[SCOPES[-1], p, panel, metric] for p in PROCS}
        if any((e.splits, e.fits) != (change.splits, change.fits) for e in common.values()):
            raise ValueError("Inconsistent common support")
        if change.fits and not math.isclose(common["TT"].point - common["EE"].point,
                                            change.point, abs_tol=1e-10):
            raise ValueError("Common-sample points disagree with the paired change")
    return pairs, changes


def limits(pairs):
    values = [v for e in pairs.values() for v in (e.point, e.lo, e.hi) if math.isfinite(v)]
    low, high = min([0., *values]), max([0., *values])
    span = high - low or 1.
    ticks = MaxNLocator(nbins=5, steps=[1, 2, 2.5, 5, 10]).tick_values(
        low - .04 * span, high + .04 * span)
    return ticks, (ticks[0] - .02 * span, ticks[-1] + .02 * span)


def fmt(x):
    return (f"{x:.2f}" if abs(x) < 10 else f"{x:.1f}").replace("-", "−")


def interval(e):
    if not e.fits:
        return "No paired completions" if e.splits else "No eligible splits"
    if not math.isfinite(e.lo):
        return fmt(e.point) + "   [interval unavailable]"
    return f"{fmt(e.point)}   [{fmt(e.lo)},  {fmt(e.hi)}]"


def plot(pairs, changes):
    mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42,
                         "mathtext.fontset": "dejavusans", "text.color": INK})
    fig = plt.figure(figsize=(11.2, 9.4), facecolor="white")
    ticks, extent = limits(pairs)
    left, right = .04, .96
    cols = (.245, .617)
    width = .34
    n_cols = (.140, .202)

    def label(x, y, msg, size=10, color=INK, bold=False, align="left"):
        fig.text(x, y, msg, va="center", ha=align, fontsize=size, color=color,
                 weight="bold" if bold else "normal")

    def band(y):
        fig.add_artist(Rectangle((left-.008, y-.015), right-left+.016, .030,
                                 transform=fig.transFigure, facecolor=PALE, edgecolor="none"))

    def marker(panel, x, y):
        fig.add_artist(Line2D([x], [y], marker=MARKERS[panel], markersize=6,
                             color=COLORS[panel], transform=fig.transFigure))

    label(left, .960, "ABS-M versus ABS-S across tuning and validation objectives", 17, bold=True)
    label(left, .922, "Geometric mean of paired tracking error ratios (M/S), expressed as a percent change with 95% crossed bootstrap intervals",
          10.5, DIM)
    label(left, .890, "In each plot, negative changes favor ABS-M.", 10.5, bold=True)
    for x, panel in zip((.808, .900), PANELS):
        marker(panel, x, .894)
        label(x+.014, .894, panel, 10.5, COLORS[panel], True)
    label(left, .852, "Fit / rank", 9.5, DIM, True)
    for panel, x in zip(PANELS, n_cols):
        label(x, .852, panel + "  n", 9.5, COLORS[panel], True, "center")
    for x, title in zip(cols, ("Tolerance-scaled error  $J_t$", "Original error  $J_e$")):
        label(x + width / 2, .852, title, 12, INK, True, "center")

    for index, (scope, heading) in enumerate(zip(SCOPES, HEADINGS)):
        top = .819 - .203 * index
        band(top)
        label(left, top, heading, 10.5, bold=True)
        bottom, height = top - .164, .144
        for j, proc in enumerate(PROCS):
            y = bottom + height * (3.5 - j) / 4
            label(left+.008, y, proc, 11, bold=True)
            for panel, x in zip(PANELS, n_cols):
                est = pairs[scope, proc, panel, METRICS[0]]
                n = str(est.fits) if est.fits == est.splits else f"{est.fits}/{est.splits}"
                label(x, y, n, 10, COLORS[panel], align="center")
        for x, metric in zip(cols, METRICS):
            ax = fig.add_axes((x, bottom, width, height))
            ax.set(xlim=extent, ylim=(-.5, 3.5), yticks=[], xticks=ticks)
            ax.set_xticklabels([f"{t:g}".replace("-", "−") for t in ticks])
            ax.tick_params(axis="x", length=0, pad=2, labelsize=9, colors=DIM)
            ax.spines[:].set_visible(False)
            for t in ticks:
                ax.axvline(t, color="#738895" if t == 0 else "#DFE6EB",
                           lw=1.0 if t == 0 else .7, ls="--" if t == 0 else "-", zorder=0)
            for j, proc in enumerate(PROCS):
                if all(not pairs[scope, proc, panel, metric].fits for panel in PANELS):
                    ax.text(.5, 3-j, "No estimate", va="center", ha="center", fontsize=9,
                            transform=ax.get_yaxis_transform(), color=DIM,
                            bbox={"facecolor":"white", "edgecolor":"none", "pad":.5})
                    continue
                for panel, offset in zip(PANELS, (.165, -.165)):
                    e = pairs[scope, proc, panel, metric]
                    y, color = 3 - j + offset, COLORS[panel]
                    if not e.fits:
                        ax.text(.5, y, "No estimate", ha="center", va="center", fontsize=8,
                                transform=ax.get_yaxis_transform(), color=color,
                                bbox={"facecolor":"white", "edgecolor":"none", "pad":0.2})
                        continue
                    if math.isfinite(e.lo):
                        ax.hlines(y, e.lo, e.hi, color=color, lw=1.65)
                        ax.vlines([e.lo, e.hi], y-.072, y+.072, color=color, lw=1.2)
                    border, fill = ("white", color) if math.isfinite(e.lo) else (color, "white")
                    ax.plot(e.point, y, marker=MARKERS[panel], ms=5.8 if panel == "T1" else 5.2,
                            mec=border, mew=.7, mfc=fill, ls="none", zorder=3)

    band(.207)
    label(left, .207, "Matched TT minus EE on common support   /   Percentage points [95% interval]",
          10.5, bold=True)
    for panel, y in zip(PANELS, (.174, .145)):
        marker(panel, left+.014, y)
        label(left+.032, y, panel, 10.5, COLORS[panel], True)
        for x, metric in zip(cols, METRICS):
            label(x + width / 2, y, interval(changes[panel, metric]), 10.5,
                  COLORS[panel], align="center")
    notes = (
        "The first letter gives the tuning objective and the second gives the validation ranking.   E = $J_e$     T = $J_t$.",
        "Counts show contributing splits out of 20. When fewer splits contribute than qualify, n shows contributing / eligible.",
        "Common support uses identical eligible splits and completed cases across EE, ET, TE and TT.",
        "Exploratory comparison on the reused T1 and T2 panels. Each fit received 483 proposals."
    )
    if any(e.fits and not math.isfinite(e.lo) for e in pairs.values()):
        notes += ("Open markers indicate unavailable intervals.",)
    for j, line in enumerate(notes):
        label(left, .106 - j * .023, line, 9.5, DIM)
    fig.savefig("objective.png", dpi=220)
    fig.savefig("objective.pdf", metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=Path)
    plot(*load(parser.parse_args().evidence))
