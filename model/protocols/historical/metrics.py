"""C4/C5-compatible training reduction and additional per-flight measures."""
import importlib.util
import numpy as np
from locked import ROOT, CONFIG, require

_spec = importlib.util.spec_from_file_location("c4measure", ROOT/"protocols/allocation/measure.py")
measure = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(measure)

AXES = CONFIG["axis_order"]
RATIOS = ["Jt", "Je", *AXES, "V", "X"]
LEVELS = ["S", "lower", "upper", "outside", "static", "D", "peak", "speed_rms",
          "thrust_rms", "Mx_rms", "My_rms", "Mz_rms"]
TRIM = 2.1*9.81 / (6*1.5e-5*1.3e6)


def training(t, sc, trace, delay):
    return measure.score(t, sc, *trace, "base", delay)


def reduce_trace(t, sc, trace, delay=0):
    L, info = trace
    require(L.shape in ((6000, 42), (6000, 46)) and info.shape == (13,), "V4 trace format")
    n = round(info[1] / t.dt) + 1
    require(1 <= n <= 6000 and abs((n-1)*t.dt-info[1]) < 1e-12, "end time")
    require(info[0] in (0, 1) and (info[0] or n == 6000), "truncated run")
    # Ignore absent controller-specific diagnostics in columns 30:38.
    finite = np.isfinite(L[:n, np.r_[0:30, 38:42]]).all(axis=1)
    crossings = np.column_stack((abs(L[:n, 1]) > 1.4, abs(L[:n, 2]) > 1.4,
                                  abs(L[:n, 0]-L[:n, 4]) > 10, ~finite))
    require(not crossings[:-1].any(), "late guard or invalid earlier decision")
    flags = [a for a, hit in zip(("roll","pitch","altitude","nonfinite"), crossings[-1]) if hit]
    require(bool(info[0]) == bool(flags), "guard mismatch")
    k = n - int(not finite[-1])
    err = None
    if k:
        prefix_info = info.copy()
        prefix_info[1] = (k-1)*t.dt
        err, checked, _ = measure.check(t, "RLS", L, prefix_info)
        require(checked == k and np.isfinite(err) and err <= 1e-8, "RLS certificate")
        require(np.allclose(L[:k, 22:28]**2 @ t.A.T-L[:k, 8:12], L[:k, 12:16],
                            atol=1e-9, rtol=1e-10), "nominal residual mismatch")
    o = training(t, sc, trace, delay)
    require(o["fail"] == int(bool(flags)), "unexpected score failure")
    row = dict(stop="+".join(flags), end_s=float(info[1]), checked=k, kkt=err)
    if flags:
        row["at_stop"] = [float(v) if np.isfinite(v) else None
                          for v in [L[n-1, 1], L[n-1, 2], L[n-1, 0]-L[n-1, 4]]]
        return dict(**row, **dict.fromkeys(RATIOS + LEVELS))
    wc = L[:, 22:28]
    e = np.array([o[a] for a in AXES])
    o.update(Jt=np.mean(e/np.sqrt(12)/CONFIG["rms_scales"]),
             X=np.sqrt(np.mean(np.sum((wc**2/1.3e6-TRIM)**2, axis=1))),
             peak=np.max(abs(np.diff(wc, axis=0))),
             lower=np.mean(np.any(wc < 1e-5, axis=1)),
             upper=np.mean(np.any(wc > np.sqrt(1.3e6)-1e-5, axis=1)),
             speed_rms=np.sqrt(np.mean(wc**2)))
    o.update(zip(LEVELS[-4:], np.sqrt(np.mean(L[:, 8:12]**2, axis=0))))
    require(all(np.isfinite(o[a]) and o[a] >= 0 for a in RATIOS + LEVELS), "invalid metric")
    return dict(**row, **{a: float(o[a]) for a in RATIOS + LEVELS})
