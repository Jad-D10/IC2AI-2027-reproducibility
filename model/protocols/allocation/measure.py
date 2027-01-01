"""V4 metrics on completed runs, preserving the archived failure guards."""
import numpy as np


def score(t, sc, L, info, extra, delay):
    end = float(info[1])
    assert len(L) == 6000
    metrics = ("Je", "V", "S", "D", "outside", "static", "z", "roll", "pitch", "yaw")
    if info[0]:
        return dict(fail=1, end_s=end, loss=100-50*end/12, **dict.fromkeys(metrics, np.nan))
    error = np.sqrt(t.dt*np.sum((L[:, :4]-L[:, 4:8])**2, axis=0))
    je = np.mean(error/[.41, .023, .026, .021])
    wc = L[:, 22:28]
    v = np.mean(np.sum(abs(np.diff(wc, axis=0)), axis=0))/12
    bound = np.mean(np.any((wc < 1e-5) | (wc > np.sqrt(1.3e6)-1e-5), axis=1))
    # Consistent with V4 extended.calc. Additive torque belongs to this diagnostic.
    actual = (L[:, 16:22]**2 * sc[3]) @ t.A.T + sc[4]
    rms = lambda x: np.sqrt(np.mean(np.sum((x @ t.W)**2, axis=1)))
    delivery = rms(actual-L[:, 8:12])
    static = rms(L[:, 12:16])
    loss = je + v/5000 + ("S" in extra)*bound + ("D" in extra)*delivery
    if not np.isfinite([loss, static, bound, delivery]).all():
        return dict(fail=1, end_s=end, loss=100-50*end/12, **dict.fromkeys(metrics, np.nan))
    return dict(fail=0, end_s=end, loss=loss, Je=je, V=v, S=bound, D=delivery,
                outside=L[:, 28].mean(), static=static, **dict(zip(metrics[-4:], error)))


def check(t, arm, L, info):
    """Check every recorded decision, including the stopping sample."""
    n = round(info[1]/t.dt) + 1
    p = L[:n, 8:12] @ t.Ai.T
    x = L[:n, 22:28]**2/1.3e6
    exterior = L[:n, 28].astype(bool)
    err = np.max(np.abs(x - np.clip(x, 0, 1)))
    if arm == "PIS":
        err = max(err, np.max(np.abs(x - p.clip(0, 1))))
    else:
        grad = (x-p) @ t.G
        if arm == "RLS":
            grad += .01*(x-p)
        err = max(err, np.max(np.abs(x - np.clip(x-grad, 0, 1))))
        if arm == "LEX":
            # Unique minimum norm at this wrench. Every free pair has
            # the same sum, with the others projected onto their intervals.
            d = abs(x[:, :3]-x[:, 3:])
            s = x[:, :3]+x[:, 3:]
            level = (np.where(s < 2-d-1e-11, s, np.inf)).min(axis=1)
            level = np.minimum(2, level)
            err = max(err, np.max(abs(s-np.clip(level[:, None], d, 2-d))))
    assert err <= 1e-8, (arm, err)
    return float(err), n, int(exterior.sum())
