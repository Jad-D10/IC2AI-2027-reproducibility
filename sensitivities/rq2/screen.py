"""Nominal 0 and 8 ms C5-X hover derivative. ABS is transverse.

Pass decoded V4 gains using C5 law labels. Gate with rho0 < 1 and rho8 < 1,
without tolerance. Use replay.py for archive verification.
"""
import numpy as np

_H = np.array([2.1, .031, .034, .064])
_D = np.array([.15, .12, .12, .12])
_DT = .002
_SHAPE = {"PID": (12,), "ABS-S": (12,), "ABS-M": (13,),
          "SMC-S": (12,), "SMC-M": (9,), "LQI-F": (4, 12)}


def _plant():
    # Per channel, state = error, error rate, delivered wrench, held command.
    a = np.zeros((4, 4, 4))
    a[:, 0, 1] = 1
    a[:, 1, 1] = -_D / _H
    a[:, 1, 2] = -1 / _H
    a[:, 2, 2:] = [-50, 50]   # 20 ms motor lag
    x = _DT * a
    i = np.eye(4)
    return i + x @ (i + x @ (.5*i + x @ (i/6 + x/24)))


_R = _plant()
# Identical actuator lags. Two uncommanded kernel modes decay with this
# multiplier. Additional queue modes on the kernel have eigenvalue zero.
_KERNEL = float(_R[0, 2, 2])
_BASE = np.zeros((4, 8, 8))
_BASE[:, :3, :3] = _R[:, :3, :3]
_BASE[:, :3, 4] = _R[:, :3, 3]
_BASE[:, 4:7, 5:] = np.eye(3)
_DENSE = np.zeros((32, 32))
for _i in range(3):
    for _j in range(4):
        _DENSE[4*_i:4*_i+4, 4*_j+(4 if _j == 3 else 0):4*_j+(4 if _j == 3 else 0)+4] = np.diag(_R[:, _i, _j])
_DENSE[12:16, :4] = _DT * np.eye(4)
_DENSE[12:16, 12:16] = np.eye(4)
_DENSE[16:28, 20:32] = np.eye(12)


def _radius(f):
    rho = float(np.max(np.abs(np.linalg.eigvals(f))))
    if not np.isfinite(rho):
        raise FloatingPointError("nonfinite spectral radius")
    return max(rho, _KERNEL)


def radii(law, g):
    """Return (rho0, rho8) in this order, including lag and FIFO dynamics."""
    g = np.asarray(g, dtype=float)
    if g.shape != _SHAPE[law] or not np.isfinite(g).all():
        raise ValueError(f"invalid decoded gain for {law}")
    if law == "LQI-F":
        # States e, v, w, integral, FIFO. Gain columns integral, e, v.
        f = _DENSE.copy()
        f[28:, :8] = g[:, 4:]
        f[28:, 12:16] = g[:, :4]
        now = f[:16, :16] + f[:16, 16:20] @ f[28:, :16]
        return _radius(now), _radius(f)

    # Independent channel blocks: e, v, w, memory, FIFO. Unused memory
    # slots are zero padding. At hover only the ABS mass estimate couples.
    f = _BASE.copy()
    k = f[:, 7, :4]
    if law == "PID":
        k[:, 0], k[:, 1], k[:, 3] = g[:4], g[8:], g[4:8]
        f[:, 3, 0], f[:, 3, 3] = _DT, 1.
    elif law.startswith("ABS"):
        a, b = g[:4], g[4:8]
        k[:, 0], k[:, 1] = 1 + a*b, b + _H*a - _D
        k[0, 3] = 9.81
        q = _DT * g[8] * 9.81
        f[0, 3, :] = [q*a[0], q, 0, 1, 0, 0, 0, 0]
    else:
        a = g[:4]
        slope = g[4:8] / g[8:] if law == "SMC-S" else g[8]
        k[:, 0], k[:, 1] = _H*a*slope, _H*(a + slope) - _D
    now = f[:, :4, :4] + f[:, :4, 4:5] * k[:, None, :]
    return _radius(now), _radius(f)


if __name__ == "__main__":
    from screen_verify import verify
    from pathlib import Path
    import sys
    verify(radii, Path(sys.argv[1]))
