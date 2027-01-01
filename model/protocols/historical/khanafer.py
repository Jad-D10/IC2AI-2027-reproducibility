"""Historical published gain conventions for the paper's refit adapter."""
import numpy as np

ABS_GAINS = (2.3, 10, 10, 3, 2.3, 10, 10, 3, 3, 10, 10, 3)
SMC_GAINS = (30, 20, 20, 1, 15, 200, 200, 100, .1, 1, 1, .1)
GATE_TOL = np.array([.2, .01, .01, .002])
LAWS = ("ABS-23", "SMC-23-print", "SMC-23-cancel", "ABS-23-gated", "ABS-23-frozen")


def hand(law):
    if law not in LAWS:
        raise ValueError(law)
    return np.array(ABS_GAINS if law.startswith("ABS") else SMC_GAINS, dtype=float)


def _vector(x, size=4):
    a = np.asarray(x, dtype=float)
    if a.shape != (size,) or not np.isfinite(a).all():
        raise ValueError(f"Expected {size} finite coordinates")
    return a


def triples(gains):
    g = _vector(gains, 12)
    if np.any(g <= 0):
        raise ValueError("Gains must be positive")
    return g.reshape(3, 4)


