"""Audit stored C5-X selections and fixed nominal derivative spectra.

Only archived working points and prescribed settings are evaluated. No flight,
new tuning, or command sequence. The 4-dimensional row space replaces 6 motors
in the spectral readback. The omitted two independent factors are known.
"""
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.linalg import solve_continuous_are

INPUTS = Path(__file__).resolve().parents[2] / "model/simulator/inputs"
H = np.array([2.1, .031, .034, .064])
D = np.array([.15, .12, .12, .12])
GRAV = 9.81
STEP = .002
STAGES = ("short", "first", "final")
LAWS = ("PID", "LQI-F", "ABS-S", "ABS-M", "SMC-S", "SMC-M")


def check(b, label):
    if not b:
        raise ValueError(label)


def digest(a):
    return hashlib.sha256(np.asarray(a, dtype="<f8").tobytes()).hexdigest()


def centers():
    files = sorted(INPUTS.glob("tuned_*.mat"))
    check(len(files) == 5, "historical centers")
    by_name = {}
    for f in files:
        value = loadmat(f, simplify_cells=True)["res"]["g"]
        check((value > 0).all(), f.name)
        by_name[f.stem.split("_")[1]] = value
    return dict(zip(LAWS, (by_name["PID"], by_name["LQID"], by_name["ABS"],
                           np.r_[by_name["ABS"], .002], by_name["SMC"], by_name["USMC"])))


def checked_gain(record, inherited):
    """Independently unpack only a saved candidate and check the locked digest."""
    name, x = record["law"], np.array(record["x"])
    check(np.abs(x).max() <= 1, "coordinate bounds")
    check(len(x) == (87 if name == "LQI-F" else len(inherited[name])), name)
    quality = None
    if name != "LQI-F":
        gain = inherited[name] * 10 ** x
        check(np.all(gain > 0), "positive scales")
    else:
        U = np.eye(12)
        T = np.eye(4)
        U[np.tril_indices(12, -1)] = x[12:78] * .12
        T[np.tril_indices(4, -1)] = x[81:] * .4
        U *= np.sqrt(inherited[name] * 10 ** x[:12])[:, None]
        T *= (np.sqrt(10 ** np.r_[0., x[78:81]]) / [H[0]*GRAV, .5, .5, .1])[:, None]
        Q, R = U @ U.T, T @ T.T
        A = np.zeros((12, 12))
        A[:8, 4:] = np.eye(8)
        A[8:, 8:] = -np.diag(D/H)
        B = np.zeros((12, 4))
        B[8:, :] = -np.diag(1/H)
        P = solve_continuous_are(A, B, Q, R)
        gain = -np.linalg.solve(R, B.T @ P)
        F = A + B @ gain
        closed = Q + gain.T @ R @ gain
        defect = F.T @ P + P @ F + closed
        # Relative Frobenius residual, keeping large and small terms distinct.
        rel = np.linalg.norm(defect) / (2*np.linalg.norm(P @ F) + np.linalg.norm(closed))
        abscissa = np.max(np.linalg.eigvals(F).real)
        check(min(np.linalg.eigvalsh(v).min() for v in (P,Q,R,closed)) > 0,
              "continuous cost or storage")
        check(rel < 1e-9 and abscissa < 0, "continuous LQI residual")
        quality = (rel, abscissa)
    if "gain_hash" in record:
        check(digest(gain) == record["gain_hash"],
              (name, record.get("split"), "gain digest, check BLAS/version"))
    return gain, quality


def transverse_radii(name, g):
    """Read back the V4 S3 linearization after projecting rotor deviations.

    w denotes delivered wrench variation. The matched lag gives
    w' = 50(u-w), and the two null modes contribute only the scalar RK4
    multiplier. ABS retains mass only. Other estimates are neutral.
    """
    memory = 4 if name in ("PID", "LQI-F", "LQI-D") else int(name.startswith("ABS"))
    base = 12 + memory
    z = np.eye(base)
    err, rate, w, dyn = z[:4], z[4:8], z[8:12], z[12:]
    if name == "PID":
        kp, ki, kd = np.split(g, 3)
        request = np.diag(kp) @ err + np.diag(ki) @ dyn + np.diag(kd) @ rate
        updated = dyn + STEP*err
    elif name.startswith("LQI"):
        request = g @ np.vstack((dyn, err, rate))
        updated = dyn + STEP*err
    elif name.startswith("ABS"):
        a, b = g[:4], g[4:8]
        request = np.diag(1 + b*a) @ err + np.diag(b + H*a - D) @ rate
        request[0] += GRAV*dyn[0]
        updated = dyn + STEP*g[8]*GRAV*(rate[:1] + a[0]*err[:1])
    else:
        a = g[:4]
        slope = g[4:8]/g[8:] if name == "SMC-S" else g[8]
        request = np.diag(H*a*slope) @ err + np.diag(H*(a+slope)-D) @ rate
        updated = dyn
    # Independent column propagation with a constant delayed wrench input.
    T = np.zeros((16, 16))
    T[:4, 4:8] = np.eye(4)
    T[4:8, 4:8] = -np.diag(D/H)
    T[4:8, 8:12] = -np.diag(1/H)
    T[8:12, 8:12] = -50*np.eye(4)
    T[8:12, 12:16] = 50*np.eye(4)
    P4 = np.eye(16)
    term = P4.copy()
    for k in range(1, 5):
        term = (STEP/k)*(T @ term)
        P4 += term
    out = []
    for delay in (0, 4):  # only the archived 0 and 8 ms settings
        sections = np.eye(base + 4*delay)
        now = sections[:base]
        command = request @ now
        held = command if delay == 0 else sections[base:base+4]
        top = P4[:12] @ np.vstack((now[:12], held))
        bottom = () if delay == 0 else (sections[base+4:], command)
        F = np.vstack((top, updated @ now, *bottom))
        out.append(max(abs(P4[8,8]), abs(np.linalg.eigvals(F)).max()))
    return np.array(out)
