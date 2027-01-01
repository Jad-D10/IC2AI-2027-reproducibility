"""Independent integer Schur tests for the nominal archived gain roles.

No spectral tolerances in the sign test. Uses SI decimal model constants as
rationals and the exact binary64 gains identified by the lock digests. Checks
only the existing 0 and 4 tick conditions. No simulation or fitting.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import gcd, lcm

import numpy as np

from gains import check, transverse_radii

H = [Q("2.1"), Q(".031"), Q(".034"), Q(".064")]
D = [Q(".15")] + [Q(".12")]*3
h = Q(1,500)
gravity = Q("9.81")
Z1 = [-1, 1]


# Coefficients ordered by ascending degree throughout.
def add(*seq):
    c = [0] * max(map(len, seq))
    for p in seq:
        for i, x in enumerate(p):
            c[i] += x
    return c


def scale(a, p):
    return [a*x for x in p]


def times(p,q):
    c = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                c[i+j] += a*b
    return c


def schur(coeff):
    """Strict pass, or a strict failure proving a root outside. Refuse all ties."""
    c = coeff
    while len(c) > 1:
        tail, lead = c[0], c[-1]
        check(lead != 0 and abs(tail) != abs(lead), "degenerate Schur step")
        if abs(tail) > abs(lead):
            return False
        n = len(c) - 1
        new = [lead*c[k] - tail*c[n-k] for k in range(1,n+1)]
        common = gcd(*new)
        c = [x//common for x in new]
    return True


def transfer(i):
    """Return the 3 scalar numerators/denominator from the constant-input hold.

    Compute RK4 exactly by four explicit slopes on unit columns. Coordinates
    are e (desired minus actual), v, delivered wrench perturbation w, hold u.
    """
    def slope(y):
        e,v,w,u = y
        return [v, -(D[i]*v+w)/H[i], 50*(u-w), 0]

    def step(y):
        k1 = slope(y)
        k2 = slope(add(y, scale(h/2,k1)))
        k3 = slope(add(y, scale(h/2,k2)))
        k4 = slope(add(y, scale(h,k3)))
        return add(y, scale(h/6, add(k1, scale(2,k2), scale(2,k3), k4)))

    a,b,c = [step(col) for col in [[0,1,0,0],[0,0,1,0],[0,0,0,1]]]
    check(b[2] == Q(217161,240000) and c[2] == 1-b[2], "lag polynomial")
    zm, za = [-b[2],1], [-a[1],1]
    vel = add([b[1]*c[2]],scale(c[1],zm))
    pos = add(scale(a[0],vel),times(za,add([b[0]*c[2]],scale(c[0],zm))))
    return pos, times(vel,Z1), times(times(za,zm),Z1)


def column(law, g, j, delay):
    """Column j of the polynomial characteristic equation after clearing poles."""
    e,v,den = TRANSFER[j]
    u = []
    if law.startswith("LQI") or law == "PID":
        integral = scale(h,e)
        e,v,den = [times(t,Z1) for t in (e,v,den)]
        if law.startswith("LQI"):
            for i in range(4):
                u.append(add(scale(g[12*i+j],integral), scale(g[12*i+j+4],e),
                             scale(g[12*i+j+8],v)))
        else:
            u = [[0] for _ in H]
            u[j] = add(scale(g[4+j], integral), scale(g[j],e), scale(g[8+j],v))
    else:
        u = [[0] for _ in H]
        surface = add(v,scale(g[j],e))
        if law.startswith("ABS"):
            u[j] = add(e, scale(g[4+j],surface), scale(H[j]*g[j]-D[j],v))
            if j == 0:
                # The only continuously excited estimate at steady hover is mass.
                u[j] = add(times(Z1,u[j]), scale(h*gravity**2*g[8],surface))
                den = times(Z1,den)
        else:
            slope = g[4+j]/g[8+j] if law == "SMC-S" else g[8]
            u[j] = add(scale(H[j]*slope,surface), scale(H[j]*g[j]-D[j],v))
    out = [scale(-1,p) for p in u]
    out[j] = add(out[j], [0]*delay + den)
    mult = lcm(*(Q(x).denominator for p in out for x in p))
    return [[int(x*mult) for x in p] for p in out]


def determinant(cols):
    terms = []
    for perm in permutations(range(4)):
        inv = sum(perm[i] > perm[j] for i in range(4) for j in range(i+1,4))
        p = [(-1)**inv]
        for j, i in enumerate(perm):
            p = times(p,cols[j][i])
        terms.append(p)
    return add(*terms)


def classify(law, gain):
    # A failure in any independent scalar factor is a failure of the product.
    g = [Q.from_float(float(x)) for x in gain.ravel()]
    status = []
    for delay in (0,4):
        cols = [column(law,g,j,delay) for j in range(4)]
        polys = [determinant(cols)] if law.startswith("LQI") else [cols[i][i] for i in range(4)]
        degree = sum(len(p)-1 for p in polys)
        check(degree == 12 + 4*delay + (4 if law.startswith("LQI") or law=="PID"
                                       else int(law.startswith("ABS"))), "degree")
        flags = [schur(p) for p in polys]
        status.append(all(flags))
    check((np.array(status) == (transverse_radii(law, gain)<1)).all(), "Schur/radius mismatch")
    return tuple(status)


TRANSFER = [transfer(i) for i in range(4)]
