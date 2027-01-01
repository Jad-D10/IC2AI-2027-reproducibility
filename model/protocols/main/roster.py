"""Development ID checks. The evaluator holds all other inputs."""
import numpy as np

SEED = 520261226
N = 20
P = 2147483647


def valid(k):
    # V4 tune.valid. Indices 9:12 of Park-Miller uniforms, no case generation.
    values = [((90000 + 37*k)*pow(16807, i, P) % P)/P for i in (10, 11, 12)]
    j = np.array([.031, .034, .064])*(.8 + .5*np.array(values))
    return bool(j.sum() - 2*max(j) >= .001)


def states(k):
    for s, n in [(90000+37*k, 40), (5000+k, 960)]:
        for _ in range(n):
            s = 16807*s % P
            yield s


