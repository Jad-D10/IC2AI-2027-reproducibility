"""C7 optimization/proposals.py with a sequential scoring callback for tails."""
import numpy as np


def proposal_matrix(x0, scores, seed, sigma, fill=None):
    n = len(x0)
    size = 9 + int(3*np.log(n))
    keep = size // 2
    weights = np.log((keep + 0.5)/np.arange(1, keep+1))
    weights /= sum(weights)
    eff = 1 / sum(weights*weights)
    cc = (4 + eff/n)/(n + 4 + 2*eff/n)
    cs = (eff + 2)/(n + eff + 5)
    one = 2/((n + 1.3)**2 + eff)
    many = min(1-one, 2*(eff - 2 + 1/eff)/((n+2)**2 + eff))
    damp = 1 + 2*max(0, np.sqrt((eff-1)/(n+1))-1) + cs
    chi = np.sqrt(n)*(1 - 1/(4*n) + 1/(21*n*n))
    covariance = np.eye(n)
    path, whitened = np.zeros(n), np.zeros(n)
    rng = np.random.default_rng(seed)
    mean = np.array(x0, float)
    out = np.empty((len(scores), n))
    out[0] = mean
    if fill is not None:
        fill(0, out[0])
    for i in range(1, len(out), size):
        j = min(i+size, len(out))
        eigen, basis = np.linalg.eigh(covariance)
        z = rng.normal(size=(n, size))
        steps = basis @ (np.sqrt(eigen.clip(1e-20))[:, None]*z)
        raw = mean[:, None] + sigma*steps
        out[i:j] = raw[:, :j-i].T.clip(-1, 1)
        if fill is not None:
            for a in range(i, j):
                fill(a, out[a])
        if j == len(out):
            break
        penalized = scores[i:j] + 10*np.sum((out[i:j]-raw.T)**2, axis=1)
        order = np.argsort(penalized)[:keep]
        step = steps[:, order] @ weights
        mean += sigma*step
        whitened = (1-cs)*whitened + np.sqrt(cs*(2-cs)*eff)*basis @ (z[:, order] @ weights)
        h = np.linalg.norm(whitened)/np.sqrt(1-(1-cs)**(2*(j-1)/size))/chi < 1.4+2/(n+1)
        path = (1-cc)*path + h*np.sqrt(cc*(2-cc)*eff)*step
        covariance = ((1-one-many)*covariance +
                      one*(np.outer(path, path) + (1-int(h))*cc*(2-cc)*covariance) +
                      many*(steps[:, order]*weights) @ steps[:, order].T)
        covariance = (covariance+covariance.T)/2
        sigma *= np.exp(cs/damp*(np.linalg.norm(whitened)/chi-1))
    return out
