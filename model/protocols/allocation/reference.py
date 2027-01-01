# Parsed by solver.oracle with the local allocation matrices.

def peak(x):
    return np.abs(x).max(axis=1)


def faces(tau, gamma, weight=W):
    """Vectorized 729-face cross-check. No reliance on pair symmetry or BVLS.

    On each face use the minimum length displacement from p, even for rank
    deficient faces. A rejected candidate can only move the optimum to a
    subface (also enumerated). Use stationarity, not rounded objective bins,
    to screen candidates before the nearest-to-p comparison.
    """
    C = weight@A
    p = tau@Ai.T
    G = C.T@C + gamma*np.eye(6)
    best = np.full(len(tau), np.inf)
    chosen = np.full_like(p, np.nan)
    for state in product((-1, 0, 1), repeat=6):
        free = np.array(state) == 0
        x = p.copy()
        x[:, ~free] = (np.array(state)[~free] == 1).astype(float)
        if free.any():
            M = np.vstack([C[:, free], np.sqrt(gamma)*np.eye(free.sum())])
            # Use SVD of the augmented rectangular matrix, including at gamma=0.
            x[:, free] += (p-x) @ C.T @ np.linalg.pinv(M, rcond=1e-13)[:, :4].T
        ok = (x.min(axis=1) >= -1e-11) & (x.max(axis=1) <= 1+1e-11)
        if not ok.any():
            continue
        pg = peak(x - np.clip(x-(x-p)@G, 0., 1.))
        dist = np.sum((x-p)**2, axis=1)
        take = ok & (pg < 1e-11) & (dist < best)
        best[take], chosen[take] = dist[take], x[take]
    if not np.isfinite(chosen).all():
        raise ArithmeticError("No certified candidate on any face")
    return chosen.clip(0., 1.)
