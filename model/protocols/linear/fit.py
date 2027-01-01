"""Fixed-budget linear benchmark. Use the root benchmark.py driver."""
import hashlib
import math
from time import process_time, perf_counter
from study import HERE, EYE, OFF, np, expand, links, mask, norms, put, read, rng, sha
import fixture as fx

BUDGET = (322, 966, 3006, 7206)
PHASE = (161, 161, 510, 1050)
PENALTY = {"G0": 0., "G2": .002}
SCALE = np.tile(fx.EPS, 3)[None, :] / fx.OUT[:, None]
CROSS = np.repeat([.5, .12, .025], 4) / SCALE
ON = expand(EYE)
SETTINGS = read(HERE / "roster.json")
SIGNATURE = sha(HERE / "fit.py")
ACTIVE = 1e-10


def family(arm):
    return int(arm.startswith("C"))


def parent(arm):
    return "CD" if family(arm) else "D"


def coordinates(arm, support):
    if family(arm):
        return np.arange(12 if arm == "CD" else 87)
    return np.flatnonzero(expand(support))


def base(arm):
    if family(arm):
        return np.concatenate([fx.XD, np.zeros(75)])
    return np.zeros(48)


def decode(arm, x):
    if family(arm):
        return fx.p.v4.decode("LQI-F", x)[1]
    w = x.reshape(4, 12)
    return np.where(ON, fx.D0*(1.5**w), CROSS*w)


def fingerprint(g):
    # Normalize signed zeros. Hash only, no export of fitted coefficients.
    raw = np.asarray(np.where(g == 0, 0., g), dtype="<f8").tobytes()
    return hashlib.sha256(raw).hexdigest()


def structural(g, allowed):
    y = g*SCALE
    gn = norms(y)
    assert np.all(gn[~allowed] <= ACTIVE)
    return dict(key=fingerprint(g), allowed=links(allowed), active=links(gn > ACTIVE),
                gt001=links(gn > .01), gt01=links(gn > .1),
                cross_sum=float(gn[OFF].sum()), exact_zero=int((g == 0).sum()),
                forced_zero=3*(16-int(allowed.sum())),
                axis_nonzero=int((gn[EYE] > ACTIVE).sum()))


def measure(arm, x, cases):
    try:
        g = decode(arm, x)
        r = fx.radii(g)
    except (AssertionError, ValueError, np.linalg.LinAlgError):
        return "decode", None, [], [], None
    if not np.isfinite(r).all() or max(r) >= 1:
        return "local", None, [], [], None
    values, stops = [], []
    for key, sc in cases.items():
        res = fx.p.v4.run(sc, "LQID", "RLS", exact=1, delay=0, g=g, gamma=.01)
        if int(res["fail"]):
            stops.append([key, float(res["end_s"])])
        else:
            values.append([float(res[k]) for k in ("Je", "tv", "e_z", "e_phi", "e_theta", "e_psi", "sat")])
    if stops:
        return "stop", None, stops, r, None
    assert len(values) == len(cases) == 4 and np.isfinite(values).all()
    return "ok", values, [], r, g


def strategy(center, sigma, random, count, evaluate):
    """Full-covariance CMA update as in C4-BS, stable sort, fixed population."""
    n = len(center)
    pc, ps, cov = np.zeros(n), np.zeros(n), np.eye(n)
    w = np.log(8.5/np.arange(1, 9))
    w /= sum(w)
    me = 1/sum(w*w)
    cc, cs = (4+me/n)/(n+4+2*me/n), (me+2)/(n+me+5)
    c1 = 2/((n+1.3)**2+me)
    cm = min(1-c1, 2*(me-2+1/me)/((n+2)**2+me))
    dm = 1+2*max(0, np.sqrt((me-1)/(n+1))-1)+cs
    chi = np.sqrt(n)*(1-1/(4*n)+1/(21*n*n))
    for gen in range(1, (count+15)//16+1):
        eig, basis = np.linalg.eigh(cov)
        z = random.normal(size=(n, 16))
        y = basis @ (np.sqrt(np.maximum(1e-20, eig))[:, None]*z)
        raw = center[:, None]+sigma*y
        merit = []
        for v in raw.T:
            x = np.clip(v, -1, 1)
            merit.append(evaluate(x, bool(np.any(x != v)))+10*np.sum((x-v)**2))
            count -= 1
            if not count:
                return
        idx = np.argsort(merit, kind="stable")[:8]
        step = y[:, idx] @ w
        center += sigma*step
        ps = (1-cs)*ps+np.sqrt(cs*(2-cs)*me)*basis @ (z[:, idx] @ w)
        hs = np.linalg.norm(ps)/np.sqrt(1-(1-cs)**(2*gen))/chi < 1.4+2/(n+1)
        pc = (1-cc)*pc+hs*np.sqrt(cc*(2-cc)*me)*step
        cov = ((1-c1-cm)*cov+c1*(np.outer(pc, pc)+(1-int(hs))*cc*(2-cc)*cov)
               + cm*(y[:, idx]*w) @ y[:, idx].T)
        sigma *= np.exp(cs/dm*(np.linalg.norm(ps)/chi-1))
        cov = (cov+cov.T)*.5


def phase_fit(i, arm, st, start, phase, center, fallback, support, cases):
    cpu0, wall0 = process_time(), perf_counter()
    idx = coordinates(arm, support)
    d = len(idx)
    count = PHASE[st]
    random = rng(526202, i, family(arm), st, start, phase, d)
    sigma = (.04 if phase else .08)*math.sqrt(12/d)
    lam = PENALTY.get(arm, 0.) if phase == 0 else 0.
    trace, rejects, offers = [], [], {}
    nominal = np.array(center)
    assert np.all(nominal[np.setdiff1d(np.arange(len(nominal)), idx)] == 0)

    def evaluate(v, clipped=False):
        number = len(trace)+1
        x = np.zeros_like(nominal)
        x[idx] = v
        state, scores, stopped, rho, g = measure(arm, x, cases)
        if state == "ok":
            je, tv = np.mean(scores, axis=0)[:2]
            raw = float(je+tv/5000)
            objective = raw+lam*float(norms(g*SCALE)[OFF].sum())
            assert math.isfinite(objective)
            metrics = dict(objective=objective, J=raw, Je=float(je), TV=float(tv))
            for criterion, value in metrics.items():
                if criterion not in offers or value < offers[criterion][criterion]:
                    if not family(arm):
                        assert np.count_nonzero(g[~expand(support)]) == 0
                    offers[criterion] = dict(**metrics, **structural(g, support), at=number,
                                             rows=scores, x=x.tolist(), rho=rho,
                                             boundary=int((abs(x[idx]) == 1).sum()))
            if number == 1:
                offers["initial"] = offers["J"]
        else:
            raw, objective = None, 100.
            rejects.append(dict(at=number, status=state, stopped=stopped))
        trace.append([raw, objective, int(state in ("ok", "stop"))*4, int(clipped),
                      process_time()-cpu0, perf_counter()-wall0])
        return objective

    evaluate(nominal[idx])
    used_fallback = "initial" not in offers
    if used_fallback:
        assert arm in PENALTY and phase == 1
        nominal = np.array(fallback)
    strategy(nominal[idx].copy(), sigma, random, count-1, evaluate)
    assert len(trace) == count
    return dict(i=i, arm=arm, stage=st, start=start, phase=phase, dim=d,
                support=links(support), sigma=sigma, penalty=lam, fallback=used_fallback,
                offers=offers, trace=trace, rejects=rejects, src=SIGNATURE,
                cpu=process_time()-cpu0, wall=perf_counter()-wall0)


def directory(root, i, arm, st):
    return root / "fit" / str(st) / f"{i:02}_{arm}"


def receipt(root, i, arm, st):
    r = read(directory(root, i, arm, st) / "receipt.json")
    assert r["src"] == SIGNATURE and (r["i"], r["arm"], r["stage"]) == (i, arm, st)
    return r


def development(root, i, arm, stage):
    dest = directory(root, i, arm, stage)
    rp = dest / "receipt.json"
    if rp.exists():
        return receipt(root, i, arm, stage)
    data = inputs(i)
    shared = receipt(root, i, parent(arm), 0)["best"] if stage else None
    previous = receipt(root, i, arm, stage-1)["best"] if stage > 1 else shared
    initial = np.asarray(previous["x"]) if previous else base(arm)
    best, hashes, previous_cost = previous, {}, previous["J"] if previous else None
    proposals, entries, rejected = [], [], []
    cpu, wall, calls, clipped = 0., 0., 0, 0
    valid_change = False
    for start in range(2):
        support = mask("F" if arm in ("CF", *PENALTY) else "D" if arm == "CD" else arm)
        center = initial.copy()
        for phase in range(2 if stage else 1):
            path = dest / f"s{start}p{phase}.json"
            if not path.exists():
                r = phase_fit(i, arm, stage, start, phase, center,
                              shared["x"] if stage else None, support, data)
                put(path, r)
            result = read(path)
            assert result["src"] == SIGNATURE
            assert (i, arm, stage, start, phase, links(support)) == tuple(
                result[k] for k in ("i", "arm", "stage", "start", "phase", "support"))
            hashes[path.name] = sha(path)
            cpu += result["cpu"]
            wall += result["wall"]
            calls += sum(t[2] for t in result["trace"])
            clipped += sum(t[3] for t in result["trace"])
            valid_change |= any(t[0] is not None for t in result["trace"][1:])
            rejected.extend(result["rejects"])
            options = result["offers"]
            if phase == 0:
                first = options["initial"]
                if previous is not None:
                    assert first["key"] == previous["key"] and first["J"] == previous["J"]
                else:
                    if not entries:
                        entries.append(first)
                        previous_cost = first["J"]
                    assert first == entries[0]
                center = np.array(options["objective"]["x"])
                if arm in PENALTY:
                    support = EYE | (norms(decode(arm, center)*SCALE) >= .10)
                    center[~expand(support).ravel()] = 0
            if not stage or phase == 1:
                if options:
                    if best is None or options["J"]["J"] < best["J"]:
                        best = options["J"]
                    for criterion in (("J", "TV", "Je") if stage else ("J",)):
                        entries.append(dict(options[criterion], start=start, criterion=criterion))
                else:
                    assert result["fallback"] and arm in PENALTY
                    # An entirely failed phase supplies no eligible candidate.
        proposals.append(result["offers"].get("J", {}).get("J"))
    assert best is not None and best["J"] <= previous_cost
    n = (4 if stage else 2)*PHASE[stage]
    assert n == BUDGET[stage] - (BUDGET[stage-1] if stage else 0)
    rejected_n = {k: sum(r["status"] == k for r in rejected) for k in ("decode", "local", "stop")}
    assert calls == 4*(n-rejected_n["decode"]-rejected_n["local"])
    result = dict(i=i, arm=arm, stage=stage, hashes=hashes, src=SIGNATURE, cpu=cpu, wall=wall,
                  n=n, calls=calls, clipped=clipped, **rejected_n, valid_change=valid_change,
                  stopped_trials=sum(len(r["stopped"]) for r in rejected), previous=previous_cost,
                  end=proposals, best=best, offers=entries)
    put(rp, result)
    return result


def inputs(i):
    # At most four single-threaded processes. Cache only the current development split.
    global cached
    if cached is None or cached[0] != i:
        cached = i, fx.inputs(SETTINGS["ids"]["T"+str(i)])
    return cached[1]


cached = None


