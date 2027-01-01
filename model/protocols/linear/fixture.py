"""Common matrix interface for the restricted linear comparison."""
from study import np
import pilot as p

EPS = np.array([.41, .023, .026, .021])
OUT = np.array([2.1*9.81, .5, .5, .1])
VARS = ("Je", "TV", "J", "z", "roll", "pitch", "yaw", "outside", "bounds", "peak")
LIMIT = np.sqrt(1.3e6)
D0 = np.loadtxt(p.source("inputs/diagonal.csv"), delimiter=",")
XD = p.diagonal_coordinates()


def radii(g):
    p.linear.controls["LQI"] = (None, g)
    return [float(max(abs(np.linalg.eigvals(p.linear.system("LQI", d)[0]))))
            for d in (0, 4)]


def reduced_radius(g, delay):
    """Check non-redundant hover modes by propagating independent basis columns.

    Exact local actuator composition gives 4 wrench states plus decoupled
    null-space lag modes. Advance with RK4, holding the input during the step.
    """
    h = .002
    inverse = 1 / np.array([2.1, .031, .034, .064])[:, None]
    drag = np.array([.15, .12, .12, .12])[:, None]
    basis = np.eye(16 + 4*delay)
    q, state, fifo = basis[:4], basis[4:16], basis[16:]
    request = g @ basis[:12]
    hold = fifo[:4] if delay else request

    def rhs(z):
        vel, lag = z[4:8], z[8:12]
        return np.vstack([vel, -(drag*vel + lag)*inverse, (hold-lag)/.02])

    k1 = rhs(state)
    k2 = rhs(state + .5*h*k1)
    k3 = rhs(state + .5*h*k2)
    k4 = rhs(state + h*k3)
    increment = h*(k1 + 2*k2 + 2*k3 + k4)/6
    next_fifo = np.vstack([fifo[4:], request]) if delay else fifo
    matrix = np.vstack([q + h*state[:4], state+increment, next_fifo])
    return float(np.max(abs(np.linalg.eigvals(matrix))))


def inputs(ids):
    return {s: p.v4.scenario("random", s) for s in ids}


def score_trace(log, info):
    """Use only complete unmodified V4 traces. Return no metrics on failure."""
    if info[0] or not np.isfinite(log[:, :30]).all():
        return None
    assert log.shape == (6000, 42) and abs(info[1]-11.998) < 1e-12
    e = np.linalg.norm(log[:, :4] - log[:, 4:8], axis=0)*np.sqrt(.002)
    je = (e / EPS).mean()
    command = log[:, 22:28]
    step = abs(np.diff(command, axis=0))
    tv = step.sum()/72
    outside = log[:, 28].mean()*100
    bound = ((command < 1e-5) | (command > LIMIT-1e-5)).any(1).mean()*100
    assert command.min() >= -1e-8 and command.max() <= LIMIT+1e-8
    return np.array([je, tv, je+tv/5000, *e, outside, bound, step.max()])


def trajectory(g, sc):
    return p.v4.run(sc, "LQID", "RLS", exact=1, delay=0, g=g, gamma=.01, trace=True)


def verify_request(g, sc, log):
    """Recover the matrix law from recorded states and held noise."""
    n = len(log)
    ref = sc[0]
    freq = np.array([4., 7., 7., 7.])
    noise = sc[-1][np.arange(n)//50]
    observed = log[:, :4] + noise[:, :4]
    rates = log[:, 38:42] + noise[:, 4:]
    error = log[:, 4:8] - observed
    prior = np.vstack([np.zeros(4), log[:-1, 12:16]])
    keep = ~((np.abs(prior) > [.2,.01,.01,.002]) & (prior*error < 0))
    integral = np.vstack([np.zeros(4), np.cumsum(.002*keep[:-1]*error[:-1], axis=0)])
    # Invert the exact held filter position update, except at the final
    # sample where there is no next position. Use the exact rate update there.
    decay = np.exp(-.002*freq)
    offset = log[:, 4:8]-ref
    derivative = np.zeros((n, 4))
    derivative[:-1] = ((log[1:, 4:8]-ref[:-1])/decay-offset[:-1])/.002 - freq*offset[:-1]
    a = derivative[-2]+freq*offset[-2]
    derivative[-1] = (derivative[-2]-.002*freq*a)*decay
    assert abs(derivative[0]).max() < 1e-10
    accel = freq**2*(ref-log[:, 4:8])-2*freq*derivative
    lin = np.column_stack([integral, error, derivative-rates]) @ g.T
    pred = lin + accel*[2.1,.031,.034,.064] + derivative*[.15,.12,.12,.12]
    tilt = np.maximum(.2, np.cos(observed[:,1])*np.cos(observed[:,2]))
    pred[:, 0] = (pred[:, 0]+2.1*9.81)/tilt
    inverse = log[:, 8:12] @ p.v4.Ai.T
    np.testing.assert_array_equal(((inverse < 0) | (inverse > 1)).any(1), log[:, 28])
    delivery = log[:, 22:28]**2 @ p.v4.A.T - log[:, 8:12]
    gap = float(abs(pred-log[:, 8:12]).max())
    residual = float(abs(delivery-log[:, 12:16]).max())
    assert gap < 1e-8 and residual < 1e-9, (gap, residual)
    return gap, residual


