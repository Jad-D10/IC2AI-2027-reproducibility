"""Independent arithmetic on selected raw traces and same-request reference solves."""
import numpy as np

from study import METRICS


def feasible(p):
    d = abs(p[:,:3]-p[:,3:])
    t = np.sum(p,axis=1)
    return (d.max(axis=1)<=1+1e-10) & (d.sum(axis=1)<=np.minimum(t,6-t)+1e-10)


def verify_trace(sc, L, info, o):
    # Rebuild the V4 nominal map without reading the simulator's precomputed matrices.
    A = np.array([[15e-6]*6, np.array([-1,-2,-1,1,2,1])*15e-6/8,
                  np.array([-1,0,1,1,0,-1])*np.sqrt(3)*15e-6/8,
                  np.array([-1,1,-1,1,-1,1])*1.7e-7])
    weights = np.array([1.,3.,3.,1.])/np.linalg.norm(A*1300000,axis=1)
    steps = int(round(o["end_s"]*500))+1
    assert 1<=steps<=6000 and len(L)==6000
    live = L[:steps]
    err = live[:,:4]-live[:,4:8]
    # Full status from observed states and recorded rates.
    bad = np.logical_or.reduce((np.any(abs(live[:,1:3])>1.4,axis=1), abs(err[:,0])>10,
                                ~np.isfinite(live[:,np.r_[0:4,16:22,38:42]]).all(axis=1)))
    if o["fail"]:
        assert bad[-1] and not bad[:-1].any()
        assert np.isnan(L[steps:,:30]).all()
        assert np.isnan([o[k] for k in METRICS]).all()
        return None
    assert steps==6000 and not bad.any() and not info[0]
    speed = L[:,22:28]
    y = np.linalg.norm(err,axis=0)/np.sqrt(500)
    j = sum(x/u for x,u in zip(y,[.41,.023,.026,.021]))/4
    inc = np.abs(speed[1:]-speed[:-1])
    x0 = 2.1*9.81/(6*15e-6*1300000)
    X = np.linalg.norm((speed/np.sqrt(1300000))**2-x0)/np.sqrt(6000)
    static = np.einsum("ts,js->tj",speed**2,A) - L[:,8:12]
    delivered = np.einsum("ts,ts,js->tj",L[:,16:22]**2,sc[3],A)+sc[4]-L[:,8:12]
    bound = (np.min(speed,axis=1)<1e-5)|(np.max(speed,axis=1)>np.sqrt(1300000)-1e-5)
    inv = L[:,8:12] @ np.linalg.pinv(1300000*A).T
    exterior = np.any((inv<0)|(inv>1),axis=1)
    assert np.array_equal(exterior,L[:,28].astype(bool))
    rms = lambda a: np.linalg.norm(a*weights)/np.sqrt(6000)
    expected = [j,inc.sum()/72,*y,bound.mean(),exterior.mean(),rms(static),rms(delivered),X,inc.max()]
    delta = np.abs(np.array(expected)-[o[k] for k in METRICS])
    assert np.max(delta)<=1e-9, delta
    return delta


