"""Paired whole-scenario medians crossed with independent development-set resampling."""
from dataclasses import dataclass
import warnings

import numpy as np


@dataclass
class Estimates:
    # One row per split, full-sample value then all panel resamples.
    values: np.ndarray

    def __sub__(self, other):
        return Estimates(self.values-other.values)

    def __add__(self, other):
        return Estimates(self.values+other.values)

    def __truediv__(self, scalar):
        return Estimates(self.values/scalar)

    @property
    def points(self):
        return self.values[:,0]

    @property
    def valid(self):
        return np.isfinite(self.points)


def percentiles(x, axis=None):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN slice encountered")
        return np.nanpercentile(x,[2.5,97.5],axis=axis)


def middle(x, axis=None):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "All-NaN slice encountered")
        return np.nanmedian(x,axis=axis)


def weighted_median(x, weights):
    """One cell per fit at a time, integer multiplicities for entire scenario rows."""
    flat=x.ravel()
    finite=np.flatnonzero(np.isfinite(flat))
    assert weights.shape[1]==len(x) and flat.size<32767
    if not len(finite):
        return np.full(len(weights),np.nan)
    order=finite[np.argsort(flat[finite])]
    # Each occurrence of a scenario brings its complete set of observed law scores.
    pos=order//(len(flat)//len(x))
    cumulative=np.cumsum(weights[:,pos],axis=1,dtype=np.int16)
    n=cumulative[:,-1:]
    left=(cumulative>(n-1)//2).argmax(axis=1)
    right=(cumulative>n//2).argmax(axis=1)
    values=(flat[order[left]]+flat[order[right]])*.5
    values[n[:,0]==0]=np.nan
    return values


class Crossed:
    def __init__(self, panel, n_fits=20, n_ids=96, n_draws=5000):
        assert panel in ("primary","repeat")
        self.n_fits, self.n_ids, self.n_draws=n_fits,n_ids,n_draws
        def panel_weights(seed,n):
            index=np.random.default_rng(seed).integers(0,n,(n_draws,n))
            w=np.array([np.bincount(s,minlength=n) for s in index],dtype=np.int16)
            assert (w.sum(axis=1)==n).all()
            return w
        self.fits=panel_weights(520261227,n_fits)
        self.cases=panel_weights(520261228+int(panel=="repeat"),n_ids)

    def estimate(self,x):
        x=np.asarray(x,dtype=float)
        assert x.shape[:2]==(self.n_fits,self.n_ids)
        z=x.reshape(self.n_fits,self.n_ids,-1)
        out=np.empty((self.n_fits,self.n_draws+1))
        out[:,0]=middle(z.reshape(len(z),-1),axis=1)
        for i,y in enumerate(z):
            out[i,1:]=weighted_median(y,self.cases)
        return Estimates(out)

    @staticmethod
    def _mean(z, weights):
        # A supported split with no completions on a resampled panel makes that
        # draw undefined whenever it is selected. Do not silently remove it.
        denom=weights.sum(axis=1)
        ok=(denom>0)&np.all((weights==0)|np.isfinite(z),axis=1)
        return np.divide((np.where(weights>0,z,0.)*weights).sum(axis=1),denom,
                         out=np.full(len(denom),np.nan),where=ok)

    def draws(self,x):
        assert x.values.shape==(self.n_fits,1+self.n_draws)
        active=x.valid
        w=self.fits[:,active]
        main=x.points[active][None,:]
        panels=x.values[active,1:].T
        return {"fit":self._mean(main,w),
                "scenario":self._mean(panels,np.ones_like(w)),
                "crossed":self._mean(panels,w)}

    def summarize(self,x):
        p=x.points[x.valid]
        record=dict(fits=len(p), positive=int((p>0).sum()), negative=int((p<0).sum()),
                    point=float(np.mean(p)) if len(p) else np.nan,
                    minimum=float(np.min(p)) if len(p) else np.nan,
                    maximum=float(np.max(p)) if len(p) else np.nan)
        for kind,z in self.draws(x).items():
            lo,hi=percentiles(z)
            record.update({kind+"_lo":lo,kind+"_hi":hi,kind+"_undefined":int(np.isnan(z).sum())})
        return record
