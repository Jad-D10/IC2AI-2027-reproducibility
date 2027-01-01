"""Structured H-infinity design per channel (same problem as v4_hinf.m / systune), for the reference implementation's V4 engine.
Static gain K = [KI KP KD] on (int e, e, e_dot); plant G(s) = 1/(H s^2 + D s) * 1/(tau_m s + 1).
  soft1  || W1 dmax T(d->e) ||inf,   W1 = (s/2 + wb)/(s + 1e-3 wb)
  soft2  || kappa sigma/ulim T([n nd]->u) ||inf
  hard   || W3 T(d->u) ||inf <= 1,   W3 = (2.1 tau s + dg)/(tau s + 1)
minimize max(soft1, soft2) subject to hard <= 1 and closed-loop stability."""
import numpy as np
from scipy.optimize import minimize
H=np.array([2.1,.031,.034,.064]); D=np.array([.15,.12,.12,.12]); TAU=.02
DMAX=np.array([15,.5,.5,.1]); ULIM=np.array([20.6,.5,.5,.1]); SIG=np.sqrt([1e-3,1e-5,1e-5,1e-5])
w=np.logspace(-4,4.5,1500); s=1j*w
def parts(k,c,wb,kap,tau,dg):
    KI,KP,KD=k
    G=1/((H[c]*s**2+D[c]*s)*(TAU*s+1)); C=KI/s+KP+KD*s; L=C*G; S=1/(1+L)
    W1=(s/2+wb)/(s+1e-3*wb); W3=(2.1*tau*s+dg)/(tau*s+1)
    f1=np.max(np.abs(W1*DMAX[c]*G*S))
    f2=np.max(kap*SIG[c]/ULIM[c]*np.sqrt(np.abs((KI/s+KP)*S)**2+np.abs(KD*S)**2))
    hd=np.max(np.abs(W3*L*S))
    return f1,f2,hd
def stable(k,c):
    KI,KP,KD=k
    r=np.roots([H[c]*TAU,H[c]+D[c]*TAU,D[c]+KD,KP,KI])
    return np.all(r.real<0)
wg=np.logspace(-3.5,4.2,260); sg=1j*wg
def cons_vec(x,c,wb,kap,tau,dg):
    """per-frequency constraints >= 0 for the epigraph form: t - f1(w), t - f2(w), 1 - hard(w), Hurwitz"""
    KI,KP,KD=np.exp(x[:3]); t=x[3]
    G=1/((H[c]*sg**2+D[c]*sg)*(TAU*sg+1)); C=KI/sg+KP+KD*sg; L=C*G; S=1/(1+L)
    W1=(sg/2+wb)/(sg+1e-3*wb); W3=(2.1*tau*sg+dg)/(tau*sg+1)
    f1=np.abs(W1*DMAX[c]*G*S); f2=kap*SIG[c]/ULIM[c]*np.sqrt(np.abs((KI/sg+KP)*S)**2+np.abs(KD*S)**2); hd=np.abs(W3*L*S)
    a4,a3,a2,a1,a0=H[c]*TAU,H[c]+D[c]*TAU,D[c]+KD,KP,KI
    r1=(a3*a2-a4*a1)/(a3*a2); r2=(a3*a2*a1-a4*a1**2-a3**2*a0)/(a3*a2*a1)
    return np.r_[(t-f1)/max(t,1e-9),(t-f2)/max(t,1e-9),0.998-hd,r1-1e-6,r2-1e-6]
def design_channel(c,wb,kap,tau=.008,dg=.2,k0=None,scales=(1.0,0.3,0.1,3.0)):
    if k0 is None: k0=np.array([.1,1,.3])*np.array([H[c]*wb**3/4,H[c]*wb**2,H[c]*wb])
    best=None; fallback=None
    for sc in scales:
        x0=np.log(k0*sc)
        for i in range(60):
            k=np.exp(x0)
            if stable(k,c) and parts(k,c,wb,kap,tau,dg)[2]<=0.99: break
            x0=x0+np.log([.6,.7,.8])
        k=np.exp(x0)
        if not (stable(k,c) and parts(k,c,wb,kap,tau,dg)[2]<=0.99): continue
        if fallback is None: fallback=(k.copy(),max(parts(k,c,wb,kap,tau,dg)[:2]),parts(k,c,wb,kap,tau,dg)[2])
        t0=max(parts(k,c,wb,kap,tau,dg)[:2])*1.01
        X0=np.r_[x0,t0]
        r=minimize(lambda X: X[3],X0,method='SLSQP',constraints=[dict(type='ineq',fun=cons_vec,args=(c,wb,kap,tau,dg))],
                   bounds=[(-15,15)]*3+[(1e-9,None)],options=dict(maxiter=300,ftol=1e-10))
        k=np.exp(r.x[:3])
        if not stable(k,c): continue
        f1,f2,hd=parts(k,c,wb,kap,tau,dg)
        if hd>1.005: continue
        v=max(f1,f2)
        if best is None or v<best[1]: best=(k,v,hd)
    opt=best is not None
    if best is None: best=fallback
    if best is None: return np.array([1e-6,1e-6,1e-6]),dict(soft=np.inf,hard=np.inf,ok=False,opt=False)
    k,v,hd=best
    return k,dict(soft=v,hard=hd,ok=True,opt=opt)
def design(wb,kap,tau=.008,dg=.2,fast=False):
    K=np.zeros((3,4)); info=[]
    for c in range(4):
        k,i=design_channel(c,wb[c],kap[c],tau,dg,scales=(1.0,) if fast else (1.0,0.3,0.1,3.0))
        if fast and not i.get('opt',False): k,i=design_channel(c,wb[c],kap[c],tau,dg)
        K[:,c]=k; info.append(i)
    return K,info
def to_lqid(K):
    """3x4 [KI;KP;KD] -> 4x12 gain on (xi, e, e_dot), the LQI-D input of the reference implementation's engine"""
    M=np.zeros((4,12))
    for c in range(4): M[c,c]=K[0,c]; M[c,4+c]=K[1,c]; M[c,8+c]=K[2,c]
    return M
