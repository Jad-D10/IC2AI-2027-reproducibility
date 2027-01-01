"""Scenario generator and metric calculations translated from the team's MATLAB files."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import ctypes as ct
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.linalg import solve_continuous_are
F=lambda a: np.asfortranarray(a,dtype=np.float64)
f=ct.CDLL(str(Path('flight.so').resolve())).flight
X=np.ctypeslib.ndpointer(dtype=np.float64,flags='F_CONTIGUOUS')
I=ct.c_int
f.argtypes=[X]*4+[I,X,I]+[X]*8+[I,I,X,X,I,I,ct.c_double]
f.restype=None
J=np.array([.031,.034,.064]) # illustrative projection with +0.001 triangle slack
m=2.1; dt=.002
A=F([1.5e-5*np.ones(6),1.5e-5*.125*np.array([-1,-2,-1,1,2,1]),1.5e-5*.125*np.sqrt(3)*np.array([-1,0,1,1,0,-1]),1.7e-7*np.array([-1,1,-1,1,-1,1])])
Ab=F(1.3e6*A); Ai=F(np.linalg.pinv(Ab))
W=np.diag([1,3,3,1]/np.linalg.norm(Ab,axis=1))
G=(W@Ab).T@(W@Ab)
names=['PID','ABS','SMC','LQID','LQIF','USMC']
allocs=['PIS','CLS','RLS','CLSW','IDEAL']
gains={c:loadmat('inputs/tuned_'+c+'.mat',simplify_cells=True)['res']['g'] for c in names if c!='LQIF'}
def design(rate=(0,0,0),R=None,Q=None):
    a,b,c=rate; x,y,z=J
    D=-np.diag([.15/m,*(.12/J)])
    D[1:,1:]+=np.array([[0,c,b],[c,0,a],[b,a,0]])*np.array([(y-z)/x,(z-x)/y,(x-y)/z])[:,None]
    H=np.eye(12,k=4); H[8:,8:]=D
    B=np.zeros((12,4)); B[8:]=-np.diag([1/m,*(1/J)])
    if Q is None: Q=np.diag(gains['LQID'])
    if R is None: R=np.diag(1/np.array([m*9.81,.5,.5,.1])**2)
    K=-np.linalg.solve(R,B.T@solve_continuous_are(H,B,Q,R))
    assert max(np.linalg.eigvals(H+B@K).real)<0
    return K
K0=design()
vec={**gains,'LQID':F(K0),'LQIF':F(np.stack([K0]+[design(r)-design(-r) for r in np.eye(3)*.5],axis=2))}
def uniform(seed,n):
    u=[]
    for i in range(n):
        seed=(seed*16807)%2147483647
        u.append(seed/2147483647)
    return np.array(u)
def scenario(mode,seed=0,rate=1.5,health=.75):
    T={'training':17,'imcet':24,'rad':24}.get(mode,12)
    N=T*500;t=np.arange(N)*dt
    r=np.zeros((N,4));mass=np.full(N,m);j=np.tile(J,(N,1));eff=np.ones((N,6));bias=np.zeros((N,4));wind=np.zeros(N)
    if mode=='training':seed=101
    if mode=='random':
        u=uniform(90000+37*seed,40)[7:];seed+=5000
        mass*=.8+.5*u[1];j*=.8+.5*u[2:5];eff*=.8+.2*u[5:11]
    z=uniform(seed,8*T*10) if seed else None
    if seed:
        p,b=np.split(z,2);h=np.sqrt(-2*np.log(p));b=2*np.pi*b
        noise=np.r_[h*np.cos(b),h*np.sin(b)].reshape((-1,8),order='F')*np.sqrt(np.array([1e-4,1e-6,1e-6,1e-6]*2)/.1)
    else:noise=np.zeros((10*T,8))
    def window(a,b):return (t>=a)&(t<b)
    def ramp(start,slope,d):r[:,0]+=np.sign(d)*np.minimum(abs(d),slope*np.maximum(0,t-start))
    def wave(i,start,end,amp,w):
        on=window(start,end); y=np.sin(w*(t[on]-start))
        r[on,i]=amp*(np.sign(y+1e-9) if i==3 else y)
    pi2=2*np.pi
    if mode!='training':ramp(0,5,5)
    if mode in ('imcet','rad'):
        k=pi2 if mode=='imcet' else 1.
        wave(1,3,13,.2,k*1.5);wave(2,2,13,.15,k*1.5);wave(3,3,13,.1,k*.5)
        on=window(5,7);eff[on]=[.9,.75,1,1,.9,.75];bias[on]=[-2,0,1,0]
        mass[window(10,11)]=3;mass[window(11,12)]=1.2
        j[window(10,12)]=[.038+.001/3,.031+.001/3,.068+.002/3] # projection of [.035,.028,.072] with slack .001
        wind[window(15,18)]=19;wind[window(18,21)]=-19
    elif mode in ('aggressive','weak'):
        ramp(5,3,-2.4);ramp(8,4,4)
        wave(1,2,11,.6,pi2*.8);wave(2,2,11,.5,pi2*.6);wave(3,2,11,.2,pi2*.4)
        if mode=='weak':eff[:,1]=health
    elif mode=='training':
        ramp(0,4,4);ramp(8,2.5,-1.5)
        wave(1,2,13,.25,pi2);wave(2,2.5,13,.2,pi2*.8);wave(3,3,13,.12,pi2*.4)
        eff[window(3.5,5.5),2]=.75;eff[window(3.5,5.5),5]=.9
        bias[window(6,7.5),1]=1;bias[window(8,9.5),2]=-1
        mass[window(10,11.5)]=2.9;j[window(10,11.5)]*=1.15
        wind[window(12,14)]=-19;wind[window(14,16)]=19
    elif mode=='random':
        ramp(6,4,5*u[11]-2.5)
        wave(1,2,11,.1+.5*u[12],pi2*(.3+1.2*u[13]));wave(2,2,11,.1+.4*u[14],pi2*(.3+1.2*u[15]))
        wave(3,2,11,.05+.15*u[16],pi2*(.25+.35*u[17]))
        t0=3+5*u[18];wind[window(t0,t0+2)]=30*u[19]-15
        t1=3+5*u[20];bias[window(t1,t1+1.5),1:3]=u[21:23]-.5
    elif mode=='turn':
        r[:,3]=rate*np.maximum(t-1.5,0);wave(1,3,12,.4,4);wave(2,3,12,.4,3.2)
    else:raise ValueError(mode)
    return tuple(map(F,[r,mass,j,eff,bias,wind,noise]))
def run(sc,c,al='RLS',exact=1,gamma=None,delay=0,shape=0,init=1,g=None,priority=(1,3,3,1),trace=False):
    if gamma is None and al=="RLS":gamma=float(Path("results/selected.txt").read_text())
    pp=F([m,9.81,*J,.15,.12,1.3e6,.02,dt,4,7,7,7,.2,.01,.01,.002,np.sqrt(m*9.81/(6*1.5e-5)),delay])
    N=len(sc[0]);L=np.full((N,42),np.nan,order='F');info=np.zeros(13)
    v=vec[c] if g is None else F(g)
    allnames=names+['ABS-S','ABS-M','SMC-S','SMC-M']
    required=[12,12,12,48,192,9,12,13,12,9]
    assert v.size==required[allnames.index(c)] and 0<=delay<64
    assert [z.shape for z in sc]==[(N,4),(N,),(N,3),(N,6),(N,4),(N,),(N//50,8)]
    if priority==(1,3,3,1): H=G
    else:
        M=np.diag(priority/np.linalg.norm(Ab,axis=1))@Ab
        H=M.T@M
    f(pp,A,Ab,Ai,allocs.index(al),F(H+np.eye(6)*(gamma if al=='RLS' else 0)),allnames.index(c)+1,v,*sc,N,len(sc[-1]),L,info,exact,shape,init)
    if trace:return L,info
    err=np.sqrt(dt*np.sum((L[:,:4]-L[:,4:8])**2,axis=0))
    tv=np.mean(np.sum(abs(np.diff(L[:,22:28],axis=0)),axis=0))/(N*dt)
    dw=np.sqrt(np.mean(np.sum((L[:,12:16]@W)**2,axis=1)))
    bad=bool(info[0]) or not np.isfinite([*err,tv,dw]).all()
    if bad:tv=dw=np.nan;err[:]=np.nan
    if al=='IDEAL':tv=dw=np.nan
    return dict(fail=int(bad),end_s=info[1],stop_phi=info[10],stop_theta=info[11],stop_zerr=info[12],Je=np.mean(err/[.41,.023,.026,.021]),tv=tv,dw=dw,sat=100*L[:,28].mean(),e_z=err[0],e_phi=err[1],e_theta=err[2],e_psi=err[3],max_signal=max(info[2:6]),outside_pct=100*sum(info[6:10])/(4*N))
