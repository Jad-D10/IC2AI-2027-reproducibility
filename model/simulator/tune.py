"""Equal-budget pilot. Run after build.py. No test flights are used here."""
from engine import *
import json
# Scale the rotor-effort metric to the same diagonal as the baseline.
def R_eff(eta):
    B=Ab*np.array([1,eta,1,1,1,1])
    M=np.linalg.inv(B@B.T)
    d=1/np.sqrt(np.diag(M))/[m*9.81,.5,.5,.1]
    return d[:,None]*M*d[None,:]
base={'PID':gains['PID'],'LQI-D':gains['LQID'],'LQI-F':gains['LQID'],'ABS-S':gains['ABS'],'ABS-M':np.r_[gains['ABS'],.002],'SMC-S':gains['SMC'],'SMC-M':gains['USMC']}
def factors(x):
    # SPD weights with arbitrary lower triangular factors. Fix the first R pivot.
    q=base['LQI-D']*10**x[:12]
    L=np.eye(12);T=np.eye(4)
    L[np.tril_indices(12,-1)]=.12*x[12:78]
    T[np.tril_indices(4,-1)]=.4*x[81:87]
    U=np.sqrt(q)[:,None]*L
    V=(np.sqrt(10**np.r_[0.,x[78:81]])/[m*9.81,.5,.5,.1])[:,None]*T
    return U@U.T,V@V.T
def decode(name,x):
    if name=='LQI-F':
        Q,R=factors(x)
        return 'LQID',F(design(R=R,Q=Q)),Q
    v=base[name]*10**x
    if name=='LQI-D':
        return 'LQID',F(design(Q=np.diag(v))),np.diag(v)
    return name,v,None
def valid(n):
    y=J*(.8+.5*uniform(90000+37*n,40)[9:12])
    return bool(y.sum()-2*max(y)>=.001)
def training():
    raise RuntimeError("Use benchmark.py with a development split.")
def first(name):
    return min((json.loads(Path(f'initial/{name}_{s}.json').read_text()) for s in (17,34,51)),key=lambda z:z['best'])
def selected():
    return float(Path('results/selected.txt').read_text())
def alternative():
    return .01 if selected()!=.01 else 10.
def tune(job):
    from time import process_time
    tick=process_time()
    initial=job[1] in (17,34,51)
    gamma=.01 if initial else selected()
    name,seed,budget=job[:3];scale=job[3] if len(job)>3 else 5000;scenarios=training();rng=np.random.default_rng(seed)
    # CMA-ES adapted from the draft's cmaes_min.m, with a hard evaluation cap.
    n=87 if name=='LQI-F' else len(base[name])
    def score(x):
        try:c,g,_=decode(name,x)
        except (ValueError,np.linalg.LinAlgError,AssertionError):return 100.
        total=0
        for sc in scenarios:
          for delay in [0,4]:
            o=run(sc,c,'RLS',exact=1,delay=delay,g=g,gamma=gamma)
            total+=.25*((100-50*o['end_s']/(len(sc[0])*dt)) if o['fail'] else o['Je']+o['tv']/scale)
        return float(total)
    xm=np.zeros(n);pc=xm.copy();ps=xm.copy();C=np.eye(n);sigma=.16
    if not initial: xm=np.array(first(name)["x"]);sigma=.08
    la=9+int(3*np.log(n));mu=la//2;w=np.log((mu+.5)/np.arange(1,mu+1));w/=sum(w)
    me=1/sum(w*w);cc=(4+me/n)/(n+4+2*me/n);cs=(me+2)/(n+me+5)
    c1=2/((n+1.3)**2+me);cm=min(1-c1,2*(me-2+1/me)/((n+2)**2+me))
    dm=1+2*max(0,np.sqrt((me-1)/(n+1))-1)+cs;chi=np.sqrt(n)*(1-1/(4*n)+1/(21*n*n))
    ne=1;best=xm.copy();start=low=score(xm);history=[low]
    while ne<budget:
        E,B=np.linalg.eigh(C)
        Z=rng.normal(size=(n,la));Y=B@(np.sqrt(np.maximum(1e-20,E))[:,None]*Z)
        raw=xm[:,None]+sigma*Y;X=np.clip(raw,-1,1);val=[]
        for x,r in zip(X.T,raw.T):
            cost=score(x);ne+=1;val.append(cost+10*np.sum((x-r)**2))
            if cost<low:best=x.copy();low=cost
            history.append(low)
            if ne>=budget:break
        if ne>=budget:break
        ix=np.argsort(val)[:mu];y=Y[:,ix]@w;xm+=sigma*y
        ps=(1-cs)*ps+np.sqrt(cs*(2-cs)*me)*B@(Z[:,ix]@w)
        hs=np.linalg.norm(ps)/np.sqrt(1-(1-cs)**(2*(ne-1)/la))/chi<1.4+2/(n+1)
        pc=(1-cc)*pc+hs*np.sqrt(cc*(2-cc)*me)*y
        C=(1-c1-cm)*C+c1*(np.outer(pc,pc)+(1-int(hs))*cc*(2-cc)*C)+cm*(Y[:,ix]*w)@Y[:,ix].T
        sigma*=np.exp(cs/dm*(np.linalg.norm(ps)/chi-1));C=(C+C.T)*.5
    result=dict(allocator='RLS',gamma=gamma,cpu=process_time()-tick,name=name,seed=seed,start=start,best=low,x=best.tolist(),history=history)
    (Path(f'initial/{name}_{seed}.json') if initial else Path(f'results/{name}_{seed}.json') if len(job)==3 else Path(f'extra/{name}_{seed}_{scale}.json')).write_text(json.dumps(result))
    return name,seed,start,low
