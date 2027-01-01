H=np.r_[m,J];D=np.array([.15,.12,.12,.12]); h=dt
w0=np.sqrt(m*9.81/(6*1.5e-5)); L=2*w0*A; C=1.3e6/(2*w0)*Ai
assert np.allclose(L@C,np.eye(4))
T=np.zeros((20,20));T[:4,4:8]=np.eye(4)
T[4:8,4:8]=-np.diag(D/H);T[4:8,8:14]=-L/H[:,None]
T[8:14,8:14]=-50*np.eye(6);T[8:14,14:]=50*np.eye(6)
T*=h;I=np.eye(20);R=I+T@(I+T@(.5*I+T@(I/6+T/24)))
def system(n,d):
    g=controls[n][1];ab=n.startswith('ABS');sm=n.startswith('SMC')
    r=1 if ab else 0 if sm else 4
    z=14+r
    F0=np.zeros((z+6*d,)*2);F0[:14,:14]=R[:14,:14]
    K=np.zeros((4,z))
    if ab:
        a,b=g[:4],g[4:8]
        K[:,:4]=np.diag(1+a*b);K[:,4:8]=np.diag(b+H*a-D)
        K[0,14]=9.81
        F0[14,[0,4,14]]=[h*g[8]*9.81*a[0],h*g[8]*9.81,1.]
    elif sm:
        a=g[:4];l=g[4:8]/g[8:] if n=='SMC-S' else g[8]
        K[:,:4]=np.diag(H*a*l);K[:,4:8]=np.diag(H*(a+l)-D)
    else:
        F0[14:18,:4]=h*np.eye(4);F0[14:18,14:18]=np.eye(4)
        if n=='PID':g=np.hstack([np.diag(v) for v in [g[4:8],g[:4],g[8:]]])
        K[:,:8]=g[:,4:];K[:,14:]=g[:,:4]
    if d:
        F0[:14,-6:]=R[:14,14:];F0[z:z+6,:z]=C@K
        F0[z+6:,z:-6]=np.eye(6*(d-1))
    else:F0[:14,:]+=R[:14,14:]@C@K
    return F0,K
rows=[]
