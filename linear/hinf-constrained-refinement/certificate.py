"""Strict post-selection continuous upper bounds, adapted from AJ certificate.py.
Exact rational arithmetic for K, kappa, b and T as stored binary floats. Model
constants and noise variances are exact decimal values. No scenario access.
"""
from common import *
import math
import scipy.linalg as la
import sympy as sp

R,eye,zero,diag=sp.Rational,sp.eye,sp.zeros,sp.diag
OUT=DATA/'certificates.json'
I=eye(4)
U=diag(*map(R,['20.6','.5','.5','.1']))
H=diag(*map(R,['2.1','.031','.034','.064']))
D=diag(*map(R,['.15','.12','.12','.12']))

def systems(k,m):
    band,t,price=[diag(*map(R,m[name])) for name in ['wb','scale','kappa']]
    a=zero(16)
    a[:8,4:12]=eye(8)
    a[8:12,8:12]=-H.inv()*D
    a[8:12,12:]=-H.inv()
    a[12:,:12]=50*k
    a[12:,12:]=-50*I
    u=k.row_join(zero(4))
    pos=zero(4,16)
    pos[:,4:8]=I
    al=sp.diag(a,-band/1000)
    al[16:,:16]=band*pos
    bl=zero(20,4)
    bl[12:16,:]=50*diag(15,R('.5'),R('.5'),R('.1'))
    cl=t.inv()*(pos/2).row_join(R('.9995')*I)
    yield 'load',al,bl,cl,zero(4),I
    bn=zero(16,8)
    bn[:4,:4]=-I
    bn[12:,:]=-50*k[:,4:]
    weight=diag(1000,100000,100000,100000)
    norm=t.inv()*price*U.inv()
    yield 'noise',a,bn,norm*u,-norm*k[:,4:],sp.diag(weight,weight)
    ah=sp.diag(a,-250*I)
    ah[16:,:16]=250*u
    bh=zero(20,4)
    bh[12:16,:]=50*U
    ch=U.inv()*(-R('2.1')*u).row_join(R('1.9')*I)
    yield 'hard',ah,bh,ch,zero(4),I

def positive(m):
    """Sylvester criterion via exact integer Bareiss pivots without permutations."""
    assert m==m.T
    denom = math.lcm(*(int(x.q) for x in m))
    z = [[int(x.p)*(denom//int(x.q)) for x in row] for row in m.tolist()]
    last = 1
    for j,row in enumerate(z):
        pivot = row[j]
        if pivot<=0:
            return False
        for i in range(j+1,len(z)):
            for h in range(j+1,len(z)):
                val = pivot*z[i][h]-z[i][j]*row[h]
                z[i][h],rem = divmod(val,last)
                assert rem==0
        last = pivot
    return True


def check(system,gamma,p):
    name,a,b,c,d,w = system
    m = a.T*p+p*a+c.T*c
    n = p*b+c.T*d
    r = d.T*d-gamma**2*w
    return positive(p) and positive(-m.row_join(n).col_join(n.T.row_join(r)))


def witness(system,gamma):
    name,a,b,c,d,w = system
    q,r,s = c.T*c,d.T*d-gamma**2*w,c.T*d
    aa,bb,qq,rr,ss = [np.array(x,float) for x in (a,b,q,r,s)]
    # The floating CARE is only a witness finder. Exact strict tests decide.
    for eps in [1.e-7,1.e-8,1.e-9,1.e-10,1.e-6,1.e-5,1.e-4]:
        try:
            p = la.solve_continuous_are(aa,bb,qq+eps*np.eye(len(aa)),rr,s=ss)
        except np.linalg.LinAlgError:
            continue
        # Refine the CARE residual before exact checking.
        for _ in range(2):
            gain = la.solve(rr,bb.T@p+ss.T)
            res = aa.T@p+p@aa+qq+eps*np.eye(len(aa))-(p@bb+ss)@gain
            p += la.solve_continuous_lyapunov((aa-bb@gain).T,-res)
            p = .5*(p+p.T)
        exact = sp.Matrix(p.tolist()).applyfunc(lambda y:R(float(y)))
        if check(system,gamma,exact):
            return dict(gamma=str(gamma),eps=eps,P=p.tolist())
    raise ArithmeticError(name)


def rational(rows):
    return sp.Matrix([[R(x) for x in row] for row in rows])



def run(verify):
    t0=charges()
    result=read(OUT) if verify else dict(sympy=sp.__version__,records={},aliases={})
    checked=set()
    for i in range(12):
        roster=read(DATA/str(i)/'freeze.json')
        meta=read(ROOT/'setup.json')['starts'][i]
        for label,obj in roster.get('designs',{}).items():
            if label=='K0' or not obj['admissible']:
                continue
            assert key(np.array(obj['K']))==obj['key']
            token=str(i)+'-'+obj['key']
            alias=str(i)+'-'+label
            if verify:
                assert result['aliases'][alias]==token
            else:
                result['aliases'][alias]=token
            if token in checked:
                continue
            checked.add(token)
            if not verify:
                result['records'][token]={}
            rec=result['records'][token]
            for sys_ in systems(rational(obj['K']),meta):
                name=sys_[0]
                gamma=R(1) if name=='hard' else R(11,10)
                if not verify:
                    guard(10150)
                    try:
                        rec[name]=witness(sys_,gamma)
                    except (ArithmeticError,ValueError,np.linalg.LinAlgError) as e:
                        rec[name]=dict(unresolved=repr(e))
                cert=rec[name]
                if 'unresolved' in cert:
                    print(alias,name,cert['unresolved'])
                else:
                    assert R(cert['gamma'])==gamma and check(sys_,gamma,rational(cert['P']))
    assert checked==set(result['records'])
    if not verify:
        result['cost']=delta(t0)
        write(OUT,result)
    print('verified',len(checked),'distinct K/weight pairs covering',len(result['aliases']),'records',delta(t0))

if __name__=='__main__':
    run('--verify' in sys.argv)
