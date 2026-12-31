"""Exact checks for Waring_Full_Quotient_20261231.md. Python 3, standard library.
The last tests use synthetic polynomial data, not Waring counterexamples.
"""
from fractions import Fraction as F
from math import comb, gcd
from random import Random

if not __debug__:
    raise RuntimeError("Enable assertions, do not pass -O.")

M = 20_000_000
D = 16_000
TEXP = F(1,24)
H = F(1,25)
MODES = [(24,6309,8100), (31,8100,9100), (36,9100,9700),
         (38,9700,9900), (39,9900,10000)]
K2 = [4,3,3,2,1,1,0]

def log_pair(t):
    a = 2*sum(t**(2*i+1)/F(2*i+1) for i in range(32))
    return a, a+2*t**65/((1-t*t)*65)

def bounds():
    a,b=log_pair(F(1,5))
    c,d=log_pair(F(1,3))
    al,ah=F(5849625,10**7),F(5849626,10**7)
    assert al<a/d<b/c<ah
    assert 1/(1+ah)>F(6309,10000)
    p=24*(D+1)
    assert p<2**19 and F(5,10**6)*M>19
    slack=(p-1)*F('.039995')-23-F(23,24)*D
    assert slack>2 and slack*M>2*D+21
    assert (TEXP-H)*M>30000
    assert TEXP*M>100
    # log2(1000*ceil(m)) < m since 2000*m < 2^m for m >= M.
    assert 2000*M<2**40 and M>40
    assert 32<M and F(1,24)*M>2
    assert 2+TEXP+H+D+22 < 21000
    assert 46*1000*(M+1) < 50_000*M
    assert 2**22*F(1,2**24)==F(1,4)
    assert F(99,101)/2>F(1,3) and F(1,3)-F(1,4)>F(1,2**10)
    print("PASS: logarithms, target, geometric separation and counting.")

    last=6309
    labels={24:(41664,110066),31:(41413,100333),36:(40064,91977),
            38:(40458,90173),39:(40233,88890)}
    for h,lo,hi in MODES:
        assert last==lo and gcd(h,7)==1
        last=hi
        l,r=F(lo,10000),F(hi,10000)
        # Worst endpoint of each affine inequality, including both roundings.
        tmin=F(23,24)-(ah+(1+ah)*F(7,h))*r-(1+ah)/M
        tmax=F(23,24)-(al+(1+al)*F(7,h))*l+F(1,M)
        gmin=(1+al)*l/h
        assert gmin*10**6>labels[h][0] and tmin*10**6>labels[h][1]
        assert tmin>F('.088') and tmax<l
        assert gmin>F('.04006') and (gmin-H)*M>46*(1+ah)+23
        assert (gmin-H)*M>153*(1+ah)+23
        b=h+7
        pjs=[((7-j)*b+6)//7 for j in range(7)]
        for j,pj in enumerate(pjs):
            assert 7*(pj-1)<(7-j)*b<=7*pj
            assert pj*tmin>=K2[j]*(r-tmin)
        # Exact enumeration of the finite triangle of leading weights.
        ws=[7*i+b*j for j in range(24) for i in range(b+1) if 7*i+b*j<7*b]
        assert len(ws)==len(set(ws))==sum(pjs)
        assert all(i+j<=46 for j in range(7) for i in range(pjs[j]))
        for w in range(7*b,23*b+1):
            layer=[((w-b*j)//7,j) for j in reversed(range(24))
                   if w>=b*j and (w-b*j)%7==0]
            if layer:
                x0,j0=layer[0]
                assert x0+j0<=151 and len(layer)<=4
                assert all((i,j)==(x0+b*k,j0-7*k) for k,(i,j) in enumerate(layer))
                if w==7*b:
                    assert layer==[(0,7),(b,0)]
        # Unit vectors at cuts r0=0,1,2. Full triangles of depths 3 and 4.
        for r0 in range(3):
            for j in range(3):
                if r0>=j:
                    assert pjs[r0-j]*tmin >= (3-j)*(r-tmin)
            for j in range(4):
                assert 7*pjs[r0+1+j] >= (4-j)*b
        print("h =", h, "gap >", int(gmin*10**6)/10**6,
              "t/m >", int(tmin*10**6)/10**6, "orders", pjs)
    assert last==10000

def trans(c,q):
    # Coefficients of c(q-Z).
    return [(-1)**i*sum(comb(j,i)*c[j]*q**(j-i)
             for j in range(i,len(c))) for i in range(len(c))]

def linmul(d,a,b):
    return [a*(d[i-1] if i else 0)-b*(d[i] if i<len(d) else 0)
            for i in range(len(d)+1)]

def check_algebra():
    rng=Random(241223)
    for it in range(100):
        q=rng.randint(3,150)
        A=2**rng.randrange(4,15)
        U=rng.randrange(1,A,2)
        B=A*q-U
        e=[rng.randint(-200,200) for i in range(23)]
        P=linmul(e,A,U)
        d=[-x for x in trans(e,q)]
        C=trans(P,q)
        assert C==linmul(d,A,B)
        assert trans(C,q)==P
        lam=[rng.randrange(-20,21)+q*rng.randrange(-4,5) for i in range(23)]
        mu=[sum((-1)**(i+1)*comb(j,i)*q**(j-i)*lam[i]
                for i in range(j+1)) for j in range(23)]
        assert sum(x*y for x,y in zip(lam,d))==sum(x*y for x,y in zip(mu,e))
        # Division in both coordinates and the two signed partial sums.
        for j in range(23):
            assert A**(23-j)*e[j]==sum(P[k]*U**(k-1-j)*A**(23-k) for k in range(j+1,24))
            assert -B**(j+1)*d[j]==sum(A**(j-i)*B**i*C[i] for i in range(j+1))
        def pair(row,r):
            return sum(a*row[j+r] for j,a in enumerate(lam) if 0<=j+r<len(row))
        v=pair(d,0)
        for k in range(1,8):
            assert sum(A**j*B**(k-1-j)*pair(C,-j) for j in range(k))==A**k*pair(d,-k)-B**k*v
            assert sum(A**(k-1-j)*B**j*pair(C,1+j) for j in range(k))==A**k*v-B**k*pair(d,k)
    print("PASS: 100 exact coordinate changes, quotient and signed telescoping tests.")

def check_models():
    # Exactly soluble real model. Here B=T^24-1 need not be a power of 3.
    for T in (5,16,97,1024):
        q=T**23
        e=[T**i for i in range(23)]
        P=linmul(e,T,1)
        assert P==[-1]+[0]*22+[q]
        d=[-x for x in trans(e,q)]
        assert trans(P,q)==linmul(d,T,T*q-1)
        assert all(d[i]*(-1)**(i+1)>0 for i in range(23))
        assert q*e[0]==T*e[22] and all(e[j+1]==T*e[j] for j in range(22))
    # A separate local model tests divisibility, without a height assumption.
    A,B=2**41,3**67
    d=[(-1)**j*(1+6*j)*A**K2[j]*B**(6-j) for j in range(7)] + [0]*16
    C=linmul(d,A,B)
    assert all(C[j]%(A**K2[j]*B**(7-j))==0 for j in range(7))
    assert d[2] and d[2]%(A**3*B**4)==0
    print("PASS: real geometric model and separate local divisibility model.")

def check_first_layer():
    # All rounding residues. The synthetic V is a 3-adic unit. E may be
    # negative in this identity check. No small-error assumption is used.
    total=0
    for h,_,_ in MODES:
        rs=set()
        for n in range(100*h,101*h):
            s=(7*n+h-1)//h
            t=n//5
            r=h*s-7*n
            rs.add(r)
            V=3*n+1
            E=(1<<n)*V-3**n
            A=1<<(n-t)
            B=3**(n+s)
            q=(2**t)*(3**s)*V
            xi=3**r*2**(7*n+t*h)*V**(h+7)
            assert q**(h+7)*A**7==xi*B**7
            modulus=3**211
            assert (xi-3**r*(2**t*V)**h*E**7)%modulus==0
            total+=1
        assert rs==set(range(h))
    print("PASS:",total,"first-layer ratio and error substitutions, all rounding residues.")

if __name__=="__main__":
    bounds()
    check_algebra()
    check_models()
    check_first_layer()
