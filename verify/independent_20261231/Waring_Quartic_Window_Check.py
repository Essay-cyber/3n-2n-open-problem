"""Exact checks for Waring_Quartic_Window_20261230.md. Python 3.9+, no packages."""
from fractions import Fraction as F
from math import gcd, isqrt
from itertools import product


def check(test, msg):
    if not test:
        raise ArithmeticError(msg)


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]


def dot(a, b):
    return sum(x*y for x,y in zip(a,b))


def lin(i, a, k, b):
    return (i*a[0]+k*b[0], i*a[1]+k*b[1])


def inf(a):
    return max(map(abs,a))


def corner(a, b):
    return (a[0]+b[0], a[1]+b[1])


def near(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def norm(x):
    return abs(x-near(x))


def identities():
    # Homogeneous degree four and five identities by coefficients.
    def mul(f, g):
        t=[0]*(len(f)+len(g)-1)
        for i,x in enumerate(f):
            for k,y in enumerate(g):
                t[i+k]+=x*y
        return t
    p=[1,3,3,1]
    check(mul([1,-1],p)==[1,2,0,-2,-1], 'first syzygy')
    check(mul([0,0,1],p)==[0,0,1,3,3,1], 'second syzygy')
    check([x-y for x,y in zip(mul([1,2],[0,0,1]),mul([1,-1],[0,0,1]))]
          ==[0,0,0,3], 'minor')
    check(2**158496 < 3**100000 < 2**158497, 'log2(3)')
    check(3**100 * 2 < 4**100, 'sigma < 2')
    check(3**100*2*4**200 < 7**200, 'sigma < 7/4')
    # eta/epsilon = 12*(2^(123/200)*(sqrt(3)/2)^3)^r
    check(9600**200 * (3**300)**2048 < (2**477)**2048, 'eta < epsilon/100')
    check(224**200 * (3**300)**2048 < (2**477)**2048, 'window constants')
    check(3**1000*1000**2000 > 2**2411 *751**2000, 'conditional base')
    check(180*751**2>74*1000**2, 'absorb constants')
    print('Polynomial identities and exact constant comparisons passed')


def gauss(r):
    # Scaled lattice coordinates (3^r*j, 2^r*(2^r*z-3^r*j)), covolume 12^r.
    P,Q=3**r,2**r
    a,b=(P,-Q*P),(0,Q*Q)
    while True:
        if dot(a,a)>dot(b,b):
            a,b=b,a
        c=near(F(dot(a,b),dot(a,a)))
        if not c:
            break
        b=lin(1,b,-c,a)
    # A sup-minimizer has Euclidean length <= sqrt(2)*|a|_2. Reduced
    # basis and projection give |k|<=1 and |i|<=1 for i*a+k*b.
    candidates=[lin(i,a,k,b) for i,k in product(range(-1,2), repeat=2)
                if (i,k)!=(0,0)]
    x=min((w for w in candidates if w[0]>0),key=inf)
    area=12**r
    y=next(w for w in candidates if det(x,w)==area)
    H=x[0]+abs(x[1])
    s=1 if x[1]>0 else -1
    t=near(F(-s*area-H*y[0], H*x[0]))
    y=lin(1,y,t,x)
    check(det(x,y)==area and inf(x)**2<area, 'unimodular basis')
    check(2*inf(y)*H<=2*area+inf(x)*H, 'balanced companion')
    return x,y


def point(r,w):
    P,Q=3**r,2**r
    j=w[0]//P
    z=(w[1]+Q*P*j)//(Q*Q)
    check((P*j,Q*(Q*z-P*j))==w and gcd(j,z)==1,'primitive preimage')
    if j<0:
        return -j,-z
    return j,z


def phase(r,w):
    j,z=point(r,w)
    P,Q=3**r,2**r
    u,v=Q*z,P*j
    d,U=u-v,2*u-v
    check(0<abs(d)*2**20<v,'relative error')
    A=F(12*Q*z**4,U)
    beta=F(4*P**3*j**3,Q**3)
    err=F(4*d**3*(u+v),Q**3*U)
    check(A==8*z**3+beta-err, 'signed phase')
    check(abs(norm(A)-norm(beta))<=abs(err),'norm error')
    return j


def real_lattice(r):
    a,b=gauss(r)
    area=12**r
    # A dyadic inner box; testing a subbox suffices to verify the constructed directions.
    L=2**(r//200)
    h=a[0]+abs(a[1])
    check((L*h)**2>=4*area,'test input in dense branch')
    K=isqrt(L**2*area//(16*inf(a)**2))
    M=max(1,isqrt((L*h)**2//(16*area)))
    check(K>=1 and M>=1 and 64*K*M>=L**2,'primitive count lower bound')
    check((K*inf(a)+M*inf(b))**2<L*L*area,'whole rectangle')
    tri=[a,b,corner(a,b)]
    js=sorted(phase(r,w) for w in tri)
    check(js[0]+js[1]==js[2] and gcd(js[0],js[1])==1,'triangle')
    wings=[lin(k,a,m,b) for k,m in [(K,1),(K,-1),(1,M),(-1,M)]]
    high=max(phase(r,w) for w in wings)
    check((high*24)**2*3**r>=L**2*4**r,'large denominator')
    # Two small-condition tests using artificial phases close to integers.
    # These do not assert anything about the actual 4*(3/2)^(3r).
    eps=F(1,2**(3*r//5))
    for s in (-1,1):
        alpha=7+s*eps/(2*max(js)**3)
        nums=[near(alpha*j**3) for j in js]
        verify_lock(js,nums)
    print('r =',r,'inner scale =',L,'count guaranteed >=',K*M//4)


def verify_lock(js,nums):
    a,b,c=js
    A,B,C=nums
    check(c==a+b and gcd(a,b)==1,'triangle input')
    check((a+2*b)*A-(2*a+b)*B==(a-b)*C,'integer relation 1')
    check(b*b*(C-A)==(3*a*a+3*a*b+b*b)*B,'integer relation 2')
    check(A%a**3==0 and B*a**3==A*b**3 and C*a**3==A*c**3,'common integer')

def thin_samples():
    # Unit-area rational model lattices. Rows with |det|>=2 miss the
    # open square; the independent direct enumeration checks the endpoints.
    L=16
    counts=[]
    for excess,offset in [(F(-1,1000),0),(F(1,4096),0),
                          (F(1,720),F(1,2)),(F(1,400),0)]:
        s=(1+excess)/(2*L)
        a=(s,s)
        b=(-1/(2*s)+offset*s,1/(2*s)+offset*s)
        check(det(a,b)==1 and L*2*s<2,'thin model')
        # Inverse of the basis gives |m|<2 and |k|<L*(|b1|+|b2|).
        bound=1+int(L*sum(map(abs,b)))
        hits=[]
        for m in (0,1):
            for k in range(-bound,bound+1):
                if (m==0 and k!=1) or gcd(k,m)!=1:
                    continue
                if inf(lin(k,a,m,b))<L:
                    hits.append((k,m))
        predicted=1+sum(abs(k+offset)*s+1/(2*s)<L for k in range(-bound,bound+1))
        check(len(hits)==predicted,'row count')
        counts.append(predicted)
    check(counts==[1,2,3,4],'thin transitions')
    print('Exact thin-model counts:',counts)


def trajectory():
    # Formal lifts (z,j) -> reduced (3z,2j). Only the scale changes,
    # and the residual linear form transforms by 3 divided by the same gcd.
    for z,j in [(2**9*5,3**4*7),(2**4,3**9),(5,7),(1,3**12)]:
        a,b=z,j
        previous=6
        for k in range(1,16):
            g=gcd(3*a,2*b)
            check(g in (1,2,3,6) and g<=previous,'monotone factors')
            previous=g
            a,b=3*a//g,2*b//g
            G=gcd(3**k*z,2**k*j)
            check((a*G,b*G)==(3**k*z,2**k*j),'reduced lift')
    print('60 exact lift comparisons passed')


if __name__=='__main__':
    identities()
    thin_samples()
    trajectory()
    for r in (2048,2200,2400,4000):
        real_lattice(r)
