"""Exact certificates for Waring_Dyadic_Tradeoff_20261230.md.
Python 3.9+, standard library. No floating point arithmetic.
The external analytic input is Broadbent et al., Theorem 1, Table 15.
"""
from fractions import Fraction as F
from math import comb, gcd, isqrt
from functools import lru_cache

DATA = """353 313 454 403 218232 179276 18796
379 317 500 418 230029 179365 21334
401 328 535 437 240197 182756 21609
420 338 565 455 248876 185771 21662
434 343 589 466 255052 186877 22218
445 349 607 476 259986 188605 22474
459 347 638 483 265587 186602 23932
500 320 758 485 279859 171616 34019
550 375 821 560 302983 190031 25680
568 375 866 572 309615 188183 27144
595 377 936 593 319499 186092 28026
625 375 1025 615 329776 181905 30323"""
ROWS = [tuple(map(int, line.split())) for line in DATA.splitlines()]
BASE = 2**31


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def local_log(x):
    # Bounds log x, 1<=x<=2, by the series for 2*atanh((x-1)/(x+1)).
    require(1 <= x <= 2, "log input")
    t = (x-1)/(x+1)
    u, value = t, F(0)
    for i in range(22):
        value += 2*u/(2*i+1)
        u *= t*t
    return value, value+2*u/(45*(1-t*t))


L2, U2 = local_log(F(2))


@lru_cache(None)
def log_bounds(x):
    x = F(x)
    require(x > 0, "positive")
    k = 0
    while x < 1:
        k -= 1
        x *= 2
    while x >= 2:
        k += 1
        x /= 2
    lo,hi = local_log(x)
    return lo+min(k*L2,k*U2), hi+max(k*L2,k*U2)


def log2_upper(terms):
    upper = sum(c*log_bounds(x)[int(c>0)] for c,x in terms)
    return max(upper/L2, upper/U2)


def frac(x):
    return x-x//1


def prime_lower(s,t):
    # Prime intervals p/m in (a,b] versus exact cells in y=m/p.
    h=s+t
    edges={F(0),F(100)}
    for f in (s,t,h,1-s,1+t):
        edges.update(F(i)/f for i in range(1,int(100*f)+1))
    edges=sorted(edges)
    loss=F(55,100000)
    gain=F(0)
    kept=0
    for a,b in zip(edges,edges[1:]):
        y=(a+b)/2
        if frac(h*y)<frac(t*y) and frac(h*y)+frac((1-s)*y)>=1:
            require(a>0, "finite")
            value=(1-loss)/a-(1+loss)/b
            if value>0:
                gain+=value
                kept+=1
    return gain/F(69315,100000),kept


def certificate():
    require(U2<F(69315,100000), "log 2")
    require(log_bounds(10**7)[0]>16 and F(84725,10**7)/16<F(55,100000),
            "theta input")
    require((BASE//2000)*1000//100>10**7,"prime argument")
    require(2**158496<3**100000<2**158497,"log_2 3")
    require(F(-2,BASE)>=F(-1,1000),"initial interval")
    worst_p=worst_q=F(1)
    for k,(i,j,ru,rv,ep,eq,eg) in enumerate(ROWS):
        s,t,u,v=F(i,1000),F(j,1000),F(ru,10000),F(rv,10000)
        A,B,G=F(ep,100000),F(eq,100000),F(eg,100000)
        require(0<s<1 and 0<t and s+t<=1 and 0<u<F(1,3) and 0<v<F(1,15),"domains")
        require(9*(1+t)*(1+u)**2>(1-s)*(1+9*u)**2,"P circle")
        require(9*(1-s)*(1+v)**2>(1+t)*(1+9*v)**2,"Q circle")
        require(log2_upper([(1+t,1+9*u),(s-1,1+u),(-s,u)])<A,"P upper")
        require(log2_upper([(1+t,1-v),(s-1,1-9*v),(-t,v)])<B,"Q upper")
        gain,kept=prime_lower(s,t)
        require(gain>G,"common primes")
        low=3*(s+t)/2-1
        top=F(3*sum(ROWS[k+1][:2]),2000)-1 if k+1<len(ROWS) else F(59,100)
        require(low<top,"partition")
        dp=3*(s+t)+G-A
        dq=(3*(s+t)+G-B)/2-top-F(15,100)
        worst_p=min(dp,worst_p)
        worst_q=min(dq,worst_q)
        require(dp>=F(105,100000) and dq>=F(765,10**6),"slacks")
        require(3*(s+t)+G-B<2,"rounding loss")
        print("row",k+1,"intervals",kept,"margins",dp,dq)
    # m>n/2-1000, log2(4m)<=n/10^6 for n>=2^31; check at left endpoint.
    require(BASE>10**6*33 and L2*BASE>10**6,"linear log majorant")
    require(worst_p*(F(1,2)-F(1000,BASE))>F(1,2500)+F(1,10**6)+F(3201,BASE),
            "P remainder")
    require(worst_q>F(1,10**6)+F(2001,BASE),"Q remainder")
    print("exact table and exponent margins OK",worst_p,worst_q)

def pade(m,s,t):
    d=s+t
    p=[comb(d-i,t)*comb(m+t,i) for i in range(s+1)]
    q=[(-1)**i*comb(d-i,s)*comb(m-s+i-1,i) for i in range(t+1)]
    return p,q


def derivative(f,shift):
    return [(i+shift)*x+((i+1)*f[i+1] if i+1<len(f) else 0)
            for i,x in enumerate(f)]


def at8(f):
    z=0
    for x in reversed(f):
        z=8*z+x
    return z


def test_polys():
    for m in range(5,38):
        for s,t in ((m//2,m//3),(m//2,m-m//2)):
            p,q=pade(m,s,t)
            d=s+t
            coeff=[(p[i] if i<=s else 0)-sum(comb(m,i-j)*q[j]
                   for j in range(min(i,t)+1)) for i in range(d+2)]
            require(not any(coeff[:-1]) and coeff[-1]!=0,"order")
    for s,t,*_ in ROWS:
        p,q=pade(1000,s,t)
        p1,q1=derivative(p,-1000),derivative(q,0)
        common=gcd(*p,*q)
        # Only tests divisibility at this toy scale, never uses the prime
        # counting theorem for m=1000.
        for b in range(11,1500):
            if any(b%j==0 for j in range(2,isqrt(b)+1)):
                continue
            if (s+t)%b<t%b and (s+t)%b+(1000-s)%b>=b:
                require(common%b==0,"local divisibility")
        P,Q,U,V=map(at8,(p,q,p1,q1))
        require((P-9**1000*Q)%8**(s+t+1)==0,"contact")
        require((U-9**1000*V)%8**(s+t)==0,"derivative")
        require(P*V-U*Q!=0,"independence")
    print("66 coefficient pairs and 12 degree-1000 input tests OK")


def check_height():
    # Bounds for all phase points and the finite piecewise linear certificate.
    g,q=F(158496,100000),F(2075,10000)
    require(3*BASE*F(63,100)>BASE,"reduced exponent")
    require(F(158497,100000)-1+F(3,3*BASE)<F(586,1000),"initial height")
    require(F(586,1000)/g<F(37,100),"3-adic range")
    require(F(158497,100000)-F(115,100)+F(4,3*BASE)<F(436,1000),
            "joint constraint")
    step=F(1,400)
    least=F(10)
    cases=cells=0
    for i in range(200):
        for j in range(80):
            t,u=i*step,j*step
            b=F(1436,1000)-t-F(2434,1000)*u
            if b<1:
                continue
            a=1+t+step
            c=F(4,3)*a
            slope=a/b
            cells+=1
            for w in (F(0),F(1),(c-1)/slope,c/(1+slope)):
                if not (0<=w<=1):
                    continue
                z=min(F(1),c-slope*w)
                value=g*(1-u-step)+q*max(w,z)-z-w
                least=min(least,value)
                cases+=1
    require(cases==25488 and cells==6372 and least==F(202261707573,2006465000000) and least>F(100,1000),"quartic curve height")
    require(F(100,1000)-F(3,512)-F(1,200)-F(1,BASE)>
            F(84,1000)+F(1,200)+F(3,BASE),"interpolation slack")
    print(cells,"boxes",cases,"endpoint tests; lower bound",least)


if __name__=="__main__":
    certificate()
    test_polys()
    check_height()
