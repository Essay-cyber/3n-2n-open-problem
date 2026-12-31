from fractions import Fraction as F
from math import gcd, isqrt
from random import Random

def check(cond, msg):
    if not cond:
        raise AssertionError(msg)

def ceil_f(x):
    return -((-x.numerator)//x.denominator)

def floor_f(x):
    return x.numerator//x.denominator

def points(x,L,D):
    return [(h,a) for h in range(1,D+1)
            for a in range(floor_f(h*x)+1,ceil_f(h*(x+L)))]

def trial(x,L,D):
    V=points(x,L,D)
    integer=bool(points(x,L,1))
    rank2=bool(V and any(V[0][0]*a != V[0][1]*h for h,a in V))
    if rank2:
        check(len(V)-1<D*D*L,"rank 2 area")
    elif V:
        h,a=V[0]
        g=gcd(h,a)
        q,p=h//g,a//g
        check(V==[(j*q,j*p) for j in range(1,D//q+1)],"rank 1 classification")
    check(len(V)==D if integer else len(V)<=D//2,"half gap")
    if (D+1)%3==0 and (D+1)>=9 and (D+1)*L< F(1,12):
        units=sum(a%3!=0 for h,a in V)
        primitive=integer and (floor_f(x)+1)%3!=0
        check(units==2*(D+1)//3 if primitive else units<=(D+1)//3,"unit gap")
        # strict endpoints using ceil and floor, including artificial integer boundaries
        calc=sum(ceil_f(h*(x+L))-floor_f(h*x)-ceil_f(h*(x+L)/3)+floor_f(h*x/3)
                 for h in range(1,D+1))
        check(calc==units,"four sums")
    return rank2, integer

def prime(p):
    return p>=2 and all(p%d for d in range(2,isqrt(p)+1))

rng=Random(129)
tests=rank2_count=integer_count=prime_tests=0
for D in (8,26,80,242):
    for _ in range(300):
        x=F(rng.randrange(100000,110000),10000)
        L=F(rng.randrange(1,10),100*D)
        r,i=trial(x,L,D)
        tests+=1;rank2_count+=r;integer_count+=i
        D0=isqrt(L.denominator//L.numerator)
        P=[p for p in range(D0//2+1,D0+1) if prime(p)]
        M=sum(bool(points(x,L,p) and any(h==p for h,a in points(x,L,p))) for p in P)
        check(M==len(P) if i else M<=1,"prime denominator dichotomy")
        prime_tests+=1
    # artificial interval contains an integer or a half integer
    for v in (F(12),F(25,2)):
        trial(v-F(1,100*D*D),F(1,50*D*D),D)
        tests+=1

# No computation of the true failure indicator: only construct two substitute numerators.
for n in (4096,8192):
    H,Q=3**n,2**n
    X,L=F(H,Q),F(H,Q*Q)
    Y=ceil_f(X)
    s=3**(n//4)
    for k,ell in ((1,0),(n//20,n//3)):
        u,v=2**k,3**ell
        m=u*v
        check(m<X/2,"CRT scale")
        r=(-H)%u
        if v>1:
            r+=u*((Q*Y-r)*pow(u,-1,v)%v)
        a0=r+m*floor_f((X-r)/m)
        a1=a0+m
        check(0<a0<X<a1<Q,"strict controls")
        h0,h1=Q*Y-a0,Q*Y-a1
        check(h0%u==h1%u==H%u and h0%v==h1%v==0,"local congruences")
        check(ceil_f(F(h0,Q))==ceil_f(F(h1,Q))==Y,"same ceiling")
        check(F(a0,Q)<L<F(a1,Q),"opposite indicator")
        check(abs(F(h0-h1,Q))==F(m,Q) and abs(h0-H)<Q and abs(h1-H)<Q,"gap and magnitude")
print(f"{tests} artificial interval checks ({rank2_count} random rank-2, {integer_count} random integer hits); {prime_tests} prime tests; 4 large CRT control pairs passed.")

def log_bounds(q,N=40):
    z=(F(q)-1)/(F(q)+1)
    low=2*sum((z**(2*i+1)/ (2*i+1) for i in range(N)), F(0))
    tail=2*z**(2*N+1)/((2*N+1)*(1-z*z))
    return low,low+tail

l2,u2=log_bounds(2)
l3,u3=log_bounds(3)
l43,u43=log_bounds(F(4,3))
l15,u15=log_bounds(F(3,2))
check(l43/2>F('0.14384') and u43/2<F('0.144'),"prime exponents")
check(F('0.00384')*4096>12*u2 and F('0.00384')>F(1,4096),"explicit n start")
check(4096*l43/2>50 and 50>2*u2+19*log_bounds(10)[1],"prime estimate range")
check(l2-u3/4>F('0.41849'),"single-bit bandwidth")
check(l15-u2/20-u3/3>F('0.00460'),"mixed-depth scale")
check(F('0.00460')*4096>u2,"CRT modulus condition")
check(19*l2/20-7*u3/12>F('0.01763'),"mixed-depth bandwidth")
check(l43-u3/4>F('0.01302') and F('0.01302')*4096>log_bounds(12)[1],"unit gap")
print("All logarithmic constants certified by rational bounds.")
