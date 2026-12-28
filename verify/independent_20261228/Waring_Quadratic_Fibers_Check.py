"""Exact arithmetic for Waring_Quadratic_Fibers_20261227.md.
Python 3.9+, standard library. No search over the Waring indices.
"""
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, isqrt


def check(b, where):
    if not b:
        raise ArithmeticError(where)


def mul(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def add(a,b):
    c = [0]*max(len(a),len(b))
    for i,x in enumerate(a):
        c[i] += x
    for i,x in enumerate(b):
        c[i] += x
    return c


def times(a,k):
    return [x*k for x in a]


def power(a,m):
    b = [1]
    for _ in range(m):
        b = mul(b,a)
    return b


def derivative(a):
    return [i*a[i] for i in range(1,len(a))]


def evaluate(a,x):
    v = 0
    for c in reversed(a):
        v = v*x+c
    return v


def budget():
    n = 3_200_000_000
    check(2**10000 > 3**6309, "beta")
    lam = Q(1,10000)+Q(1,n)
    check(lam < Q('0.000100001'), "log C")
    for d in range(2,13):
        check((2*d-1)*lam+Q(4,n) < Q('.00231'), "upper height")
        check((d+1)*(lam+Q(d,n))+Q(2*d,n) < Q('.00131'), "local error")
    check(Q('.628')*Q('1.00231')+Q('.00131') < Q('.6309'), "local mass")
    check(Q(11,12)*Q('1.00231')+Q('.00131') < 1, "poles")
    for d in [4,6,8,9,12]:
        k = ceil(Q('.628')*d)
        opts = [(r,e) for r in (1,2) for e in range(1,d+1) if k <= r*e <= d]
        poles = [(r,d//r) for r in (1,2) if d%r==0]
        feasible = set()
        for triple in product(poles,opts,opts):
            used = sum(r*(e-1) for r,e in triple)
            if used<=2*d-2:
                feasible.add(triple)
        print("d =", d, "selected factors (pole, 0, -1):",sorted(feasible))
        if d in [8,9,12]:
            check(feasible == {({8:(2,4),9:(1,9),12:(2,6)}[d],
                               (2,k//2),(2,k//2))}, "rigid triple")
        if d == 4:
            check(feasible=={((2,2),a,b) for a in [(1,3),(2,2)]
                             for b in [(1,3),(2,2)]}, "quartic")


def equations():
    # Equality on enough integer nodes certifies the displayed polynomial
    # identities by interpolation. In each variable the degree is <= 4.
    for a,b,p in product(range(-2,3),repeat=3):
        X = p*p
        D = [-4,0,1]
        K = [b,p]
        R = [a,1]
        for s in (2,3):
            left = [0]
            for j in range(0,s+1,2):
                left=add(left,times(mul(power(K,s-j),power(D,j//2)),
                                    comb(s,j)*(X-1)**(j//2)))
            if s==2:
                check(left==[b*b-4*(X-1),2*p*b,2*X-1], "s=2 left")
                right=add(mul([0,1],R),times(D,3))
                check(right==[-12,a,4], "s=2 right")
                continue
            check(left==[b**3-12*(X-1)*b,3*p*(b*b-4*(X-1)),
                         3*b*(2*X-1),p*(4*X-3)],"s=3 left")
            k=Q(p*(4*X-3),6)
            h=(3*b*(2*X-1)-2*a*k)/5
            right=add(mul(mul([0,1],R),[h,k]),
                      mul(D,add(times([h,k],4),times(R,k))))
            check(right==[-16*h-4*a*k,a*h-20*k,5*h+2*a*k,6*k],"s=3 right")
            check(5*(left[0]-right[0]) == 5*b**3+(36*X+12)*b-2*p*(4*X-3)*a,
                  "constant elimination")
            check(5*(left[1]-right[1]) == 15*p*b*b-60*p*(X-1)-3*a*b*(2*X-1)
                  +2*a*a*k+100*k, "linear elimination")
            check(15*p-2*k==Q(4,3)*p*(12-X), "symmetric difference")
    check(68**2-4*4==4608 and isqrt(4608)**2!=4608,"s=2 discriminant")
    f=add(mul([9,42,-18,4],[-12,-6,-36,8]),[0,150,0,100])
    check(f==[-108,-408,-360,-1280,960,-288,32],"sextic")
    residues=[evaluate(f,x)%7 for x in range(7)]
    check(f[-1]%7 != 0 and 0 not in residues,"mod 7")
    print("Sextic mod 7 at 0..6:",residues)
    for r in [Q(-1,2),Q(12),Q(-3,2)]:
        v=(r-1)/r
        check(v in (Q(3),Q(11,12),Q(5,3)),"pole ratio")
    check(112**2+6*24**2==16000 and 126**2<16000<127**2,"quadratic norm")
    print("Coefficient identities and pole restrictions passed.")


def sextic():
    # 1024 f(w) and its derivative, in ascending powers of w.
    f=times(mul([0]*4+[1],[20,-12,5]),27)
    D=[8,-6,3]
    E=[16,24,15]
    check(add(f,[1024])==mul(power(D,2),E), "sextic factorization")
    check(derivative(f)==times(mul([0,0,0,1],D),270), "sextic derivative")
    check(add([0,0,-6,1],[32])==mul(power([-4,1],2),[2,1]), "cubic quotient")
    # w=(-12+4*sqrt(-6))/15. The conjugate is covered by the norm.
    a,b=Q(-12,15),Q(4,15)
    check(15*(a*a-6*b*b)+24*a+16==0 and 30*a*b+24*b==0,"other roots")
    check((a-1)**2-6*b*b+Q(5,3)==Q(112,25) and 2*(a-1)*b==Q(-24,25),"norm input")
    for c in map(Q,range(-5,6)):
        u=Q(5,3)*c*(3*c-4)/(2*c-1)**2
        v=Q(5,3)*(c-1)*(3*c+1)/(2*c-1)**2
        check((2+c)*u+5*c*(1-v)==0 and (3-c)*v+5*(1-c)*(1-u)==0, "moving family")
    for odd in range(1,32,2):
        for q in range(1,32,2):
            for m,r in [(2,2),(4,5)]:
                p=m*odd
                T=15*p*p+24*p*q+16*q*q
                check(T%2**(r+1)==2**r,"2-adic valuation")
    check(Q(27,1024)*Q(64,5)*81>8, "archimedean bound")
    check(Q(9**2,16**2*2)<Q(398,1000)**2,"distance base")
    # Certified exponent arithmetic for the fixed degree-six branch.
    # For n = 6k-3, 2*v2(D1)+v2(D2) >= 6k+7.
    for v2T,extra,rho in [(2,3,1),(5,1,4)]:
        check(ceil(Q(7-v2T,2)) == extra, "lower bound on v2(D1)-3k")
        check((2**extra * rho)%8==0, "integral comparison")
        for delta in (1,5):
            check(100%(rho*delta**2)==0, "uniform multiplier")
    # A denominator with one 5 can lose all six factors of 5.
    # This local example is not a Waring point.
    q=5
    check(any((5*m*m-12*m*q+20*q*q)%5**6==0
              for m in range(1,5**5) if m%5), "5 cancellation")
    for m in range(1,26):
        if m%5:
            q=25
            check((5*m*m-12*m*q+20*q*q)%25!=0,"v5(q)>=2")
    print("Quotient, sextic identities, local constants and moving family passed.")


if __name__=="__main__":
    budget()
    equations()
    sextic()
    print("Arithmetic only. No formal verification of geometric arguments.")
