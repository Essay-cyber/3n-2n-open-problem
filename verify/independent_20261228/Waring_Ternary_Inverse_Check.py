"""Exact checks for Waring_Ternary_Inverse_20261227.md. Python >=3.10."""
from fractions import Fraction as F
from math import comb, isqrt, gcd
from functools import lru_cache

N0 = 2**31
# a,b,J, 10^5*z, 10^3*w, 10^4*u, 10^4*v
rows = [
    (3,8,36,5285,9754,22,156),
    (17,45,7,5288,9875,42,132),
    (11,29,10,5290,9942,54,119),
    (8,21,14,5291,10015,68,107),
    (13,34,9,5293,10077,79,95),
    (5,13,23,5295,10178,98,78),
    (12,31,10,5298,10289,119,59),
    (7,18,17,5300,10370,136,46),
    (9,23,13,5303,10481,157,28),
    (15,38,8,5306,10639,188,4),
    (2,5,60,5312,10885,242,-28),
    (17,42,8,5316,11111,273,-76),
    (9,22,14,5321,11320,306,-114),
    (7,17,18,5323,11450,327,-137),
    (5,12,26,5328,11693,369,-177),
]


def check(test, tag):
    if not test:
        raise ArithmeticError(tag)


def unit_log(q):
    check(1 <= q <= 2, "log domain")
    z = (q-1)/(q+1)
    a, s = z, F(0)
    for i in range(27):
        s += 2*a/(2*i+1)
        a *= z*z
    return s, s + 2*a/(55*(1-z*z))


@lru_cache(None)
def log_bounds(q):
    q = F(q)
    check(q >= 1, "log input")
    j = 0
    while q > 2:
        q /= 2
        j += 1
    return tuple(x+j*y for x,y in zip(unit_log(q),unit_log(F(2))))


def lo(q):
    return log_bounds(q)[0]


def hi(q):
    return log_bounds(q)[1]


def root_upper(q):
    s = 10**14
    return F(isqrt(q.numerator*s*s//q.denominator)+1, s)


def pieces(a,b,N):
    # x=t/p in (0,N]
    pts=sorted({F(j,v) for v in (a,2*a,b+a,b-a) for j in range(v*N+1)})
    out=[]
    for l,u in zip(pts,pts[1:]):
        x=(l+u)/2
        if (a+b)*x%1<2*(a*x%1)-1:
            if out and out[-1][1]==l:out[-1]=(out[-1][0],u)
            else:out.append((l,u))
    return out


def check_split(b):
    # Check the two truncations at every residue n mod 6b and first 2b+1 depths.
    for n in range(N0,N0+6*b):
        for k in (*range(n//3,n//3+2*b+1),368*n//1000):
            t = min((n-k)//(2*b),n//(3*b))
            m = t*b
            s,f = n-3*m,n-k-2*m
            check(s >= 0 and 0 <= f <= 2*b, "truncation")
            check(m*2+f==n-k and 3*m+s==n,"power identity")
            check(t>=316*N0//(1000*b),"t0")

def constants():
    eps = F(23,10**9)
    prev = 0
    g1 = F(7,200)
    for row in rows:
        a,b,J,zz,ww,i,j = row
        check_split(b)
        z,w,u,v = F(zz,100000), F(ww,1000), F(i,10000), F(j,10000)
        t0 = 316*N0//(1000*b)
        intervals = pieces(a,b,J)
        check(t0 >= 1427*J and a < b <= 45, "range")
        D = sum((1-eps)/l-(1+eps)/r-F("1.95")*root_upper(1/(l*t0))
                for l,r in intervals)/b
        h = F(a,b)
        P = (1-h)*hi(1/(1-z)) + h*hi(1/(1-9*z)) + h*hi(1/z)
        E = h*hi(8) + (1+h)*hi((9+w)/8) - h*lo(1+w) - h*lo(w)
        c = P-D-lo(F(9,8))
        e = D-E
        margin_u = e/(3*hi(3))-u
        margin_v = F(1,3)-c/(3*lo(3))-v
        print(f"{a:2}/{b:2}  {float(D):.8f}  {float(c):.8f}  {float(e):.8f}"
              f"  {float(margin_u)*1e6:.3f}  {float(margin_v)*1e6:.3f}")
        check(0 < e < 1 and 1 < c < 2, "rates")
        check(1-F(3,2)*hi(2)/lo(3)+c/(2*hi(3)) > F(".52"), "slope")
        check(min(margin_u,margin_v) > F(".0000033"), ("slack",row))
        check(0 < z < F(1,16) and w > 1, "radii")
        check(u > prev, "table order")
        for g in (F(0),g1):
            check(prev*(1-3*g/2)+v+F(".52")*g >= F(".015")+F(".47")*g,
                  ("cover",row))
        prev = u
    check(prev*(1-3*g1/2) > F(".0349") > F(".015")+F(".47")*g1, "cover end")
    check(F(".015")+F(".47")*g1 < F(".0315"), "failure gap")
    check(F(".015")+F(".47")*(F(368,1000)-F(1,3)-F(1,N0))>F(".03129"), "period bound")
    check(F(".0315")*hi(3) < lo(F(4,3)), "error")
    check(F(".52")*(F(368,1000)-F(1,3)-F(1,N0)) > F(".0177"), "inverse end")
    check(F(".000002")*N0*lo(3) > 200 + 3*hi(N0), "rounding costs")


def choose(n, i):
    if i < 0:
        return 0
    if n < 0:
        return (-1)**i*comb(i-n-1,i)
    return comb(n,i)


def pad_pairs():
    cases = 0
    for m in range(2,43):
        for r in range(1,m):
            if r > 10 and (m,r) not in [(b,a) for a,b,*_ in rows]:
                continue
            Q = [(-1)**i*comb(m+r,i)*comb(2*r-i,r) for i in range(r+1)]
            P = [comb(m-r+i-1,i)*comb(2*r-i,r) for i in range(r+1)]
            def deriv(A):
                return [(i+1)*A[i+1]-i*A[i] for i in range(r)]+[-r*A[r]]
            Q1 = deriv(Q)
            P1 = [d-m*p for d,p in zip(deriv(P),P)]
            def mul(A,B,k):
                return sum(A[i]*B[k-i] for i in range(max(0,k-r),min(k,r)+1))
            det = [mul(P,Q1,k)-mul(Q,P1,k) for k in range(2*r+1)]
            check(not any(det[:-1]) and det[-1]!=0, "determinant")
            def ev(A):
                return sum(a*9**(r-i) for i,a in enumerate(A))
            for k in (0,1):
                a,c = (ev(P),ev(Q)) if k==0 else (ev(P1),ev(Q1))
                lhs = 9**m*c-8**m*a
                rhs = sum(comb(m+r,i)*choose(2*r-i,r)*8**(m+r-i)*
                          (1 if k==0 else 9*i-r-m) for i in range(2*r+1,m+r+1))
                check(lhs == rhs, ("remainder",m,r,k))
            for p in range(5,m+r+1):
                if any(p%q==0 for q in range(2,isqrt(p)+1)):
                    continue
                if (m+r)%p <= 2*(r%p)-p:
                    check(all(x%p==0 for x in P+Q+P1+Q1),"common divisibility")
            cases += 1
    print("polynomial cases:",cases)


def digit_and_residue():
    cases = 0
    for k in range(2,8):
        R = 3**k
        for y in range(1,R):
            if y%3==0:
                continue
            inv = pow(y,-1,R)
            def norm(t):
                return min(t%R,(-t)%R)
            for h in (1,2,R//2,R-1):
                s = (h*y)%R
                check(norm(s*inv)==norm(h),"inverse swap")
            dig = [(y//3**i)%3 for i in range(k)]
            for L in range(k):
                for p in range(1,k-L+1):
                    if all(dig[i]==dig[i-p] for i in range(L+p,k)):
                        low = y%3**L
                        block = (y//3**L)%3**p
                        rem = (3**p-1)*low-3**L*block
                        check(((3**p-1)*y-rem)%R==0 and abs(rem)<3**(L+p),
                              "periodic suffix")
                        cases += 1
    print("periodic digit cases:",cases)


def screen(n,Y,k):
    """Exact low-product residue search. Input Y is the proposed upper integer.

    Returns (h,r) or None. A hit applies to the manuscript if n>=2**31.
    For the test |hr| <= 3**((15*n+470*(k-n//3))/1000), the very
    large integer comparison is exact. No floating-point thresholds.
    This routine is for illustration; the Euclidean loop need not be short.
    """
    if not (n//3 <= k <= 368*n//1000 and Y%3 != 0):
        raise ValueError("range or non-unit")
    R = 3**k
    a,b,s,t = R,Y%R,0,1
    exponent = 15*n+470*(k-n//3)
    q0, rest = divmod(exponent,1000)
    cap = 3**q0
    # Usually the size comparisons alone decide. Bound the quotient by
    # successive dyadic intervals when the fractional exponent matters.
    def inside(value):
        if value <= cap:
            return True
        if rest == 0 or value >= 3*cap:
            return False
        precision = 32
        while True:
            z = (value << precision)//cap
            limit = (3**rest) << (1000*precision)
            if z**1000 > limit:
                return False
            if (z+1)**1000 <= limit:
                return True
            precision *= 2

    while b and abs(t)<3*cap:
        if inside(abs(t)*b):
            return t,b
        q = a//b
        a,b,s,t = b,a-q*b,t,s-q*t
    return None


def euclidean_samples():
    cases = 0
    hits = 0
    for n in range(9,25):
        k=n//3
        R=3**k
        for Y in range(1,R,17):
            if Y%3==0:
                continue
            hit = screen(n,Y,k)
            p = min(h*min(h*Y%R,-h*Y%R) for h in range(1,R))
            check((hit is not None)==(p**1000<=3**(15*n)), "Euclidean sample")
            if hit:
                h,r=hit
                check((h*Y-r)%R==0, "witness")
                hits += 1
            cases += 1
    for n in (90,101,125,143,155,170,201,230):
        k=368*n//1000
        R=3**k
        cap=3**(15*n+470*(k-n//3))
        for Y in range(1,100,2):
            if Y%3==0:
                continue
            # For h <= 3^6 these products have no modular wrap.
            check((screen(n,Y,k) is not None)==(Y**1000<=cap), "dyadic rounding")
    print("small Euclidean comparisons:",cases,"hits:",hits)


def count_classes():
    for B in (1,4,9,18,31,61,81,105):
        R=3**10
        # Direct inclusion even when h and r are multiples of 3.
        allowed=set()
        for h in range(1,B+1):
            d=gcd(h,R)
            for r in range(-(B//h),B//h+1):
                if r and r%d==0:
                    y=(r//d)*pow(h//d,-1,R//d)%(R//d)
                    if y%3:
                        allowed.update(range(y,R,R//d))
        expected=0
        for j in range(1,B+1):
            if j%3:
                power=1
                while 9*power**2*j<=B:
                    power*=3
                expected += 2*power*sum(j%d==0 and gcd(d,j//d)==1 for d in range(1,j+1))
        check(len(allowed)==expected, "distinct class count")


if __name__ == "__main__":
    print(" a/ b  prime LB    cost UB     error rate LB   surplus u,v (ppm)")
    constants()
    pad_pairs()
    digit_and_residue()
    euclidean_samples()
    count_classes()
    print("PASS. Finite examples check identities, not the general theorem.")
