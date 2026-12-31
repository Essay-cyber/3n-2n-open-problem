"""Exact checks for Waring_Reciprocal_Window_20261229.md, Python 3.10+.
The analytic prime bound is an input. No search for a counterexample.
"""
from fractions import Fraction as F
from math import isqrt, gcd, comb
from functools import lru_cache

N = 10**9
K0 = F(36907, 100000)
# denominator parameter d, lower exponents for ell and w (units 10^-5)
ROWS = [(9550, 1480, 5370), (9226, 3090, 4920), (8940, 3250, 3250),
        (8830, 3440, 2730), (8600, 3910, 1720), (8450, 4480, 1320),
        (8300, 5000, 850), (8210, 5120, 380), (8140, 5230, 40)]


def check(test, *data):
    if not test:
        raise ArithmeticError(data)


def fl(x):
    return x.numerator // x.denominator


def basic_log(q):
    check(1 <= q <= 2)
    z = (q-1)/(q+1)
    y = z*z
    base = sum(2*z*y**i/(2*i+1) for i in range(26))
    return base, base + 2*z*y**26/(53*(1-y))


L2, U2 = basic_log(F(2))


@lru_cache(None)
def logs(x):
    q = F(x)
    check(q > 0)
    r = 0
    while q < 1:
        q *= 2
        r -= 1
    while q > 2:
        q /= 2
        r += 1
    a, b = basic_log(q)
    # Outward rounding keeps the peak computations small.
    scale = 10**22
    return (F(fl((a+min(r*L2, r*U2))*scale), scale),
            F(-fl(-(b+max(r*L2, r*U2))*scale), scale))


def root_upper(x):
    q = 10**17
    return F(isqrt(fl(x*q*q))+1, q)


def prime_budget(lam, top=200):
    total = sum(lam)
    eps = F(23, 10**9)
    gain, number = F(0), 0
    for h in range(2, top+1):
        f = [1+fl(h*z/total) for z in lam]
        if sum(f) != h+1:
            continue
        lo = max(x/y for x, y in zip(lam, f))
        hi = (total-F(3, N))/h
        if hi <= lo:
            continue
        check(lo >= total/(h+1) and lo*N > 1427)
        v = hi-lo-eps*(hi+lo)-F(195, 100)*root_upper(hi/N)
        if v > 0:
            gain += v
            number += 1
    return gain, number


def peak(lam, first):
    a, b, d = lam

    def deriv(x):
        if first:
            return a/x-b/(1-x)-d/(9-x)
        return 8*a/(1+8*x)+b/x-d/(1-x)

    low, high = F(1, 20), F(19, 20)
    check(deriv(low) > F(100, N) and deriv(high) < -F(100, N))
    for _ in range(32):
        z = (low+high)/2
        if deriv(z) > 0:
            low = z
        else:
            high = z
    args = (low, 1-low, 9-low) if first else (1+8*low, low, 1-low)
    return sum(c*logs(t)[1] for c,t in zip(lam,args)) + deriv(low)*(high-low)


def certificate():
    l3, u3 = logs(3)
    check(K0 < 1-U2/l3 and 1-L2/u3 < F(369071, 10**6))
    check(2*L2/u3-1 > F('0.26185'))
    check(logs(N)[1]+40 < N*l3*F(1, 10**6))
    previous = 0
    for num, u, v in ROWS:
        d = F(num, 100000)
        lam = K0/2-d, F(1, 3)-d, d
        check(min(lam)/sum(lam) > F(1,6) and sum(lam) < F(1, 2))
        ent = -sum(x*logs(x/sum(lam))[0] for x in lam)
        g, count = prime_budget(lam)
        p, q = (ent+peak(lam, flag) for flag in (True, False))
        check(p > g and q > g)
        ex = K0-(p-g)/l3
        ey = K0-(q-g)/l3
        check(ex > F(u,100000)+F(1,10**6) and ey > F(v,100000)+F(1,10**6))
        check(u > previous and previous+v > 5100)
        previous = u
        print(num, count, fl(g*10**8), fl(ex*10**6), fl(ey*10**6))
    check(previous > 5100)
    check(F('0.26185')+F('.0325') > F('.2943'))
    check(F('.2943')-F('.26185') < F('.0325'))
    check(F('.0308')+F('.0183') < F('.0492'))
    check(2**15 > 1000 and F('.00005')*N*l3 > 15*U2)
    # Independent pair of rows at the shallower depth for the 3-6 problem.
    for ds, pbound, qbound in [('0.083175', '0.30876', '0.29388'),
                              ('0.080980', '0.30738', '0.30694')]:
        d = F(ds)
        lam = F('0.16635')-d, F(1, 3)-d, d
        check(min(lam)/sum(lam) > F(1,6) and sum(lam) < F(1, 2))
        ent = -sum(x*logs(x/sum(lam))[0] for x in lam)
        g, count = prime_budget(lam, 500)
        p, q = ((ent+peak(lam, flag)-g)/l3 for flag in (True, False))
        check(p < F(pbound)-F(1,10**6) and q < F(qbound)-F(1,10**6))
        print("3-6", ds, count, fl(g*10**8), -fl(-p*10**6), -fl(-q*10**6))
    check(logs(100*N)[1] < N*l3*F('.001'))
    check(logs(2)[1] < N*l3*F('.00001'))
    check(4*logs(6)[1]+4*logs(20)[1] < 20)
    print("constant certificates passed")


def rows_at_9(j, b, d, i):
    # Integral P expanded in (-u)^r, and Q in powers of 9.
    t = j+b+d
    ell = j-1+i
    p = sum((-1)**r * 9**(d-r) * comb(ell+r,r)*comb(t+i,d-r)
            for r in range(d+1))
    q = (-1)**d*sum(comb(ell+d-r,d)*comb(b+r,b)*9**r
                    for r in range(ell+1))
    f = sum((-1)**r*comb(t+i,b-r)*comb(ell+r,r)*9**r for r in range(b+1))
    check(p == (-8)**(b+d+1)*q+9**(j+d+i)*f)
    return p, q


def integrals():
    count = 0
    for j in range(1, 12):
        for b in range(1, 13):
            for d in range(1, 10):
                p, q = rows_at_9(j,b,d,0)
                a, c = rows_at_9(j,b,d,1)
                check(p*c != q*a and (p*c-q*a) % 9**(j+d) == 0)
                count += 1
    print("two-row identities:", count)


def floor_sum(n, m, a, b):
    total = 0
    while n:
        u,a = divmod(a,m)
        v,b = divmod(b,m)
        total += u*n*(n-1)//2+v*n
        n,b = divmod(a*n+b,m)
        if n:
            a,m = m,a
    return total


def parameters(n):
    h,q = 3**n, 2**n
    y = h//q+1
    lo,hi = 0,n
    while hi-lo > 1:
        md = (hi+lo)//2
        if 3**md*q < h:
            lo = md
        else:
            hi = md
    r = 3**lo
    return h,q,y,r,h//r


def reciprocal(h,q,y,r,s,start,stop):
    check(r*s == h and 1 <= start <= stop < y)
    size = stop+1-start
    value = (floor_sum(size,r,q,start*q)+floor_sum(size,r,q,(y-stop)*q)
             +size*(1-s))
    return F(r*value,y*size)


def small_models():
    pairs = intervals = floors = steps = 0
    for n in range(4, 22):
        h,q,y,r,s = parameters(n)
        a = q*y-h
        check(q < s < 3*q and r <= y <= 3*r)
        # Signed Euclidean remainders encode all convergent denominators.
        u,v,g0,g1 = q,r,1,0
        minimum = r
        while v:
            b = u//v
            if g1:
                check((g1*q-v) % r == 0)
                check(b*abs(g1)*v <= r)
                minimum = min(minimum,abs(g1)*v)
                steps += 1
            u,v,g0,g1 = v,u-b*v,g1,g0-b*g1
        check(minimum == min(t*min(t*q % r, (-t*q) % r) for t in range(1,r)))
        for l in range(1,min(41,r)):
            for z in (l*q//r,l*q//r+1):
                w = q*l-z*r
                check(r*(l*s-z*y) == y*w-l*a)
                check(q*(l*s-z*y) == s*w-z*a)
                check((0 < (l*s*q-z*h)*q < z*h) == (0 < w < l))
                pairs += 1
            check(l*q//r-l*s//y == sum(1 for w in range(l*q % r,
                  (l*a+y-1)//y,r) if w*y < l*a))
            floors += 1
        for lo, hi in ((1,y-1),(1,1),(y//3, y//2),(max(1,y//7), y-2)):
            expected = reciprocal(h,q,y,r,s,lo,hi)
            vals = [q*l//r + q*(y-l)//r + 1-s for l in range(lo,hi+1)]
            check(min(vals) >= a//r and max(vals) <= a//r+1)
            check(expected == F(r*sum(vals), y*(hi-lo+1)))
            errors = sum((q*l)%r+(q*(y-l))%r-r for l in range(lo,hi+1))
            check(expected-F(a,y) == F(-errors, y*(hi-lo+1)))
            intervals += 1
    print("Euclidean steps, signed slope pairs, comparisons, intervals:",
          steps, pairs, floors, intervals)


def general_intervals():
    # Here H=R*S need not equal 3^n. This deliberately tests both sides.
    hits = total = 0
    for r in (3,9,27,81):
        for q in (16,32,64,128):
            for s in range(q+1,3*q):
                h = r*s
                if h % q == 0:
                    continue
                y = h//q+1
                a = q*y-h
                check((a < y) == (a*q < h))
                hits += a < y
                total += 1
                for l in range(1,min(q,r)):
                    b = l*q//r
                    w = l*q-r*b
                    if a < y and min(w,r-w) >= l:
                        check(l*s//y == b)
                    check((0 < (l*s*q-b*h)*q < b*h) == (0 < w < l))
    print("artificial models, including hits:", total, hits)


if __name__ == '__main__':
    certificate()
    integrals()
    small_models()
    general_intervals()
    print("all checks passed")
