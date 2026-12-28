"""Checks for Waring_Window_Cost_20261227.md. Python 3.10+, no packages.

Numerical comparisons use rational bounds. Tiny cases check identities only.
Run normally or with -O. No assertions depend on the optimization setting.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod


def require(test, label):
    if not test:
        raise ArithmeticError(label)


def log_unit(q):
    """Bound log(q) for 1 <= q <= 2 using atanh and a geometric tail."""
    require(1 <= q <= 2, "log domain")
    t = (q - 1) / (q + 1)
    t2 = t * t
    a, s = t, F(0)
    for i in range(32):
        s += 2 * a / (2 * i + 1)
        a *= t2
    return s, s + 2 * a / (65 * (1 - t2))


def log_bounds(q):
    q = F(q)
    require(q >= 1, "log input")
    k = 0
    while q > 2:
        q /= 2
        k += 1
    return tuple(a + k * b for a, b in zip(log_unit(q), log_unit(F(2))))


def lo(x):
    return log_bounds(x)[0]


def hi(x):
    return log_bounds(x)[1]


def constants():
    N, L, c = 2**31, F("21.48"), F("1.2762")
    require(L < lo(N) < hi(N) < 22, "log N")
    require(73**5 < N and N * 14**5 > 1000**5, "fifth roots")
    require(F(".15")*(3+hi(256)/L) < F(".49") < (1-F(6,N))*lo(3), "rank")
    require(1+c/L < F("1.060"), "Dusart n")
    require(1+c/(L*F(".8")) < F("1.075") < F("1.344")*F(".8"), "Dusart y")
    require((1+c/(L/5))/(L/5) < F(".304"), "Dusart z")
    require(F("1.344")*F(".014")+F(66,N) < F(".1"), "dimension")
    require((F(".304")*22*1000)**5 < N**4, "rounding in (3)")
    bad = F("1.075")*hi("1.25") + (2*F("1.060") - F("1.25")
                                      + F(".304")*F("1.344")+F(".001"))/L
    require(bad < F(".2996"), "finite exception bound")
    print("finite exception bound (approx.):", float(bad))
    B = 13*hi(10)+3*hi(200)
    require(B < F(".24")*200 and 1+c/152 < F("1.01"), "log y at 200")
    require(F("1.01")/F(".76") < F("1.33"), "small prime count")
    require(4*10**12 * 200**4 < F(".008")*2**200, "rounding in (4)")
    require(F("1.4")**2*30**12*3**9 < (2*10**11)**2, "Matveev constant")
    require(lo(2)-hi(81)/N > F(".69"), "Lambda")
    require(2*10**11*(1+(1+hi(2))/200)*hi(3)*2 < F(".69")*4*10**12, "power cutoff")
    require(3*F("1.01")+1+F(".54") < 5, "error sum")
    E = F(5,200)+F("1.01")*hi(200/(200-B))
    require(E < F(".288"), "all powers exception bound")
    print("all-power bound at L=200 (approx.):", float(E))
    require((40+2/L)*(1+hi(4)/L) < 44, "sieve rounding")
    require(40*(lo(F(40,3))-1) > 60, "sieve tail")
    require(3*5*(F("2.8")-1) < 42 and lo("2.8") > 1+F(1,N**5)/(5*L),
            "Euler product")
    require(F(1590,20)-42 > 37 and 1590*L/4-5 > 37, "rare divisors")
    require(F("1.99")*(F(".6")-(hi(2)+1+L*(1+L))/(1590*L*L)) > F("1.15"),
            "square sieve")
    require(F(7,16)*lo(3)-hi("1.5") > (22+hi(2)/2)/N, "shift spacing")
    require(hi("1.5")/3 < lo(3)/8, "cube spacing")
    require(hi("1.5")-lo("1.16140030") < F(".255839"), "F121 threshold")
    require(hi(F(1000,218)) < F("1.6"), "left endpoint")
    require((1+c/(L-F("1.6")))*L/(L-F("1.6")) < F("1.15"), "pi(an)")
    require((F(".963")-F("1.15")*F(".544"))*(1-F("1.6")/L) > F(".31"),
            "total window capacity")
    require(F(1600*22**2,N) < F(".00083"), "uniform surplus")
    require(F(".394")-hi(3)/8-F(".255839")-hi(3)/N > F(".00083"), "copying")
    require(lo("1.5")-F(".13")*hi(3)-F(".25584")-F(22,N) > F(".0068"), "crossing")
    require((5*22+hi(6))/N < F(".00003"), "count loss")
    print("constant checks passed")


def factors(m):
    require(m > 0, "factor domain")
    out = Counter()
    p = 2
    while p*p <= m:
        while m % p == 0:
            m //= p
            out[p] += 1
        p += 1 if p == 2 else 2
    if m > 1:
        out[m] += 1
    return out


def rank_mod(matrix, ell):
    rows = [[a % ell for a in row] for row in matrix]
    r = 0
    for j in range(len(rows[0])):
        i = next((k for k in range(r, len(rows)) if rows[k][j]), None)
        if i is None:
            continue
        rows[r], rows[i] = rows[i], rows[r]
        inv = pow(rows[r][j], -1, ell)
        pivot = [(a*inv) % ell for a in rows[r]]
        for k in range(r+1, len(rows)):
            rows[k] = [(a-rows[k][j]*b) % ell for a,b in zip(rows[k], pivot)]
        r += 1
    return r


def private_columns():
    total = 0
    for n in range(11,20):
        B = 3**(n-4)
        for A in (1, 5, 11, 17, 25):
            cols = [factors(A+t*B) for t in range(1,n+1)]
            den = factors(A)
            seen, good = set(), []
            for col in cols:
                large = {p for p in col if p > n}
                require(large.isdisjoint(seen | set(den)), "private prime")
                seen.update(large)
                if gcd(*(col[p] for p in large)) == 1:
                    good.append(col)
            if not good:
                continue
            mat = [[col[p]-den[p] for col in good] for p in sorted(seen | set(den))]
            for ell in (2,3,5,7,11,13,17,19):
                require(rank_mod(mat,ell) == len(good), "valuation rank")
                total += 1
    require(total > 0, "matrix samples")
    print("valuation matrix tests:", total)


def combine(r, m, s, p):
    return r + m*((s-r)*pow(m,-1,p) % p), m*p


def exact_count(bound, C, j, pattern, data, primes_y):
    # Count in 1..bound by two CRT progressions and full inclusion-exclusion.
    banned = {p:{0} for p in primes_y if p > 3}
    forced = []
    for (p, _, h, k), state in zip(data,pattern):
        if state:
            v = h if state & 1 else k
            forced.append((p,v))
            banned.pop(p,None)
        else:
            banned.setdefault(p,set()).update((h,k))
    terms = []
    for sign in (-1,1):
        r,m = combine(1,2,C+sign*3**j,3**(j+1))
        for p,s in forced:
            r,m = combine(r,m,s,p)
        terms.append((r,m,1))
    for p, residues in banned.items():
        terms += [(*combine(r,m,s,p), -coeff) for r,m,coeff in terms for s in residues]
    return sum(coeff*((bound-r)//m-(-r)//m) for r,m,coeff in terms)


def window_checks():
    checked = ties = zero_roots = total = 0
    for n in range(25,49):
        H,Q = 3**n,2**n
        Y = (H+Q-1)//Q
        if Y%3 == 0:
            continue
        C = Q*Y
        A0 = C-H
        j = (n+7)//8
        roots = {F(0)}
        S = {F(t,81) for t in range(1,n+1)} | {F(1,9**i) for i in range(1,n//16+1)}
        roots.update(-c*H for c in S)
        roots.update(-c*C/(1-c) for c in S if c != 1)
        require(len(roots)==1+2*len(S)-int(1 in S), "affine roots")
        data, choices = [], []
        for i,(left,right) in enumerate(((326,648),(218,315)),1):
            for p in range(2,n+1):
                if not left*n < 1000*p <= right*n or factors(p) != {p:1}:
                    continue
                h = -H*pow(9**i,-1,p) % p
                k = -C*pow(9**i-1,-1,p) % p
                require((h==k)==((A0+H//9**i)%p==0), "coincidence")
                require((k==0)==(Y%p==0), "zero root")
                ties += int(h==k)
                zero_roots += int(k==0)
                data.append((p,i,h,k))
                allowed = {(a==h)+2*(a==k) for a in range(p) if a or Y%p}
                choices.append(sorted(allowed))
        bound = min(Y-1,40000)
        brute = Counter()
        for A in range(1,bound+1,2):
            X = C-A
            if gcd(A,Y) != 1 or X%3**j or X%3**(j+1) == 0:
                continue
            require((X+Q-1)//Q == Y and gcd(X,A)==1, "ceiling and gcd")
            state = tuple(((A+H//9**i)%p==0)+2*((A+X//9**i)%p==0) for p,i,_,_ in data)
            brute[state] += 1
            W = prod(p for (p,i,h,k),s in zip(data,state) if s==3)
            require((A-A0)%(3**j*W)==0, "distance divisibility")
        counts = 0
        primes_y = list(factors(Y))
        for pattern in product(*choices):
            count = exact_count(bound,C,j,pattern,data,primes_y)
            require(count==brute[pattern], ("pattern",n,pattern,count,brute[pattern]))
            counts += count
            checked += 1
        require(counts==sum(brute.values()), "coverage")
        total += counts
    require(ties > 0 and zero_roots > 0 and total > 0, "edge cases")
    print("CRT patterns:",checked,"points:",total,"ties:",ties,"zero roots:",zero_roots)


if __name__ == "__main__":
    constants()
    private_columns()
    window_checks()
    print("PASS. Small examples test identities only, not the large-n theorems.")
