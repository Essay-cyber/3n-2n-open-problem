"""Exact arithmetic checks for Waring_Jacobi_Translation_20261228.md.

Python 3.9+, standard library. No large indicator search and no use of SAC.
Run with python -B Waring_Jacobi_Translation_Check.py (also works with -O).
"""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, lcm, prod
from functools import lru_cache


def check(cond, label):
    if not cond:
        raise ArithmeticError(label)


@lru_cache(maxsize=None)
def factors(n):
    out = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            a = 0
            while n % p == 0:
                a += 1
                n //= p
            out.append((p, a))
        p = 3 if p == 2 else p + 2
    if n > 1:
        out.append((n, 1))
    return tuple(out)


def sf(n):
    return prod(p for p, a in factors(n) if a % 2)


def mu(n):
    f = factors(n)
    return 0 if any(a > 1 for p, a in f) else (-1)**len(f)


def radical(n):
    return prod(p for p, a in factors(n))


def divisors(n):
    divs = [1]
    for p, a in factors(n):
        divs = [d*p**i for d in divs for i in range(a+1)]
    return divs


def jacobi(a, b):
    check(b > 0 and b % 2 == 1, ("Jacobi modulus", b))
    a %= b
    sign = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if b % 8 in (3, 5):
                sign = -sign
        if a % 4 == b % 4 == 3:
            sign = -sign
        a, b = b % a, a
    return sign if b == 1 else 0


def symbol_via_euler(a, b):
    """Independent check with prime factorization, for small moduli only."""
    sign = 1
    for p, e in factors(b):
        t = pow(a, (p-1)//2, p)
        sign *= (-1 if t == p-1 else t)**e
    return sign


def check_translations():
    trials = 0
    for n in range(7, 12):
        Q = 2**n
        for k in range(3, min(n, 7)):
            h, a = 2**k, (-3**n) % (2**k)
            marks = list(range(a, Q, h))
            b = len(marks)
            for width in sorted({1, min(5, b-1), min(13, b-1)}):
                def block(start):
                    return [marks[(start+j) % b] for j in range(width)]
                def energy(seq):
                    return sum(gcd(x-y, Q) for i, x in enumerate(seq) for y in seq[:i])
                base = energy(block(0))
                for i in range(b):
                    D, E = block(i), block(i+1)
                    check(energy(E) == base, "energy")
                    for mark in (a, marks[-1], marks[b//2]):
                        check((mark in D)-(mark in E) == (mark == D[0])-(mark == E[-1]),
                              "endpoint identity")
                        trials += 1
    return trials


def z_data(n):
    Q, H = 2**n, 3**n
    Y = H//Q + 1
    s, m = 1, 0
    while 3*s < Y:
        s *= 3
        m += 1
    R = 3**(n-2*m)
    lo = (Q-1)*Y//R + 1
    hi = (Q*Y-1)//R
    first = lo + (1-lo) % 8
    count = max(0, (hi-first)//8 + 1)
    return Q, H, Y, R, s, lo, hi, first, count


def check_endpoints():
    n_values = list(range(7, 301)) + [500, 999, 1000, 4096, 12000]
    reconstructions = 0
    for n in n_values:
        Q, H, Y, R, s, lo, hi, first, count = z_data(n)
        check(s*s*R == H and s < F(H, Q) < 3*s, ("scale", n))
        check(lo > s*s-s and hi < s*s+s, ("gap", n))
        check(count*8**n <= 9**n, ("count", n))
        check((lo <= s*s <= hi) == ((H-1)//(Q-1) != H//Q), ("indicator", n))
        check(first % 8 == 1 and first-8 < lo <= first, "start")
        if n <= 22:
            via_u = sorted((Q*Y-u)//R for u in range(1, Y)
                           if (Q*Y-u) % R == 0 and (u+H) % 8 == 0)
            check(via_u == list(range(first, hi+1, 8)), ("inverse", n))
        if count:
            for i in {0, count//2, count-1}:
                z = first+8*i
                u = Q*Y-R*z
                check(0 < u < Y and (u+H) % 8 == 0 and z % 8 == 1, ("u", n))
                check((isqrt(z)**2 == z) == (u == Q*Y-H), ("square", n))
                reconstructions += 1
    return len(n_values), reconstructions


def moduli(t, length):
    return [6*j+1 for j in range(t+1, t+length+1)]


def check_characters():
    num = 0
    for z in range(1, 4097, 8):
        d = sf(z)
        q = d//gcd(d, 3)
        w = prod(p for p, _ in factors(z) if 3*d % p)
        check(q*w*w <= z and gcd(6*w, q) == 1, "conductor")
        for v in moduli(0, 80):
            j = jacobi(z, v)
            check(j == symbol_via_euler(z, v), ("direct Jacobi", z, v))
            check(j == jacobi(v, q)*(gcd(v, w) == 1), ("reciprocity", z, v))
            num += 1
        for t, length in [(0, 9), (12, 17), (31, 50)]:
            seq = moduli(t, length)
            direct = sum(jacobi(z, v) for v in seq)
            inv = sum(mu(e)*sum(jacobi(v, q) for v in seq if v % e == 0)
                      for e in divisors(w))
            check(direct == inv, ("inversion", z))
    return num


def check_moments():
    # Include an artificial hit, non-hit and square-free-kernel cutoff cases.
    cases = 0
    for s in [9, 27, 81]:
        windows = [[s*s+8*h for h in rng] for rng in (range(-1, 2), range(1, 4))]
        for window in windows:
            for p, length in [(2, 10), (12, 2)]:
                rows = [moduli(i % (length+1), length) for i in range(p)]
                expanded, retained, small = 0, 0, 0
                for tup in product(*rows):
                    P = prod(tup)
                    v = sum(jacobi(z, P) for z in window)
                    kernel = 1
                    for t in tup:
                        b = sf(t)
                        kernel = kernel*b//gcd(kernel, b)**2
                    expanded += v
                    if kernel > 80:
                        retained += v
                    else:
                        small += 1
                other = sum(prod(sum(jacobi(z, t) for t in row) for row in rows)
                            for z in window)
                check(other == expanded, "multiplicativity and sum order")
                check(abs(expanded-retained) <= len(window)*small, "discard")
                cases += 1
    return cases


def check_squarefree_sieve():
    cases, num_pairs = 0, 0
    for L in [6, 15, 28, 48]:
        B = 19*L
        for t1, t2 in [(L, L), (L, 2*L), (L+1, L+3)]:
            seq1, seq2 = moduli(t1, L), moduli(t2, L)
            pairs = [(u, v) for u in seq1 for v in seq2 if mu(u*v) != 0]
            num_pairs += len(pairs)
            check(all(gcd(u, v) == 1 and sf(u*v) == u*v for u, v in pairs),
                  "primitive pairs")
            for z in [9, 17, 25, 49, 81, 89, 225, 441, 625, 729, 1089]:
                def filtered(seq):
                    out = {}
                    for v in seq:
                        for d in divisors(v):
                            if mu(d) and mu(v):
                                out[d] = out.get(d, 0)+jacobi(z, v)
                    return out
                d1, d2 = filtered(seq1), filtered(seq2)
                inverted = sum(mu(d)*a*d2.get(d, 0) for d, a in d1.items())
                direct = sum(jacobi(z, u*v) for u, v in pairs)
                check(direct == inverted, ("joint sieve", L, t1, t2, z))
                if z in (9, 81, 729):
                    check(direct == len(pairs), ("power of three", z))
                for c in range(1, 20):
                    if not mu(c):
                        continue
                    total = 0
                    for e in range(1, isqrt(B)+1):
                        if not mu(e):
                            continue
                        a = gcd(c, e)
                        d = c*a*(e//a)**2
                        check(d == lcm(c, e**2), "lcm")
                        total += mu(e)*sum(jacobi(z, v) for v in seq1 if v % d == 0)
                    check(total == d1.get(c, 0), "mu-square expansion")
                cases += 1
    return cases, num_pairs


def log_interval(x):
    """Bounds using ln(x)=k ln(2)+2 atanh((y-1)/(y+1)), 1 <= y <= 2."""
    x = F(x)
    check(x >= 1, "log domain")
    def unitlog(y):
        u = (y-1)/(y+1)
        lo = sum(2*u**j/j for j in range(1, 37, 2))
        hi = lo+2*u**37/(37*(1-u**2))
        return lo, hi
    k = 0
    while x >= 2:
        k += 1
        x /= 2
    lo, hi = unitlog(x)
    a, b = unitlog(F(2))
    return lo+k*a, hi+k*b


def check_centres():
    # A subset of the centre shifts at large indices. Include artificial
    # configurations with two or more hits to exercise the line argument.
    count = triples = blocks = 0
    def validate(points, R, X):
        nonlocal triples, blocks
        pts = sorted(points)
        M = len(pts)
        check(len(set(t for d,t,u in pts)) == M, "distinct centres")
        check(len(set(d for d,t,u in pts)) == M, "distinct roots")
        if M > 2:
            d1,t1,u1 = pts[0]
            d3,t3,u3 = pts[-1]
            for d2,t2,u2 in pts[1:-1]:
                check((d2-d1)*(t3-t1) == (d3-d1)*(t2-t1), "collinearity")
                check((d3-d1)*u2 - (d3-d2)*u1 - (d2-d1)*u3
                      == R*(d2-d1)*(d3-d2)*(d3-d1), "interpolation")
                triples += 1
            check((M-2)**2*R < 8*X, "cardinality")
            direction_gcd = gcd(d3-d1, abs(t3-t1))
            step = (d3-d1)//direction_gcd
            step *= 1+(step % 2)
            check(sum(b[0]-a[0] != step for a,b in zip(pts, pts[1:])) <= 1,
                  "two progression pieces")
            blocks += 1
    for n in range(56, 107):
        Q,H,Y,R,s,*_ = z_data(n)
        T = 0
        while (4*(T+1))**3 <= s:
            T += 1
        X = F(H,Q)
        check(R*(2*T)**3+4*X*T < Q, "area bound")
        pts = []
        for t in range(-T,T+1):
            W = Y+t
            lo,hi = (Q-1)*W//R+1, (Q*W-1)//R
            b = isqrt(hi)
            count += 1
            if b*b >= lo and b % 2:
                u = Q*W-R*b*b
                check(abs(b-s) <= T and 0 < u < W, "root box")
                pts.append((b-s,t,u))
        validate(pts, R, X)
    # These synthetic parameters enforce the same integer quadratic relation,
    # without requiring the centre and scale to arise from powers of 2 and 3.
    for h in (8, 12, 20, 28):
        for A in (900, 1450, 1510, 1680):
            R, s, Q, Y, T = 1, 10**7+1, 10**7+1, 1500, h*2
            pts = []
            for d in range(-T, T+1, 2):
                for t in range(-T,T+1):
                    u = A+Q*t-2*s*R*d-R*d*d
                    if 0 < u < Y+t:
                        pts.append((d,t,u))
            validate(pts,R,Y)
    check(triples > 0 and blocks > 0, "nonvacuous tests")
    return count, triples, blocks


def check_constants():
    low = lambda x: log_interval(x)[0]
    high = lambda x: log_interval(x)[1]
    c = F
    check(low(2) > c("0.693") and high(2) < c("0.694"), "ln2")
    check(high(3) < c("1.099") and high(c(9, 8)) < c("0.118"), "logs")
    check(2*high(c(3, 2)) < c("0.811"), "lnX")
    n = 4096
    check(high(4*n*n) < n*c("0.0052"), "(11)")
    check(high(26*n*n) < n*c("0.0056"), "(15)")
    check(high(304*n*n)+6 < n*c("0.0104"), "(18)")
    check(low(c(3,2)) > c("0.405") and high(30) < n*c("0.001"), "(21)")
    check(c("0.8")*low(2)-high(c(3, 2)) > (high(2)+15*high(n))/n, "sieve error")
    check(9**7*7 >= 9*8**7, "size at n=7")
    check(c("0.42")+c(10, 2**100)+c(2*n+19, 2**200) < c(1, 2), "density")
    n = 2**31
    check(c("0.048")*(low(c("0.048")*n)-1) > c("0.812"), "factorial")
    check(2*high(2)*(3*c("3.0758")+c("1.38402")*high(12)-c("1.5379")) < 16,
          "Burgess threshold function")
    check(low(n//10) > 16 and n//10 > 1145*high(10), "q threshold")
    check(high(72) < c("4.277"), "ln72")
    check(c("0.18")*c("0.693")-(c("0.812")+c("0.048")*c("4.277"))/9
          > c("0.0117"), "Burgess exponent")
    check(1300**3 > n and high(12)+high(n)/2+3*1300 < n*c("0.0001"),
          "Burgess prefactor")
    check(c(7, 8)**5 > c(1, 2) and 12*12**5*high(8) < 7000000, "(16)")
    check((high(2)+7000000+c("8.4")*high(13))/n+c("0.118")+c("1.099")
          -c("3.6")*c("0.54")*c("0.693") < c("-0.12"), "(17)")


def main():
    check_constants()
    print("Exact arithmetic thresholds passed.")
    print("Endpoint instances and reconstructed positions:", check_endpoints())
    print("Translation tests:", check_translations())
    print("Jacobi/reciprocity tests:", check_characters())
    print("Mixed sums in both orders:", check_moments())
    print("Squarefree-sieve tests and pairs:", check_squarefree_sieve())
    print("Centre shifts, interpolation checks and multi-point examples:", check_centres())
    print("PASS. No proof of a uniform bound on the retained signed sum.")


if __name__ == "__main__":
    main()
