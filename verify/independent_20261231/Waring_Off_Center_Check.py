"""Exact checks for the off-centre Waring note, 2026-12-29. Python 3.10+.
No external modules. Run with python Waring_Off_Center_Check.py.
Tests of identities and explicit margins, not an all-index proof.
"""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from itertools import combinations


def check(ok, *data):
    if not ok:
        raise ArithmeticError(data)


def ceildiv(a, b):
    return -((-a) // b)


def floor_sum(n, modulus, slope, offset):
    """Sum floor((slope*i+offset)/modulus), 0 <= i < n; signs allowed."""
    val = 0
    while n > 0:
        a, slope = divmod(slope, modulus)
        b, offset = divmod(offset, modulus)
        val += a*n*(n-1)//2 + b*n
        bound = slope*n + offset
        if bound < modulus:
            break
        n, offset = divmod(bound, modulus)
        slope, modulus = modulus, slope
    return val


def packet(num, den, ell_num, ell_den, s, r, lo=1, hi=None):
    """h in [lo,hi], a=r mod s, num/den < a/h < num/den+ell_num/ell_den."""
    r %= s
    if hi is None:
        hi = s-1
    count = hi-lo+1
    top = num*ell_den+den*ell_num
    return (floor_sum(count, s*den*ell_den, top, top*lo-r*den*ell_den-1)
            - floor_sum(count, s*den, num, num*lo-r*den))


def waring_packet(n, r, lo=1, hi=None, shift=0):
    q, h = 2**n, 3**n
    return packet(h+shift*q, q, h, q*q, 3**(n//4), r, lo, hi)


def chain(n, seed=1, shift=0):
    """Exact product for n>=4096. This is not intended as a large-index scan."""
    check(n >= 4096 and seed % 3)
    s, u = 3**(n//4), 2**(n//54)
    r = seed % s
    value = waring_packet(n, -r, shift=shift)
    for _ in range(22):
        value *= waring_packet(n, r, shift=shift)
        r = r*u % s
    return value


def all_index_indicator(n, seed=1):
    total = sum(chain(n, seed, t) for t in range(3))
    check(total in (0, 2))
    return total//2


def jacobi(a, b):
    check(b % 2 and b > 0)
    sign = 1
    a %= b
    while a:
        while not a % 2:
            a //= 2
            if b % 8 in (3, 5):
                sign = -sign
        if a % 4 == b % 4 == 3:
            sign = -sign
        a, b = b % a, a
    return sign if b == 1 else 0


def primes(P):
    good = bytearray([1])*(P+1)
    good[0:2] = b"\x00\x00"
    for i in range(2, isqrt(P)+1):
        if good[i]:
            good[i*i::i] = b"\x00"*((P-i*i)//i+1)
    return [i for i in range(P//2+1, P+1) if good[i]]


def test_windows():
    cnt = Counter()
    for n in range(10, 81):
        Q, H = 2**n, 3**n
        S = 1
        while 3*S*Q < H:
            S *= 3
        R = H//(S*S)
        for p in primes(2**min(10, 3*n//16)):
            if p <= 3 or p*p*H >= Q*Q:
                continue
            W = ceildiv(p*p*H, Q)
            if W >= Q:
                continue
            lo = (Q-1)*W//R+1
            hi = (Q*W-1)//R
            z0 = lo+(1-lo)%8
            hit = Q*(Q*W-p*p*H) < p*p*H
            squares = isqrt(hi)-isqrt(lo-1)
            check(squares == int(hit) == int(z0 <= (p*S)**2 <= hi), n, p)
            cnt["windows"] += 1
            cnt["individual_hits"] += int(hit)
            if n <= 27 and p <= 13:
                zz = list(range(z0, hi+1, 8))
                B = 47
                values = [6*j+1 for j in range(1, B+1)]
                a = sum(sum(jacobi(z, v) for v in values) for z in zz)
                b = sum(sum(jacobi(z, v) for z in zz) for v in values)
                check(a == b and sum(jacobi((p*S)**2, v) for v in values)
                      == sum(v % p != 0 for v in values))
                cnt["Jacobi_windows"] += 1
        k = n//4
        s = 3**k
        for d in range(-15, 16):
            b = s*s + 2*s*d - 2*d*d
            check(s**4+4*s**3*d-8*s*d**3+4*d**4 == b*b)
            cnt["square_expansions"] += 1
    return cnt


def test_energy():
    cnt = Counter()
    for P in (8, 12, 16, 24, 32, 48, 64, 96, 128):
        dif = Counter(i*i-j*j for i in range(1, P+1) for j in range(1, P+1))
        E = sum(v*v for v in dif.values())
        harmonic = sum(F(1, j) for j in range(1, 2*P+1))
        check(E <= P*P*(1+16*harmonic))
        ps = primes(P)
        for den in (37, 121, 269):
            for num in range(den):
                # Width 1/(2P^2). Include rational endpoint cases.
                hits = []
                for p in ps:
                    a = num*p*p//den + 1
                    if (a*den-num*p*p)*2*P*P < p*p*den:
                        hits.append((p*p, a))
                cnt["rational_windows"] += 1
                if (den-num)*2*P*P < den:
                    check(len(hits) == len(ps))
                    continue
                if len(hits) < 2:
                    continue
                D = max(abs(x*v-y*u) for (x,y),(u,v) in combinations(hits, 2))
                diffs = {(x-u, y-v) for x,y in hits for u,v in hits}
                check(0 < 2*D < P*P and len(diffs) <= 25*D)
                check(len(hits)**4 <= len(diffs)*E)
                cnt["noncollinear"] += 1
    return cnt


def test_packets():
    cnt = Counter()
    for s in (3, 9, 27, 81):
        # Synthetic intervals, both signs of the distance, exact open endpoints.
        U = 2
        power = 1
        ell_d = 7*s
        mult = [1]
        while power*ell_d <= 2*s*s:
            power *= U
            mult.append(power)
        units = [i for i in range(1, s) if i%3]
        for den in (2*s+1, 7*s, 11*s+2):
            points = set(range(0, den, max(1, den//55)))
            points.update([1, den-1, den//2, den-2, den-3])
            shift_sum = Counter()
            for whole in (0, 1, 2):
                for rem in points:
                    num = whole*den+rem
                    c = Counter()
                    for h in range(1, s):
                        a = h*num//den+1
                        if (a*den-h*num)*ell_d < h*den and a%3:
                            c[a%s] += 1
                    Y = whole+1
                    prim = (Y%3 != 0 and (Y*den-num)*ell_d < den)
                    for r in units:
                        check(packet(num, den, 1, ell_d, s, r) == c[r])
                        prod = c[-r%s]
                        for u in mult:
                            prod *= c[r*u%s]
                        check(prod == int(prim), num, den, s, r)
                        cnt["products"] += 1
                        cnt["positive_products"] += int(prim)
                        shift_sum[rem, r] += prod
                    if prim:
                        check(all(c[r] == 1 for r in units))
                    elif any(c[r]*c[-r%s] for r in units):
                        check(sum(c.values())*ell_d < 6*s*s)
                        cnt["nonprimitive_pairs"] += 1
                    cnt["synthetic_centres"] += 1
            for (rem, r), value in shift_sum.items():
                check(value == 2*int((den-rem)*ell_d < den))
                cnt["shift_triples"] += 1
                cnt["positive_triples"] += int(value == 2)
    # Mid-band version with nonempty removed ends, including true and false cases.
    for s in (243, 729):
        den = 14*s
        lo, hi = ceildiv(s, 100), 99*s//100
        weights = [-1, 1]
        while weights[-1]*7 <= 2*s:
            weights.append(2*weights[-1])
        for num in (den-1, 2*den-1, 3*den-1, den-2, den//2-1, den+17):
            scores = {r: packet(num, den, 1, 7*s, s, r, lo, hi)
                      for r in range(s) if r%3}
            total = 0
            for r in scores:
                term = 1
                for w in weights:
                    term *= scores[w*r % s]
                total += term
            if num in (den-1, 2*den-1):
                check(20*total > 11*len(scores))
            else:
                check(total == 0)
            cnt["trimmed_sums"] += 1
    # An explicit false pair: the multiplier sum is 51, not 27.
    check([packet(571, 270, 1, 189, 27, r) for r in (1, -1, 2)] == [1, 1, 0])
    for n in (4096, 4097, 4098, 4099, 8192):
        y = ceildiv(3**n, 2**n)
        expected = int(y%3 != 0 and 2**n*(2**n*y-3**n) < 3**n)
        check(chain(n) == expected)
        cnt["large_chains"] += 1
    check(all_index_indicator(4096) == int(2**4096*(2**4096*ceildiv(3**4096,2**4096)-3**4096) < 3**4096))
    return cnt


def test_constants():
    # Rational enclosures via ln(x)=2*atanh((x-1)/(x+1)).
    def enclosure(x):
        v = F(x-1, x+1)
        low = sum(2*v**(2*i+1)/(2*i+1) for i in range(28))
        return low, low+2*v**57/(57*(1-v*v))

    l, L = enclosure(2)
    g, G = enclosure(3)
    check(F('.693147180') < l < L < F('.693147181'))
    check(F('1.098612288') < g < G < F('1.098612289'))
    mu = G-l
    la = 2*l-G
    La = 2*L-g
    a = g/4
    A = G/4
    delta = la-A
    N = 4096
    # 2*s*ell*(U+1) < 1; U>=128; log(1+1/U)<=1/128.
    check((delta-L/54)*N > L+F(1,128))
    check((21*l/54-2*A+la)*N > 22*L)
    check(delta > F('.01302'))
    # At most 21 unsigned test classes always leave another D, for n>=65536.
    check((22*a-21*La)*65536 > 22*G+21*L+2*L)
    # The prime count uses the explicit theta bound in Proposition 2.1.
    b = 3*L/16
    check(b < F('.13') and b+(1+L)/N < F('.131'))
    check((3*l/16)*N-L > 19*4*L)  # P > 10^19
    check(3*F(23,10**9) < F(1,6))
    check(la/4-b/2 > F('.00693'))
    check((3*5*F('.13'))**4*F('.131') < F('1.3')**4)
    check((F('.00693')-F('.0041'))*N > F('.3')+15*L)
    check((F('.0041')-F('.004'))*N > F('.4'))
    # Jacobi error, p^2 X<Q, and elementary factors.
    check(la > 2*b)
    check(2*b+2*mu+L/N < F('1.1'))
    check(3*l/2-3*b-(2*G-3*l)-mu > F('.126'))
    check((F('.126')-F('.11'))*N > 15*L)
    check((3*l/16-F('.11'))*N > 3*L)
    check(F('.01')*N > 2*L)
    check(F('.096')*N > 2*L)
    check((2*a-mu)/3 > F('.0479'))
    for n in (4096, 4097, 4098, 4099, 65536):
        s, U = 3**(n//4), 2**(n//54)
        check(2*s*3**n*(U+1) < 4**n)
        check(U**21*4**n > 2*s*s*3**n)
        if n >= 65536:
            check(ceildiv(4**n, s*3**n)**21 < s//2)
    return "rational logarithm bounds and integer thresholds OK"


if __name__ == "__main__":
    for func in (test_constants, test_windows, test_energy, test_packets):
        print(func.__name__, func())
