"""Reproduce the finite checks in Waring_Algebraic_Directions_20261229.md.
Python 3.10+, standard library. Run even with -O. No claims about all n.
All proof-relevant comparisons are integer or rational comparisons.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import prod, gcd, factorial


def check(ok, *why):
    if not ok:
        raise ArithmeticError(why)


def ceildiv(a, b):
    return -((-a) // b)


def logs(q):
    z = F(q-1, q+1)
    low = sum(2*z**(2*i+1)/(2*i+1) for i in range(40))
    return low, low + 2*z**81/(81*(1-z*z))


def margins():
    l2, u2 = logs(2)
    l3, u3 = logs(3)
    a, A = l3/4, u3/4
    l, L = 2*l2-u3, 2*u2-l3
    e, E = l-A, L-a
    n = 65536
    check(e > F('0.013029'), 22*a-21*L > F('0.001044'))
    check(e-u2/54 > F('0.0001929'), 21*l2/54-2*A+l > F('0.007933'))
    check(l3-u2-A-F('.18')*u2 > F('.00604'))
    check(A/5-6*e < F('-.023243'))
    check(12*u3+6*(u2+u3) < n*F('.001243'))
    check(1000*3 < 2**12 and 12*u2 < n*(a/5-F('.022')))
    check(F(1, 40)*F(3*29, 2*28) < F('.04'))
    check(F(1, 40)+F(8,28**2) < F('.04'))
    check(M*100 < 2**35)
    check(22*u3+21*11*u2+35*u2 < 262144*(22*a-21*L))
    for m in range(1, 6):
        check(factorial(m) <= 3**m)
        check((a/m-E)*n - (1+F(1,m))*u3 > 11*u2)
        if m <= 4:
            check(n*(a/m-(m+1)*E)-(m+1+F(1,m))*u3 > 10*(m+1)*u2)
        if m == 4:
            check(l3/75 > A-20*e)
            check((l3/70-A+20*e)/4 > F('.000405'))
            check(4*e > F('.000405'))
            check(F(4, 3)**4 > 3)
            bound = F(3, 2)*72**4*9*500*F(4, 3)
            check(bound < 2**38)
            check(38*u2 < n*F('.000405'))
        print("m, exponent and critical log-depth (display only):",
              m, f"{float(a/m-(m+1)*E):.10f}", f"{float(a-m*(m+1)*E):.10f}")


def directions(k, m):
    theta, t = 1, 3
    for _ in range(1, k):
        ys = [y for y in (theta, theta+t, theta+2*t)
              if (y**3-2*y-2 if m == 3 else y**m+2) % (3*t) == 0]
        check(len(ys) == 1)
        theta, t = ys[0], 3*t
    return [pow(theta, i, t) for i in range(m)]


def cen(a, t):
    return (a+t//2) % t-t//2


def separation():
    cases = 0
    for m in range(1, 6):
        for k in range(1, 11):
            t = 3**k
            vs = directions(k, m)
            c = 8 if m == 3 else 6
            for w in range(1, t):
                z = max(abs(cen(w*v, t)) for v in vs)
                check((c*z)**m >= t**(m-1), m, k, w)
                cases += 1
    print("nonzero residues checked for separation:", cases)


def floor_sum(n, mod, a, b):
    """Sum floor((a*i+b)/mod) on 0 <= i < n."""
    total = 0
    while n:
        q, a = divmod(a, mod)
        r, b = divmod(b, mod)
        total += q*(n*(n-1)//2)+r*n
        n, b = divmod(a*n+b, mod)
        if n == 0:
            break
        mod, a = a, mod
    return total


def packet(x, width, s, v):
    lo, hi = ceildiv(s, 100), 99*s//100
    def line(y, strict):
        a, b = y.as_integer_ratio()
        return floor_sum(hi-lo+1, b*s, a, a*lo-v*b-int(strict))
    return line(x+width, True)-line(x, False)


def hits(x, width, s):
    """All middle hits by direct strict inequalities."""
    tab = defaultdict(list)
    a, b = x.as_integer_ratio()
    c, d = (x+width).as_integer_ratio()
    for h in range(ceildiv(s, 100), 99*s//100+1):
        p = a*h//b+1
        if p % 3 and p*d < h*c:
            tab[p % s].append((h, p))
    return tab


def small_models():
    counts = Counter()
    for k in (3, 4, 5, 6):
        s = 3**k
        units = [r for r in range(s) if r % 3]
        lists = [directions(k, m) for m in range(1, 6)]
        lists += [[1,1,1,1], [1,2], [1,2,4,8,16]]
        main = [sum(all(s <= 100*(r*v % s) <= 99*s for v in vs)
                    for r in units) for vs in lists]
        for mult in (5, 8):
            width = F(1, mult*s)
            models = {F(s*b, d)-width*z
                      for d in range(2, min(2*s, 49))
                      for b in (1, 2, 5) for z in (F(1,2), F(1,4))}
            models.update(F(y)-width*z for y in (5, 6, 7)
                          for z in (0, 1, F(1,2)))
            models.update(F(j, 31) for j in range(32))
            for x in sorted(models):
                tab = hits(x, width, s)
                c = Counter({v:len(a) for v,a in tab.items()})
                y = int(x//1)+1
                prim = bool(y < x+width and y % 3)
                counts['intervals'] += 1
                counts['primitive'] += prim
                for v in set(tab) | {1, s-1}:
                    check(c[v] == packet(x, width, s, v))
                    counts['floor sums'] += 1
                signed = sum(c[r]*c[-r % s]-c[r]*(c[r]-1) for r in c)
                check(2*signed == 2*sum(c.values())-sum(
                    (c[r]-c[-r % s])**2 for r in set(c) | {-v % s for v in c}))
                check(signed == main[0] if prim else signed < 6*s*s*width)
                pairs = [r for r in c if c[-r % s]]
                if not pairs:
                    check(not prim)
                    continue
                slopes = {F(a+b, s*(h+j)) for r in pairs
                          for h,a in tab[r] for j,b in tab[-r % s]}
                check(len(slopes) == 1)
                frac = slopes.pop()
                d = frac.denominator
                check(x < s*frac < x+width)
                if not prim:
                    counts['nonprimitive paired'] += 1
                    check(d % s and d < 2*s)
                    for v in c:
                        check(abs(cen(d*v,s)) < d*s*width and (c[v]-1)*d <= s)
                for G in (1, 3, s):
                    paircount = {r:sum((h+j) % G == 0 for h,_ in tab[r]
                                      for j,_ in tab[-r % s]) for r in pairs}
                    for i, vs in enumerate(lists):
                        m = len(vs)
                        value = sum(paircount[r]*prod(c[v*r % s] for v in vs[1:])
                                    for r in pairs)
                        counts['products summed'] += 1
                        if prim:
                            check(value == main[i])
                        elif value:
                            counts['positive off-line'] += 1
                            if i < 5:
                                # (10), raised to m only if the positive part is needed.
                                z = F(value, 72**m*s) / (s*width)**m - 1
                                check(z <= 0 or z**m <= (8*s*width)**m*(s//G))
                                if m in (4,5) and G == 1:
                                    check((F(value, 3**(2*m+1)*6**(m+1)*s) /
                                           (s*width)**(m+1))**m <= s)
    print("exact model checks:", dict(counts))


M = 2*5*7*11*13*17*19*23


def synthetic_center(n, s, b, d):
    """Choose H' by CRT in the middle fifth. All interval tests are strict."""
    Q, H = 2**n, 3**n
    L2 = 2**(18*n//100)
    step = 3*s*L2
    offset = s+3*s*((H-s)*pow(3*s, -1, L2) % L2)
    low_num, den = 5*s*b*Q*Q-3*d*H, 5*d*Q
    Hp = offset + step*ceildiv(low_num-den*offset, den*step)
    check(0 < Hp != H and Hp % (3*s) == s and (Hp-H) % L2 == 0)
    gap = s*b*Q-d*Hp
    check(2*d*H <= 5*Q*gap <= 3*d*H)
    check(gcd(b,d) == 1 and s % d != 0 and d*H < Q*Q)
    # y = sb/d is nonintegral at distance >=1/d, and x in (13).
    return Hp


def times4(x, y):
    """Multiplication modulo T^4 + 2, in ascending order of degree."""
    c = [0]*7
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            c[i+j] += a*b
    return tuple(c[i]-2*c[i+4] if i < 3 else c[i] for i in range(4))


def vec4(k):
    a = (1, 1, 1, 1)
    u = (-1, 0, 1, 1)
    v = (1, 0, -1, 1)
    z = (1, 0, 0, 0)
    check(times4(u, v) == z)
    for bit in bin(k)[2:]:
        z = times4(z, z)
        if bit == '1':
            z = times4(z, a)
        for _ in range(3):
            z = min((z, times4(z, u), times4(z, v)), key=lambda x: max(map(abs, x)))
    return z[::-1]


def quartic_example():
    """Exhibit an actual false large raw moment, not merely distance data.
    Work in Z[T]/(T^4+2) to suggest a short vector. Its congruences and
    size are certified directly below, independently of the search rule.
    """
    n = 65536
    k = n//4
    Q, H, s = 2**n, 3**n, 3**k
    z = vec4(k)
    w = z[0] % s
    check(gcd(w,s) == 1 and max(map(abs,z))**4 <= 16*s**3)
    theta = z[1]*pow(w,-1,s) % s
    check(theta % 3 == 1 and pow(theta, 4, s) == s-2)
    vs = [pow(theta, i, s) for i in range(4)]
    check(all(cen(w*v,s) == c for v,c in zip(vs,z)))
    u_den = 3**(k//4)
    d = 1 << (ceildiv(128*Q**2, H*u_den)-1).bit_length()
    check(d < s//8 and d*H*u_den >= 128*Q**2 and d*H*u_den < 256*Q**2)
    b = 1+6*((d*H-s*Q+3*s*Q)//(6*s*Q))
    Hp = synthetic_center(n, s, b, d)
    check(abs(Hp-H)*32*u_den*Q < s*s*H)
    r = w*pow(d,-1,s) % s
    inv = pow(b,-1,d)
    lower = []
    residue = []
    for v in [-r]+[v*r % s for v in vs]:
        c = (d*v+s//2)//s
        h0 = c*inv % d
        lo = h0+d*ceildiv(ceildiv(s,4)-h0,d)
        hi = h0+d*((3*s//4-h0)//d)
        check(s <= 4*lo <= 4*hi <= 3*s)
        # The error is affine in h, so checking the two ends certifies
        # the open inequalities on the entire arithmetic progression.
        for h in (lo,hi):
            check((h*b-c) % d == 0)
            a = v+s*((h*b-c)//d)
            check(a % s == v % s and 0 < (a*Q-h*Hp)*Q < h*H)
        lower.append((hi-lo)//d+1)
        residue.append(h0)
    check((residue[0]+residue[1]) % d == 0)
    ph = 2*s//3
    ratio = prod(lower)//ph
    check(ratio > 1)
    print("quartic synthetic n=65536, certified T/phi >= 2^", ratio.bit_length()-1,
          " from just one seed", sep="")


def fixed_example():
    """Check 21 directions, both signs, at the stated large scale."""
    n = 262144
    s, Q, H = 3**(n//4), 2**n, 3**n
    d = s-M
    b = 1+d*((2*d*H-2*s*Q+d*s*Q)//(2*d*s*Q))
    Hp = synthetic_center(n, s, b, d)
    check(abs(Hp-H) < s*Q and 2*d*H < Q*Q)
    seen = set()
    for i in range(1,22):
        v = i*s//46
        if not v % 3:
            v += 1
        c = v-i*(M//46)
        check(1000*abs(d*v-s*c)*Q**2 < s*s*H)
        for a0, h in ((v,c), (s-v,d-c)):
            check(a0 not in seen and a0 % 3 and 0 < a0 < s)
            seen.add(a0)
            check(80*min(h,d-h) >= d and h+d > s and h-d < 1)
            check(s <= 100*h <= 99*s and (h*b-h) % d == 0)
            a = a0+s*((h*b-h)//d)
            check(0 < (a*Q-h*Hp)*Q < h*H)
            check(2*abs(d*a0-s*h) < s)
    print("synthetic n=262144, distinct signed classes with unique hits:", len(seen))


if __name__ == '__main__':
    margins()
    separation()
    small_models()
    quartic_example()
    fixed_example()
    print("all checks passed")
