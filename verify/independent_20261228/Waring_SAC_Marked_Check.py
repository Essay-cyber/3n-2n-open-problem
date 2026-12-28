"""Finite marked tests for the Waring floor identity. Standard library only.

Run with Python 3.10+. No floating point or assertions disabled by -O.
The checks exercise the finite reductions, not an unbounded verification.
"""
from fractions import Fraction as F
from math import gcd, lcm
from itertools import product
from random import Random


def check(ok, message="identity failed"):
    if not ok:
        raise ArithmeticError(message)


def floorlog(a, b):
    """Floor of log_b(a) for a >= 1, integer b >= 2."""
    check(a >= 1 and b >= 2)
    hi, lo = 1, 0
    while b ** hi <= a:
        hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if b ** m <= a:
            lo = m
        else:
            hi = m
    return lo


def ceillog(a, b):
    v = floorlog(a, b)
    return v + int(b ** v < a)


def params(n):
    q = 1 << n
    x = F(3 ** n, q)
    return q, x, floorlog(x, 3), ceillog(q / x, 3)


def short_rows(n, k):
    """Exact roots by k-th power comparisons, rows are (s,j)."""
    q, x, J, _ = params(n)
    check(k >= 1 and 2 ** k <= q / x)
    rows = []
    for i in range(1, k+1):
        j = J - floorlog((q/x) ** (k-i), 3 ** k)
        s = ceillog(F(q, 3 ** J) ** k / (q/x) ** (i-1), 2 ** k)
        rows.append((s, j))
    return rows


def band(n, d=None):
    q, x, J, L = params(n)
    if d is None:
        d = (L+2)//2
    check(1 <= d <= L)
    return [(ceillog(x * 3 ** d / 3 ** j, 2), j)
            for j in range(J-L, J+1)]


def modulus(row):
    s, j = row
    return (1 << s) * 3 ** j


def hit(u, x, M):
    """Signed row score; u may have either sign."""
    check(u % 2 and M % 2 == 0 and M > 2*x)
    return int(0 < u % M < x) - int(0 < (u + M//2) % M < x)


def via_interval(n, y, row):
    q, x, _, _ = params(n)
    s, j = row
    low, high = (q*y-x)/3**j, F(q*y, 3**j)
    r = pow(3, n-j, 1 << s)
    candidate = int(low // 1) + 1
    def exists(b):
        return int(candidate + (b-candidate) % (1 << s) < high)
    return exists(r) - exists(r+(1 << (s-1)))


def char_table(s):
    """Coordinates of all units as (-1)^e * 5^a mod 2^s."""
    m = 1 << s
    order = m // 4
    out = {}
    for a in range(order):
        for e in range(2):
            out[((-1)**e * pow(5, a, m)) % m] = (e, a)
    check(len(out) == m//2)
    return out


def primitive_spectrum(s, target, points, tbl):
    """Compute the character sum in the cyclotomic ring, no floats."""
    m, order = 1 << s, 1 << (s-2)
    points = [z % m for z in points if z % 2]
    if s == 2:  # the unique primitive character mod 4
        return sum(1 if z == target % 4 else -1 for z in points)
    e0, a0 = tbl[target % m]
    half = order // 2
    co = [0] * half
    for t, w in product(range(2), range(1, order, 2)):
        for z in points:
            e, a = tbl[z]
            b = ((a-a0)*w) % order
            co[b % half] += (-1) ** (t*(e-e0) + b//half)
    check(not any(co[1:]) and co[0] % order == 0)
    return co[0]//order


def check_spectrum():
    count = 0
    for s in range(2, 9):
        tbl, m = char_table(s), 1 << s
        for start in (-3, 0, 1, 7, m-3):
            for length in sorted({0, 1, m//4, m//2-1}):
                points = range(start, start + length)
                scores = []
                for u in tbl:
                    v = primitive_spectrum(s, u, points, tbl)
                    exact = sum(int(z % m == u) - int(z % m == (u+m//2)%m)
                                for z in points if z % 2)
                    check(v == exact)
                    scores.append(v)
                    count += 1
                check(sum(scores) == 0)
                check(sum(z*z for z in scores) == 2*sum(z % 2 for z in points))
    return count


def margins():
    """Check the inequalities behind both families and the near-sharp example."""
    count = tight = 0
    for n in list(range(32, 145)) + [255, 256, 511, 1000, 2026]:
        q, x, J, L = params(n)
        for k in (1, 2, 3, 5, 8, 12):
            rows = short_rows(n, k)
            mods = list(map(modulus, rows))
            check(all(2 <= s <= n and 0 <= j <= J for s, j in rows))
            check(all(x**k*(q/x) <= M**k < (6*x)**k*(q/x) for M in mods))
            check(all(gcd(a, b) > x for a, b in zip(mods, mods[1:])))
            check(lcm(*mods) >= q)
            check(rows[0][0] == ceillog(F(q, 3**J), 2))
            count += 1
        for d in sorted({1, 2, (L+2)//2, L-2, L}):
            rows = band(n, d)
            mods = list(map(modulus, rows))
            check(all(2 <= s <= n and 0 <= j <= J for s, j in rows))
            check(all(x*3**d <= M < 2*x*3**d for M in mods))
            check(lcm(mods[0], mods[L-d]) >= q)
            for i in range(L+1-d):
                check(gcd(mods[i], mods[i+d]) > x)
            if d <= L-2:
                bad = 1 + lcm(*mods[:L-d-1])
                check(x < bad < q)
                misses = sum(hit(bad, x, M) != 1 for M in mods)
                check(d <= misses <= d+2)
                tight += 1
            count += 1
    return count, tight


def exhaustive_marks():
    # All admissible signed marks at small scales, not only the genuine powers.
    count = positive = single_wrong = 0
    for n in range(10, 16):
        q, x, J, L = params(n)
        ks = (1, 2, 3)
        short = [list(map(modulus, short_rows(n, k))) for k in ks]
        spectra = [(d, list(map(modulus, band(n, d)))) for d in range(1, L+1)]
        for u in range(-3*q//4+1, 3*q//4, 2):
            true = 0 < u < x
            for mods in short:
                ok = [hit(u, x, M) == 1 for M in mods]
                check(all(ok) == true)
                single_wrong += int(not true and any(ok))
            for d, mods in spectra:
                v = [hit(u, x, M) for M in mods]
                check(all(z == 1 for z in v) == true)
                if not true:
                    check(sum(z != 1 for z in v) >= d)
                    check(sum(v) <= len(v)-d)
            positive += int(true)
            count += 1
    return count, positive, single_wrong


def signed_lifts():
    """Direct comparison with local interval counts, including artificial hits."""
    rng = Random(387)
    count = 0
    for n in range(32, 98):
        q, x, J, L = params(n)
        nearest = int((x + F(1,2)) // 1)
        delta = q*nearest - 3**n
        literal = (3**n-1)//(q-1) != int(x)
        check((0 < delta < x) == literal)
        for family in (short_rows(n, 2), band(n)):
            for s, j in family:
                M = modulus((s, j))
                for y in (nearest, nearest-3**J, rng.randrange(-q, q)):
                    u = q*y-3**n
                    check(via_interval(n, y, (s, j)) == hit(u, x, M))
                    count += 1
    return count


def gluing_example():
    # Two distinct positive answers are possible without sufficient overlap.
    x, u = 12, 33
    a, b = 32, 28
    check(hit(u, x, a) == hit(u, x, b) == 1 and u % a != u % b)
    check(gcd(a, b) < x)
    # Moduli with factors 2 and 3 only.
    x, u, a, b = 12, 37, 32, 36
    check(hit(u, x, a) == hit(u, x, b) == 1 and u % a != u % b)
    check(gcd(a, b) < x)


def past_bits():
    """Test the past-table locking lemma on rational perturbations.
    No claim that actual failures occur in this range. Compare both bounds
    on each side of the proof separately, where their hypotheses hold.
    """
    count = 0
    for n in range(10, 48):
        q, x, J, _ = params(n)
        for a in (1, int(x)//2, int(x)):
            for r in range(1, n):
                m = n-r
                for b in sorted({0, min(n//25, m-1)}):
                    if 3**r > x:
                        z = F((1 << b)*3**m, 2**m)
                        for sig in (-1, 1):
                            z1 = z + sig*F((1 << b)*a, 3**r*2**m)
                            check(z//1 == z1//1)
                            count += 1
                    else:
                        center = F(2**(b+r) * (int(x)+1), 3**r)
                        z1 = center - F(2**(b+r)*a, q*3**r)
                        check(2**(b+r)*x < q)
                        check(-((-z1)//1) == -((-center)//1))
                        count += 1
        for t in range(n//4+1):
            for b in sorted({0, t, (41*n-59*t)//100}):
                center = F(3**t*2**b*(int(x)+1), 2**t)
                z1 = center - F(3**t*2**b*int(x), q*2**t)
                check(-((-z1)//1) == -((-center)//1))
                count += 1
    return count


def log_bounds(x, terms=24):
    """Positive artanh series bounds, 1 <= x <= 3."""
    z = (F(x)-1)/(F(x)+1)
    check(0 <= z <= F(1, 2))
    lo = 2 * sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    return lo, lo + 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))


def shifts():
    a, b = log_bounds(2)
    c, d = log_bounds(3)
    e, _ = log_bounds(F("1.16140030"))
    f, g = log_bounds(F(3, 2))
    N = 2**31
    check(a/d > F(".63092") and c > F("1.0986"))
    check(e - d/8 - F(".0115") > F(".00079"))
    check(1600*(31*b)**2/N < F(".00035"))
    check(F(".00009")*N > 5*31*b+d+b)
    check(g-F(".0115")+b/N < F(".394"))
    check(d-2*a+F(".71")*g-F(".0115") < -F(".0113"))
    check(F(".38")-a+F(".77")*g < -F(".00093"))
    for exponent, count, stop in [(".394",2,".43"), (".394",8,".71"), (".38",13,".77")]:
        t = F(".26184")
        for _ in range(count-1):
            t = F(".63092")*(1+t) - F(exponent)/F("1.0986")
        check(t > F(stop))
    # Check jump locations and the orientation of the half-open cells.
    checked = 0
    for n in range(5, 24):
        q, x, _, _ = params(n)
        C = q*(int(x)+1)
        for t in range(1, (77*n)//100+1):
            step = F(q*2**t, 3**t)
            lower, upper = (C-x)//step, C//step
            for z in range(lower+1, upper+1):
                a0 = C - z*step
                if 0 < a0 < x:
                    check(3**t*x > q)
                    check((C-a0)/step == z)
                    eps = min(a0, x-a0, step)/2
                    check(-((-(C-a0-eps))//step) == z)
                    check(-((-(C-a0+eps))//step) == z+1)
                    checked += 1
    return checked


def exact_constants():
    # No log routines are needed for the rational slope margins.
    check(3**63 < 2**100)  # log_3(3/2) < 0.37
    check(3**100 < 2**159)  # log_2(3/2) < 0.59
    check(3**5 < 2**8)  # for t <= n/4
    check(3**10 > 2**15)  # log_3(3/2) > 1/3
    check(3**57 > 2**90)  # log_3(3/2) > 11/30, so J-L >= 2 for n>=32


if __name__ == "__main__":
    exact_constants()
    gluing_example()
    print("shift boundaries:", shifts())
    print("primitive character scores:", check_spectrum())
    print("parameter families and near-sharp examples:", margins())
    print("signed marks, hits and partial false positives:", exhaustive_marks())
    print("local interval comparisons:", signed_lifts())
    print("past/future precision checks:", past_bits())
    print("PASS")
