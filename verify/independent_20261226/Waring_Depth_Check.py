"""Exact checks for Waring_Depth_20261226.md. Python 3.9+, no dependencies.

Run with python Waring_Depth_Check.py. This is a certificate of the numerical
inequalities in Sections 5-9, not a proof checker for the geometric arguments.
No Waring indices are searched. Checks also run with python -O.
"""
from fractions import Fraction as F
from math import comb, factorial, prod, gcd

N0 = 3_200_000_000
BETA = F(".630929")  # lower bound
LN2_UPPER = F(".694")
LN3_LOWER = F("1.098")
DATA = [
    (7, ".95", "0", ".369071", "2.52", "2.8631", 31, 40, "1.2118", 18,
     [".0324", ".0647", ".097", ".1293", ".1901", ".2951", ".418"]),
    (6, "1", ".01", ".428", "1.62", "1.8337", 17, 30, "1.191", 17,
     [".0591", ".118", ".1769", ".2358", ".2947", ".350"]),
    (8, "1", "0", ".494", "2.04", "2.2388", 75, 29, "1.1369", 34,
     [".0134", ".0268", ".0402", ".0767", ".1668", ".2941", ".4398", ".587"]),
]


def check(cond, name):
    if not cond:
        raise ArithmeticError(name)


def log_bounds(r, terms=32):
    """Enclose log r by the series for 2 atanh((r-1)/(r+1))."""
    z = (F(r) - 1) / (F(r) + 1)
    check(0 < z < 1, "log input")
    lower = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(terms))
    tail = 2 * z**(2*terms+1) / ((2*terms+1)*(1-z*z))
    return lower, lower + tail


def elementary():
    low2, high2 = log_bounds(2)
    low3, high3 = log_bounds(3)
    check(low2 / high3 > BETA, "beta")
    check(high2 < LN2_UPPER and low3 > LN3_LOWER, "natural logs")
    check(1 - low2 / high3 < F(".369071"), "alpha")
    check(F("1.01")**100 < 3, "multiplier")
    check(F("1.6")**250 < 3**107, "0.80")
    check(F("1.72")**500 < 3**247, "0.86")
    check(F(".86")**5 < F(1, 2), "nearest integer")
    check(F(".7") > F(".51"), "larger sieve")
    check(LN2_UPPER / 100 < F(".03")*LN3_LOWER, "subset count")
    check(1-BETA + F(".2") < BETA, "affine slopes")
    check(F(4,9)*F(1,2) * 6 / ((1-F(1,4))*(1-F(1,9))) == 2,
          "density with pi squared removed")


def volume(p, z):
    return sum((-1)**i * comb(p, i) * max(z-i, F(0))**p
               for i in range(p+1)) / factorial(p)


def certify(row):
    p, gamma, ell, xi, b, r, G, C, gap, w, cuts = row
    gamma, ell, xi, b, r, gap = map(F, (gamma, ell, xi, b, r, gap))
    cuts = [F(0)] + list(map(F, cuts))
    check(len(cuts) == p + 1 and all(x < y for x, y in zip(cuts, cuts[1:])),
          "nested levels")
    check(0 < xi < BETA and xi < gamma <= 1 and ell >= 0, "direction bounds")
    check(cuts[-1] < b < r < p and C > 4 and 1 < gap < G, "parameters")
    check((gamma + BETA - xi - (1+ell)*gap)*N0 > 2, "determinant")
    check(gap**w > G, "spacing")
    D = F(G, G-1)
    Vb, Vr = volume(p, b), volume(p, r)
    check(Vr > 2*Vb, "volume")
    cost = LN2_UPPER*D*Vb/(Vr-2*Vb)
    check(cost < C - 4, "pigeonhole")
    check(D < 2 and (LN2_UPPER+log_bounds(3)[1])*D < 6, "norm slack")
    margin = gamma*(p-r)+(BETA-xi)*(b-cuts[-1])-(1+ell)*(p-b)
    check(margin > F(".00015"), "vanishing margin")
    check(margin*N0*LN3_LOWER > C+2, "vanishing threshold")
    geom, height = [], []
    for s in range(1, p+1):
        Bs = prod(cuts[s]-cuts[i] for i in range(s))
        if s < p:
            geom.append(Bs*G**s/factorial(s))
            check(geom[-1] > 1, ("projection", p, s))
        for c in range(1, s+1):
            check(c*G**(s-c) >= s, ("constant coordinates", p, s, c))
        lower = Bs*s*factorial(p-s+1)*(gamma-xi)*N0*LN3_LOWER
        upper = factorial(p)*(p*p*D+s*C)
        height.append(lower/upper)
        check(height[-1] > 1, ("height", p, s))
    print(f"p={p}  directions={(p-1)*w}  cost={float(cost):.7f}"
          f"  margin={float(margin):.9f}  g^w={float(gap**w):.5f}")
    print(f"  minimum projection ratio={float(min(geom)):.8f}"
          f"  minimum height ratio={float(min(height)):.8f}")
    return (p-1)*w


def valuation(a, p):
    check(a != 0, "zero valuation")
    t = 0
    while a % p == 0:
        a //= p
        t += 1
    return t


def multiplier_window():
    # For t=(m-n)/n in [-4/25, 2/25]. All power comparisons are exact.
    a, q, t, ratio = F("1.01"), F(".80"), F(3, 4), F(3, 2)
    check(2**4 >= 3**2, "two directions of the denominator")
    check(16*a**27*t**25 < t, "D k e")
    check(3**4*q**21 < t and 2**2*q**27 < t, "D q^m")
    check(t**3 < F(1, 2) and N0 >= 75, "uniform half gap")
    check((a/q)**27 * ratio**2 * t**25 < 1, "k e / q^m")
    check(a**21 < 3**4 and a**27 < 2**2, "endpoint offsets")
    check(F(2, 3)**3 + ratio*F(1, 2)**3 < 1, "disjoint X intervals")
    low, high = log_bounds(a)
    l3a, u3a = log_bounds(3*a)
    l2a, u2a = log_bounds(2/a)
    for lower, upper, approx in [(low/u3a, high/l3a, F(".00897589")),
                                 (low/u2a, high/l2a, F(".01456437"))]:
        check(approx-F(".000000005") < lower <= upper < approx+F(".000000005"),
              "rounded offset")
    # Scaled synthetic examples. They do not assume an actual counterexample.
    n = 100
    for h in (0, 2, 7):
        Y = 5 * 2**h
        delta = t**n / 2
        for m in range(84, 109):
            R = Y * ratio**(m-n)
            e = delta * ratio**(m-n)
            D = 3**(n-m) if m <= n else 2**max(m-n-h, 0)
            check(R.denominator == D, "reduced denominator")
            for k in range(1, int(a**m)+1):
                z = k*(R-e)
                check((abs(z-round(z)) <= q**m) == (k % D == 0), "hit pattern")


def identity_tests():
    # Toy examples of the least scaling integer, independent of the target n.
    for u, v in [(81, -1), (27, 5), (45, -13), (256, 9), (5, 3)]:
        check(gcd(u, v) == 1, "primitive pair")
        a, h = valuation(u, 3), valuation(u+v, 2)
        for n in range(1, 9):
            d = 3**max(n-a, 0) * 2**max(n-h, 0)
            exact = (3**n // gcd(3**n, u)) * (2**n // gcd(2**n, u+v))
            check(d == exact and d*u % (3**n) == 0 and d*(u+v) % (2**n) == 0,
                  "minimal scaling")
    # A nontrivial basis of the congruence lattice, with det +/- 3^j.
    Q, mod = 2**12, 3**5
    e1, e2 = (1, Q % mod), (0, mod)
    e2 = tuple(y-4*x for x, y in zip(e1, e2))
    e1 = tuple(x+3*y for x, y in zip(e1, e2))
    check(abs(e1[0]*e2[1]-e1[1]*e2[0]) == mod, "determinant")
    seen = set()
    for k in range(30):
        for l in range(30):
            T, B = (k*x+l*y for x, y in zip(e1, e2))
            L, remainder = divmod(Q*T-B, mod)
            check(remainder == 0, "lattice congruence")
            seen.add((T % 30, L % 30))
            check((T % 5 == B % 5 == 0) == (k % 5 == l % 5 == 0), "coprimality")
    check(len(seen) == 900, "uniform small moduli")


if __name__ == "__main__":
    elementary()
    check([certify(row) for row in DATA] == [108, 85, 238], "counts")
    identity_tests()
    multiplier_window()
    print("All exact inequalities and identity tests passed.")

