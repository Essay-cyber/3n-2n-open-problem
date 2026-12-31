"""Exact checks for Waring_Anchor_Root_20261231.md. Run with Python 3.10+.

No full-size polynomial construction or exhaustive test of the conjecture.
The separate C++/GMP program checks Section 6 at m=20,000,000.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd

if not __debug__:
    raise RuntimeError("Run without -O so that the checks are enabled.")

M0 = 20_000_000
A0, A1 = F("0.58496250072115618"), F("0.58496250072115619")
K = F("0.0014")
W = F("0.0075")
KB = F("0.000002")
H = F("0.025")
HB = F("0.0418")


def log_bounds(t, count=28):
    """Rational enclosures for log((1+t)/(1-t)), 0<t<1."""
    v = 2*sum(t**(2*i+1)/(2*i+1) for i in range(count))
    return v, v+2*t**(2*count+1)/((2*count+1)*(1-t*t))


def constants():
    l2, h2 = log_bounds(F(1, 3))
    l15, h15 = log_bounds(F(1, 5))
    assert A0 < l15/h2 < h15/l2 < A1
    for a, inv in product([A0, A1], [F(0), F(1, M0)]):
        b, rho = 1-a, 1+a
        for k in [0, F("0.0109")]:
            assert H + 23*rho*k - a < -F("0.00358")
            assert H + 23*rho*k - b - k < -F("0.00358")
            assert 24 < 2**int(F("0.00358")*M0)
        assert F("0.19")*rho - F("0.302") < -F("0.0008")
        assert F("0.302")+F("0.19")*a-b < -F("0.0018")
        for s in [b, 1+KB*rho]:
            jraw = 100000*(23*s/114-inv)/a
            assert 14000 <= jraw < 35001
        assert a*(F("0.14")-inv) > F("0.081")
        assert a*F("0.35")+inv < F("0.205")
        assert (F("0.081")*(F(1, 23)-HB)
                - F(114, 23)*(a/100000+2*inv)
                - 23*rho*KB-23*inv > F("0.000032"))
        # The selected three indices for the synthetic example.
        for k in [0, KB]:
            target = F(23, 114)*(b+k)
            assert F("0.14") < (target-inv)/a-3*inv
            assert (target-inv)/a < F("0.15")
            assert F("0.081") < target-(1+3*a)*inv
            assert target < F("0.084")
        assert 1+3*a+F(23, 114) < 3
        # Section 4.4: loss below gamma/23 is strictly less than 8/m.
        assert F(114, 23)*(1+a) < 8
        # 2^m > 46m+1 holds from M0 onwards by induction.
        assert 2**32 > 46*M0+1 and M0 >= 32
        assert F("0.05")+F("0.01")*rho+6*F("0.084")+7*inv+KB < a
        assert F("0.65")*a > F("0.35")
        assert (F(23, 114)*(b*M0+40)-1)//a == 2_862_952
    for family, g in [("A", A0), ("A", A1+F(1, M0)),
                      ("B", F("0.081")), ("B", F("0.205"))]:
        if family == "A":
            L, h0, h = 2048, F("0.0249"), H
        else:
            L, h0, h = 131072, F("0.041765")*g, HB*g
            assert h < F("0.0086")
        bits = (48*L).bit_length()
        assert 24*L*h0 > 23+h0+(L-1)*g+F(bits, M0)
        assert (h-h0)*M0 > bits
    print("PASS: logarithm intervals, both counting bounds, grid and moduli")


def weight_gaps():
    # All expressions below are affine in each individual parameter.
    # Thus box corners suffice, including the products k*w and rho*k.
    corners = list(product([A0, A1], [F(0), F(1, M0)],
                           [F(0), K], [F(0), W]))
    def box(c):
        a, delta, k, w = c
        s = 1-a+k+(1+k)*w
        g = a+delta
        return s, g, lambda j: H+(23-2*j)*(1+a)*k+F(23, M0)
    for v in range(-6, 7):
        # |u| >= 8 implies a negative gap or a gap greater than 0.15.
        for u in range(-7, 8):
            if u == v == 0:
                continue
            vals = []
            for c in corners:
                s, g, B = box(c)
                assert 8*g-6*s > F("0.15")
                gap = v*s-u*g
                vals.append(gap)
                if (v, u) == (3, 2):
                    assert gap > B(0)+F("0.0033")
                if (v, u) == (-4, -3):
                    assert gap > B(4)+F("0.0008")
            if (v, u) not in [(3, 2), (-4, -3)]:
                assert max(vals) < 0 or min(vals) > F("0.15"), (v, u)
    for c in corners:
        s, g, B = box(c)
        assert B(0) < F("0.15") and 7*s-B(0) > 4*g
        for h, r in enumerate([7, 6, 5, 3, 2]):
            assert 7*s-h*g-B(0) > (r-1)*s
    # Section 4: use units D, so gamma/D >= 23.
    for j, jp in product(range(24), repeat=2):
        for group_difference in range(3):
            if group_difference == 0:
                assert j == jp or abs(j-jp) >= 1
                continue
            min_gap = 23*group_difference + jp-j
            if min_gap < 1:
                assert (group_difference, j, jp) == (1, 23, 0)
                assert 5*(j-jp)-group_difference == 114
    orders = [(114-h)//5+1 for h in range(114)]
    assert orders == [23-h//5 for h in range(114)]
    assert sum(orders) == 1379
    print("PASS: 194 nontrivial small differences, five columns, 114 columns")


def toy_polynomials():
    # Algebra only. Q and epsilon here are artificial, not Waring points.
    for a, k, u in [(1, 1, 3), (8, 2, 6), (17, 4, 8), (293, 6, 10)]:
        d = 3**k
        Q = 2**(23*u)
        eps = F(1, 2**(114*u))
        t = F(a, d)
        assert t.denominator == d
        top = [comb(23, j)*d**j*(-a)**(23-j) for j in range(24)]
        assert F(-top[22], 23*top[23]) == t
        # P=x^114(dy-a)^23-d^23. Verify all translated coefficients.
        for j in range(24):
            c = sum(top[h]*comb(h, j)*t**(h-j) for h in range(j, 24))
            assert c == (d**23 if j == 23 else 0)
        assert Q**114*sum(z*(t+eps)**j for j, z in enumerate(top)) == d**23
        # Check the sharpened first-coefficient bound is attained for
        # P_i=(dy-a)^j y^(23-j) at a=1.
        for j in range(24):
            lead = d**j*t**(23-j)
            assert lead >= F(d)**(2*j-23)
            if a == 1:
                assert lead == F(d)**(2*j-23)
    print("PASS: four algebraic examples, powers and signed cancellation")


def ceildiv(num, den):
    return -(-num//den)


def synthetic(m, k):
    # Small analogues exercise the identities, not the large-index thresholds.
    a0 = (F(23, 114)*((1-A0)*m+k)-1)//A0
    n, d = m+k, 3**k
    Hn, B = 3**n, 3**m
    V = (B >> m)+1
    Em = (V << m)-B
    Wn = (((V-1)*d) >> k)+1
    if Wn % 3 == 0:
        Wn += 1
    a = d*V-(Wn << k)
    assert 0 < a < d and gcd(a, d) == 1
    M = (2**(m//20))*(3**(m//100))
    qs = []
    for l in range(a0, a0-3, -1):
        q = (3**l >> l)+1
        M *= q*(q+1)
        qs.append(q)
    assert M << (m+k+4) <= B
    step = 2*d*M
    base = (Wn << n)-Hn
    low = (Hn >> (n+1))+1
    E = base + ceildiv(low-base, step)*step
    if E == base:
        E += step
    T = (Wn << n)-E
    assert (E << (n+1)) >= Hn and (E << (n+2)) <= 3*Hn
    assert 0 < (E << n) < T and T != Hn and (T-Hn)%step == 0
    assert (T >> n)+1 == Wn and Wn%3
    Tm = T//d
    Emp = (V << m)-Tm
    assert 0 < Emp < 2**m and Emp%2 and Emp != Em
    assert (Emp-Em)%(2*M) == 0 and d*Emp == (a << m)+E
    for q in qs:
        assert (Emp-Em)%q == (Emp-Em)%(q+1) == 0
    for l in range(1, 35*m//100+1):
        assert ceildiv(Tm, (3**(m-l)) << l) == (3**l >> l)+1
    assert F(Emp, 2**m)-F(a, d) == F(E, (2**m)*d)


if __name__ == "__main__":
    constants()
    weight_gaps()
    toy_polynomials()
    for sample in [(1024, 3), (1536, 4), (2048, 7), (3072, 8)]:
        synthetic(*sample)
    print("PASS: four scaled synthetic samples, all early ceilings and six moduli")
