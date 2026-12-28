"""Exact finite checks for Waring_SAC_Split_Phase_20261228.md.

Only the finite group, time supports and normalizations are tested.
This does not compute a synthetic cohomology object.
Run with Python 3.10+ (standard library only, including with -O).
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def constants():
    # e^(1/32) <= 32/31 < 3/2, so the fixed support is in (log 2,log 4).
    check(F(32, 31) < F(4, 3) < F(3, 2), "support")
    # e < 3 by the series and a geometric majorant after order 4.
    check(sum(F(1, factorial(i)) for i in range(5))
          + F(1, factorial(5)) * F(6, 5) < 3, "log 3")
    check(F(3, 4)**8 < F(1, 9), "first split")
    check(F(1, 2) - F(1, 16) > F(1, 4) > F(1, 16), "threshold")


@lru_cache(None)
def characters(n):
    # Every odd class is (-1)^e 5^j. We only need exact sums over odd
    # frequency indices on the cyclic factor of size m.
    q = 1 << n
    m = q // 4
    index = {}
    value = 1
    for j in range(m):
        for e, g in enumerate((value, q - value)):
            check(g not in index, "duplicate color")
            index[g] = e, j
        value = 5 * value % q
    check(len(index) == q // 2 and value == 1, "unit group")
    check(index[1 + q // 2] == (0, m // 2), "top involution")
    return index


def top_sum(n, r, points, parity):
    """Sum of the parity-restricted Fourier contributions to T(r).
    Sum_{k odd mod m} zeta^(k*t) is m/2, -m/2, or zero.
    Each primitive character contributes twice, with Haar weight 1/(2m).
    """
    index = characters(n)
    m = 1 << (n - 2)
    e, j = index[r]
    ans = 0
    for g in points:
        a, i = index[g]
        sign = -1 if parity and a != e else 1
        ans += sign * {0: 1, m // 2: -1}.get((j - i) % m, 0)
    return F(ans, 2)


def run():
    constants()
    fourier = thresholds = atoms = comparisons = 0
    signs = set()
    for n in range(4, 15):
        q = 1 << n
        N = q // 2
        H = 3**n
        B = 1
        while 9 * B <= q:
            B *= 3
        d = H // B
        check(q < 9 * B and 3 * B <= q and H == B*d, "split")
        check(3 * H <= d*q < 9 * H, "size of d")
        check(F(1, 4*d) < F(1, d+1), "no adjacent logarithm")
        check(pow(3, N//2, q) == 1 and pow(3, N//4, q) == 1 + N, "order")
        # exp(t) is in (1,2). Check disjoint time intervals by powers of 3.
        for k in range(0, 2*n+1):
            meet = (3**k < 2*H and H < 2*3**k)
            check(meet == (k == n), "time atom")
            atoms += 1
        if n >= 8:
            check(all((z % q)*q > H for z in (B, -B, B+N, -B+N)), "four points")
        # Besides the original window use short artificial ones, so all
        # three signs can be checked without postulating a Waring failure.
        windows = {tuple(range(1, (H-1)//q + 1, 2)), (1,), (1, 3)}
        for points in windows:
            table = set(points)
            def f(g):
                return int(g % q in table)
            def T(g):
                return f(g) - f(g+N)
            for y in range(1, q, 2):
                check(T(y+N) == -T(y), "orientation")
                check((T(y) > 0) == bool(f(y)), "signed hit")
                signs.add(T(y))
                if n <= 11:
                    even, odd = [top_sum(n, y, points, e) for e in (0, 1)]
                    check(even + odd == T(y) and even - odd == T(-y), "parity")
                    check(top_sum(n, 3*y % q, points, 0)
                          + top_sum(n, 3*y % q, points, 1) == T(3*y), "shift")
                    fourier += 1
                # Endpoints of the error interval suffice, by affinity.
                for error in (-F(1, 16), F(1, 16)):
                    check((T(3*y)*F(1, 2)+error > F(1, 4)) == bool(f(3*y)), "threshold")
                    thresholds += 1
                # In units of log(3), using integral_0^log(2) exp(t)dt = 1.
                mass = F(sum((z - y*H) % q == 0 for z in points), N)
                local = F(1, 2)*mass
                check(2*N*local == f(y*H), "local length")
                check(2*N*local - f((y+N)*H) == T(y*H), "two lifts")
                comparisons += 1
    check(signs == {-1, 0, 1}, "missing sign")
    print("Fourier/parity tests:", fourier, "threshold endpoints:", thresholds)
    print("time atoms:", atoms, "local mass tests:", comparisons)
    print("OK (finite checks only)")


if __name__ == "__main__":
    run()
