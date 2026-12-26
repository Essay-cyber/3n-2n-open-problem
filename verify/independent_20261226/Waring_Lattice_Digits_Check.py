"""Self-checks for Waring_Lattice_and_Digits_20261226.md.

Run with Python 3, SymPy and assertions enabled. The orbit examples are
synthetic. No interval of Waring's floor problem is certified by this file.
"""
if not __debug__:
    raise RuntimeError('Enable Python assertions to run this check.')
from fractions import Fraction as F
from math import comb, prod
from random import Random
from itertools import product
import sympy as sp

random = Random(163)


def vq(z, q):
    assert z != 0
    t = 0
    while z % q == 0:
        z //= q
        t += 1
    return t

def mul(p, q):
    y = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            y[i + j] += a * b
    return y

def power(p, m):
    out = [1]
    for i in range(m):
        out = mul(out, p)
    return out

def add(p, q):
    return [a + b for a, b in zip(p, q)]

def times(p, k):
    return [i * k for i in p]

def evalform(p, a, b):
    return sum((x * a ** (len(p) - 1 - j) * b ** j for j, x in enumerate(p)))



# Local congruences with unequal multiplicities at two primes.
def make_form(d):
    ms = [random.randrange(d + 1) for _ in (2, 3)]
    coeffs = [random.choice([-3, -2, -1, 1, 2, 3]) * prod((q ** max(0, m - j) for q, m in zip((2, 3), ms))) for j in range(d + 1)]
    return (coeffs, ms)


count = 0
for _ in range(140):
    d, e = (random.randint(1, 5), random.randint(1, 5))
    a, m = make_form(d)
    b, t = make_form(e)
    S = [[0] * i + a + [0] * (e - 1 - i) for i in range(e)] + [[0] * i + b + [0] * (d - 1 - i) for i in range(d)]
    det = int(sp.Matrix(S).det())
    if not det:
        continue
    count += 1
    for i, q in enumerate([2, 3]):
        assert vq(det, q) >= m[i] * t[i]
    assert abs(det) <= sum(map(abs, a)) ** e * sum(map(abs, b)) ** d
print('Nonzero resultants:', count)


# Inequality (4). The inverse basis bounds the coordinates of any shorter vector.
test = 0
for a, b, r, s in [(1, 1, 1, -1), (2, 1, -1, 3), (1, 0, 0, 1), (3, -2, 1, 4), (-3, 3, 1, 4)]:
    lam = max(abs(a), abs(b))
    D = abs(a * s - b * r)
    h = F(D, lam)
    assert h >= lam
    assert (lam - 1) * max(abs(a) + abs(b), abs(r) + abs(s)) <= 5 * D
    assert min((max(abs(a * i + r * j), abs(b * i + s * j)) for i, j in product(range(-5, 6), repeat=2) if (i, j) != (0, 0))) >= lam
    for d in range(1, 9):
        for k in range(d + 1):
            g = [0] * (d + 1)
            for j in range(k + 1):
                p = mul(power([a, b], d - j), power([r, s], j))
                g = add(g, times(p, random.choice([1, -1, 2, -2])))
            assert sum(map(abs, g)) * comb(d, k) >= lam ** (d - k) * h ** k
            if d == k:
                assert abs(evalform(g, -b, a)) >= D ** d
            test += 1
print('Homogeneous forms:', test)

def fl(x):
    return x.numerator // x.denominator

def ce(x):
    return -fl(-x)

def ord2(a):
    return (a & -a).bit_length() - 1

def log2int(x):
    return fl(x).bit_length() - 1


# Joint binary census (11) on the perturbed orbits in Section 7.
cases = 0
for n in [49, 112, 311, 1217, 4093]:
    x = F(3, 2) ** n
    b = 0
    while 2 * 3 ** (b + 1) <= x:
        b += 1
    U = fl(x) + 2
    U += (1 - U) % 6
    B = 2 ** n * U % 3 ** b
    if B % 2 == 0:
        B += 3 ** b
    z = U - F(B, 2 ** n)
    assert 0 < z - x < 7 and 0 < ce(z) - z < F(3, 4) ** n
    r = log2int(1 / (ce(z) - z))
    for h in [1, b // 2, b]:
        f = z * F(2, 3) ** h
        assert f.denominator == 2 ** (n - h)
        if h <= r:
            assert fl(2 ** (r - h) * f) == fl(F(2 ** r * U, 3 ** h))
        if 4 ** h * F(3, 4) ** n <= 1:
            assert ce(f) - f >= F(3, 4) ** (n - h)
    for H in range(1, 8):
        w = 3 ** H
        for t in [1, 3, w.bit_length() - 1, w.bit_length(), w.bit_length() + 1]:
            if H + 2 * 3 ** (H - 1) + t - 1 > r:
                continue
            W = []
            for h in range(1, H + 1):
                f = z * F(2, 3) ** h
                for j in range(2 * 3 ** (h - 1)):
                    W.append(fl(2 ** (j + t) * f) % 2 ** t)
            assert sorted(W) == [2 ** t * i // w for i in range(1, w)]
            cases += 1
print('Joint binary censuses:', cases)


# Congruences and directed remainders (9) on artificial rational orbits.
words = 0
for sample in range(100):
    z = F(random.randrange(1, 2 ** 35), 2 ** 13)
    Z = {i: z * F(3, 2) ** i for i in range(-6, 35)}
    Y = {i: ce(f) for i, f in Z.items()}
    if Y[0] % 3 == 0:
        continue
    C = {i: 3 * Y[i] - 2 * Y[i + 1] for i in range(-6, 34)}
    for p in range(1, 23):
        for u in range(1, 5):
            for v in range(6):
                if any((C[i] != C[i + p] for i in range(-u, v))):
                    continue
                B = 3 ** p - 2 ** p
                E = 2 ** p * F(2, 3) ** v
                M = 3 ** u * 2 ** (p + v)
                r = B * Y[0] % M
                K = 3 ** p * Y[0] - 2 ** p * Y[p]
                eps = Y[0] - Z[0]
                assert r == K % M and r > 0 and (abs(K - B * eps) < E) and (abs(K) >= 2 ** min(p, ord2(Y[0])))
                if r + E <= M:
                    assert eps > (r - E) / B
                words += 1
print('Carry matches:', words)
