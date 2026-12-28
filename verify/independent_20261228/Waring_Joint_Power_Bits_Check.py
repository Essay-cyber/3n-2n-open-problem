"""Exact, finite checks for Waring_Joint_Power_Bits_20261228.md.

Run with Python 3.10+ (standard library only). Tests include both empty
readouts and occupied readouts. They do not make the Subspace Theorem effective.
"""
from fractions import Fraction as F
from itertools import product


def check(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def log_interval(t, terms=24):
    z = (t-1)/(t+1)
    check(0 < z < 1, "log series")
    lower = sum(2*z**k/k for k in range(1, 2*terms, 2))
    return lower, lower + 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))


def constants():
    a, b = log_interval(F(3, 2))
    c, d = log_interval(F(2))
    mu0, mu1 = a/d, b/c
    check(F("0.58496250072115") < mu0 < mu1 < F("0.58496250072116"), "mu")
    eta0, eta1 = (F(9, 5)*m-F(21, 20) for m in (mu0, mu1))
    check(F("0.002932501298") < eta0 < eta1 < F("0.002933"), "eta")
    check((F(2, 625)-eta1)*32000 >= 8, "explicit length")
    check(eta0*32000-3*mu1-1 > 80, "width lower bound")
    x, Q = F(3, 2)**20, 2**20
    z = 4*x/Q
    check(3*(x+1)*(z+z*z)+z**3+1 < 3*x/2, "extended prefix bound")
    check((1-F(4, Q))**2-1/(3*F(9, 8)**20) > F(1, 2), "spacing")
    check(192*F(27, 32)**40+64*F(27, 64)**40 < 1, "small gate error")


def icbrt(t):
    """Floor of the real cube root, including for negative arguments."""
    if t < 0:
        x = icbrt(-t)
        return -x-int(x**3 != -t)
    if t < 2:
        return t
    x = 1 << ((t.bit_length()+2)//3)
    while True:
        y = (2*x+t//(x*x))//3
        if y >= x:
            check(x**3 <= t < (x+1)**3, "cube root")
            return x
        x = y


class Row:
    def __init__(self, n):
        self.n = n
        self.Q = Q = 1 << n
        self.H = H = 3**n
        self.Y = Y = (H+Q-1)//Q
        self.A = Q*Y-H
        T = (n+9)//10
        j = n-T
        lo, hi = 0, j
        while lo < hi:
            mid = (lo+hi)//2
            if 3**(j+mid) >= 1 << (2*j):
                hi = mid
            else:
                lo = mid+1
        check(3**(j+lo-1) < (1 << (2*j)) <= 3**(j+lo), "log3 ceiling")
        self.D = D = 3**(T+lo) << (n//20)
        self.first = self.A % D or D
        self.R = ((2*H*H) >> (3*n)).bit_length()-1
        self.k = ((3*H-1)//(2*Q)).bit_length()
        self.ceilM = ((H-1)//(Q*D)).bit_length()  # clipped below at zero
        self.cut = 1 << (self.R+2)

    def candidates(self, scale):
        return range(self.first, (scale*self.H-1)//self.Q+1, self.D)

    def record(self, a):
        n, H, Q, Y = self.n, self.H, self.Q, self.Y
        X = Q*Y-a
        square = Y*Y - ((X*X + (1 << (2*n))-1) >> (2*n))
        cube = Y**3 - ((X**3 + (1 << (3*n))-1) >> (3*n))
        check(square == (2*H*a + a*(2*self.A-a)) >> (2*n), "square")
        err3 = 3*H*a*(2*self.A-a)+a*(3*self.A**2-3*self.A*a+a*a)
        check(cube == (3*H*H*a+err3) >> (3*n), "cube")
        if a*Q < 4*H:
            check(-3*H < 2*Q*cube-3*H*square < 6*H, "prefix")
            if self.A*Q < 4*H:
                check(abs(err3)*Q**3 <= (96*Q+64)*H**3, "gate")
        if a*Q < H:
            check(square < self.cut, "short gate")
        return square, cube


class Reader:
    def __init__(self, row, u, v):
        self.row, self.u, self.v = row, u, v
        self.p = p = row.R+2-u
        self.b = b = p+row.k+1-v
        check(p >= 2 and u >= 1 and v >= 4 and b >= 0, "width")
        check((row.D*row.Q << (u+v)) >= 32*row.H, "budget")
        check((2 << b)*row.Q**3 <= 3*row.H**2*row.D, "bound on L")

    def encode(self, record):
        s, c = record
        check(0 <= s < self.row.cut, "missing prefix")
        return s >> self.p, (c >> self.b) % (1 << self.v)

    def decode(self, code, scale):
        row = self.row
        I, J = code
        Y, Q, H, D = row.Y, row.Q, row.H, row.D
        den = (2*Q) << self.b
        zmin = 3*H*((I << self.p)-1)//den
        Z = zmin+(J-zmin) % (1 << self.v)
        if Z*den >= 3*H*(((I+1) << self.p)+2):
            return None
        upper = (Y**3-(Z << self.b)) << (3*row.n)
        lower = upper-(1 << (self.b+3*row.n))
        left = max(1, Q*Y-icbrt(upper))
        right = min((scale*H-1)//Q, Q*Y-icbrt(lower)-1)
        a = left+(row.first-left) % D
        if a > right:
            return None
        check(a+D > right, "two lifts")
        pair = row.record(a)
        if pair[0] >= row.cut or self.encode(pair) != code:
            return None
        return a


def allocation():
    cases = 0
    # Twice the depths, so half-integers and ties are represented exactly.
    for s in range(1, 5):
        for blocks in product([(1, 0), (1, 3), (2, 4), (2, 7), (3, 9), (1, 13)], repeat=s):
            w, P = zip(*blocks)
            subsets = [[i for i in range(s) if (mask >> i) & 1] for mask in range(1 << s)]
            H2 = min(max((P[i] for i in S), default=0)+2*(sum(w)-sum(w[i] for i in S))
                     for S in subsets)
            check(H2 == min([2*sum(w)]+[p+2*sum(w[i] for i in range(s) if P[i]>p)
                                         for p in P]), "capacity")
            for V in range(H2//2+1):
                rest, take = V, [0]*s
                for i in sorted(range(s), key=lambda i:-P[i]):
                    take[i] = min(rest, w[i])
                    rest -= take[i]
                check(rest == 0, "greedy")
                for S in subsets:
                    if any(take[i] for i in S):
                        check(max(P[i] for i in S)-2*sum(take[i] for i in S)
                              >= H2-2*V, "subset slack")
                cases += 1
    return cases


def main():
    constants()
    for i in range(-1024, 1025):
        for t in (i**3-1, i**3, i**3+1):
            z = icbrt(t)
            check(z**3 <= t < (z+1)**3, "signed root")
    print("allocations:", allocation())
    total = matched = 0
    for n in (20, 21, 25, 31, 40, 48, 60, 80, 120, 230, 400, 640, 800, 1000):
        r = Row(n)
        for u in sorted({1, min(4, r.R)}):
            v = max(4, r.ceilM+5-u)
            reader = Reader(r, u, v)
            for scale in (1, 4):
                truth = {}
                for a in r.candidates(scale):
                    pair = r.record(a)
                    if pair[0] < r.cut:
                        code = reader.encode(pair)
                        check(code not in truth, "explicit collision")
                        truth[code] = a
                for code in product(range(1 << u), range(1 << v)):
                    val = reader.decode(code, scale)
                    check(truth.get(code) == val, "exhaustive decoding")
                    total += 1
                    matched += (val is not None)
            real = r.record(r.A)
            hit = real[0] < r.cut and reader.decode(reader.encode(real), 1) is not None
            check(hit == (r.A*r.Q < r.H), "real data")
    print("exhaustive comparisons:", total, "occupied:", matched)
    count = 0
    print("n, candidates, aligned patterns, offset patterns")
    for n in (1250, 2000, 2500, 3000, 3750, 4200):
        r = Row(n)
        u = n//625
        p = r.R+2-u
        mask = (1 << u)-1
        groups, offset = {}, set()
        for a in r.candidates(1):
            S, C = r.record(a)
            groups.setdefault(S >> p, set()).add(C >> (p+r.k))
            offset.add(((S >> (n//25)) & mask, (C >> (n//4)) & mask))
            count += 1
        check(all(len(J) <= 3 for J in groups.values()), "three choices")
        print(n, len(r.candidates(1)), sum(map(len, groups.values())), len(offset))
    print("enumerated for aligned vs offset:", count)
    tested = 0
    for n in (32000, 32001, 32500):
        r = Row(n)
        a = r.candidates(1)
        size = (a.stop-a.start+r.D-1)//r.D
        check(size > 10, "sample")
        for bits in (2*(n//625), r.ceilM+5):
            reader = Reader(r, bits//2, bits-bits//2)
            for j in (0, 1, size//2, size-2, size-1):
                cand = a.start+j*r.D
                check(reader.decode(reader.encode(r.record(cand)), 1) == cand, "large decode")
                tested += 1
            print("large sample n, candidate count, bits:", n, size, bits)
    print("large decodings:", tested, "OK (finite checks only)")


if __name__ == "__main__":
    main()
