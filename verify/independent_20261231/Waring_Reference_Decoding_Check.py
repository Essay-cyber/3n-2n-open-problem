"""Waring reference recognition. Python 3.10+, SymPy and mpmath.
The two full decoding tests use synthetic coordinates with a certified
tiny residual. They are not tests of the Waring conjecture at large n.
"""
from fractions import Fraction as Q
from math import gcd
from functools import reduce
from collections import defaultdict
import sympy as sp
import mpmath as mp

if not __debug__:
    raise RuntimeError('Do not run with -O')


def log_bounds(t):
    a = 2*sum(t**(2*j+1)/(2*j+1) for j in range(32))
    return a, a+2*t**65/(65*(1-t*t))


def audit():
    a, b = log_bounds(Q(1, 5))
    u, v = log_bounds(Q(1, 3))
    lo, hi = a/v, b/u
    gamma = 7*lo-4-4*Q('0.0009')
    gap = 3-5*hi+3*Q('0.000875')
    assert gamma > Q('0.09113') and gap > Q('0.07781')
    assert 12*lo-7-7*Q('0.0009') > 0
    h = Q('0.0135')
    assert (37*2560+230)//2+1 == 47476
    for b0, g, caps in [(20_000_000, 0, [990]),
                        (8_000_000_000, 32, [1176, 1086, 1080])]:
        for slope, cost in [(gamma-3*h-Q('.05'), 7),
                            (gap-2*h-Q('.05'), 18)]:
            assert slope*b0 > cost+2*(5159+47475*g)
        D = 2546
        for J in caps:
            N = (23*D+14*J)//2+1
            # N also works when the actual y-degree is less than 23.
            assert 14*N > 7*(23*D+14*J)
            # Box coefficients 0,...,floor(2^x) with x as below.
            dim = 24*(J+1)
            assert 48*(J+1) <= 2**16 and dim <= 2**15
            slope = (23+hi*J)/(dim-1)
            fixed = Q(2*J+17, dim-1)+15
            margins = []
            for e, c, overhead in [(gamma, 3, 7), (gap, 2, 18)]:
                margin = (e-c*h-2*slope)*b0-2*fixed-2*(N-1)*g-overhead
                assert margin > 0
                margins.append(int(margin))
            print('degree step', D, '->', J, 'layers', N, 'slack bits >=', min(margins))
            D = J
        N = (23*D+14*2560)//2+1
        assert N == (29306 if not g else 30341)
        print('original targets, sufficient layers:', N)
        assert 3*(37547-1)*g+10 < (gamma-3*h-3*Q('.01669'))*b0
        assert 3*(37547-1)*g+20 < (gap-2*h-3*Q('.01669'))*b0
    assert 21*37547 > 7*(23+21)*2560
    for t, scale in [(2, 1_000_000), (3, 3_300_000)]:
        for s in range(t+1):
            e = Q('.09113') if s == t else Q('.07781')
            main = e-(s+t)*h-Q(t*10241, scale)
            assert main > 0 and main*20_000_000 > 100
        for m in range(7):
            r = 7*t
            J = r-((r-3*m) % 7)
            nxt = r-((r-3*(m+1)) % 7)
            assert nxt-J in (-4, 3)
            assert J != r or nxt == J-4
    print('PASS: initial hypotheses, degree bootstrap, recognition costs and 21-lift')


def nearest(a, b):
    """Nearest integer to a/b, ties toward positive infinity, b positive."""
    assert b > 0
    return (2*a+b)//(2*b)


def reduce_integer(rows):
    """Small-rank LLL using integral Gram determinants, with exact rounding."""
    B = [row[:] for row in rows]
    n = len(B)
    U = [[int(i == j) for j in range(n)] for i in range(n)]
    def gram():
        G = [[0]*n for _ in B]
        for i in range(n):
            for j in range(i+1):
                a = sum(b*c for b,c in zip(B[i],B[j]))
                for h in range(j):
                    a = (a*G[h][h]-G[i][h]*G[j][h])//(G[h-1][h-1] if h else 1)
                G[i][j] = a
        return G
    G = gram()
    i = 1
    while i < n:
        for j in reversed(range(i)):
            if 2*abs(G[i][j]) <= G[j][j]:
                continue
            z = nearest(G[i][j], G[j][j])
            for mat in (B,U):
                mat[i] = [a-z*b for a,b in zip(mat[i],mat[j])]
            for l in range(j+1):
                G[i][l] -= z*G[j][l]
        if 4*(G[i][i]*(G[i-2][i-2] if i>1 else 1)+G[i][i-1]**2) >= 3*G[i-1][i-1]**2:
            i += 1
        else:
            for mat in (B,U):
                mat[i-1],mat[i] = mat[i],mat[i-1]
            G = gram()
            i = max(1,i-1)
    return sp.Matrix(B), sp.Matrix(U)


def small_vector(diagonal, last, scale, need_d):
    """Use only the rounded integer matrix. Check the reduced basis exactly."""
    n = len(diagonal)
    rows = [[d if i == j else 0 for j in range(n)]+[last[i]]
            for i, d in enumerate(diagonal)]
    red, trans = reduce_integer(rows)
    assert abs(trans.det()) == 1 and trans*sp.Matrix(rows) == red
    # Verify size and Lovasz conditions independently of the LLL implementation.
    star, lengths = [], []
    for i, b in enumerate(red.tolist()):
        x = list(map(Q, map(int, b)))
        for j, prev in enumerate(star):
            mu = sum(c*d for c, d in zip(x, prev))/lengths[j]
            assert abs(mu) <= Q(1, 2)
            x = [c-mu*d for c, d in zip(x, prev)]
        star.append(x)
        lengths.append(sum(c*c for c in x))
        if i:
            assert lengths[i] >= (Q(3, 4)-mu*mu)*lengths[i-1]
    for i, b in enumerate(red.tolist()):
        if (not need_d or b[0]) and sum(c*c for c in b) <= (16*scale)**2:
            return [int(z) for z in trans.row(i)]
    raise ValueError('No small row with the required coordinate')


def paderecover(R, r, D):
    """Recover common denominator and all numerators, then clear x-content."""
    def a(j, i):
        return R.get((7*i-5*(r-j), j), Q(0))
    # R_r(0) nonzero. Solve A_r N_j = B A_j through order 2D.
    # First form the truncated ratios A_j/A_r.
    ratios = []
    for j in range(r+1):
        u = []
        for i in range(2*D+1):
            val = a(j, i)-sum(a(r, l)*u[i-l] for l in range(1, i+1))
            u.append(val/a(r, 0))
        ratios.append(u)
    eq = [[u[i-l] for l in range(1, D+1)]+[-u[i]]
          for u in ratios for i in range(D+1, 2*D+1)]
    M = sp.Matrix(eq)
    B = [sp.Integer(1)]+list(sp.linsolve(M).args[0])
    syms = set().union(*(p.free_symbols for p in B))
    B = [p.subs({s: 0 for s in syms}) for p in B]
    x, y = sp.symbols('x y')
    cols = []
    for u in ratios:
        nums = [sum(B[l]*u[i-l] for l in range(min(D, i)+1))
                for i in range(2*D+1)]
        assert not any(nums[D+1:])
        cols.append(sp.Poly(sum(nums[i]*x**(D-i) for i in range(D+1)), x, domain=sp.QQ))
    common = reduce(sp.gcd, cols)
    result = sum(c.exquo(common).as_expr()*y**j for j, c in enumerate(cols))
    P = sp.Poly(result, x, y, domain=sp.QQ).clear_denoms(convert=True)[1]
    return P.primitive()[1].as_expr()


def sample(t, p=320):
    """End-to-end reconstruction from dyadic v,h. No hidden coefficients in prefix."""
    r, D = 7*t, 5*t+1
    T = 14*D+1
    L, C = 80, 2
    # Synthetic reference with initial content 2, E=6, Lambda=2.
    exact = {(0, r): 2, (0, r-7): -62, (0, 0): 2, (1, r-4): 1,
             (7, r): 1, (7, r-7): 3, (7, 0): 1}
    w = sp.symbols("w")
    assert sp.Poly(1-31*w+w**t, w).is_irreducible
    # Round a high precision positive root; certify the residual by integers.
    bits = (T+2)*p+64
    with mp.workprec(bits+120):
        z = mp.mpf(2)**(-p)
        h = mp.mpf(31)**(mp.mpf(1)/7)
        for _ in range(18):
            f = sum(c*z**i*h**j for (i, j), c in exact.items())
            fp = sum(c*j*z**i*h**(j-1) for (i, j), c in exact.items() if j)
            h -= f/fp
        H = int(mp.nint(mp.ldexp(h, bits)))
    assert 2**bits < H < 2**(bits+1)
    powers = [H**i for i in range(r+5)]
    residual = sum((c*powers[j]) << ((r-j)*bits+(T+1-i)*p)
                   for (i, j), c in exact.items())
    assert 0 < abs(residual) < 1 << (r*bits)
    # Decode. Only H, bits, p and the public bounds enter the lattice calls.
    def round_h_power(s, multiplier):
        # nearest integer to multiplier*h^s/v
        if s >= 0:
            return nearest((multiplier*powers[s]) << p, 1 << (s*bits))
        return nearest(multiplier << (p-s*bits), powers[-s])
    init = [round_h_power(4-7*i, 64) for i in range(t+1)]
    f = small_vector([64]*(t+1), init, 64*L, False)
    content = reduce(gcd, f)
    f = [v//(content if f[0] > 0 else -content) for v in f]
    assert f[0] == 1  # the special samples allow lambda(g)=g[0].
    pivot = max(range(t+1), key=lambda i: abs(f[i]))
    R = {}
    fix = T//7+1
    prefix = 0
    def term(m, j, c):
        scaled = c*(1 << fix)
        assert scaled.denominator == 1
        return (scaled.numerator*powers[j]) << ((r-j)*bits+(T-m)*p)
    for i, c in enumerate(f):
        if c:
            R[0, r-7*i] = Q(c)
        prefix += term(0, r-7*i, Q(c))
    zeros = 0
    last_cache = {}
    for m in range(1, T):
        J = r-((r-3*m) % 7)
        block = (m-1)//7
        A, Z = C**(block+1), (block+1)*L*C**block
        factor = 4 if J == r else -3  # 1/epsilon = h^factor / v
        shift = J-factor
        # Prefix divided by v^m h^J, multiplied by 64 A / epsilon.
        e = (r-shift)*bits+(T-m-1)*p+fix
        dlast = nearest((64*A*prefix) << max(0, -e), powers[shift] << max(0, e))
        key = (A, factor)
        if key not in last_cache:
            last_cache[key] = [round_h_power(factor-7*i, 64*A)
                               for i in range(J//7+1)]
        last = [dlast]+last_cache[key]
        row = small_vector([64*Z]+[64*A]*(len(last)-1), last, 64*A*Z, True)
        g = [Q(n, row[0]) for n in row[1:]]
        if J == r:
            g = [c-g[0]*f[i] for i, c in enumerate(g)]
            ratio = g[pivot]/f[pivot]
            mult = nearest(ratio.numerator, ratio.denominator)
            g = [c-mult*f[i] for i, c in enumerate(g)]
        if not any(g):
            zeros += 1
        for i, c in enumerate(g):
            if c:
                R[m, J-7*i] = c
                prefix += term(m, J-7*i, c)
    # Check every normalized coefficient against the synthetic source.
    canon = defaultdict(Q)
    ds = [Q(1)]
    for a in range(T//7+1):
        if a:
            ds.append(Q(0))
            raw = [canon[7*a, r-7*i] for i in range(t+1)]
            ratio = raw[pivot]/f[pivot]-raw[0]
            ds[a] = -raw[0]-nearest(ratio.numerator, ratio.denominator)
        for (i, j), c in exact.items():
            if i+7*a < T:
                canon[i+7*a, j] += ds[a]*c/2
    assert R == {key: c for key, c in canon.items() if c}
    x, y = sp.symbols('x y')
    original = sum(c*x**(D-(m+5*(r-j))//7)*y**j for (m,j), c in exact.items())
    recovered = paderecover(R, r, D)
    assert sp.expand(recovered-original)==0 or sp.expand(recovered+original)==0
    print('PASS: span',r,'LLL calls',T,'zero layers',zeros,
          'largest normalized denominator',max(c.denominator for c in R.values()),
          'and exact Pade recovery', flush=True)


if __name__ == '__main__':
    audit()
    sample(2)
    sample(3)
