"""Exact checks for Waring_Cubic_Height_20261230.md. Python 3.9+, no packages."""
from fractions import Fraction as Fr
from math import comb, gcd

# Each pair lists the coefficients of P and U in ascending order.
TABLE = {
    (9, 'A'): ((-16705, -8120, -1216), (-359, 3395, 13555)),
    (9, 'B'): ((-1819, -1892, -640), (-17, -79, 505)),
    (81, 'A'): ((-126074881, -118771760, -38368000), (-32399, 3570563, 49274083)),
    (81, 'B'): ((-1564759, -1571240, -524800), (-161, -3643, 514837)),
}


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def exact(a, b):
    q, r = divmod(a, b)
    check(not r, 'nonintegral quotient')
    return q


def alpha(p, side):
    return Fr(1, p-1) if side == 'A' else Fr(1-2*p, (p+1)*(p-1))


def taylor(coeffs, x, k):
    return sum(comb(i, k) * coeffs[i] * x**(i-k)
               for i in range(k, len(coeffs)))


def proof_checks():
    check(2**158496 < 3**100000 < 2**158497, 'log2(3) enclosure')
    check(3**500 * 20**1500 > 19**1500 * 2**903, 'conditional base')
    check(27 * 20**3 < 32 * 19**3, 'subtracted term')
    for (p, side), (P, U) in TABLE.items():
        a = alpha(p, side)
        c = (p-1)**2 * a**3
        check(abs(c) <= 1 and max(map(abs, P + U)) < 2**27 and P[2] % 3, 'sizes')
        for target, factor, mult in [(-1, -1, 3), (a, c, 2)]:
            f = tuple(factor*y for y in U) + P
            check(all(taylor(f, target, k) == 0 for k in range(mult)), 'jet')
            check(taylor(f, target, mult) != 0, 'exact order')
    for a in range(101):
        check(max(min(a, 3*b)-b for b in range(102)) == 2*a//3, 'local optimum')
        for b in range(102):
            check(min(a, 3*b) <= b+2*a//3, 'local gcd')
    print('4 polynomial pairs, exact orders 3 and 2; 10302 local checks; log bounds OK')


def aux(p, d, rho, g, side, K, L, Y, V, j, m, n, H, E):
    # x = Y/V is kept unreduced. The test never needs an actual factorization.
    P, U = TABLE[p, side]
    def form(f):
        return f[0]*V**2 + f[1]*Y*V + f[2]*Y**2
    mult = 3**(d+rho)*K*j**3
    check((mult - g*L) % 2**m == 0 and (mult - g*L) % 3, 'first integer')
    check(L > 2**(m-26), 'one-sided loss')
    x = Fr(Y, V)
    check(gcd(Y*L*V, 2) == 1 and gcd(Y*L, 3) == 1 and V % 3 == 0, 'units')
    check((Y + V) % 2**m == 0, 'binary node')
    check(Fr(1, 128) < abs(x) < 1 and abs(x-alpha(p, side))*2**m < 16, 'real node')
    check((mult*Y**3 + g*L*V**3) % 2**(n-7) == 0, 'binary value')
    val = Fr(mult, g*L)*x**3
    check(abs(val - (p-1)**2 * alpha(p, side)**3)*H <= 2*abs(E), 'real value')
    I = g*L*form(P) + mult*form(U)
    check(I % 3 and I % 2**(n-7) == 0, 'nonzero auxiliary integer')
    T = 3**(m-2)*j
    check(abs(I)*H*2**(2*m) < 2**78 * L*T*T*(H + abs(E)*2**(2*m)), 'upper bound')
    check(L*T*T*(H + abs(E)*2**(2*m)) > 2**(n-85+2*m)*H, 'combined bound')


def test(n, h, d, mode):
    Q, H, r = 2**n, 3**n, (n+2)//3
    p, e = 3**d, (4 if d == 4 else 3)
    g, eta, m = (p-1)//2**e, (p+1)//2, r+2
    E = Q*h-H
    A = exact(H+p*E, 2**e*p)
    B = exact((2*p-1)**3*H-p*(p-2)**3*E, 2**(e+3)*p)
    R = exact((2*p-1)*H-p*(p-2)*E, 2**(e+1)*p)
    g0 = gcd(A, B)
    Ap, Bp = A//g0, B//g0
    check(gcd(A*B*R, 6) == 1 and abs(E) < Q, 'adjacent input')
    check(A*A*B-R**3 == g*g*E*h*2**(n-e-3)*3**(n+3-d), 'cubic identity')
    check(g0 < 2**15 and gcd(A, R) <= 5 and gcd(B, R) < 2**17, 'common factors')
    check(all(H < 4096*x < 4096**2*H for x in (A, B, R)), 'normalization')
    if mode == 0:  # u/v = 1
        s, t = A//gcd(A, R), R//gcd(A, R)
    else:  # Deliberately large j. These are not low-height certificates.
        j0 = 3**(2*r) if mode == 1 else 5**r
        T0 = 3**r*j0
        z0 = p*T0//((p-1)*2**(m+1))
        while gcd(z0, 3*j0) != 1:
            z0 += 1
        s = 2**(m+1)*z0 - T0
        t = exact(3*T0-(p-2)*s, 2)
    check(min(s, t) > 0 and gcd(s, t) == gcd(6, s*t) == 1, 'parameters')
    j = exact((p-2)*s+2*t, 3**(m-1))
    T = 3**r*j
    z = exact(s+T, 2**(m+1))
    check(gcd(z, j) == 1 and j % 2 and z % 3, 'reduced direction')
    check(abs((p-1)*2**(m+1)*z-p*T)*2*4**r <
          (p-1)*2**(m+1)*j*3**r, 'rational interval')
    cs, ct, k = gcd(Ap, s**3), gcd(Bp, t**3), gcd(A*t, R*s)
    Ls, Lt, Ks, Kt = s**3//cs, t**3//ct, Ap//cs, Bp//ct
    a, b, u, v = Kt*Ls, Ks*Lt, A*t//k, R*s//k
    D, M = max(a, b), max(s, t)
    check(gcd(a, b) == gcd(u, v) == 1 and a*R**3*u**3 == b*A*A*B*v**3, 'reduction')
    check((a-b) % 6**m == 0 and abs(a-b)*2**m <= D, 'three-place condition')
    check(p*M >= 3*T and M < 2*T, 'parameter size')
    check(cs*ct*D*2**27 > H*M**3, 'D')
    check(k*gcd(Bp, t) <= gcd(A, R)*gcd(Bp, R)*s*t, 'k bound')
    # Use the exact ct/gcd(Bp,t) here, no factorization of Bp needed.
    check(2**59*v*D*cs*ct > H**2*M*s*gcd(Bp, t), 'joint with local excess')
    for side, N, Y, V in [('A', A, s, T), ('B', B, -t, eta*T)]:
        c = gcd(N, abs(Y)**3)
        aux(p, d, 3*r-n, g, side, N//c, abs(Y)**3//c, Y, V, j, m, n, H, E)
    return gcd(A*B, R) > 1


if __name__ == '__main__':
    proof_checks()
    count = shared = 0
    for n in (512, 513, 514, 515, 521, 600, 767, 1024, 2048, 4096):
        base = 3**n//2**n
        for h in (base, base+1):
            if h % 3:
                for d in (2, 4):
                    for mode in range(3):
                        shared += test(n, h, d, mode)
                        count += 1
    print(f'{count} representations; {2*count} auxiliary integers; '
          f'{shared} representations with gcd(A*B,R)>1; all checks passed')
