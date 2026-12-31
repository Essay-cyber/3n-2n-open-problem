"""Exact arithmetic checks for the Waring block profile note, Python 3.10+.
Default runs the local checks and a full four-floor synthetic block N=4100.
Use --quick for local checks alone. No external packages. Works under -O.
"""
from fractions import Fraction as F
from math import gcd
from random import Random
from sys import argv


def check(ok, *what):
    if not ok:
        raise ArithmeticError(what)


def fs(n, m, a, b):
    """Sum floor((a*j+b)/m), 0 <= j < n."""
    ans = 0
    while n:
        u, a = divmod(a, m)
        v, b = divmod(b, m)
        ans += u*n*(n-1)//2 + v*n
        n, b = divmod(a*n+b, m)
        if n:
            a, m = m, a
    return ans


def four(i, H):
    s, Q = 3**(i//4), 1 << i
    def col(a, d):
        return fs(s-1, d, a, a)
    check(H % 2 and s < Q)
    return (col(H*(Q+1), Q*Q) - col(H, Q)
            - col(H*(Q+1), 3*Q*Q) + col(H, 3*Q))


def T(z):
    k = int(z)
    return k-F(k*(k+1), 2)/z if k else F(0)


def J(z):
    return F(3, 2)*(T(z)-T(z/3))


def profile(N, m):
    # Common denominator 2*3**(2*m+floor(m/4)).
    R = 3**(2*m+m//4)
    ans = 0
    for i in range(N, m+1):
        p, d, q = 3**(m+i//4), 1 << (2*i), 3**(m-i)
        k = p//d
        ans += (R//(q*p))*(2*p*(k+1)-k*(k+1)*d)
    return F(ans, 2*R)


def E4(i):
    check(i % 4 == 0)
    return F(3**(5*i//4), 1 << (2*i))


def synthetic():
    N = 4100
    m, b = 59*N//50, 6*N//5
    H, Q = 3**m, 1 << m
    y = H//Q+1
    y += int(y % 3 == 0)
    D, W = 3**(m-3*N//4), 1 << (m//160)
    a = -H + W*(((Q*y+H)*pow(W, -1, D)) % D)
    a += ((H - 3*Q*a + 3*Q*D*W-1)//(3*Q*D*W))*(D*W)
    if Q*y-a == H:
        a += D*W
    h = Q*y-a
    check(H <= 3*Q*a <= 2*H and 0 < Q*a < h and y % 3)
    check(0 < abs(h-H) <= 3*Q and h % D == 0)
    scale, acc = 3**(b//4), 0
    num, ref = h//(3**(m-N)), 3**N
    for i in range(N, b+1):
        s = 3**(i//4)
        check((num-ref) % (W*s) == 0)
        hits = four(i, num)
        if i == m:
            check(3*hits == 2*s)
        if m < i <= m + 47*m//5000:
            check(hits == 0)
        acc += (scale//s)*hits
        num *= 3
        ref *= 3
    S = F(3*acc, 2*scale)
    C = (S-F(3, 2))/E4(N)
    K = profile(N, m)
    # Rounding the exponent up to a multiple of 4 makes the test stricter.
    tail = E4(4*((5047*m+19999)//20000))
    check(F('26.91') < C < F(350, 13))
    check(abs(S-K) < 40*tail)
    print("Synthetic, not pure powers: N, m, b, rows =", N, m, b, b-N+1)
    print("  normalized correction =", float(C))
    print("  |S-K|/E_rounded_up =", float(abs(S-K)/tail))


def logbounds(q):
    z = F(q-1, q+1)
    lo = 2*sum(z**(2*j+1)/(2*j+1) for j in range(48))
    return lo, lo+2*z**97/(97*(1-z*z))


def constants():
    a, A = logbounds(2)
    b, B = logbounds(3)
    d, D = 2*a-5*B/4, 2*A-5*b/4
    r, R = d/(B+D), D/(b+d)
    eta = F('0.0094')
    check(d > F('0.013029') and D < F('0.01303'))
    check((2*a-B-2*D)/(B+D) > F('.23534'))
    check(4*(1+d)/d < 320 and 4096*d > 70*A)
    check(3**3 * 2**4 < 5**4)
    check(F('1.01')*(1+d)/(2*d) + F(3, 2) < 41)
    check(43**4*27 < 100**4 and F('.215')*37 > F('7.5'))
    check(F('2.02')**4 < 3**5)
    check(r*a-D*(eta+R) > F('.007'))
    check((F(350, 13)+F('7.5'))/(1-D) < 35)
    check(d*(F('1.18')*(1-R)-1) > F('.00216'))
    check(d*(eta+r) > F('.000275'))
    check((d-eta*(5*B/4))*4096 > F('.01'))
    check((r*a-D*(eta+R))*4096 > 20*A)
    check((b/20-D*(F('.2')+1/F(4096)))*4096 > 25*A)
    check((2*a-B-B/5-D*(1+eta))*4096 > 30*A)
    check((F('.18')*b-F('1.2')*D)*4096 > 30*A)
    check((b-a)-F(43, 118)*B-A/160 > F('.00079'))
    check(F('.00079')*4838 > 5*A)
    check(F('.000275')*32768 > 13*A)
    check(b-a-B/3-A/20 > F('.00460'))
    check(F('.00460')*4096 > 5*A)
    # Lower Taylor sums give rigorous one-sided exponential tests.
    def ex(x):
        u = v = F(1)
        for k in range(1, 65):
            u *= x/k
            v += u
        return v
    check(70/ex(F('.00216')*4096) < F(350, 13)-F('26.91'))
    for j in range(4):
        v = F(128, 13)*sum(3**((j+k)//4)*F(3, 4)**k for k in range(4))
        c4 = v**4/3**j
        check(26**4 < c4 <= F(350, 13)**4)
        print("  N mod 4 =", j, "V_N/(2E_N) =", float(c4)**.25)
    print("Constants certified by rational inequalities.")


def local():
    for j in range(1, 1001):
        z = F(j, 19)
        k = int(z)
        v = z-3*(k//3)
        piece = v*v if v <= 1 else (v*v-3*v+3 if v <= 2 else (3-v)**2)
        check(z/2-J(z) == piece/(2*z))
        check(0 <= z/2-J(z) <= F(1, 2))
        check(T(3*z)/3-T(z) >= (F(5, 24) if z >= 1 else 0))
        deriv = F(3, 2)*sum(h for h in range(1, k+1) if h % 3)/z**2
        check(deriv <= F(1, 2)+F(5, 4)/z)
    for D in (1, 3, 9, 27, 81):
        check(sum(j-j//3 for j in range(1, D+1))*3 == D*D+2*D)
    rng = Random(1229)
    for j in range(2000):
        s = 3**rng.randint(1, 5)
        pre = j % 2 == 0
        q = rng.choice([q for q in [1, 3, 9, 27, 81, 243] if q <= s]) if pre else 2**rng.randint(0, 6)
        P = 6*rng.randint(1, 150)+(1 if pre else 3)
        check(gcd(P, q) == 1)
        B = F(rng.randint(1, 98), 100)
        ell = B/s
        eps = ell*F(rng.randint(1, 99 if pre else 500), 100)
        x = F(P, q)-eps
        v, u = q*B, q*s*eps
        count = 0
        for h in range(1, s):
            a = (h*x).__floor__()+1
            if a < h*(x+ell) and a % 3:
                count += 1
        Z = F(3*count, 2*s)
        if pre:
            R = Z-(F(1, q) if q < s else 0)
            check(0 <= R <= B/2+q*ell)
            check(abs(R-(T(v-u)+T(u))/q) <= 3*q*ell)
        else:
            main = J(u)+J(v-u) if u <= v else J(u)-J(u-v)
            check(abs(Z-main/q) <= F(3, 2*s)*max(u, v))
            check(main <= v/2+(F(5, 2)*v/u if u > 1 else 0))
    for i in range(4, 21):
        Q, s = 1 << i, 3**(i//4)
        for H in [3**i, 3**i+2, 3**i-2]:
            expected = sum(1 for h in range(1, s)
                           for a in range(h*H//Q+1, h*H*(Q+1)//(Q*Q)+1)
                           if a % 3)
            check(four(i, H) == expected)
    N = 256
    old = profile(N, N)
    for m in range(N+1, 6*N//5+1):
        new = profile(N, m)
        direct = sum((1+T(F(3**(m+i//4), 1 << (2*i))))/3**(m-i)
                     for i in range(N, m+1))
        check(new == direct and new-old >= F(1, 3**(m-N)))
        old = new
    # For a denominator 2 hit, the main line at its center contributes 1/2.
    for e in range(1, 8):
        s = 3**e
        for den in (1, 2):
            k = sum(bool(j % 3) for j in range(1, (s-1)//den+1))
            check(F(3*k, 2*s) == F(1, den))
    print("2000 local windows, 51 four-floor rows and 51 profile gaps passed.")


if __name__ == "__main__":
    constants()
    local()
    if "--quick" not in argv:
        synthetic()
