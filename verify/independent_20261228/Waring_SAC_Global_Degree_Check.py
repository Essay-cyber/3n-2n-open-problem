"""Elementary consistency checks for Waring_SAC_Global_Degree_20261228.md.

Python 3.9+. No external packages. No simulation of SAC objects, HN slopes,
or evidence by sampling for a claim about every n.
"""
from fractions import Fraction as R
from math import gcd, isqrt


def check(condition, diagnostic):
    if not condition:
        raise ArithmeticError(diagnostic)


def log_interval(x, count=20):
    """Bounds on ln(x) for x>1 from 2*atanh((x-1)/(x+1))."""
    u = (x - 1) / (x + 1)
    lo = sum(2 * u ** (2 * j + 1) / (2 * j + 1) for j in range(count))
    return lo, lo + 2 * u ** (2 * count + 1) / ((2 * count + 1) * (1 - u*u))


def phi(x):
    result, p = x, 2
    while p * p <= x:
        if x % p == 0:
            result -= result // p
            while x % p == 0:
                x //= p
        p = 3 if p == 2 else p + 2
    return result if x == 1 else result - result // x


def is_prime(p):
    return p >= 2 and all(p % j for j in range(2, isqrt(p) + 1))


def check_crt(n):
    Q, H = 2**n, 3**n
    L, Rm = H-2, H+2
    M, D = L*Rm, Q*L*Rm
    check(gcd(L, Rm) == gcd(Q, M) == gcd(D, 3) == 1, ("coprime", n))
    inv = pow(M, -1, Q)
    r = (-H) % Q
    size = 0
    for z in range(1, Q, 2):
        a = (-H + M * (((z+H) * inv) % Q)) % D
        check((a % Q, a % L, a % Rm) == (z, L-2, 2), ("CRT", n, z))
        check(gcd(a, D) == 1 and a not in (1, D-1), ("unit", n, z))
        check((a == (-H) % D) == (z == r), ("unique mark", n, z))
        size += int(z * Q < H)
    check((r*Q < H) == ((H-1)//(Q-1) != H//Q), ("floor", n))
    check(0 < size * Q <= H, ("short interval", n))
    return size


def check_isolation(n):
    """Test every candidate integer under weaker necessary conditions than p^k."""
    H = 3**n
    L, Rm = H-2, H+2
    hits = []
    for m in range((2*H)//5 + 1, (5*H+1)//2):
        d = m - H
        if m % 2:
            allowed = (d % L == 0 or d % Rm == 0)
        else:
            allowed = d % (L*Rm) == 0
        if allowed:
            hits.append(m)
    check(hits == [H], ("other contact", n, hits[:4]))
    # 2 and its inverse cannot act trivially on the two auxiliary coordinates.
    for t in (L, Rm):
        check(2 % t != 1 and pow(2, -1, t) != 1, ("time shift", n))
    return (5*H+1)//2 - (2*H)//5 - 1


def check_inertia(n):
    """For the cyclotomic action use v(1-zeta_{2^j})=e/phi(2^j)."""
    Q, e = 2**n, 2**(n-1)
    spectrum = {}
    for a in range(3, Q, 2):
        order = Q // gcd(a-1, Q)
        count_bound = e // (order // 2)
        check(1 <= count_bound <= e, ("wild multiplicity", n, a))
        spectrum[count_bound] = spectrum.get(count_bound, 0) + 1
    check(sum(spectrum.values()) == e-1 and max(spectrum) == e, ("inertia", n))
    check(sum(k*v for k, v in spectrum.items()) == (n-1)*e, ("sum", n))
    return e-1


def check_translation(n, b_lo, b_hi):
    H, Q = 3**n, 2**n
    D = Q*(H**2-4)
    m0 = (H-3)//2
    p = next(j for j in range(m0+1, 2*m0) if is_prime(j))
    q = R(p, H)
    check(gcd(p, D) == 1 and q > R(49, 100), ("prime", n))
    a = (-H + (H**2-4)*(((1+H)*pow(H**2-4, -1, Q)) % Q)) % D
    tau = (-p * pow(a, -1, D)) % D
    check((tau*a + p) % D == 0 and gcd(tau, D) == 1, ("translation", n))
    log_p_lo = n * b_lo - log_interval(1/q)[1]
    lower = log_p_lo * (1 - R(2, 5)/q) / (b_hi * R(3, 5))
    check(lower > R(n-1, 4), ("contact lower bound", n))
    return p


def check_cross_weights(n):
    """Sum both sides of the chart bound in units of H*log(2)/(b*e)."""
    Q, H, e = 2**n, 3**n, 2**(n-1)
    F = [z for z in range(1, Q, 2) if z*Q < H]
    outside = [z for z in range(1, Q, 2) if z*Q >= H]
    column_max = [0]*len(outside)
    row_max, pairs = 0, 0
    for z in F:
        # gcd(y/z-1,Q) = gcd(y-z,Q) since z is odd.
        row = [gcd(y-z, Q) for y in outside]
        check(sum(row) <= (n-1)*e, ("row", n, z))
        row_max += max(row)
        pairs += sum(row)
        column_max = list(map(max, column_max, row))
    check(row_max+sum(column_max) <= 2*pairs <= 2*len(F)*(n-1)*e, ("cross", n))


def bounds(n, log2_hi, b_lo, b_hi, alpha_hi):
    H, Q, g = 3**n, 2**n, 2**(n-1)
    c = R(3, 5)
    M = H**2 - 4
    N = g * phi(H-2) * phi(H+2)
    rho_hi = c / (b_lo * N)
    eps = R(12*n*n, g*H)
    check(rho_hi < R(1, H), ("rho", n))
    check(R(H*g, N) <= R(6*n, H), ("phi", n))
    check(2*c*H*n*log2_hi/(b_lo*b_lo*N) < 1, ("slope gap", n))
    check(12*c*n*log2_hi/(b_lo*b_lo*H) < 1, ("coarse gap", n))
    if n >= 7:
        check(2*(n-1)*log2_hi/(Q*b_lo) < 1, ("low threshold", n))
        check(1 < b_lo*Q/(24*c*n) < b_lo*N/(2*c*H*H), ("high threshold", n))
    check(M*100 > 99*H*H, ("auxiliary size", n))
    D_log_hi = n * (log2_hi+2*b_hi)
    check(D_log_hi < 3*n, ("log D", n))
    coeff = 2*alpha_hi/b_lo + (c*(D_log_hi/2+1)+2)/(b_lo*b_lo)
    check(coeff < 2*n and coeff * H/N <= eps, ("degree", n))
    lower = 1-2*(eps+R(1, H))
    check(lower > 0 and (n < 7 or lower > R(99, 100)), ("rank", n))
    if n == 4:
        check(lower == R(31, 81), ("boundary", lower))
    if n >= 5:
        check(eps-R(n-1, 4) < -R(1, 2), ("translated slope", n))
    return lower


def main():
    log2_hi = log_interval(R(2))[1]
    b_lo, b_hi = log_interval(R(3))
    alpha_hi = log_interval(R(5, 2))[1]
    check(log2_hi < R(7, 10) and R(109, 100) < b_lo < b_hi < R(11, 10)
          and alpha_hi < 1, "log estimates")
    total, wild = 0, 0
    for n in range(4, 17):
        size = check_crt(n)
        wild += check_inertia(n)
        if n <= 12:
            total += check_isolation(n)
            check_cross_weights(n)
        p = check_translation(n, b_lo, b_hi)
        lower = bounds(n, log2_hi, b_lo, b_hi, alpha_hi)
        print(f"n={n:2d} |F|={size:4d}  p={p:9d}  rank bound >= {float(lower):.10f} (rounded)")
    print(f"PASS. Tested {total} window integers (n=4..12), {wild} nonidentity "
          "inertia labels and CRT/parameter checks (n=4..16).")
    print("Only arithmetic checks. The rank bound is a formula, not an observed SAC rank.")


if __name__ == "__main__":
    main()
