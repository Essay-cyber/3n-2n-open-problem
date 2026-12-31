"""Waring_Cyclotomic_Interpolation_20261229.md. Python 3.10+, no dependencies.
Proof checks, exact modular tests, and smaller synthetic examples.
No assertion about the original conjecture is inferred from these examples.
"""
from fractions import Fraction
from math import factorial, gcd

M = 140
D = 57
L = (1 << M) - 1
DEN = 4_000_000
A0 = [1, -2, 4, -6, 7, -8, 8, -7, 6, -4, 1, 1, -4, 6, -8,
      10, -12, 13, -13, 12, -9, 6, -2, -2, 6, -9, 12, -13, 14]
A = A0 + [-x for x in A0[::-1]]


def check(test, *why):
    if not test:
        raise ArithmeticError(why)


def div_up(a, b):
    return -(-a // b)


def mul(f, g):
    ans = [0] * (len(f)+len(g)-1)
    for i, u in enumerate(f):
        for j, v in enumerate(g):
            ans[i+j] += u*v
    return ans


def exact(f, g):
    # Increasing powers. Divisor is monic.
    z = f[:]
    check(g[-1] == 1 and len(f) >= len(g))
    q = [0] * (len(f)-len(g)+1)
    for i in range(len(q)-1, -1, -1):
        q[i] = z[i+len(g)-1]
        for j, v in enumerate(g):
            z[i+j] -= q[i]*v
    check(not any(z))
    return q


def xm1(m):
    return [-1] + [0]*(m-1) + [1]


def algebra():
    phi = {}
    for m in range(1, M+1):
        if M % m:
            continue
        f = xm1(m)
        for j in sorted(phi):
            if m % j == 0:
                f = exact(f, phi[j])
        phi[m] = f
    f = [1]
    for j in (1, 4, 14, 140):
        f = mul(f, phi[j])
    check(f[::-1] == A and len(f) == 58 and min(map(abs, f)) == 1)
    check(max(map(abs, f)) == 14 and all(f))
    g = exact(xm1(M), f)
    check(mul(f, g) == xm1(M) and len(g) == 84)
    check(3**200 < 2**317 and 3**5 > 2**7)
    check(factorial(58) < 2**348)
    gap = Fraction(82, 140)-Fraction(1463, 2500)-Fraction(1653, DEN)
    check(gap > Fraction(1, 10000))
    check(Fraction(1463, 2500)-Fraction(117, 200) == Fraction(1, 5000))
    # Check all constant costs at the endpoint; the margins grow with n.
    n0 = 10**9
    check(n0*gap > 3900)
    check(n0*(Fraction(1,5000)-Fraction(140,DEN)) > 140*142+4)
    check(n0*(Fraction(1,140)-Fraction(1,DEN)) > 142+7)
    check(n0*(Fraction(83,140)-Fraction(1463,2500)) > 150)
    check(5+143+348+2*1653+1 < 3900)
    check(L**141 > 4 * 2**140)
    check(Fraction(140,DEN)==Fraction(35,1_000_000))
    check(Fraction(1585,1000)*Fraction(2617,10000)-Fraction(4148,10000)
          == -Fraction(55,10_000_000))
    print("polynomial division and exponent margins OK, gap =", gap)


def multiplier(B, c):
    # Evaluate sum a_j B^(57-j) c^j using c as the variable.
    v = A[-1]
    p = B
    for a in reversed(A[:-1]):
        v = v*c + a*p
        p *= B
    return v


def setup(n):
    b = div_up(n, M)
    return 1 << b, 1 << (M*b-n), 1 << div_up(1463*n, 2500)


def reading(B, T, H, c):
    f = multiplier(B, c)
    d, rem = divmod(B**M-c**M, f)
    check(rem == 0 and d > 0)
    r = (-T*H) % d
    if 2*r >= d:
        r -= d
    return f, d, r


def pair(n, H, j):
    """Only the two residues are used in the decision."""
    B, T, W = setup(n)
    c = L*(2*j+1)
    f, d, r = reading(B, T, H, c)
    g, e, s = reading(B, T, H, 2*c)
    check(gcd(f,g) == 1 and min(d,e) > 4*T*W)
    wide = max(abs(r),abs(s)) < 2*T*W
    P, V = r-s, (r << M)-s
    gate = wide and 0 < c**M * V < T * P
    prim = gate and P % (3*L*c**M) != 0
    return wide, gate, prim, P, V


def interpolate(xs, ys):
    # Exact Newton interpolation, converted to monomial coefficients.
    v = [Fraction(t) for t in ys]
    for j in range(1, len(xs)):
        for i in range(len(xs)-1, j-1, -1):
            v[i] = (v[i]-v[i-1])/(xs[i]-xs[i-j])
    out = [v[-1]]
    for i in range(len(xs)-2, -1, -1):
        out = mul(out, [-xs[i], 1])
        out[0] += v[i]
    return out


def interpolation_tests():
    for b in (200, 253, 333):
        B = 1 << b
        h = (1 << (b-7))+13
        js = [i*i+3*i+2 for i in range(29)]
        xs = [u for j in js for u in (2*j+1, 4*j+2)]
        vals = [h*multiplier(B,L*x) for x in xs]
        q = interpolate(xs,vals)
        check(q == [h*a*B**(D-j)*L**j for j,a in enumerate(A)])
        check(all(L*A[j+1]*q[j] == B*A[j]*q[j+1] for j in range(D)))
        vals[9] += 1
        q = interpolate(xs,vals)
        check(any(L*A[j+1]*q[j] != B*A[j]*q[j+1] for j in range(D)))
    print("58 nodes: 3 exact reconstructions and 3 one-unit perturbations OK")


def check_synthetic():
    # These H are not powers of 3. Build them to test the boundary signs.
    checked = 0
    for n in (70000, 70001, 70139):
        B,T,W = setup(n)
        Q = 1 << n
        for y in ((1 << 12000)+1, (1 << 12000)+2):
            for a in (-1, 0, 1, y-1, y, y+1):
                H = Q*y-a
                for j in (0, 1, 28):
                    c = L*(2*j+1)
                    wide, gate, prim, P, V = pair(n,H,j)
                    check(wide and P == L*c**M*y and V == L*T*a)
                    check(gate == (0 < a < y))
                    check(prim == (gate and y%3 != 0))
                    checked += 1
        # One complete family of 29 index pairs.
        y = (1 << 12000)+1
        for j in range(29):
            wide, gate, prim, P, V = pair(n,Q*y-y+1,j)
            check(wide and gate and prim)
            checked += 1
    print("altered H, boundary and paired tests:", checked)


def check_real():
    # Small true input below the theorem threshold; check by direct division.
    seen=wide=hits=0
    for n in (70000,70001,70139,70140):
        H = 3**n
        Q = 1 << n
        B,T,W = setup(n)
        for j in (0, 1, 9, 28):
            c = L*(2*j+1)
            w, ok, prim, P, V = pair(n,H,j)
            for v in (c,2*c):
                f,d,r = reading(B,T,H,v)
                u,rem = divmod(T*H,d)
                if 2*rem > d:
                    u += 1
                # Use centered convention [-d/2,d/2).
                check(r == u*d-T*H and f*d == Q*T-v**M)
                check(Q*r+v**M*H == d*(Q*u-f*H))
                seen+=1
            wide+=int(w)
            hits+=int(ok)
    print("true H, centered readings:", seen, "wide pairs:", wide, "full pairs:", hits)


if __name__ == "__main__":
    algebra()
    interpolation_tests()
    check_synthetic()
    check_real()
