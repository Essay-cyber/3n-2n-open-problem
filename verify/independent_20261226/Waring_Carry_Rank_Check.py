"""Arithmetic tests for Waring_Carry_Rank_20261226.md (Python 3.9+).

All comparisons use integers or Fractions. The samples are formal words and
synthetic trajectories, not a new finite verification of the Waring problem.
This does not prove the p-adic Subspace Theorem or any asymptotic assertion.
"""
from fractions import Fraction as F
from math import ceil, gcd, floor, isqrt
from itertools import product


def check(cond, label):
    if not cond:
        raise ArithmeticError(label)


def logs(x, k=42):
    """Rational bounds for ln(x) using the atanh series and a geometric tail."""
    x = F(x)
    check(x > 0, "log input")
    if x < 1:
        low, high = logs(1/x, k)
        return -high, -low
    shift = 0
    while x > 2:
        shift += 1
        x /= 2
    z = (x-1)/(x+1)
    lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(k))
    hi = lo + 2*z**(2*k+1)/((2*k+1)*(1-z*z))
    if shift:
        a, b = logs(2, k)
        lo += shift*a
        hi += shift*b
    return lo, hi


def constants():
    low2, up2 = logs(2)
    low3, up3 = logs(3)
    lowx, upx = logs(F(3, 2))
    al, au = lowx/up3, upx/low3
    bl, bu = 1-au, 1-al
    check(F(".3690702464") < al <= au < F(".3690702465"), "alpha")
    check(F(".2158922542") < al*al/bu <= au*au/bl < F(".2158922543"), "t0")
    check(au*au/bl < bl-au, "range of t")
    check(F(".541902258") < F(1,5)/au <= F(1,5)/al < F(".541902259"), "L/n")
    check(F(".396238234") < 2*al-bu/(5*al) <= 2*au-bl/(5*au)
          < F(".396238235"), "depth")
    check(F(".0537097") < F(".85")*al-F(".26") <= F(".85")*au-F(".26")
          < F(".0537098"), "positive numerator budget")
    check(F(".11129") < (F(1,2)-au)*F(".85") < F(".11130"), "exponent gap")
    # For T >= 10^6, sqrt(log(T)/T) and 1/log(T) decrease.
    T = 10**6
    z = F(".00372")
    check(logs(T)[1]/T < z*z, "square root estimate")
    check(z + (1+z)*(1+logs(5)[1]/logs(T)[0]) < F("1.13"), "budget")
    check(3*low3-2 > low2 and al > F(".36"), "balanced window")
    N = 3_200_000_000
    check(logs(N)[1]/N < (F(".000083")-F(1, N))**2, "r/n")
    check(upx + up2/N < F(".585")*low2, "h/n")
    pp, vv, b = F(".260083"), F(".5899"), F(".000166")
    check(F(".85")-pp-F(1,N)>vv, "floor allowance")
    q = logs(F(".751"))[1]
    check(b+pp*up3+q < F("-.0004"), "3-adic size")
    check(b+pp*up2-vv*lowx < F("-.0004"), "tail")
    check(F(".0004")*N > up2, "sum of tails")
    check(vv*low2 > b+pp*up3 and vv*low2 > b+up2/N, "nonzero F and K")
    check((F(".585")+F(1,N))*upx+q < -up2/N, "half-integer step")
    print("Exact log inequalities and rounded constants passed.")


def rank(rows):
    a = [list(row) for row in rows]
    r = 0
    for j in range(len(a[0])):
        k = next((i for i in range(r, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[k], a[r] = a[r], a[k]
        for i in range(r+1, len(a)):
            x, y = a[r][j], a[i][j]
            if y:
                a[i] = [x*u-y*v for u, v in zip(a[i], a[r])]
        r += 1
        if r == len(a):
            break
    return r


def hankel(word, m):
    return [word[i:i+m] for i in range(len(word)-m+1)]


def word_tests():
    cases = 0
    for length in range(1, 7):
        for word in product((-1, 0, 1, 2), repeat=length):
            ranks = [rank(hankel(word, m)) for m in range(1, length+1)]
            check(ranks == ranks[::-1], "transpose")
            check(all(ranks[i] <= ranks[i+1] for i in range(length//2)),
                  "middle rank")
            cases += 1
    print("Hankel rank profiles checked:", cases)


def synth(T, delta, L):
    z = [(T-delta)*F(3, 2)**i for i in range(L+1)]
    u = [ceil(x) for x in z]
    e = [y-x for x, y in zip(z, u)]
    return u, e, [3*a-2*b for a, b in zip(u, u[1:])]


def zero_tests():
    cases = planted = 0
    for p in range(2, 15):
        v = 0
        while 3**(v+1) <= 2**(p+v+1):
            v += 1
        v -= 1
        L = p+v
        mod = 2**L
        check(F(3,2) <= 2**p*F(2,3)**v < F(9,4), "floor lambda")
        a = (-pow(3, -p, mod)) % mod
        samples = range(1,mod,2) if L <= 13 else [a, (a+2)%mod, (a-2)%mod, 1, mod-1]
        for t in samples:
            T = mod+t
            for delta in (F(1,2**(2*p+4)), F(1,3**(p+1))):
                u, e, c = synth(T, delta, L)
                hit = not any(c[p:])
                check(hit == ((3**p*T+1) % mod == 0), "zero run equivalence")
                if hit:
                    check(2**p*u[p]-3**p*T == 1, "unit equality")
                    check(c[p-1] != 0 and rank(hankel(c, L//2+1)) == p,
                          "sharp rank")
                    planted += 1
                cases += 1
    check(planted > 0, "missing positive sample")
    print("Artificial zero-run cases:", cases, "positive:", planted)


def residual_tests():
    cases = 0
    for T in (13, 26, 43, 64, 121):
        for s in (5, 7, 9):
            Q, delta = 2**s, F(3, 2**s)
            H = Q*T-3
            p, v = 3, 6
            U, E, c = synth(T, delta, p+v)
            for a in product((-1, 0, 1), repeat=p+1):
                def dot(seq, i):
                    return sum(u*seq[i+j] for j, u in enumerate(a))
                f = sum(u*3**j*2**(p-j) for j, u in enumerate(a))
                X = H*f
                Z = 2**(s+p)*dot(U,0)-X
                R = sum(2**i*3**(v-1-i)*dot(c,i) for i in range(v))
                check(Z == 2**(s+p)*dot(E,0), "exact real value")
                check(2**p*dot(U,0)-f*T == 2**p*dot(E,0)-f*delta, "K")
                check(3**v*dot(U,0) == 2**v*dot(U,v)+R, "D residual")
                check(3**v*dot(E,0) == 2**v*dot(E,v)+R, "E residual")
                check((R % 2**v == 0) == ((X+Z) % 2**(s+p+v) == 0),
                      "residual divisibility")
                if R % 2**v == 0:
                    bound = sum(map(abs, a))+abs(R)//2**v
                    check(abs(Z)*3**v <= bound*2**(s+p+v), "residual size")
                cases += 1
    print("Cross-index and residual identities checked:", cases)


def lift_tests():
    """Check (22)-(23), including all-even and odd correction digits."""
    cases = parity = zeros = 0
    for W in (7, 11, 17, 35, 78, 97, 256, 411):
        for delta in (F(1, 17), F(2, 5), F(11, 12)):
            for p, v in ((2, 4), (3, 6), (5, 7), (6, 9), (8, 11)):
                L = p + v
                Y, E, c = synth(W, delta, L)
                if not any(c[:p]):
                    zeros += 1
                    continue
                j = next(i for i in range(p) if c[i])
                x = W - delta
                J = 1 + isqrt(3**L - 1)
                slots = {}
                for i in range(J+1):
                    w = i*x / 2**L
                    bucket = int(J*(w % 1))
                    if bucket in slots:
                        i0, w0 = slots[bucket]
                        f = i-i0
                        k = floor(w)-floor(w0)
                        break
                    slots[bucket] = (i, w)
                else:
                    raise ArithmeticError("pigeonhole")
                check(1 <= f <= J and abs(f*x-2**L*k)*J <= 2**L, "joint approximation")
                a, u = [], f
                for i in range(p):
                    weight = 2**(p-i)
                    z = next(z for z in (-1, 0, 1) if (u-z*weight) % 3 == 0)
                    a.append(z)
                    u = (u-z*weight)//3
                a.append(u)
                def form():
                    return sum(ai*3**i*2**(p-i) for i, ai in enumerate(a))
                def dot(seq, offset=0):
                    return sum(ai*seq[i+offset] for i, ai in enumerate(a))
                check(form() == f, "F lift")
                diff = dot(Y)-2**v*k
                if abs(c[j]) == 2:
                    parity += 1
                b = 2*diff // c[j]
                a = [2*z for z in a]
                a[j] -= 3*b
                a[j+1] += 2*b
                check(form() == 2*f and dot(Y) == 2**(v+1)*k, "D correction")
                R = sum(2**i*3**(v-1-i)*dot(c, i) for i in range(v))
                check(R % (2**v) == 0, "R correction")
                check(3**v*dot(E) == 2**v*dot(E, v)+R, "lifted residual")
                norm = sum(map(abs, a))
                cost = norm + abs(R)//2**v
                check(max(0, norm-12*p-36)**2 <= 22**2*3**(v-p), "norm")
                check(max(0, cost-24*p-72)**2 <= 46**2*3**(v-p), "cost")
                # Second regime in (24). Lift F=1 using the same residue rule.
                # The synthetic value x replaces x_s in the real bound.
                small, u = [], 1
                for i in range(p):
                    weight = 2**(p-i)
                    z = next(z for z in (-1, 0, 1) if (u-z*weight) % 3 == 0)
                    small.append(z)
                    u = (u-z*weight)//3
                a = small+[u]
                check(form() == 1, "unit target")
                b = 2*dot(Y)//c[j]
                a = [2*z for z in a]
                a[j] -= 3*b
                a[j+1] += 2*b
                check(form() == 2 and dot(Y) == 0, "zero D lift")
                R = sum(2**i*3**(v-1-i)*dot(c, i) for i in range(v))
                check(R % 2**v == 0, "zero D residual")
                B1 = max(1, F(3,2)**v*x/2**p)
                check(sum(map(abs,a))+abs(R)//2**v <= 24*p+46*B1+72, "other regime")
                cases += 1
    check(parity and zeros and cases > parity, "test diversity")
    print("Lifts in two regimes:", 2*cases, "even digit samples:", parity,
          "initial zero runs omitted:", zeros)


def signed_tests():
    cases = 0
    for L in range(1, 10):
        for h in range(L):
            step, m = 2**h, 2**(L-h)
            for odd in (1, 3, 5, 13, 63):
                u = pow(odd, -1, m)
                for delta in (F(1, 4*m), min(F(1, 3), F(49*step, 100*m))):
                    x = step*odd-delta
                    check(m*delta < F(step,2), "signed range")
                    residues = [x*f % 2**L for f in range(1,m)]
                    check(min(min(z, 2**L-z) for z in residues) == step-u*delta,
                          "optimal signed residual")
                    cases += 1
    print("Exact short-window minima:", cases)


def lattice_tests():
    # Compare direct enumeration with affine lattice coordinates in toy boxes.
    for n, p, L, j in [(8, 2, 4, 3), (10, 3, 7, 2), (12, 3, 7, 4)]:
        Q, q, m = 2**n, 2**L, 3**j
        a = (-pow(3, -p, q)) % q
        lo, hi, top = 17, 17+24*q, 180
        def accept(T, B):
            return (T%3 != 0 and B%2 and gcd(T,B) == 1
                    and (Q*T-B) % (3*m) != 0)
        direct = {(T,B) for T in range(lo,hi) if (3**p*T+1)%q == 0
                  for B in range(1,top) if (Q*T-B)%m == 0 and accept(T,B)}
        # Form a non-axis-aligned basis by a unimodular change of coordinates.
        b0 = (Q*a)%m
        slope = (Q*q)%m
        a1, b1 = q, slope
        a2, b2 = 2*q, 2*slope+m
        check(a1*b2-a2*b1 == q*m, "affine determinant")
        lattice = set()
        for y in range(ceil(F(lo-a,q)), ceil(F(hi-a,q))):
            for z in range(ceil(F(1-b0-slope*y,m)), ceil(F(top-b0-slope*y,m))):
                k, l = y-2*z, z
                T, B = a+a1*k+a2*l, b0+b1*k+b2*l
                check(b2*T-a2*B == b2*a-a2*b0+q*m*k, "affine prime tail")
                if accept(T,B):
                    lattice.add((T,B))
        check(lattice == direct and direct, "affine lattice counting")
    print("Affine lattice boxes checked: 3")


if __name__ == "__main__":
    constants()
    word_tests()
    zero_tests()
    residual_tests()
    lattice_tests()
    lift_tests()
    signed_tests()
    print("All tests passed.")

