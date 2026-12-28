"""Checks for Waring_SAC_Block_Quotients_20261228.md (Python 3.9+).

Only arithmetic and elementary linear algebra are tested. No SAC object or
slope is computed. The synthetic starting labels include both truth branches.
"""
from fractions import Fraction as Q
from itertools import product
from math import gcd
from random import Random


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def ln_small(x, length=22):
    """Rigorous interval for 1 <= x <= 2 from the positive atanh series."""
    require(1 <= x <= 2, "ln domain")
    t = (x-1)/(x+1)
    lower = 2*sum(t**j/j for j in range(1, 2*length, 2))
    return lower, lower+2*t**(2*length+1)/((2*length+1)*(1-t*t))


L2, U2 = ln_small(Q(2))


def log_bound(n):
    power = n.bit_length()-1
    lo, hi = ln_small(Q(n, 2**power))
    return power*L2 + lo, power*U2 + hi


L3, U3 = log_bound(3)
C = Q(3, 5)


def low_bits(n):
    lo, hi = log_bound(n)
    k = 1
    while 2**(k-1) < 2*(1+hi):
        k += 1
    require(2**(k-2) < 2*(1+lo), ("ambiguous k", n))
    return k


def phi(n):
    ans = n
    p = 2
    while p*p <= n:
        if n % p == 0:
            ans -= ans//p
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p+2
    return ans if n == 1 else ans-ans//n


def projection(columns):
    """Column rank over F_2 and a basis for the relations, using bit vectors."""
    pivots, relations = {}, []
    for j, c in enumerate(columns):
        relation = 1 << j
        while c:
            i = c.bit_length()-1
            if i not in pivots:
                pivots[i] = (c, relation)
                break
            old_c, old_relation = pivots[i]
            c ^= old_c
            relation ^= old_relation
        else:
            relations.append(relation)
    return len(pivots), relations


def check_map(columns, width):
    R, kernel = projection(columns)
    if R == 0:
        return 0
    a = []
    for i in range(0, len(columns), width):
        remaining = columns[:i]+columns[i+width:]
        drop = R-projection(remaining)[0]
        projected = [(r >> i) & ((1 << width)-1) for r in kernel]
        require(drop == width-projection(projected)[0], ("(5)", columns, i))
        a.append(drop)
    require(sum(a) <= R, ("(6)", columns))
    mass = list(a)
    left = R-sum(a)
    for z in range(len(a)):
        delta = min(width-mass[z], left)
        mass[z] += delta
        left -= delta
    require(left == 0 and sum(mass) == R, "filled rank")
    require(all(0 <= v <= w <= width for v, w in zip(a, mass)), "weights")
    for s in range(1, len(a)+1):
        require(min(a[:s])*s <= R, "upper bound (10)")
        bound = min(Q(1, s), Q(width, R))
        require(s*bound <= 1 and R*bound <= width, "uniform weights (10)")
    return 1


def check_projections():
    ncases = sum(check_map(cols, 2) for cols in product(range(4), repeat=6))
    rng = Random(20261228)
    for width in (1, 2, 3, 5):
        for groups in (2, 4, 7):
            length = width*groups
            for _ in range(180):
                rows = rng.randint(1, length+1)
                cols = [rng.getrandbits(rows) for _ in range(length)]
                ncases += check_map(cols, width)
    return ncases


def check_parameters():
    require(Q(109, 100) < L3 < U3 < Q(11, 10), "log 3")
    require(U2 < Q(7, 10) and log_bound(7)[0] > Q(19, 10), "log bounds")
    ratio = Q(109, 100)*2*Q(99, 100)/(C*Q(5, 2))
    require(ratio == Q(14388, 10000), "coefficient")
    require(ratio-Q(28, 3**7) > Q(14, 10), "(13)")
    require(1/ratio < Q(696, 1000), "(19) mass")
    require(Q(12*7**2, 8*3**7) < Q(34, 1000), "(19) degree")
    for n in range(7, 21):
        h, q = 3**n, 2**n
        g = q//2
        k = low_bits(n)
        B = 2**(k-1)
        a = (-pow(3, n, 2**k)) % 2**k
        sizeF = ((h-1)//q + 1)//2
        sizeU = (2*sizeF-1-a)//(2**k)+1
        sizeW = g//B-sizeU
        require(sizeW > 0 and B*4 <= g, ("size", n))
        require(((-h) % q < Q(h, q)) == ((-h) % q <= 2*sizeF-1), "endpoint")
        M = h*h-4
        phiM = phi(h-2)*phi(h+2)
        require(Q(M, phiM) <= Q(5, 2)*(1+log_bound(n)[0]), ("(11)", n))
        Klo = L3*g*phiM/C
        require(Klo/sizeW-4*n*h > Q(7, 5)*h*h, ("(13)", n))
        require(n*h*U2/L3 < h*h, "lambda")
        require(h*h*sizeW/Klo < Q(696, 1000), "threshold")
    require(low_bits(2**31) == low_bits(12_000_000_000) == 7, "7 bits")


def check_progression():
    frac = Q(1)
    for p in (5, 7, 11, 23, 29, 47, 53, 59):
        require(all(p % d for d in range(2, p) if d*d <= p), "primality")
        require(pow(9, 17_325_227, p) == 4, ("residue", p))
        require(pow(9, 20_030_010, p) == 1, ("period", p))
        frac *= Q(p-1, p)
    require(frac == Q(79872, 146969) < Q(544, 1000), "product")
    bound = Q(11, 6)*Q(544, 1000)/(1-2*Q(3, 4)**50) + Q(1, 3**100)+Q(50, 3**50)
    require(bound < 1, "(15)")


def check_cross(n, k, a):
    q, h = 2**n, 3**n
    F = list(range(1, (h-1)//q+1, 2))
    W = [z for z in range(a, q, 2**k) if z*q >= h]
    outside = [f for f in F if (f-a) % (2**k)]
    require(len(W) > 0, "empty W")
    pair_sum = sum(gcd(f-z, q) for z in W for f in outside)
    count_sum, total = 0, 0
    for j in range(1, k):
        u = (a+2**j) % (2**(j+1))
        mj = (2*len(F)-1-u)//(2**(j+1))+1
        count_sum += 2**j*mj
        total += mj
    require(total == len(outside), "residue counts")
    require(count_sum*len(W) == pair_sum, ("(16)", n, k, a))
    require(abs(count_sum-(k-1)*len(F)) <= 2**k-2, ("(17)", n, k, a))
    return len(W)*len(outside)


def main():
    check_parameters()
    check_progression()
    matrices = check_projections()
    cases = pairs = inside = outside = 0
    for n in range(7, 15):
        for k in sorted({2, 3, 4, 5, low_bits(n)}):
            for a in range(1, 2**k, 2):
                pairs += check_cross(n, k, a)
                cases += 1
                for x in range(a, 2**n, 2**k):
                    if x*2**n < 3**n:
                        inside += 1
                    else:
                        outside += 1
    print("PASS: formulas (5), (6), rank filling and (10):", matrices, "nonzero maps")
    print("PASS: (16)-(17):", cases, "blocks and", pairs, "ordered pairs")
    print("Synthetic starting-label counts, inside and outside F:", inside, outside)
    print("PASS: parameter checks n=7..20 and progression (14)-(15).")
    print("k at 2^31 and 12000000000:", low_bits(2**31), low_bits(12_000_000_000))
    print("No SAC slope and no instance of the unknown bound (19) was computed.")


if __name__ == "__main__":
    main()
