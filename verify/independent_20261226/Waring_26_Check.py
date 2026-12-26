"""Rational checks for Waring_26_Blocks_20261226.md (Python 3.9+, stdlib).

With an optional block_log.csv argument, check the coverage and inequalities,
and recompute only small slices. The large slices need a separate GMP replay.
No candidate search. Run without -O or with -O, the checks are identical.
"""
import csv
import sys
from fractions import Fraction as Q
from itertools import product
from math import ceil, factorial, prod
from pathlib import Path

N0 = 3_200_000_000
BETA = Q(".630929")
MU = Q(".00013")
GAP = Q("1.2616")
LOG3 = Q("1.098")
COST = 24 * (16 * Q("1.69") + 4 * 260)


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def log_bounds(x):
    """Natural log via the atanh series with an upper geometric tail."""
    z = (Q(x)-1)/(Q(x)+1)
    check(0 <= z < 1, "log domain")
    m = 36
    a = 2*sum(z**(2*i+1)/(2*i+1) for i in range(m))
    return a, a+2*z**(2*m+1)/((2*m+1)*(1-z*z))


def base_checks():
    lo2, hi2 = log_bounds(2)
    lo3, hi3 = log_bounds(3)
    check(lo3 > LOG3 and hi2 < Q(".694"), "log estimates")
    check(lo2/hi3 > BETA and hi2/lo3 < Q(".631"), "beta")
    check(Q(1, 7500)/lo3 < MU, "mu")
    check((2*BETA-1-MU-(GAP-1))*N0 > 1, "gap")
    check(207*Q(".694")*Q("1.69") < 250, "pigeonhole")
    check(250+Q(".694")*Q("1.69") < 253 < 260, "height costs")
    check(COST < 25609, "arithmetic Bezout")
    check(3**1000 < 2**1585 and 151**100 < 2*150**100, "prefix powers")
    check(Q(".00875")*8003 > 64, "two-sided prefix margin")


def shorter_argument():
    step = Q(".0981")
    theta = Q(".2969")
    gap = Q("10.2")
    check(GAP**10 > gap and gap*step > 1, "shorter 30-block estimate")
    cuts = [0, step, 2*step, 3*step, theta]
    for i, t in enumerate(cuts[1:], 1):
        B = prod(t-x for x in cuts[:i])
        check(B*LOG3*N0/Q("1.5") > COST, "30-block height")
        if i < 4:
            check(B == factorial(i)*step**i, "30-block multiplicity")


def map_checks():
    check(1-BETA/5 < Q(".874") and BETA-MU > Q(".63079"), "real exponent")
    check(Q(".9")+Q(".001")+Q(".05")/BETA < 1, "translated coefficients")
    check(Q(".05") < BETA-MU-Q(".001"), "real leading term")
    check(Q(".631")/1000 == Q(".000631"), "height allowance")

    def orders(d, sigma=None, c=Q(".05"), alpha=Q(".874")):
        if sigma is None:
            sigma = (1-2*c)*d-Q(".001")
        return (sigma-c, (Q(".63079")*sigma-c-Q(".001"))/alpha,
                (Q(".6309")*sigma-c-Q(".000631")*(d+1))/Q("1.000631"))

    def surplus(d, **kw):
        return sum(orders(d, **kw))-2*d-1

    check(surplus(11) > Q(".118") and surplus(12) > surplus(11), "d>=11")
    for d in range(1, 11):
        e = tuple(map(ceil, orders(d)))
        if d == 1:
            check(e == (1, 1, 1), "linear")
        elif d == 3:
            check(e[0] == 3 and sum(map(ceil, orders(3, Q("2.95")))) > 7, "cubic")
        else:
            check(sum(e) > 2*d+1, "ramification, d=%d" % d)
    elem = dict(c=Q(".01"), alpha=1)
    check(surplus(5, **elem) > Q(".043") and
          surplus(6, **elem) > surplus(5, **elem), "elementary map bound")
    check(Q("4.9")-Q(".01") > 4, "degree at least five")


def check_all_ranks(m):
    """Enumerate all loopless matroid ranks on m<=4 labelled coordinates.

    Increment choices establish monotonicity; test diminishing returns, the
    cut count, and the rank-one decomposition in the equality case.
    """
    full = (1 << m)-1
    masks = [u for u in range(1, full+1) if u & (u-1)]
    count = 0
    for choices in product((0, 1), repeat=len(masks)):
        r = [0]+[1]*full
        for mask, increment in zip(masks, choices):
            r[mask] = r[mask & (mask-1)]+increment
        if any(r[u]+r[v] < r[u | v]+r[u & v] or r[u] > r[u | v]
               for u in range(full+1) for v in range(full+1)):
            continue
        count += 1
        cuts = [(1 << i)-1 for i in range(m+1)]
        diff = [r[u]+r[full ^ u]-r[full] for u in cuts]
        right = [i for i in range(1, m+1)
                 if r[full ^ cuts[i-1]] > r[full ^ cuts[i]]]
        check(all(diff[i] >= (i not in right) for i in range(1, m+1)), "cut")
        if sum(diff) == m-r[full]:
            p = 0
            for i in right:
                check(diff[i] == 0 and r[cuts[i] ^ cuts[p]] == 1, "block rank")
                p = i
    check(count == {2: 2, 4: 27}[m], "loopless rank count")
    print("Loopless rank functions in dimension", m, "=", count)


def parameters(m):
    if m == 4:
        gaps = list(map(Q, ("6.415", "8.095", "8.095")))
        t = list(map(Q, ("0", ".078", ".1833", ".2951", ".2969")))
        b, r, c, u = Q("1.214"), Q("1.454"), Q("1.5"), Q(0)
        volume = lambda x: (x**4-3*(x-1)**4)/24
        check(GAP**8 > gaps[0] and GAP**9 > gaps[1], "8+9+9")
        expect = Q(".0000307488")
    else:
        gaps = [Q("4.9")]
        t = list(map(Q, ("0", ".1025", ".104")))
        b, r, c, u = Q(".706"), Q(1), Q(1), Q(".18")
        volume = lambda x: x*x/2
        check((GAP*(1+u))**4 > gaps[0], "four long blocks")
        expect = Q(".00028110208")
    check(c+1/(gaps[0]-1) < Q("1.69"), "degree sum")
    slack = volume(r)-2*volume(b)
    check(slack > 0 and volume(b)/slack < 207, "volume")
    margin = ((2*BETA-MU)*(1+u))*(b-t[m])+t[m]-r
    check(margin == expect and margin*LOG3*N0 > 253, "evaluation")
    print("m =", m, "volume ratio =", volume(b)/slack, "margin =", margin)
    for s in range(1, m+1):
        B = prod(t[s]-x for x in t[:s])
        check(B*LOG3*N0/c > 31000 > COST, "constant projection")
        if s == m:
            continue
        U = factorial(s)/(B*prod(gaps[:s]))
        check(U < 2, "projection has degree one")
        check(24*c*(16*Q("1.69")+s*260)*U/factorial(s) < 21000, "mixed height")
        check(U*max(gaps) < 17 and c*U*max(gaps) < 25, "map ratio and degree")
        print("  s =", s, "U =", U, "< 2")
    check(50 < 2**6 and 6*Q(".694") < 5, "ln(50) < 5")
    check(49*(21000*17+24*5+24*5+5)+5 < Q(".01")*LOG3*N0, "interpolation")


def check_log(path):
    previous = 4095
    split = False
    total = 0
    small = 0
    with Path(path).open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            start, end, h = (int(row[key]) for key in ("N", "E", "H"))
            w = int(row["upper64_hex"], 16)
            check(previous+1 == start <= end, "log continuity")
            check((1585*end-1000*start+999)//1000 == h < start-64, "block bound")
            check(0 <= w < 2**64-1, "stored slice")
            if start <= 50_000:
                check((3**end >> (start-64)) % 2**64 == w, "small slice")
                small += 1
            if start >= 8003:
                split |= start == 8003
                check(w > 0 and 4*end <= 5*start, "two-sided block")
            previous = end
            total += 1
    check(split and previous >= N0-1, "range overlap")
    print("Log:", total, "blocks, 4096 through", previous, "-", small,
          "small slices recomputed. Large slices and direct prefix separate.")


if __name__ == "__main__":
    base_checks()
    shorter_argument()
    map_checks()
    for m in (4, 2):
        parameters(m)
        check_all_ranks(m)
    if len(sys.argv) == 2:
        check_log(sys.argv[1])
    print("PASS: numerical inequalities for 26 blocks and 4 long blocks.")
