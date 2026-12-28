"""Exact checks for Waring_SAC_Fixed_Depth_20261228.md.

Only standard Python 3.10+ is needed. No SAC objects or proof certificates
are assumed computable. All matrix ranks are computed over Q.
"""
from fractions import Fraction as F
from math import comb, gcd
from collections import Counter


def require(cond, diagnostic):
    if not cond:
        raise ArithmeticError(diagnostic)


def matrix_rank(columns):
    """Sparse integer column elimination by fraction-free operations."""
    pivots = {}
    for vector in columns:
        col = {k: v for k, v in vector.items() if v}
        while col:
            i = min(col)
            if i not in pivots:
                pivots[i] = col
                break
            old = pivots[i]
            a, b = col[i], old[i]
            col = {k: b*col.get(k, 0)-a*old.get(k, 0) for k in col.keys() | old.keys()}
            factor = gcd(*col.values()) or 1
            col = {k: v//factor for k, v in col.items() if v}
    return len(pivots)


def defect(m, d, q, kind):
    """Dimension of the cokernel of (x+y)^q or y^q on a monomial box."""
    cols = []
    for i in range(m):
        for j in range(d):
            valid = range(q+1) if kind == "sum" else (0,)
            cols.append({(i+t, j+q-t): comb(q, t) for t in valid
                         if i+t < m and j+q-t < d})
    return m*d - matrix_rank(cols)


def strip(h, k, z):
    if z <= k-h:
        return h*z
    if z >= k+h:
        return h*k
    return h*k-F((h+k-z)**2, 4)


def strip_by_inclusion(h, k, z):
    """Independent area computation from triangular sublevel sets."""
    def cdf(t):
        return sum(sign*max(t-r, 0)**2 for r, sign in
                   [(0, 1), (h, -1), (k, -1), (h+k, 1)])/F(2)
    start = max(0, (h+k-z)/F(2))
    return cdf(start+z)-cdf(start)


def grids():
    pairs = different = flags = areas = 0
    for d in range(1, 13):
        for m in range(1, d+1):
            levels = Counter(i+j for i in range(m) for j in range(d))
            for q in range(m+d+2):
                # Count a maximal strip using the individual cells.
                top = max(sum(levels[i] for i in range(t, t+q))
                          for t in range(0, m+d))
                low_model = defect(m, d, q, "sum")
                high_model = defect(m, d, q, "y")
                require(low_model == top, (m, d, q, low_model, top))
                require(high_model == m*min(d, q), "upper model")
                require(strip(m, d, q) <= top <= high_model, "strip bracket")
                if q <= d-m or q >= m+d:
                    require(top == high_model, "exact range")
                different += (top != high_model)
                pairs += 1
                # The two sides of (10) on cells in the quotient. Indices
                # at or above an endpoint already map to zero.
                if q:
                    for i in range(m):
                        for j in range(d):
                            lhs = all(i >= e or j >= q-e for e in range(1, q))
                            rhs = any(i >= e and j >= q-1-e for e in range(q))
                            require(lhs == rhs == (i+j >= q-1), "two chains")
                            flags += 1
            for z in range(3*(m+d)+2):
                args = F(m, 4), F(d, 4), F(z, 12)
                require(strip(*args) == strip_by_inclusion(*args), "area")
                areas += 1
    return pairs, different, flags, areas


def times():
    pairs = contacts = 0
    for n in range(4, 31):
        h = [2-F(1, 3**j) for j in range(n+1)]
        require(h[0] == 1 and 1/h[-1] > F(1, 2), "end lengths")
        prod = F(1)
        for j in range(n):
            prod *= h[j]/h[j+1]
            for l in range(j+1, n+1):
                require((h[j]+h[l])/2 < 2, "strict width")
                duration = (h[l]-h[j])*3**j  # in units of log(3)
                require(duration >= F(2, 3), "step depth")
                require((duration == F(2, 3)) == (l == j+1), "threshold")
                z = F(2, 3**(j+1))
                require(strip(h[j], h[l], z) == h[j]*z, "zero image")
                pairs += 1
        require(prod == 1/h[n], "product")
        # Closed endpoints have zero measure, use open intervals here.
        for t in range(0, n+4):
            overlap = 3**n < 2*3**t and 3**t < 2*3**n
            require(overlap == (t == n), "one time atom")
            contacts += 1
    return pairs, contacts


def paths():
    labels = flips = 0
    signs = set()
    for n in range(4, 16):
        Q, H = 2**n, 3**n
        N = Q//2
        Fset = set(range(1, (H-1)//Q+1, 2))
        all_odd = set(range(1, Q, 2))
        next_set = all_odd-Fset
        # At each step, read exactly the target labels whose input survives.
        inv3 = pow(3, -1, Q)
        for step in range(n):
            next_set = {(z*inv3) % Q for z in next_set}
            require(len(next_set) == N-len(Fset), "permutation")
        require((Q-1 in next_set) == ((H-1)//(Q-1) == H//Q), "real label")
        require(pow(3, N//4, Q) == N+1 and pow(3, N//2, Q) == 1, "local degree")
        for g in all_odd:
            expected = H*g % Q
            require((g in next_set) == (expected not in Fset), "surviving label")
            signs.add(g in next_set)
            sibling = g+N if g < N else g-N
            y, z = g, sibling
            for step in range(n):
                y, z = 3*y % Q, 3*z % Q
                require(abs(y-z) == N, "lower conductor")
                flips += 1
            if expected in Fset:
                require(sibling in next_set, "opposite answer")
            labels += 1
    require(signs == {True, False}, "both outcomes must be seen")
    return labels, flips


def old_constant():
    # log 2 = 2*atanh(1/3). Use a geometric bound on the tail.
    z = F(1, 3)
    a = sum(2*z**r/r for r in range(1, 41, 2))
    upper = a + 2*z**41/(41*(1-z*z))
    require(F("0.18033688") < 1/(8*upper) < 1/(8*a) < F("0.18033689"),
            "constant height estimate")


if __name__ == "__main__":
    old_constant()
    print("model pairs, strict gaps, cell intersections, areas:", grids())
    print("layer pairs and time supports:", times())
    print("labels and lifted steps:", paths())
    print("All finite checks passed. No independent SAC evaluation.")
