"""Exact checks for Waring_75_Blocks_20261226.md. Python 3, stdlib only.

Run: python3 Waring_75_Check.py
Optionally add the path to block_log.csv to check its continuity and bounds.
The optional check does not authenticate the stored large slices.
No scan of the Waring sequence is performed.
"""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import csv
import sys


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def volume(x):
    """Volume in the unit 4-cube cut by sum(t_i)<x."""
    return sum((-1)**i * comb(4, i) * max(x-i, 0)**4 for i in range(5)) / 24


def integral(u, v, a0, a1, c):
    """Integral of (a0 + a1*t)*(c-t)^3/6 from u to v."""
    return sum(
        (-1)**j * comb(3, j) * c**(3-j) *
        (a0*(v**(j+1)-u**(j+1))/(j+1) + a1*(v**(j+2)-u**(j+2))/(j+2))
        for j in range(4)
    ) / 6


def log_bounds(x, terms=45):
    """Bounds for log(x), x>=1, by the atanh series with geometric tail."""
    require(x >= 1, "log argument")
    z = (x-1)/(x+1)
    lower = 2*sum(z**(2*i+1)/(2*i+1) for i in range(terms))
    tail = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return lower, lower+tail


def gb(n, j):
    return comb(n, j) if n >= 0 else (-1)**j*comb(j-n-1, j)


def check_centering():
    # Check the triangular identity and the Fibonacci upper bounds.
    fib = [0, 1]
    for i in range(66):
        fib.append(fib[-1]+fib[-2])
    checks = 0
    for d in (1, 2, 3, 4, 5, 8, 11, 17, 32, 49, 64):
        for j in range(d+1):
            s = (d-j)//2
            bound = comb((d+j+1)//2, j)
            require(bound <= fib[d+2], "Fibonacci bound")
            for k in range(d+1):
                value = gb(k-s, j)
                require(abs(value) <= bound, "centered coefficient")
                require(value == sum(gb(-s, j-r)*comb(k, r) for r in range(j+1)),
                        "Vandermonde translation")
                checks += 1
    return checks


def main():
    a, b, c, theta = map(Q, ("2.675", "1.115", "1.085", ".24"))
    beta0 = Q(".6309")
    require(2**10000 > 3**6309, "beta > .6309")
    l2, u2 = log_bounds(Q(2))
    l3, u3 = log_bounds(Q(3))
    require(l3 > Q("1.098") and u2 < Q(".694"), "log bounds")
    require(l2/u3 > beta0, "beta by log series")
    l, u = log_bounds(Q(5, 4))
    require(u/2 < Q(".112") and u/2+2*u2 < Q("1.5"), "small j")
    phi_upper = Q(16181, 10000)
    require(phi_upper**2 > phi_upper+1 and log_bounds(phi_upper)[1] < Q(".482"),
            "Fibonacci growth")
    gap = 4**2*5/theta
    const = Q(7*4*factorial(4)**2*4**4, 2)/theta**4
    require(gap == Q(1000, 3) and const == Q(5600000000, 9), "Roth constants")
    eta = 1-volume(a)-volume(b)-volume(c)
    J = integral(Q(0), Q(1, 5), Q(".112"), Q("1.5"), c)
    J += integral(Q(1, 5), Q(1), Q(".482"), Q(0), c)
    require(eta > Q(".00445") and J < Q(".020266"), "dimension and integral")
    tail = 1/(gap-1)
    ratio = (J+Q(".482")*volume(c)*tail)/eta
    require(ratio < Q("4.565"), "row cost versus surplus")
    n0 = 3_200_000_000
    require(const*(1+tail+Q("4.60")) < n0*Q("1.098"), "nonvanishing height")
    require(a+theta-4 == -c and b+c-2*theta == Q("1.72"), "derivative exponents")
    delta0 = a+beta0*(b+c)-4-(2*beta0-1)*theta
    require(delta0 == Q(".000148"), "lower margin")
    require(n0*delta0*Q("1.098") > 6, "strict product contradiction")
    require(Q("4.59") + (1+tail)*u2 < 6, "evaluation height")
    require((2*beta0)**25 > gap, "25 gaps cover the Roth ratio")
    extra = Q(".00013")
    require(Q(1, 7500)/l3 < extra < 2*beta0-1, "two-sided exponent")
    margin = delta0-(b-theta)*extra
    require(margin == Q(".00003425") and margin*n0*l3 > 6, "two-sided margin")
    require(2*beta0-1-extra == Q(".26167"), "two-sided gap")
    require((2*beta0-1-extra-Q(".2616"))*n0 >= 1, "two-sided separation")
    require(Q("1.2616")**25 > gap, "two-sided windows")
    require(151**100 < 2*150**100 and Q(".00875")*8003 > 64, "finite two-sided bound")
    print("Two-sided margin above zero >", margin)
    print("Surplus volume =", eta)
    print("Piecewise integral upper bound =", J)
    print("Height cost bound =", ratio, "< 4.565")
    print("Margin above zero >", delta0)
    print("Centered coefficient checks =", check_centering())
    print("Checked parameters: 3 windows x 25 starts = 75 starts for n >= 3,200,000,000.")
    if len(sys.argv) == 2:
        previous = 4095
        split = False
        require(3**1000 < 2**1585, "power comparison")
        with Path(sys.argv[1]).open(encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                start, end, h = (int(row[key]) for key in ("N", "E", "H"))
                w = int(row["upper64_hex"], 16)
                require(previous+1 == start <= end, "log continuity")
                require((1585*end-1000*start+999)//1000 == h < start-64, "block bound")
                require(0 <= w < 2**64-1, "stored slice")
                if start >= 8003:
                    split |= start == 8003
                    require(w > 0 and 4*end <= 5*start, "two-sided block")
                previous = end
        require(split and previous >= n0-1, "range overlap")
        print("Log metadata cover 4096 through", previous,
              "(stored slices and prefix require separate verification).")


if __name__ == "__main__":
    main()
