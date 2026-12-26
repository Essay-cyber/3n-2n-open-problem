"""Exact arithmetic checks for Waring_Shift_Squares_20261226.md.
Python >= 3.9, standard library only. No scan for Waring exceptions.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb, gcd, isqrt

N0 = 3_200_000_000


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def log_bounds(q):
    """Bounds for ln(q), q >= 1, by binary scaling and atanh."""
    q = F(q)
    check(q >= 1, "log domain")
    shift = 0
    while q >= 2:
        q /= 2
        shift += 1

    def local(x):
        z = (x - 1) / (x + 1)
        a = z
        s = F(0)
        for i in range(34):
            s += 2 * a / (2*i+1)
            a *= z*z
        return s, s + 2*a/(69*(1-z*z))

    l, h = local(q)
    l2, h2 = local(F(2))
    return l + shift*l2, h + shift*h2


def check_constants():
    n = N0
    L, U = log_bounds(n)
    l2, u2 = log_bounds(2)
    l3, u3 = log_bounds(3)
    L0 = F('21.8')
    check(3*F('0.7501')**4 < F('0.95') and 2*F('0.95')**16 < 1, "local gap")
    check(L0 < L < U < 22, "range of ln N0")
    check(n/U > 10**8 and U*U/n < F('0.001'), "X and log loss")
    check(F('0.405') < l3-u2 and u3-l2 < F('0.4055'), "ln(3/2)")
    check(l3-u2 > F('0.39') and u3-l2 + u2/n < F('0.406'), "height of Y")
    check(F('0.94') * (1 + 5*u2/L0) < F('1.09') < (1-F(4,n))*l3,
          "truncation threshold")
    check(L0 - F('1.1') > F('0.949')*L0, "proportion")
    check(1+F('1.2762')/L0 < F('1.06'), "prime count coefficient")
    check(F(110,47) > F(7,3) and F('1.101')/(F('1.101')-F('0.469')) > F('1.74'),
          "binomial ratios")
    lo = F('0.469')*log_bounds(F(7,3))[0] + F('0.63')*log_bounds(F('1.74'))[0]
    check(lo > F('0.746') and F('1.06')*u2 < F('0.735'), "entropy gap")
    check(F('1.101') + F(1,10**8) < L0 and F(3,10**8) < F('0.001'), "floors")
    check(F('0.39') + F('1.101') < (1-2*F('0.406'))*L0, "polynomial height")
    check(F('1.101') + F('0.406') + u2/n < F('1.51'), "linear height")
    check(2/L0 < F('0.218') and F(2,3)*(2-F(1,10**8)) > F('1.06')+F(1,10**8),
          "window comparison model")
    check(4*F('0.7') < F('0.02')*isqrt(n) and 32 < 3**4, "geometric degree")
    check(n*L0**2 > (4*270)**4, "size before floor d")
    check(F(1,16)*(1+F(1,270))*u3 < F('0.07'), "low-order product")
    check(F(1,4)*(F(1,2)-(2*u2+1)/L0) > F('0.097'), "factorial comparison")
    check(F('0.01')*isqrt(n) > 3, "matching rounding")
    check(F(1,4)*F(269,270)*F(46,10)>1 and F(46,10)**2<L0, "d lower bound")
    check(F(1,100)*isqrt(n)>U and F(1,4)*F(1,10)<F('0.7'), "d<k")
    check(F('0.39')*n > U + 2*u2, "comparison precision positive")

    def floor_q(x):
        return x.numerator // x.denominator
    r = floor_q(F('0.47')*n/U)
    b = floor_q(F('1.1')*n/U)+1
    k = isqrt(49*n//100)
    d = 0
    while (d+1)**4 <= n*L**2/256:
        d += 1
    check(r == floor_q(F('0.47')*n/L) and b-1 == floor_q(F('1.1')*n/L),
          "boundary r,b")
    check(d**4 < n*L**2/256 < n*U**2/256 < (d+1)**4, "boundary d")
    print(f"At n={n}: r={r}, ceil(1.1X)={b}, k={k}, d={d}.")
    print(f"Conditional lower count in 1..n: {n-b+1}.")


def product(xs):
    v = 1
    for x in xs:
        v *= x
    return v


def multiply(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def polynomial_check(ts, B, A):
    """Check the independent coefficient recursion and the modular square root."""
    e = len(ts)//2
    M = max(ts)
    check(len(set(ts)) == len(ts) == 2*e and (32*M)**(2*e) < B, "test hypothesis")
    D = [1]
    for t in ts:
        D = multiply(D, [1,t])
    K = 4**e
    P = [K]
    for j in range(1, e+1):
        c = K*K*D[j] - sum(P[i]*P[j-i] for i in range(1,j))
        check(c % (2*K) == 0, "integrality")
        P.append(c//(2*K))
    E = [u-K*K*v for u,v in zip(multiply(P,P),D)]
    check(not any(E[:e+1]) and any(E[e+1:]), "first nonzero coefficient")
    check(sum(map(abs,P)) <= (16*M)**e, "P bound")
    check(sum(map(abs,E)) < (32*M)**(2*e) < B, "E bound")
    T = sum(c*B**j*A**(e-j) for j,c in enumerate(P))
    Z = product(A+t*B for t in ts)
    check(gcd(T,B) == 1 and (T*T-K*K*Z) % (B**(e+1)) == 0, "local identity")
    check(T*T != K*K*Z and isqrt(Z)**2 != Z, "non-square")
    check(abs(T)+K*(isqrt(Z)+1) < B**(e+1), "archimedean check")


def comparison_example(n):
    """Use small n only to test the construction, without imposing the theorem's cutoff."""
    L, U = log_bounds(n)
    x = F(3**n, 2**n)
    K = (2*n)//U
    check(K == (2*n)//L, "floor of 2X")
    s = (x*L//(4*n)).bit_length()-1
    check(s == (x*U//(4*n)).bit_length()-1 and s > 0, "example s")
    step = 2**s
    start = int(x/2)+1
    first = start + (-3**n-start) % step
    primes = [p for p in range(2,n+1) if all(p%d for d in range(2,isqrt(p)+1))]
    hits = 0
    for j in range(K):
        a = first + j*step
        check(x/2 < a < x and (3**n+a)%step == 0, "progression")
        if not a%3 or (a+3**n) % (2**n) == 0:
            continue
        hits += all((a+3**(n-2*i))%p for i,l,u in [(1,326,648),(2,218,315)]
                    for p in primes if l*n < 1000*p <= u*n)
    check(hits > 0, "empty windows")
    print(f"Comparison example n={n}, s={s}: {hits}/{K} with both windows empty, "
          "3 coprime and full precision excluded.")


def check_aggregation():
    # Algebra test only. The error here is not required to be small.
    n = 15
    Y = 439
    A = 2**n*Y - 3**n
    check(A > 0 and gcd(A,Y) == 1, "toy coprimality")
    R = 1
    for t in range(1,n+1):
        if t in (1,9,81):
            continue
        v = A+t*3**(n-4)
        factors = []
        p = 2
        while p*p <= v:
            exponent = 0
            while v%p == 0:
                exponent += 1
                v //= p
            if p > n and exponent%2:
                factors.append(p)
            p += 1
        if v > n:
            factors.append(v)
        if not factors:
            continue
        p = max(factors)
        c = (81-t)*pow(2**n*t,-1,p)%p
        check(R%p and c and (Y+c*A)%p == 0, "CRT direction")
        R *= p
    check(R > Y**2 and A*Y < R and gcd(R,Y)==1, "toy modulus")
    a = R*pow(A,-1,Y)%Y
    b = (R-a*A)//Y
    check(a*A+b*Y == R and a>0 and b>0, "unit evaluation")


def tests():
    count = 0
    for e in range(1,6):
        B = 3**(11*e)
        for ts in combinations(range(10),2*e):
            for A in (1,2,5,(B-1)//2,B-1):
                polynomial_check(ts,B,A)
                count += 1
    print(f"{count} truncated series tests passed, including t=0.")

    # A small model of the geometric family. No Waring assumption here.
    n, k = 145, 6
    B = 3**(n-2*k)
    ts = [9**j for j in range(k)]
    for e in range(1,k//2+1):
        for subset in combinations(ts,2*e):
            polynomial_check(subset,B,17)
    # A finite check of the binomial mode estimate.
    for b in range(2,60):
        for r in range(1,b):
            check((b+1)*comb(b,r)*r**r*(b-r)**(b-r) >= b**b, "binomial mode")
    print("Geometric and binomial tests passed.")
    for n in (101,157,257,521):
        comparison_example(n)
    check_aggregation()
    print("Common evaluation test passed.")


if __name__ == "__main__":
    check_constants()
    tests()
    print("OK. The external prime bound and the general proofs are not machine-verified.")
