"""Rational constant checks for Waring_Quadratic_20261226.md, Python 3.9+.
No third-party packages. This checks arithmetic and small polynomial models.
It does not certify geometric arguments or search for Waring exceptions.
"""
from fractions import Fraction as Q
from math import ceil, factorial, isqrt, prod
from itertools import combinations

N = 3_200_000_000
HLOG = 3_500_000_000
beta = Q(".630929")
mu = Q(".00013")
gap = Q("1.2616")


def verify(ok, label):
    if not ok:
        raise ArithmeticError(label)


def log_interval(x):
    """atanh series with positive tail for x >= 1."""
    z = (Q(x)-1)/(Q(x)+1)
    n = 40
    t = 2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    return t, t+2*z**(2*n+1)/((2*n+1)*(1-z*z))


def base():
    l2, u2 = log_interval(2)
    l3, u3 = log_interval(3)
    verify(l3 > Q("1.098") and l3*N > HLOG and u2 < Q(".694"), "logs")
    verify(l2/u3 > beta and u2/l3 < Q(".631"), "beta")
    verify(Q(1,7500)/l3 < mu and beta-mu > Q(".63079"), "mu")
    verify((2*beta-mu-gap)*N > 1, "gap")
    verify(1-beta/5 < Q(".874"), "Habsieger conversion")


def shifts():
    k = isqrt(N//2)-1
    verify(k == 39999 and 32 < 3**4, "power shifts")
    # Growth inequalities are monotone beyond these endpoints.
    s = isqrt(N)//2-1
    verify(s >= 28000 and Q(1,4)+Q(1,2*isqrt(s))+Q(2,s) < Q(".26"), "orders")
    verify(Q(".74")*(Q(1,4)-Q(1,N)-Q(1,2*isqrt(N))) > Q(".18"), "many indices")
    # e < 11/4 by summing 1/j! through j=4 and bounding the tail.
    verify(sum(Q(1, factorial(i)) for i in range(5))+Q(1,100) < Q(11,4),
           "exp(1) upper bound")
    M = N//4
    verify(Q(11,4)**20 < M < 2**30, "ln M lower bound")
    verify(30*Q(".694")/isqrt(M)+4*Q(".694") < 3, "pi(M)")
    verify(30*Q(".694")/M < Q(".01"), "ln M / M")
    verify(1+(3*M+Q(".02")*M)*Q("1.175") < (4*M-4)*Q("1.098"), "affine")
    verify((Q(".85")*M-1)*20 > 4*(4*M+3), "log product")
    print("At n0: k =", k, "distinct odd prime lower bound =", k-2,
          "block size =", s, "order threshold =", isqrt(s)//2)


def quadratic():
    verify(34 < Q(".000001")*HLOG, "chart substitution")
    verify(2*Q(".000101")+Q(2,HLOG) < Q(".00021"), "discriminant")
    for e in range(1, 33):
        a, L = 6*e, 10*e
        b = Q(".00021")
        hj = (L+Q(1,2))*b + Q(6+2*L,HLOG)
        verify(hj < Q(".0023")*e, "series")
        verify(Q(4*e-1,e+2)*(hj+Q(2,HLOG)) < Q(".0094")*e, "Pade box")
        verify(hj+Q(".0094")*e+Q(6,HLOG) < Q(".012")*e, "Pade l1")
        verify(Q(".024")*e+b+Q(1,HLOG) < Q(".025")*e < 1, "norm polynomial")
        verify(Q(".012")*e < Q(".63079")-Q(1,HLOG), "nonzero leading term")
        verify(Q(".012")*e+b/2+Q(a+1,HLOG) < Q(".013")*e, "finite absolute")
        for j in range(5*e+1):
            g = Q(".63079")*(L-j)-(a-j)
            verify(g >= Q(".3079")*e > Q(".026")*e, "local gain")

    expected = [4,5,6,7,9,9,11,12,13,14,16,17,18,19,20,21,22]
    floors = []
    for ell in range(3,33):
        r0 = ceil(Q(".721")*ell-Q(".002"))
        r2 = ceil(Q(".630")*ell-Q(".002"))
        verify((Q(".63079")*(ell-Q(".001"))-Q(".001"))/Q(".874")
               >= Q(".721")*ell-Q(".002"), "real")
        verify((Q(".6309")*(ell-Q(".001"))-Q(".001"))/Q("1.000001")
               >= Q(".630")*ell-Q(".002"), "two-adic")
        dmin = ceil(Q(sum(x+(x+1)//2 for x in (r0,r2,ell)),3))-1
        floors.append(dmin)
        verify(8*dmin >= 9*ell, "Wronskian")
        for d in range(dmin,33):
            L = d+12*ell
            K, J = 23*L, 25*(L-d)
            verify(K>J and Q(J,K-J) <= 160, "reverse bound")
            verify(Q(J,K-J)*(Q(".000101")+Q(2,HLOG)) < Q(".02"), "box")
            verify(K < 2**14 and Q(".020101")+Q(14,HLOG) < Q(".021"), "Q")
            verify(Q(130,HLOG)+24*Q(".000101")+2*Q(".021") < 1, "resultant")
            verify(d-1+12*(ell+Q(".001"))+Q(".021") < L, "divisibility")
    verify(floors[:17] == expected, "degree table")
    verify(2*gap-Q(".001") > 2 and 26**26 < 2**130, "base sizes")
    print("Wronskian lower bounds, ell=3..19:", floors[:17])


def counts(p):
    if p == 4:
        g, c, u = Q("6.4"), Q("1.5"), Q(0)
        t = list(map(Q, ("0", ".06", ".165", ".2951", ".2969")))
        caps = list(map(Q, ("2.605", "2.819", "2.536")))
        b, r = Q("1.214"), Q("1.454")
        vol = lambda z: (z**4-3*(z-1)**4)/24
        verify(gap**8 > g, "24")
    else:
        g, c, u = Q("3.25"), Q(1), Q(".18")
        t = list(map(Q, ("0", ".103", ".104")))
        caps = [Q("2.988")]
        b, r = Q(".706"), Q(1)
        vol = lambda z: z*z/2
        verify((gap*(1+u))**3 > g, "3")
    verify(c+1/(g-1) < Q("1.69"), "degrees")
    verify(0 < vol(b)/(vol(r)-2*vol(b)) < 207, "aux dimension")
    verify(207*Q(".694")*Q("1.69") < 250, "aux height")
    margin = (2*beta-mu)*(1+u)*(b-t[-1])+t[-1]-r
    verify(margin*HLOG > 253, "index")
    for s in range(1,p+1):
        B = prod(t[s]-x for x in t[:s])
        verify(B*Q("1.098")*N/c > 31000 > 24*(16*Q("1.69")+260*s), "constant")
        if s == p:
            continue
        U = factorial(s)/(B*g**s)
        verify(U < caps[s-1] < 3 < g, "degree")
        verify(U*g < 20 and c*U*g < 28, "swap")
        h = 24*c*(16*Q("1.69")+260*s)*U/(factorial(s)*factorial(p-s+1))
        verify(h < 11000 and 11000*20+32 < Q(".0001")*HLOG, "height")
        print("p =", p, "s =", s, "U =", U, "< 3")


def multiply(p,q):
    out = [0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):
            out[i+j] += x*y
    return out


def examples():
    """Direct polynomial identities on small artificial data only."""
    cases = 0
    for r in range(1,5):
        for t in combinations(range(1,10),2*r):
            P = [1]
            for i in t:
                P = multiply(P,[1,i])
            B = [Q(1)]
            for j in range(1,r+1):
                B.append((Q(P[j])-sum(B[i]*B[j-i] for i in range(1,j)))/2)
            B = [4**r*x for x in B]
            verify(all(x.denominator == 1 for x in B), "integral truncation")
            E = [x-16**r*y for x,y in zip(multiply(B,B),P)]
            verify(not any(E[:r+1]) and any(E[r+1:]), "nontrivial truncation")
            verify(sum(map(abs,E)) <= 2*(32*max(t))**(2*r), "coefficient bound")
            D = 3
            while D <= 2*(32*max(t))**(2*r):
                D *= 3
            for A in (1,-2,7,D-2):
                z = prod(A+i*D for i in t)
                verify(isqrt(z)**2 != z, "square example")
                cases += 1
    print("Synthetic square tests:",cases)


if __name__ == "__main__":
    base()
    shifts()
    quadratic()
    counts(4)
    counts(2)
    examples()
    print("PASS. Constants and synthetic cases only.")

