"""Arithmetic and small artificial tests for Waring_2adic_Window_20261226.md.
Python 3.9+, no external dependencies. This is not a formal proof or a scan.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod

N = 3_200_000_000
hmin = 3_500_000_000


def require(ok, name):
    if not ok:
        raise ArithmeticError(name)


def bounds(x):
    """ln x, for 1 <= x <= 3, from the atanh series."""
    z = (Q(x)-1)/(Q(x)+1)
    m = 44
    l = 2*sum(z**(2*i+1)/(2*i+1) for i in range(m))
    return l, l+2*z**(2*m+1)/((2*m+1)*(1-z*z))


def logs(x):
    x = Q(x)
    i = 0
    while x >= 2:
        i += 1
        x /= 2
    require(x >= 1, "log domain")
    a, b = bounds(x)
    c, d = bounds(2)
    return a+i*c, b+i*d


def real_point():
    l2, u2 = bounds(2)
    l3, u3 = bounds(3)
    require(u2 < Q(".694") and l3*N > hmin, "base heights")
    require(l2/u3 > Q(".630929") and Q(".956")*l2/u3 > Q(".6026"),
            "2-adic threshold")
    require(64*u2/hmin+Q(4,20000) < Q(".00021"), "twisted coefficients")
    for e in range(1,33):
        a, L = 6*e, 10*e
        J = (L+Q(1,2))*Q(".00021")+Q(6+2*L,hmin)
        require(J < Q(".0023")*e, "Taylor coefficient bound")
        require(Q(4*e-1,e+2)*(J+Q(2,hmin)) < Q(".0094")*e, "linear system")
        require(Q(".0094")*e+J+Q(6,hmin) < Q(".012")*e, "U,V bound")
        require(Q(".024")*e+Q(".00021")+Q(1,hmin) < Q(".025")*e < 1,
                "rational root bound")
        require(Q(".012")*e+Q(".000105")+Q(a+1,hmin) < Q(".013")*e,
                "factor bound")
        for j in range(5*e+1):
            require(Q(".630929")*(L-j)-(a-j) >= Q(".309")*e, "full gain")
            require(Q(".6026")*(L-j)-(a-j) >= Q(".026")*e, "weak gain")
    require(3**100000 > 2**158496, "partial exponent")
    require(Q(".00006")*N*l2 > 2*logs(N)[1]+3, "partial count")


def sieve_constants():
    l2, u2 = bounds(2)
    l3, u3 = bounds(3)
    a, b = logs(N)
    require(a > 21 and b < 22, "N endpoint")
    require(1-(logs(22)[1]+1)/21 > Q(".8"), "factor count")
    require(u3-l2 < Q(".406") and l3-u2 > Q(".405"), "x exponent")
    require(Q(".4")-Q(".3")*u3-Q(4,N) > Q(".070"), "K lower")
    require(Q(".4")-Q(".3")*l3+Q(4,N) < Q(".071"), "K upper")
    mass = Q(322,3*326)+Q(97,3*218)+Q(2000,N)*(Q(1,326)+Q(1,218))
    require(mass < Q(".478") and mass+Q(2,N) < Q(".5"), "window mass")
    require(u2/21 < Q(".034"), "inclusion exclusion")
    require(Q(218*N,218*N-1000)<Q("1.001") and mass*Q("2.001") < Q(".957"), "two families")
    require(Q(".043")-Q(1,30) > Q(".009"), "double window leftover")
    require(3*b+10 < Q(".036")*N, "coprimality margin")
    require(Q(".4")*l3-Q(".406") > b/N, "square spacing")
    require(logs(Q(65,100)*N)[0] > 21, "pi denominator")
    require(4*u2+Q(22,isqrt(800_000_000)) < 3, "elementary prime bound")
    smooth = Q("1.95")*u2/21+b/N
    require(smooth < Q(".065"), "smooth classes")
    require(Q(1,2)*(1+Q(1,N**5)+Q(1,N**11)) < Q(".51"), "Weil fraction")
    loss = 12*b*(1+12*b)+6
    require(loss < Q(".001")*N, "excluded primes")
    require(Q(".039")/Q(".51")-Q(".071") > Q(".005"), "larger sieve")
    require(Q(".04")/Q(".005") == 8 and b+4 < Q(".001")*N, "per polynomial")
    require((Q(1,32)+Q(2,N))*u2+Q(".041") < Q(".063"), "subsets")
    forms = (Q(5,N)+65*(Q(".00021")*u3+u3/N))+Q(".041")
    require(forms < Q(".057"), "homogeneous forms")
    require(b+9 < Q(".001")*N, "fixed depth leftover")
    print("Window reciprocal mass upper bound:", mass)
    print("Fixed-depth smooth and form losses below 0.065n and 0.057n.")


def moving_depth():
    l2,u2 = bounds(2)
    l3,u3 = bounds(3)
    a,b = logs(N)
    L = Q(N,1)/b
    require((l3-u2-2/a)/u3-Q(1,N) > Q(".28"), "j_star")
    require(2/a < Q(".28") and b*b < N, "shift coverage")
    require(4 < Q(".01")*L and b+2 < Q(".006")*L, "volume and IE")
    require(logs(Q(20,13))[1] < Q(".03")*a, "prime denominator")
    require(Q("1.95")*u2/Q(".97")+b/L < Q("1.40"), "smooth at j_star")
    require(12*b*(1+12*b)+6 < Q(".01")*L, "large sieve loss")
    require(Q("1.14")/Q(".51")-2 > Q(".23"), "larger sieve denominator")
    require(Q("1.15")/Q(".23") == 5 and b+3 < Q(".01")*L, "per relation")
    require((L+2)*u2+1 < Q(".70")*L and 65*(b+1)+1 < Q(".70")*L,
            "subset count")
    require(b+9 < Q(".09")*L, "moving depth leftover")
    print("At n0, j_star/n is between",
          float((l3-u2-2/a)/u3-Q(1,N)), "and", float((u3-l2-2/b)/l3))


def v3(x):
    count=0
    while x and x%3==0:
        x//=3
        count+=1
    return count


def window_primes(n):
    def prime(p):
        return p>1 and all(p%d for d in range(2,isqrt(p)+1))
    return [(i,p) for i,lo,hi in ((1,326,648),(2,218,315))
            for p in range(lo*n//1000+1,hi*n//1000+1) if prime(p)]


def arithmetic_examples():
    # Fixed synthetic quotients, not the Waring sequence.
    cases=empty=0
    for n,Y,j in [(90,100003,12),(121,111113,15),(173,111119,16)]:
        C=2**n*Y
        b=2*3**(j+1)
        a=(C-3**j)%b
        require(a%2==1 and gcd(Y,3)==1, "sample setup")
        primes=window_primes(n)
        for t in range(180):
            A=a+b*t
            X=C-A
            require(X>0 and v3(X)==j and X+A==C, "parameter line")
            require(gcd(A,X)==gcd(A,Y), "primitive reduction")
            for i,p in primes:
                u=A+X//9**i
                require((u%p==0)==(((9**i-1)*A+C)%p==0), "window rewrite")
            if gcd(A,Y)==1 and all((A+X//9**i)%p and (A+3**(n-2*i))%p for i,p in primes):
                empty+=1
            cases+=1
    require(empty>0, "no empty examples")
    print("Artificial progression points:",cases,"coprime and both P=1:",empty)


def character_examples():
    # Small finite-field tests of the character-sum inequality for products
    # of distinct factors. No finite test proves the general bound.
    count=0
    for p in (29,43,101):
        for m in range(1,6):
            for roots in combinations(range(7),m):
                residues=[prod(x-r for r in roots)%p for x in range(p)]
                chars=[pow(y,(p-1)//2,p) for y in residues]
                S=sum(-1 if x==p-1 else x for x in chars)
                require(S*S <= (m-1)**2*p, "character sum")
                require(2*sum(x in (0,1) for x in chars)==p+S+m, "root count")
                count+=1
    print("Small character-sum checks:", count)


if __name__=="__main__":
    real_point()
    sieve_constants()
    moving_depth()
    arithmetic_examples()
    character_examples()
    print("PASS. No search over actual Waring indices.")

