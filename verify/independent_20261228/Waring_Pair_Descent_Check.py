"""Exact checks for Waring_Pair_Descent_20261227.md. Python 3.9+.

All checks are deterministic. No search over possible Waring exceptions.
The low-order polynomial checks are regression tests, not a general proof.
"""
from fractions import Fraction as F
from math import comb, gcd, isqrt


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def bounds():
    lo, hi, eps = F(".6309"), F(".631"), F(1, 10**9)
    check(3**6309 < 2**10000 < 3**6310, "bounds for beta")
    ratio = F("2.004")
    check(10**9 * ratio < 3200000000, "lower threshold for m")
    check(F(1,3) + F(".000511") * ratio < F(".3345"), "height of z")
    check((1-F(".000101")*ratio)/3 - F(".00062")*ratio > F(".331"), "pole")
    check(F(".0011") * ratio < F(".0023"), "quadratic coefficients")
    check(F(".0023") + 10*eps < F(".0024"), "fixed coefficient factors")
    check(F(".3345") - F(".331") == F(".0035"), "q0")
    check(F(".0024") + F(".3345") - lo < -eps, "first real estimate")
    check(F(".0023") + 2*eps < F(".0025"), "separation from zero")
    check(lo - F(".3345") - eps > F(".296"), "first 2-adic estimate")
    check(F(".669") + F(".0049") + F(".0024") - lo < F(".046"), "S")
    check(F(".6714") + F(".0024") - lo < F(".046"), "T")
    check(F(".092") + eps < F(".331"), "uniqueness")
    check(F(".0023") + F(".0024") + eps < F(".005"), "polynomial")
    check(F(".331") * 2 * lo > F(".3345") + eps, "k_j exceeds k_m+1")
    check(ratio/F("1.996") < 2*lo, "two incoming edges")
    for h, left, right in [(1,"1","1.34"),(2,"1.76","2.21"),(3,"2.94","3.07")]:
        for rho in [F(left), F(right)]:
            exponent = F(".046")*(h+rho) + hi*abs(rho-h)
            check(exponent <= F(".330"), (h, rho, exponent))
    low, high = F(".331")/4, F(".3345")/4 + F(".003")
    check((low, high) == (F(".08275"), F(".086625")), "r times v")
    check(7*hi < F("4.42"), "polynomial norm")
    check((2**4*F(101,100)**3)**5 < 3**13, "real Q height")
    check(F("2.05") * F(".003") / 2 + eps < F(".0031"), "t0")
    check(F(".0035") + F(".0024") == F(".0059"), "L")
    # The certified logarithm satisfies lo < beta strictly.
    check(F(".0031") + F(".3345") + F(".0073") - lo == -F(".286"), "real X")
    check((6+(F("2.6")+6*hi)/6)*high < F(".613"), "real B")
    check(eps+F(".003")+(F("4.42")/6-1)*low < -F(".018"), "real remainder")
    check(F(".613") - F(".331") - F(".286") == -F(".004"), "real J1")
    check(F(".0059") - F(".018") == -F(".0121"), "real J2")
    check(F(".0031") + F(".0023") + F(".3345") + 2*eps < F(".3401"), "X")
    check(lo - F(".0024") - F(".0059") - eps > F(".622"), "2-adic X")
    check(F("7.2")*low > F(".595"), "2-adic remainder")
    check((6+F("4.42")/20+F(".15"))*high < F(".553"), "2-adic B")
    check(max(F(".553")-F(".331")+F(".3401"), F(".556")+F(".0059"))+eps
          < F(".563") < F(".595"), "2-adic J")
    check(2*hi < F(".2")*20 and hi < F(".05")*20, "2-adic family")
    check(F(".284")+F(".046")+eps < F(".331"), "sufficient criterion")
    print("Exact bounds and the six ratio endpoints passed.")


def choose(x, n):
    result = F(1)
    for i in range(n):
        result *= (x-i)/(i+1)
    return result


def multiply(a, b):
    out = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j] += x*y
    return out


def evaluate(a, x):
    acc = F(0)
    for c in reversed(a):
        acc = acc*x+c
    return acc


def row(u, w):
    p = [comb(u+w-i,w)*choose(w+F(1,2),i) for i in range(u+1)]
    q = [comb(u+w-i,u)*choose(u-F(1,2),i) for i in range(w+1)]
    for poly in (p,q):
        check(all((c*4**i).denominator == 1 for i,c in enumerate(poly)), "4^i")
        check(sum(map(abs,poly)) <= 2**(u+w+u), "coefficient norm")
    target = u+w+1
    f = [choose(F(1,2),i) for i in range(target+1)]
    fq = multiply(f,q)
    check(fq[:target] == p+[F(0)]*w and fq[target] != 0, "order of contact")
    return p,q


def pade():
    cases = 0
    for v in range(1,21):
        u = 3*v
        p,q = row(u,v)
        p2,q2 = row(u,v-1)
        det = [x-y for x,y in zip(multiply(p,q2)+[F(0)],multiply(p2,q))]
        check(len(det)==4*v+1 and not any(det[:-1]) and det[-1], "determinant")
        for r,e in [(6,1),(6,-2),(7,4),(8,-4),(20,2**64),(20,-2**64)]:
            R, g, k = 3**r, 4//gcd(4,abs(e)), 4*r*v
            x = F(e,R**2)
            pairs = []
            for pp,qq in ((p,q),(p2,q2)):
                A = g**u*R**(2*u+1)*evaluate(pp,x)
                B = g**u*R**(2*u)*evaluate(qq,x)
                check(A.denominator == B.denominator == 1 and B%3**k==0, "scaling")
                if abs(e)>4:
                    # Squaring the approximation gives an integer test without
                    # choosing either of the two Q_2 square roots.
                    check((A*A-(R*R+e)*B*B)%2**((64-2)*4*v)==0, "2-adic residual")
                pairs.append((A,B))
            (a,b),(c,d) = pairs
            check(a*d != b*c, "scaled determinant")
            cases += 1
    print("Padé identities passed for v = 1..20 and", cases, "scaled row pairs.")


def nonsquare(x):
    return x<0 or isqrt(x)**2 != x


def families():
    for r in range(6,36):
        d = 3**(2*r)+4
        h = F(2,d+2)
        b = (1-9*d*h*h)/(3+9*d*h*h)
        check(0<b<F(1,3) and nonsquare(d), "real family interval")
        check((1+b)*(1-3*b)==d*(4*h/(1+3*d*h*h))**2, "real class")
        check(b.numerator%2 and b.denominator%2, "odd unit")
        for e in (1,2,4):
            check(e**4*(4//gcd(4,e))**3<=3**r,"real seeds")
    for r in range(20,50):
        s = (3**(2*r)).bit_length()
        d = 3**(2*r)+2**s
        b = F(-4,3+d)
        check(-1 < b < 0 and b.numerator%2 and b.denominator%2,"2-adic interval")
        check(2**(5*(s-2)) >= 3**(9*r) and 2**(20*s)<=3**(41*r), "s range")
        check(-b*(3*b+4)==d*F(4,d+3)**2, "2-adic class")
        check((1+b)*(1-3*b)==F((d+7)**2-64,(d+3)**2), "second real class")
        check(nonsquare(d) and d%8==1 and nonsquare((d+7)**2-64), "both nonsquare")
    print("Both parameter families passed 30 exact examples each.")


def ord3(x):
    def val(n):
        check(n!=0, "valuation of zero")
        j = 0
        while n%3==0:
            j += 1
            n //= 3
        return j
    return val(x.numerator)-val(x.denominator)


def local_identities():
    # These are synthetic rational points, not Waring exceptions.
    for k in (9,16,33):
        for b in (F(1,5),F(-1,7),F(-3,5),F(1,9)):
            z = F(13,5*3**k)
            U = z*z+(b-1)*z+b*b
            V = z*z+b*z+b*(b+1)
            t = -z*U/(b*(b+1))
            x = t/(1+t)
            y = U/V
            check(z==x/(x-y), "recover z")
            tau = 2**(3*k)*y
            check(ord3(2**(3*k)-tau)==k,"exact 3-adic contact")
            for h in (1,2,3):
                check(ord3(2**(3*k*h)-tau**h)==k+int(h==3), "power contact")
    print("Exact contact and reconstruction passed on synthetic rational points.")


if __name__ == "__main__":
    bounds()
    pade()
    families()
    local_identities()
