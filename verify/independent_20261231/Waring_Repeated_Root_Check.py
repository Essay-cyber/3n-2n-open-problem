"""Exact checks for Waring_Repeated_Root_20261230.md.
Python 3.9+, standard library. The algebra tests use synthetic data.
"""
from fractions import Fraction as F
from math import gcd
from random import Random


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def val(poly, x):
    a = 0
    for c in reversed(poly):
        a = a*x+c
    return a


def deriv(poly):
    return [i*a for i, a in enumerate(poly) if i]


def margins():
    b = 30000
    lo, hi = F("1.58496"), F("1.58497")
    check(2**158496 < 3**100000 < 2**158497, "log bracket")
    m = F(".025")+F(60, b)
    v = lo-1
    check(m == F(".027") and 3*F(".025")*b > 2000, "M")
    # log2 of upper bound <= constant - slope*b, slopes exact.
    gaps = {
        "M^21.6 / Q": (0, v-F("21.6")*m),
        "M^15 / theta": (2, 2-hi-15*m),
        "integer 2^30 M^6 theta / Q": (30-3, 2*v-1-6*m),
        "simple root test": (23-3, 2*v-1-6*m),
        "nearest root": (10, v-4*m-F(".46")),
        "tail of weight ten": (158, v-m),
        "linear compatibility": (42, v-16*m),
        "double root separation": (21, v/2-9*m),
        "cubic divisibility": (30, v-15*m),
        "second splitting sign": (27, v/2-9*m),
        "first angular upper": (5, v/2-F("1.25")*m-F(".258")),
        "first angular lower": (3, F(".314")-hi/2+F(".5")-F(".75")*m),
        "second angular upper": (7, v-2*m-F(".530")),
        "reciprocal angular upper": (5-3, 2*v-1-2*m-F(".115")),
        "tiny beta": (12, v-m-2*(F(".8")-v)),
    }
    for label,(cost,slope) in gaps.items():
        check(slope>0 and b*slope>cost, label)
    print(len(gaps), "explicit margins OK")


def identities():
    rand = Random(301226)
    for _ in range(1000):
        r,p = rand.randint(1,21),rand.randint(1,40)
        d = gcd(r,p)
        r,p = r//d,p//d
        rho = F(p,r)
        a = r*r*rand.choice([-5,-1,1,3,8])
        A = 2**rand.randrange(12,40)
        U = 2*rand.randrange(1,A//2)+1
        q = rand.randint(2,100)
        Q = F(q)-F(U,A)
        z,theta = 1/Q,A/Q
        beta = U/theta
        gamma = Q*(beta-rho)
        check(r*Q**2-(r*q*q-2*p) == -2*r*(beta-rho)-r*beta**2*z**2,
              "angular identity")
        check(r*U-p*theta == r*theta*gamma*z, "reciprocal")
        sigma = F(rand.randint(-2000,2000),a*r**3)
        I = a*r**3*(rho*(q*U-A*rho)-sigma*U)
        check(I.denominator == 1 and (I+A*a*r*p*p)%U == 0 and gcd(A,U)==1,
              "nonzero mechanism")
        check(I == a*r**3*theta*(beta*(gamma-sigma)+(rho*beta**2-gamma**2)*z),
              "rational approximation identity")

        # Make R divisible by rW-p, also allowing deg R=3.
        w = [rand.randrange(-80,81) for j in range(3)]
        R = [-p*w[0],r*w[0]-p*w[1],r*w[1]-p*w[2],r*w[2]]
        S = [rand.randint(-99,99) for j in range(4)]
        L = [rand.randint(-99,99) for j in range(5)]
        t = val(deriv(R),rho)
        u = val(deriv(deriv(R)),rho)/F(2)
        H = [val(S,rho),t,a]
        K = [val(L,rho),val(deriv(S),rho),u]
        check(val(R,rho)==0 and (r*t).denominator==1, "root derivative")
        check((r*r*(t*t-4*a*H[0])).denominator==1, "second discriminant")
        check(all((r**3*c).denominator==1 for c in H), "H denominators")
        center = -t/(2*a)
        check((4*a*a*r**4*val(K,center)).denominator==1, "K denominator")

        # Expand the remainder after rescaling by z^(-2), including cubic
        # and quartic coefficients that can occur at weight five.
        target = (a*(beta-rho)**2+z*val(R,beta)+z*z*val(S,beta)
                  +z**3*val(L,beta))/z**2
        rem = (z**2*R[3]*gamma**3
               +z**2*val(deriv(deriv(S)),rho)*gamma**2/2
               +z**3*S[3]*gamma**3+z*(val(L,beta)-val(L,rho)))
        check(target == val(H,gamma)+z*val(K,gamma)+rem, "expansion")
        m,n = rand.randrange(1,100),rand.randrange(-50,50)
        y = F(-n,m)
        check(m*m*(val(H,y)-val(H,gamma)) ==
              -(m*gamma+n)*(a*(m*gamma-n)+m*t), "linear compatibility")
    print("1000 exact synthetic identities and expansions OK")


def first_convergent(X,Y,lower):
    x,y = X,Y
    h0,h1,k0,k1 = 0,1,1,0
    while y:
        a,res = divmod(x,y)
        h0,h1,k0,k1 = h1,h0+a*h1,k1,k0+a*k1
        if k1>lower:
            return h1,k1
        x,y=y,res
    raise ArithmeticError("no witness")


def angular_example():
    b=30001
    A,B = 2**(b-1),3**b
    for label,X,Y in (("Q^2",B*B,A*A),("theta",A*A,B)):
        h,k=first_convergent(X,Y,2**1500)
        check(2**1500<k<2**1501 and gcd(k,h)==1, "witness")
        e=abs(k*X-h*Y)
        check(e and e*2**1400<Y, "pure power angular certificate")
        check(F(2**1501,2**3400)+F(2**406,2**1400)<1, "determinant")
        check(F(27,2000)*b<406 and F(115,1000)*b>3400, "cutoffs")
        print(label, "bits(k), bits(h), bits(Y)-bits(error numerator):",
              k.bit_length(),h.bit_length(),Y.bit_length()-e.bit_length())


if __name__=="__main__":
    margins()
    identities()
    angular_example()
