"""Rational checks for Waring_Dyadic_Product_20261230.md. Python 3.9+.
No finite test establishes the Subspace Theorem or its unknown cutoff.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random


def test(ok, name):
    if not ok:
        raise ArithmeticError(name)


def vp(x, q):
    # |x|_q, including x=0
    x = F(x)
    if not x:
        return F(0)
    a, b = abs(x.numerator), x.denominator
    w = F(1)
    while a % q == 0:
        a //= q
        w /= q
    while b % q == 0:
        b //= q
        w *= q
    return w


def height(x):
    x = F(x)
    return max(abs(x.numerator), x.denominator)


def center(x, r):
    return (x+r//2) % r-r//2


def data(n):
    h, q = 3**n, 2**n
    x = F(h, q)
    V = h//q+1
    p, r = 0, 1
    while r*3 < x:
        r *= 3
        p += 1
    return x, V, p, r


def evaluation(n, p, j, u, v, V, k):
    x, R = F(3, 2)**n, 3**p
    lhs = 2**max(j, 0)*u*V - 2**max(-j, 0)*v
    a, rem = divmod(lhs, R)
    test(rem == 0, "congruence")
    s, y = V/x, F(2)**(-j)*v/(u*x)
    t = s-y
    test(t == F(2)**(n-max(0, j))*F(3)**(p-n)*a/u, "signed t")
    test(abs(V-x)*vp(V,2)*vp(V,3) ==
         3**n*abs(V*2**n-3**n)*vp(V*2**n,2)*vp(3**n*V,3),
         "base pair product")
    prod = F(1)
    for i in range(k+1):
        prod *= abs(u*(s-1)**i)*vp(u*s**i,2)*vp(u*s**i,3)
    for i in range(k):
        prod *= abs(u*y*(s-1)**i)*vp(u*y*s**i,2)*vp(u*t*s**i,3)
    basic = u**(k+1)*F(abs(v), R)**k*abs(V-x)**(k*k)
    fac = ((vp(u,2)*vp(u,3))**(k+1)*(vp(v,2)*vp(a,3))**k
           *(vp(V,2)*vp(V,3))**(k*k))
    test(prod == basic*fac and prod <= basic, "three-place identity")
    return s, t


def random_checks():
    rng = Random(31077)
    counts = [0,0,0,0]
    for h in range(720):
        n = rng.randrange(4, 70)
        x, V, p0, _ = data(n)
        if h % 2:
            V -= 1
        p = [p0, rng.randrange(0, n+6), n+2][h%3]
        j = [rng.randrange(-2*n, 0), rng.randrange(0, n+1),
             rng.randrange(n+1, 2*n+2), 0][h%4]
        R, u = 3**p, rng.randrange(1, 170)
        v = center(pow(2,j,R)*u*V,R)
        if h % 7 == 0:
            v += R
        s, t = evaluation(n,p,j,u,v,V,1+h%4)
        counts[h%4] += 1
    return counts


def small_relations():
    # For given s,t, enumerate B,C,D and recover the missing constant
    # in A + B*s + C*s**2 + D*t = 0. Also check constant t cases.
    tested, root, constant = 0, 0, 0
    for n in range(3, 21):
        x,V,p,R = data(n)
        for j in range(n+1):
            for u in (1,2,3):
                v = center(2**j*u*V,R)
                if v == 0 or u*abs(v) >= R:
                    continue
                s,t = V/x,(V-F(v,2**j*u))/x
                a = (2**j*u*V-v)//R
                q = gcd(V,R)
                U0 = 2**(n-j)//gcd(2**(n-j),u)
                U1 = F(2**j*V,abs(v))
                test(v % gcd(2**j*V,q*a)==0, "common divisor of signed residue")
                # A(T) = t.numerator, B(T) = -t.denominator.
                test(t.numerator % U0==0, "case A(0) nonzero")
                # A(T) = den(s/t)*T, B(T) = -num(s/t).
                ratio = s/t
                test(ratio.denominator*s-ratio.numerator*t == 0
                     and abs(ratio.numerator)>=U1,"case A(0) zero")
                test(min(U0,U1)<=height(t), "numerator lower bound")
                if t == 1:
                    continue
                lower = F(R,4*u*abs(v))
                test(s.denominator*abs(v) >= 3**n, "denominator s")
                test(height(t) <= 2*u*3**(n-p), "height t")
                test(s.denominator >= 2*height(t)*lower, "root bound")
                test(height(t) >= lower, "constant bound")
                tested += 1
                lower = max(lower,min(U0,U1))
                for B,C,D in product(range(-2,3),repeat=3):
                    if B==C==D==0:
                        continue
                    A = -(B*s+C*s*s+D*t)
                    if A.denominator == 1:
                        test(max(abs(A),abs(B),abs(C),abs(D))>=lower,
                             "coefficient lower bound")
                        if B or C:
                            root += 1
                        else:
                            constant += 1
                # Include a nonzero mixed relation even when no
                # coefficients in the small box give one.
                A = -s.numerator-t.numerator
                B,D = s.denominator,t.denominator
                test(A+B*s+D*t == 0 and max(abs(A),B,D)>=lower,"mixed")
                test(-t.numerator+D*t==0 and height(t)>=lower,"constant")
                root += 1
                constant += 1
    return tested, root, constant


def forced_shift():
    # Check the identities for arbitrary V_n and the predicted size using
    # artificial positive errors. No assumption of a Waring counterexample.
    for n in range(20, 220):
        x,V,_,_ = data(n)
        d = (x.numerator//x.denominator).bit_length()+1
        b = n+d
        X,W,p,R = data(b)
        test(2*x<2**d<4*x and V<2**d and d-p in (1,2), "shift choice")
        v = 2**d*W-3**d*V
        test(v != 0 and v % R == (2**d*W)%R, "residue identity")
        test(F(v,2**d)==(W-X)-X*(V/x-1), "signed transfer")
        s,t = evaluation(b,p,d,1,v,W,1)
        test(t == V/x, "earlier point")
        # Keep a positive distance below X_b / 2^n. Test both signs
        # of the induced displacement using a synthetic boundary.
        for f in (F(1,100), F(1,2), F(99,100)):
            e = X*f/2**n
            L = F(3**d*V,2**d)
            z = L-e
            Z = -((-z)//1)
            w = 2**d*Z-3**d*V
            test(0<e<1 and 0<abs(w)<2**d and center(2**d*Z,R)==w,
                 "synthetic displacement")
            test(min(2**(b-d), F(2**d*Z,abs(w)))>Z,"forced coefficient bound")
    return 200, 600

# Rational Taylor bounds and prime interval checks adapted from the
# project's Waring_Dyadic_Tradeoff_Check.py. The analytic prime estimate
# (Broadbent et al., Table 15) is an external input, not proved here.
def local_log(x):
    # Bounds log x, 1<=x<=2, by the series for 2*atanh((x-1)/(x+1)).
    test(1 <= x <= 2, "log input")
    t = (x-1)/(x+1)
    u, value = t, F(0)
    for i in range(22):
        value += 2*u/(2*i+1)
        u *= t*t
    return value, value+2*u/(45*(1-t*t))


L2, U2 = local_log(F(2))



def log_bounds(x):
    x = F(x)
    test(x > 0, "positive")
    k = 0
    while x < 1:
        k -= 1
        x *= 2
    while x >= 2:
        k += 1
        x /= 2
    lo,hi = local_log(x)
    return lo+min(k*L2,k*U2), hi+max(k*L2,k*U2)


def log2_upper(terms):
    upper = sum(c*log_bounds(x)[int(c>0)] for c,x in terms)
    return max(upper/L2, upper/U2)


def frac(x):
    return x-x//1


def prime_lower(s,t):
    # Prime intervals p/m in (a,b] versus exact cells in y=m/p.
    h=s+t
    edges={F(0),F(100)}
    for f in (s,t,h,1-s,1+t):
        edges.update(F(i)/f for i in range(1,int(100*f)+1))
    edges=sorted(edges)
    loss=F(55,100000)
    gain=F(0)
    kept=0
    for a,b in zip(edges,edges[1:]):
        y=(a+b)/2
        if frac(h*y)<frac(t*y) and frac(h*y)+frac((1-s)*y)>=1:
            test(a>0, "finite")
            value=(1-loss)/a-(1+loss)/b
            if value>0:
                gain+=value
                kept+=1
    return gain/F(69315,100000),kept



def margins():
    n0 = 2**32
    m0 = 2**31
    low, high = F("1.58496"), F("1.58497")
    test(2**158496 < 3**100000 < 2**158497, "g")
    test(F(".63092")*high < 1 and (F(".63094")-F(1,n0))*low>1, "m/n")
    test(log_bounds(10**7)[0]>16 and F("0.0084725")/16<F(".00055")
         and U2<F(".69315") and (m0//2000)*10>10**7,"prime estimate")
    test(m0>10**6*33 and L2*m0>10**6,"log remainder")
    rows=[(625,375,1025,615,329776,181905,30323,".05",".454"),
          (595,377,936,593,319499,186092,28026,".08",".416")]
    for i,j,r,w,A,B,C,sigma,L in rows:
        s,t,u,v=F(i,1000),F(j,1000),F(r,10000),F(w,10000)
        A,B,C,sigma,L=F(A,10**5),F(B,10**5),F(C,10**5),F(sigma),F(L)
        test(0<u<F(1,3) and 0<v<F(1,15),"radii")
        test(9*(1+t)*(1+u)**2>(1-s)*(1+9*u)**2,"P circle")
        test(9*(1-s)*(1+v)**2>(1+t)*(1+9*v)**2,"Q circle")
        test(log2_upper([(1+t,1+9*u),(s-1,1+u),(-s,u)])<A,"P height")
        test(log2_upper([(1+t,1-v),(s-1,1-9*v),(-t,v)])<B,"Q height")
        gain,kept=prime_lower(s,t)
        test(gain>C,"prime lower")
        D=3*(s+t)
        test(D*F(".63094")/2<1-sigma,"modulus")
        M=F(".63092")/2-F(1000,n0)
        test((D+C-A)*M>F(".00025")+F(3201,n0)+F(1,10**6),"P slack")
        test((D+C-B)*M>L+F(1,n0)+F(1,10**6),"Q slack")
        extra=F(".038") if i==625 else F(".00025")
        test(2-low+extra+F(3,n0)<L,"residue upper")
        print("Pade",i,j,"verified intervals",kept)
    h=F(".0204")
    test(low-1-F(".564")-h-F(".00025")*(2+h)>F(4,n0),"gap")
    test(high*h+F(1,n0)<F(".042"),"propagation")
    test(F(".08")-F(".038")==F(".042"),"eta")
    test(low-1-F(".2")-F(".004")>F(".38")+F(2,10000),"wide")
    test(13*(low-1-F(".569"))>F(".2"),"27 coordinates")
    test(1+F(2,10000)/high < F("1.0002"),"rounding")
    test((high-1)*(high+F(2,10000))<1-F(1,10000),"shift error")
    test((low-1)-1+1/high-F(6,10000*low)>F(".215"),"forced ratio")
    test(1-1/high+F(2,10000*low)<F(".37"),"j bound")
    print("All exponent and rounding margins verified")


if __name__ == "__main__":
    print("Product checks (negative, standard, long, zero shifts)",random_checks())
    print("Height cases, polynomial and constant relations",small_relations())
    print("Transfer identities and synthetic cases",forced_shift())
    margins()
