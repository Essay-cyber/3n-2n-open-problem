"""Exact checks for Waring_Quadratic_Relations_20261230.md (Python 3.9+).
This verifies the constants and identities, not the Waring conjecture.
"""
from fractions import Fraction as F
from math import gcd
from random import Random


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def vp(x, p):
    if x == 0:
        raise ValueError("zero valuation")
    count = 0
    while x % p == 0:
        count += 1
        x //= p
    return count


def margins():
    N = 10000
    g0, g1 = F("1.58496"), F("1.58497")
    require(2**158496 < 3**100000 < 2**158497, "log2(3)")
    beta0, beta1 = F(".6308"), F(".63094")
    require(1/(g1+F(2,N))>beta0 and 1/g0<beta1, "n/b")
    require((g1-1)*(g1+F(2,N))<1-F(1,N), "V_b<2^n")
    # User's 33 monomials. Compare 2^(32*.56 b) with
    # 1024 * 3^(10 b + 2 n).
    require((32*F(".56")-10*g1-2)*N>10, "33 terms")
    # Box on m groups of 3 monomials, omitting the constant.
    # Number of variables is 3m, or 3m-1 with the sum-zero condition.
    # H=floor(2^(h*b) G^(-1/(r-1))); per-coordinate box floor(H/r).
    # To avoid even one bit of rounding loss, take box
    # floor(2^(h*b) G^(-1/(r-1))/r) directly.
    cases = [(4,12,F(".558"),3*g1+2-beta0),
             (3,9,F(".568"),2*g1+2-beta0),
             (2,5,F(".593"),3-1/g1),
             (6,17,F(".559"),5*g1+1)]
    for m,r,h,cost in cases:
        # range at most 2^8 R times the cost factor, rounding included
        budget = (r-1)*h-cost
        bits = (256*r**r).bit_length()
        require(budget*N > bits, "box margin")
        print("m =",m,"slack per b >",budget,"bits needed",bits)
    require(F(".593")-F(".3692")/4>0, "positive H")
    require(beta0-F(".593")>F(".037"), "first adaptive gap")
    require(g0-beta1-F(".593")-F(3,4)*(1-beta0)>F(".08"),"second adaptive gap")
    require((g0-1-F(".568"))*N>42, "factor margin, both cases")
    require(F(".593")-F(".132")/4==F(".56"),"overlap")
    require(F(".593")<beta0 and g0*beta0>F(".99"),"valuation comparison")
    require(F(".559")<F(".56") and 2**32*33<2**38,"factor size")


def data(n):
    b = (3**n).bit_length()+1
    v, w = 3**n//2**n+1, 3**b//2**b+1
    return b, v, w, F(w*2**b,3**b), F(v*2**n,3**n)


def coeffs(a,c,e,f,h,i):
    return (f*f, 2*e*f-4*c*i, e*e-4*(a*i+c*h), -4*a*h)


def disc(k):
    d,c,b,a = k
    return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d


def poly(k,z):
    return sum(a*z**j for j,a in enumerate(k))


def witness():
    n=14
    b,v,w,s,t=data(n)
    a,c,e,f,h,i=-2877,3253,3522,-3840,972,-1030
    A,B,C=a*s*s+c*s,e*s+f,h*s+i
    require((b,v,w)==(24,292,16835), "indices")
    require(3840**25<2**(14*b),"height")
    require(t-1>F(1,2**n), "not a counterexample")
    require(2**(b-n)*w-3**(b-n)*v==-3268, "large residual")
    require(a+c+e+f+h+i==0 and A+B*t+C*t*t==0,"three points")
    require(e*i != f*h, "primitive over Q[S]")
    require((2**n*v*f) % 2**b==0, "2-adic divisibility")
    k=coeffs(a,c,e,f,h,i)
    require(k==(14745600,-13646600,-12096420,11185776), "cubic")
    require(disc(k)==906355495830441852478080000, "separability")
    y=B+2*C*t
    require(poly(k,0)==3840**2 and poly(k,1)==434**2,"endpoints")
    require(y!=0 and poly(k,s)==y*y, "third square")
    require(3**b*(B+2*C*s-y)==2**(n+1)*C*(-3268), "signed identity")
    require(vp(h,3)-vp(a,3)==2*n-b+vp(w,3), "3-adic balance")
    print("n=14: D(s) = (%s)^2, cubic discriminant = %d"%(y,disc(k)))


def identities():
    rng=Random(45631)
    count=0
    for n in range(4,204):
        b,v,w,s,t=data(n)
        d=b-n
        P,Q=2**d*w,3**d*v
        g=gcd(P,Q)
        require(s/t==F(P,Q),"ratio")
        require((s-t)*3**b==2**n*(P-Q),"signed difference")
        r=vp(w,3)
        if r<d:
            require(gcd(P//g,3)==1, "3-unit numerator")
            for m in (2,4,6):
                D=3**((m-1)*b+2*n)
                for j in range(3):
                    for k in (range(1,m+1) if j==0 else range(m)):
                        z=D*s**k*t**j/(2**n*g)
                        require(z.denominator==1,"common divisor")
                        count+=1
        for _ in range(4):
            a,c,e,f,h,i=[rng.randint(-16,16) for _ in range(6)]
            A,B,C=a*s*s+c*s,e*s+f,h*s+i
            require(poly(coeffs(a,c,e,f,h,i),s)==
                    (B+2*C*t)**2-4*C*(A+B*t+C*t*t),"identity")
    print(count,"cleared monomials and 800 discriminant identities verified")
    # Artificial square factors for the repeated-root criterion.
    for _ in range(200):
        x,y,z,w=[rng.randint(1,30) for _ in range(4)]
        L=[z*z,w*w-z*z]
        if L[1]==0:
            L[1]=1-z*z if z>1 else 3
        k=[x*x*L[0],2*x*y*L[0]+x*x*L[1],y*y*L[0]+2*x*y*L[1],y*y*L[1]]
        require(disc(k)==0 and poly(k,0)==(x*z)**2, "repeated root")
        u=F(5,11)
        require(poly(k,u)==(x+y*u)**2*poly(L,u),"linear remainder")
    print("200 repeated-root identities verified")

    for n in range(10,110):
        b,v,w,s,t=data(n)
        j=3**(vp(s.denominator,3)//2)
        k=rng.randint(1,10000)
        N=k*j+s.numerator
        lam=(F(N,j)**2-k*k)/s
        require(lam.denominator==1, "integral slope")
        lam=lam.numerator
        require(vp(N-k*j,2)+vp(N+k*j,2)==b+vp(w,2)+vp(lam,2),
                "two valuations")
        require(6*j*max(k*k,abs(lam))>2**(b+vp(w,2)+vp(lam,2)),
                "linear factor height")
    print("100 synthetic linear-factor checks verified")

if __name__=="__main__":
    margins()
    witness()
    identities()
