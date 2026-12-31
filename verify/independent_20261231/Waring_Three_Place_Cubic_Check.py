"""Exact checks for Waring_Three_Place_Cubic_20261230.md.
Run with Python >= 3.10. Standard library only. No floating-point tests.
"""
from fractions import Fraction as Q
from math import gcd


def check(test, *data):
    if not test:
        raise ArithmeticError(data)


def val(x, p):
    x = Q(x)
    check(x != 0, "valuation at zero")
    a, b, r = abs(x.numerator), x.denominator, 0
    while a % p == 0:
        a //= p
        r += 1
    while b % p == 0:
        b //= p
        r -= 1
    return r


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def cube(a):
    return mul(a, mul(a, a))


def difference(a, b):
    m = max(len(a), len(b))
    return [x-y for x,y in zip(a+[0]*(m-len(a)), b+[0]*(m-len(b)))]


def symbolic():
    # Polynomials in E with H=1. All identities are homogeneous.
    # Dependence on p has degree <=6, so these 11 arguments suffice.
    for p in range(11):
        A, B, R = [1,p], [(2*p-1)**3,-p*(p-2)**3], [2*p-1,-p*(p-2)]
        c = 27*p**2*(p-1)**2
        check(difference(mul(mul(A,A),B),cube(R))==[0,c,c,0],p)
        check(B[0]+(p-2)**3==9*(p-1)*(p*p-p+1))
    # In a with b=1: a(a+2)^3-(2a+1)^3=(a-1)^3(a+1).
    check(difference(mul([0,1],cube([2,1])),cube([1,2]))==mul(cube([-1,1]),[1,1]))
    check(3**2<2**4 and 8<9 and 81*81 < 2**14)
    check(81*27*3 < 2*2**12 and 384*2**18 < 2**27)
    check(Q(1,75)-Q(133,10000) > Q(28,10**6))
    check(12**25<2**90)
    print("symbolic identities and constants OK")


def forms(n,h,d):
    H=3**n
    E=(h<<n)-H
    p=3**d
    e=val(p-1,2)
    g=(p-1)>>e
    check(d in (2,4) and e==(3 if d==2 else 4))
    A0=H+p*E
    B0=(2*p-1)**3*H-p*(p-2)**3*E
    R0=(2*p-1)*H-p*(p-2)*E
    check(val(R0,2)==e+1 and val(R0,3)==d)
    check(val(B0,2)==e+3 and val(B0,3)==d)
    check(val(A0,2)==e and val(A0,3)==d)
    A=A0//(p<<e)
    B=B0//(p<<(e+3))
    R=R0//(p<<(e+1))
    F=A*A*B
    check(gcd(A*B*R,6)==1)
    check(g%gcd(R,A)==0 and g*(2*p-1)*(p+1)%gcd(R,B)==0)
    check(g**3*(2*p-1)*(p+1)%gcd(R,F)==0)
    check((g*(p*p-p+1))%gcd(A,B)==0)
    check(F-R**3==g*g*E*h*2**(n-e-3)*3**(n+3-d))
    W=Q(F,R**3)
    check(val(W-1,2)==n-e-3+val(h,2))
    check(val(W-1,3)==n+3-d)
    check(0<R<H and F>0 and abs(W-1)*H<4096*abs(E))
    return A,B,R,F,W


def neighboring():
    # Sparse checks of both signs, not an enumeration.
    count=0
    for n in (64,65,88,144,256,511,512,513,514,777,1000,1513,2048):
        H=3**n
        for h in (H>>n,(H>>n)+1):
            if h%3==0:
                continue
            x,y=(forms(n,h,d) for d in (2,4))
            check(gcd(x[0],y[0])==1)
            d=4 if n%3==2 else 2
            check((n+3-d)%3!=0)
            count+=2
    print("normalized triples at adjacent integers:",count)


def verify_row(a,b,u,v):
    check(a>0 and b>0 and u>0 and v>0)
    P,R=2*a+b,a+2*b
    J=u*P-v*R
    W=Q(a*u**3,b*v**3)
    check(a*((u*P)**3-(v*R)**3)==v**3*(b*P**3*(W-1)-(a-b)**3*(a+b)))
    if J==0:
        return False
    D=max(a,b)
    check(2*min(a,b)>=D)
    check(abs(J)<=64*v*D*(abs(W-1)+Q(abs(a-b),D)**3))
    for p in (2,3):
        check(gcd(a*b*u*v,p)==1)
        m=val(a-b,p)
        n=val(W-1,p)
        check(m>=(1 if p==2 else 2))
        check(val(J,p)>=min(n,3*m+(1 if p==2 else -3)))
    return True


def rows():
    # Force simultaneous high 2- and 3-adic congruences. Perturb the exact
    # equality u/v=(a+2b)/(2a+b) by a small multiple of both prime powers.
    count=0
    for r in (3,4,8,13,31):
        for t in (2,3,7,12):
            for sign in (-1,1):
                b=2**r*3**t*19+1
                a=b+sign*2**r*3**t
                u0,v0=(a+2*b)//3,(2*a+b)//3
                check(not verify_row(a,b,u0,v0))
                check(val(Q(a*u0**3,b*v0**3)-1,3)==3*t-3)
                for m in (1,2,4):
                    u=u0+2**(m*r)*3**(m*t)
                    check(verify_row(a,b,u,v0))
                    count+=1
    print("nonzero common rows:",count,"exact zero rows:",count//3)


def synthetic():
    # These E, H, G check arithmetic identities, with H=3^n.
    # They need not satisfy the tiny real bound.
    counts=[0,0]
    for n in (70,71,72,180,512):
        H=3**n
        for h in range((H>>n)-8,(H>>n)+10):
            if h%3==0:
                continue
            counts[int((h<<n)>H)]+=1
            forms(n,h,2)
            forms(n,h,4)
    print("nearby trial h, negative and positive errors:",counts)


def residue_test():
    # Test the CRT distance identity by comparing two independent minima.
    _,_,R,F,_ = forms(515,(3**515)>>515,4)
    check(gcd(R,F) == 7)
    count=0
    for m in (2,5,17,173):
        for w in range(5,250,2):
            if w%3==0:
                continue
            b=6**m
            j=R*pow(b,-1,w)%w
            z=R*pow(w,-1,b)%b
            k=(R-w*z)//(w*b)
            dist=min(abs(R-w*(z+i*b)) for i in (k,k+1))
            check(dist==b*min(j,w-j))
            count+=1
    print("CRT distances:",count,"non-coprime example OK")


if __name__=="__main__":
    symbolic()
    neighboring()
    rows()
    synthetic()
    residue_test()
