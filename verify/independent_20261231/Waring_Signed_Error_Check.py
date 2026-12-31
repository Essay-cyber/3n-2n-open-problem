"""Scalar and polynomial checks for Waring_Signed_Error_20261229.md.
Python >= 3.10, standard library. All comparisons exact; run with python -B -O.
"""
from fractions import Fraction as F
from math import comb, gcd

KS = (4, 5, 7, 10, 14, 20, 28, 35, 70, 140)
N0 = 10**6


def check(ok, *info):
    if not ok:
        raise ArithmeticError(info)


def cost(k):
    a,b = {4:(111,140), 5:(125,148), 7:(142,158)}.get(k, (155,170))
    return F(a,100),F(b,100)


def constants():
    check(tuple(k for k in range(4,141) if 140%k==0) == KS)
    check(3**50 > 2**79 and 3**200 < 2**317 and 3**5 < 2**8)
    check(3**139 < 2**221)
    for k in KS:
        a,b = cost(k)
        ell = (8*k*k-1).bit_length()
        # Upper bounds for the RHS of (10) divided by n log_2 p
        # (with log_2 p replaced by 1 at infinity).
        target = F(23) if k==140 else F(8,5)
        overhead = F(6, N0) + F(3*ell,2*N0)
        first = (a*256 + ell)/(2*(256-3)) + F(3,200) + (target+F(1,100))/k + overhead
        third = b/2+(F(ell,512)+F(3,200)+(target+F(1,100))/k+overhead)/F(79,50)
        check(first < 1 and third < 1,k,first,third)
        print("k=%3d  ceil(1000000*cost) = %d, %d" %
              (k,-((-first*10**6)//1),-((-third*10**6)//1)))
    medium = (F(7,4)*256+18)/(2*(256-3)) + F(3,2)*F(7,200) + (F(8,5)+F(7,200))/140 + F(33,N0)
    check(medium < F(99,100))
    check(((1-F(1,140))*F(1,50)-F(8,5*140))*N0 > 4)
    check((1-F(16,5*140))*N0 > 5)
    check(F(2,100)+(F(117,200)+F(2,100))/4 == F(137,800))
    check(20*(N0+1) < 2**(N0*3//4000))
    print("medium range cost:",medium)


def binoms(q,n):
    out = [F(1)]
    for i in range(1,n+1):
        out.append(out[-1]*(q-i+1)/i)
    return out


def mul(a,b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            c[i+j] += x*y
    return c


def pq(k,j):
    def one(s):
        return [x*comb(2*j-i,j) for i,x in enumerate(binoms(j+F(s,k),j))]
    return one(1),one(-1)


def pade():
    ct=0
    for k in KS:
        for j in range(13):
            p,q=pq(k,j)
            a,b=pq(k,j+1)
            delta=[x-y for x,y in zip(mul(p,b),mul(q,a))]
            check(len(delta)==2*j+2 and all(x==0 for x in delta[:-1]) and delta[-1]!=0,k,j)
            series=mul(binoms(F(1,k),2*j+1),q)
            check(series[:j+1]==p and all(x==0 for x in series[j+1:2*j+1]) and series[2*j+1]!=0)
            for f in (p,q):
                check(all((x*k**(2*j)).denominator==1 for x in f))
                check(sum(abs(x)*2**i for i,x in enumerate(f)) <= 2*8**j)
            ct+=1
    print("Pade identities, determinants and denominator checks:",ct)


def val(x,p):
    # Only used on nonzero fractions.
    x=F(x)
    check(x!=0)
    a,b=abs(x.numerator),x.denominator
    w=0
    while a%p==0:
        a//=p
        w+=1
    while b%p==0:
        b//=p
        w-=1
    return w


def at(poly,z):
    x=F(0)
    for y in reversed(poly):
        x=x*z+y
    return x


def local():
    ct=0
    for k in KS:
        for p in (2,3):
            for j in (0,1,3,6):
                for sgn in (-1,1):
                    m=10
                    z=F(sgn*p**m,5)
                    loss=3 if k%p==0 else 0
                    r=(2*j+1)*(m-loss)
                    f=at(binoms(F(1,k),2*j),z)
                    mod=p**r
                    residue=lambda x: (x.numerator*pow(x.denominator,-1,mod))%mod
                    check(pow(residue(f),k,mod)==residue(1+z))
                    P,Q=pq(k,j)
                    check(residue((at(P,z)-at(Q,z)*f)*k**(2*j))==0)
                    s=f+p**(r-val(k,p))
                    check(val(s-f,p)+val(k,p)==val(s**k-f**k,p))
                    ct+=1
    print("local truncations and lifting:",ct)


def identities():
    ct=0
    for n in (17,100,139,140,141,273,420,1234):
        b=(n+139)//140
        B,C=2**b,3**b
        T,U=2**(140*b-n),3**(140*b-n)
        Q,H=2**n,3**n
        for h in (H//Q,H//Q+1,H//Q+3):
            E=Q*h-H
            check(U*h*B**140-T*C**140 == T*U*E)
            check(gcd(E,C**140-B**140)==gcd(E,U*h-T))
            for v in (1,5,13):
                L=2**140-1
                # Formal shifted readings under coherence only.
                R=lambda t:T*E-t**140*h
                P=R(v)-R(2*v)
                V=2**140*R(v)-R(2*v)
                check(F(E,Q*h)==F(v,B)**140*F(V,P))
                check(F(-E,H)==-F(U*V,L*T*C**140))
                check(F(Q*h,H)==F(U*P,L*T)*F(B,C*v)**140)
                ct+=1
    print("double-power, gcd and signed ratio identities:",ct)


if __name__=="__main__":
    constants()
    pade()
    local()
    identities()
