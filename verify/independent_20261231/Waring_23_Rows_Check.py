"""Certificates for Waring_23_Rows_20261230.md. Python 3.9+, standard library.
Run without -O. The examples test algebra and counts, not the Waring conjecture.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd
from random import Random

B0=20_000_000
AL=F('.5849625007')
AH=F('.5849625008')


def log_bounds(x):
    z=F(x-1,x+1)
    s=sum(2*z**(2*k+1)/(2*k+1) for k in range(40))
    return s,s+2*z**81/(81*(1-z*z))


def direction(v):
    # u=ceil(-v/alpha), certified using both bounds for alpha.
    u=next(j for j in range(-40,41) if min(AL*j,AH*j)+v>=0)
    assert max(AL*(u-1),AH*(u-1))+v<0
    return u


def finite_checks():
    l2,h2=log_bounds(2)
    l3,h3=log_bounds(3)
    assert AL<l3/h2-1<h3/l2-1<AH
    lower={}
    for v in range(-22,23):
        u=direction(v)
        assert abs(u)<=38 and 2*abs(u)+abs(v)<=100
        lower[v]=min(AL*u,AH*u)+v-F('.0009')*abs(v)
    assert direction(-7)==12 and direction(17)==-29
    assert lower[-7]>=F('.01325') and lower[17]>F('.02078')
    assert min(w for v,w in lower.items() if v not in {0,-7,17})>F('.02649')
    assert all(not (j>=7 and j+17<=22) for j in range(23))
    assert min(23*AL,43*AL)>0
    assert 38*AL>22
    b=B0
    assert F('.0255')+F(120,b)-F('.02649')< -F('.0009')
    assert F('.0255')+F(2,b)-AL< -F('.55')
    assert F('.01325')*b-101>10
    assert F(2001,1000)**21*23*22<2**31
    assert 8**7*4<16**7 and 17**17*4<20**17
    assert F(116,b)-1+42*F('.0009')< -AH-F(3,b)
    assert 1-43*AL+22+22*F('.0009')+F(80,b)<-2
    assert 2**25>b+2
    assert F('.025')+F(44*25,b)<F('.0255')
    assert F(32,b)+23*(F('.025')+F(44*25,b))<AL-F('.0086')
    assert AH/23 + F(2,23*b)<F('.0255')
    assert 23*F('.025')<AL
    assert 60*(AL-F(2,b))>22*(1+AH)+F('.025')+F(5,b)
    print("direction exponents",lower[-7],lower[17],
          "other minimum",min(w for v,w in lower.items() if v not in (0,-7,17)))


def upper_checks():
    # sqrt(b)>=4472 and log2(b+2)/sqrt(b) decreases for b>=B0.
    assert 4472**2<=B0
    assert 23*F('1.11')*F('1.12')>10*AH+22+AH/23+F('0.7')
    assert (F('1.12')+4*F('1.11'))/4472+F(144,B0)<F('.7')
    assert F('1.11')+F(33+25,4472)<F('1.18')
    assert F('1.11')+F(33,4472)<F('1.12')
    assert AH/23+F('2.30')/89442<F('.02546') and 89442**2<=8*10**9
    assert AH/23+F('2.30')/4472<F('.02595')
    assert 23*F('.02546')>AH
    print("critical exponent interval",AL/23,AH/23)


def control_bounds():
    b=B0
    a=F('.02514')
    h=F('.025')
    assert h+F(44*25,b)<a and h+F(2560+24,b)<a
    assert AL-h>F(5,b)
    assert a+29*AH-17+F(76,b)<0
    assert 12*AL-7>F('.01955')
    assert 23*2*F('2.001')**22<2**31
    assert 23*a==F('.57822')
    assert 23*a-AL+h-F('.01955')<-F('.00129')
    assert 23*a-AL+h-F('.01955')+F(35,b)<-F('.0012')
    assert 24*2521-276==60228
    assert 60228*F('.02487')==F('1497.87036')
    assert 2520*AH+23+F('.02487')+F(3*2520+100,b)<F('1497.14')
    assert F('.02487')+F(2520+16,b)<h
    # Small independent samples of (14) with the same floor properties.
    for b in (104,201,401,809):
        n=b-1
        A=1<<n
        V=3**n//A+1
        while gcd(V,6)>1:
            V+=1
        q=3*V
        M=6 if b<201 else 24
        assert M**40<=1<<b
        low,high=(q+1)//2,3*q//4
        first=low+(A*q-3**b-low)%M
        count=(high-first)//M+1
        assert 5*count*M>=q
        for U in (first,first+M*(count//2),first+M*(count-1)):
            C=A*V-U//3
            assert U%6==3 and (3*C-3**b)%M==0
            assert (C+A-1)//A==V and (C-1)//(A-1)!=C//A
            assert 2*((3*C+2*A-1)//(2*A))==q+1
    print("control bounds, congruences and simultaneous order 23 upper bounds OK")


def common_divisor_checks():
    # For r=1..23 and every average row length m>=1, check both
    # the slope and the boundary intercept. H can be any positive
    # integer <=2^(.025b).
    b=B0
    for r in range(1,24):
        assert r*(F('.025')+F(1,b))<AL
        assert r*F(1,23)<=1
        if r>=2:
            assert r*(F('.025')+F(1,b))<F(r-1,2)*(1-F(1,b))
            assert r*(AH+F(2,b))/23<F(r-1,2)*(1-F(1,b))
    # Check unequal widths and sparse supports on smaller toy parameters.
    for q,U in ((33,3),(35,35),(47,1)):
        A=128
        weights=[q**k*U**j*A**(22-j)
                 for k,j in ((0,0),(3,0),(0,7),(4,7),(1,22),(2,22))]
        for hs in product(range(4),repeat=len(weights)):
            active=[w for w,h in zip(weights,hs) if h]
            choices=1
            for h in hs:
                choices*=1+h
            G=gcd(*active) if active else 1
            assert choices<=1+sum(w*h//G for w,h in zip(weights,hs))
    print("all 23 common-divisor slope tests and 12288 unequal-width cases OK")


def original_box_checks():
    b=B0
    # Checks of the inequalities in (20)--(22) and the finite D=b bound.
    assert 98*AL>22*(1+AH+F(2,b))
    assert AH+F('.0009')+F(3,b)<1-F(100,b)
    assert 1+F('.0009')-2*AL<-F(100,b)
    assert 300*2**20<2**99
    assert 3*99*22+1<2**14
    assert 1-F('.0009')-F(15,b)>F(3,2)*(AH+F(3,b))
    assert AL-F(7,b)>(AH+F(3,b))/2
    assert 23*b<2**29
    assert 46*(1-F(10,b))>(10+F(1,23))*(AH+F(3,b))+22+F(32,b)
    # Exact integral weights on sparse supports. The common denominator
    # may be even. Include collinear triples, repeated endpoints, a large
    # displacement, and deliberately nonconsecutive columns.
    rng=Random(20261230)
    for b in (128,257,401):
        A=2**(b-1)
        q=3**b//A+1
        p=q+1
        for U in (q//2+1,q-1):
            B=A*q-U
            D=170
            for u in [(4,4,4),(2,3,4),(2,3,6),(88,3,14),(0,111,7),(7,8,3)]:
                hs=[D-22,D-11,D]
                width=rng.randrange(2,10)
                rows=[[A**h*B**(D-h)*p**i*q**(h-i)
                       for i in (a,a+1,a+width)] for a,h in zip(u,hs)]
                G=gcd(*(w for row in rows for w in row))
                rs=[gcd(*row)//G for row in rows]
                assert max(rs)**2>p**3
                for h,a,row,r in zip(hs,u,rows,rs):
                    assert G*r==A**h*B**(D-h)*p**a*q**(h-a-width)
                    assert max(row)//G==r*p**width
                for i in range(3):
                    for j in range(i):
                        assert max(rs[i],rs[j])**2>p
                        assert F(rs[i],rs[j])==F(A*q,B)**(hs[i]-hs[j])*F(p,q)**(u[i]-u[j])
                coeff=[u[1]-u[2],u[2]-u[0],u[0]-u[1]]
                if len(set(u))==3:
                    assert sum(c*r for c,r in zip(coeff,rs))!=0
    # Verify the support counting split by the upper capacities
    # of the rows. The inequalities are affine in k.
    for k in (1,2,3,10,10**9):
        assert 2*(k+1)+2*k+19*(k-1)<23*k
        assert F(23*k+2,23)<k+F(1,2)
    print("original-coordinate threshold and 36 three-row eliminations OK")


def digit_samples():
    rng=Random(2300)
    for _ in range(200):
        q=rng.randrange(3,60,2)
        A=1<<rng.randrange(8,18)
        U=rng.randrange(1,q+1)
        B=A*q-U
        r=rng.randrange(1,9)
        c={(k,j):rng.randrange(-6,7) for k in range(8) for j in range(r+1)}
        c={p:v for p,v in c.items() if v}
        D=max(k+j for k,j in c)
        z,t,w=F(A,B),F(A*q,B),F(U,B)
        n=sum(v*q**k*U**j*A**(r-j) for (k,j),v in c.items())
        poly=sum(v*z**(D-k-j)*t**k*w**j for (k,j),v in c.items())
        assert poly==z**D*n/A**r
        k0=min(k for k,j in c)
        digit=sum(v*(-B)**j*A**(r-j) for (k,j),v in c.items() if k==k0)
        assert (n//q**k0-digit)%q==0
        j0=min(j for k,j in c if k+j==D)
        assert c[D-j0,j0]!=0
        # Check (13) and (15) on a separate random original polynomial.
        f={(i,j):rng.randrange(-5,6) for i in range(8) for j in range(8-i)}
        f={p:v for p,v in f.items() if v}
        imin=min(i for i,j in f)
        jmin=min(j for i,j in f)
        f={(i-imin,j-jmin):v for (i,j),v in f.items()}
        D=max(i+j for i,j in f)
        s=F(A*(q+1),B)
        clear=sum(c*(A*(q+1))**i*(A*q)**j*B**(D-i-j) for (i,j),c in f.items())
        residue=sum(c*A**(22-D+i)*B**(D-i) for (i,j),c in f.items() if j==0)
        assert (A**(22-D)*clear-residue)%q==0
        adjacent=sum(c*(-A)**(22-D+j)*B**(D-j) for (i,j),c in f.items() if i==0)
        assert (A**(22-D)*clear-(-1)**D*adjacent)%(q+1)==0
        # Shift the S- and T-exponents in different terms, so D>22.
        stretched={(i+25,j) if i else (i,j+25):v for (i,j),v in f.items()}
        d=max(i+j for i,j in stretched)
        value=sum(v*(q+1)**i*q**j*A**(22-d+i+j)*B**(d-i-j)
                  for (i,j),v in stretched.items())
        residue2=sum(v*A**(22-d+i)*B**(d-i) for (i,j),v in stretched.items() if j==0)
        assert (value-residue2)%q==0
        assert (value-(-1)**d*adjacent)%(q+1)==0
        poly=sum(c*(q+1)**i*q**j*(q-F(U,A))**(D-i-j) for (i,j),c in f.items())
        assert clear==A**D*poly==B**D*sum(c*s**i*t**j for (i,j),c in f.items())
    print("200 exact transformations and residue tests OK")


def toy_collision():
    # A smaller, fully enumerated two-row example with q=3 and A=8.
    q,A,U,r=3,8,1,1
    assert 2**(r+1)>q
    terms=[(k,j) for k in range(8) for j in range(r+1)]
    seen={}
    for vec in product([0,1],repeat=len(terms)):
        n=sum(c*q**k*U**j*A**(r-j) for c,(k,j) in zip(vec,terms))
        if n not in seen:
            seen[n]=vec
            continue
        c={p:x-y for p,x,y in zip(terms,vec,seen[n]) if x!=y}
        D=max(k+j for k,j in c)
        B=A*q-U
        assert sum(v*F(A,B)**(D-k-j)*F(A*q,B)**k*F(U,B)**j
                   for (k,j),v in c.items())==0
        assert any(k+j==D for k,j in c)
        break
    else:
        raise AssertionError("missing exact example")
    print("two-row collision OK")


def rectangular_examples():
    # Verify the diagonal coefficient after dividing a common S-T power.
    for p,q in [(3,4),(4,3)]:
        A,B=4,9
        D,r=5,2
        terms=[(i,j,max(0,D-r-i)) for j in range(r+1) for i in range(D-j+1)]
        x,w,t=F(A*(p-q),B),F(A*q-B,B),F(A*q,B)
        vals=[F(B**D,A**(D-r))*x**i*w**j*t**a for i,j,a in terms]
        assert all(v.denominator==1 for v in vals)
        seen={}
        for vec in product([0,1],repeat=len(terms)):
            n=sum(v.numerator*k for v,k in zip(vals,vec))
            if n not in seen:
                seen[n]=vec
                continue
            diff=[(i,j,a,u-v) for (i,j,a),u,v in zip(terms,vec,seen[n]) if u!=v]
            h=min(i for i,j,a,c in diff)
            j0=min(j for i,j,a,c in diff if i==h)
            g={}
            for i,j,a,c in diff:
                for k in range(a+1):
                    key=(i-h,j+r-j0+k)
                    g[key]=g.get(key,0)+c*comb(a,k)
            assert g[(0,r)] and all(not g.get((0,j),0) for j in range(r))
            assert sum(c*x**i*w**j for (i,j),c in g.items())==0
            break
        else:
            raise AssertionError("missing rectangle collision")
    print("two signed diagonal extractions OK")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    finite_checks()
    upper_checks()
    control_bounds()
    common_divisor_checks()
    original_box_checks()
    digit_samples()
    toy_collision()
    rectangular_examples()
