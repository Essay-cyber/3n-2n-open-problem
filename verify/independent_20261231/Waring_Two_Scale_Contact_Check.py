"""Exact checks for Waring_Two_Scale_Contact_20261230.md. Python 3.9+, standard library."""
from math import comb, gcd, isqrt
from fractions import Fraction as Fr


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def v2(n):
    return (n & -n).bit_length()-1


def near(x):
    return (2*x.numerator+x.denominator)//(2*x.denominator)


def norm(x):
    return abs(x-near(x))


def times(f, g):
    h=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        for j,y in enumerate(g):
            h[i+j]+=x*y
    return h


def pade(k,a):
    b=k-a
    P=[comb(k-i,b)*comb(k+b,i) for i in range(a+1)]
    Q=[(-1)**i*comb(k-i,a)*comb(b+i-1,i) for i in range(b+1)]
    return P,Q


def at8(f):
    x=0
    for y in reversed(f):
        x=8*x+y
    return x


def pade_tests():
    for k in range(5,45):
        a=k//2
        p,q=pade(k,a)
        f,g=pade(k,a+1)
        for P,Q in ((p,q),(f,g)):
            rhs=times(Q,[comb(k,i) for i in range(k+1)])
            check((P+[0]*(k+1-len(P)))==rhs[:k+1],'Pade contact')
        left,right=times(f,q),times(p,g)
        check(left[:k+1]==right+[0]*(k+1-len(right)) and left[k+1]!=0,'determinant')
    for k in (1024,1025,1200,1536):
        data=[]
        for a in (k//2,k//2+1):
            p,q=pade(k,a)
            P,Q=at8(p),at8(q)
            check((P-9**k*Q)%8**(k+1)==0,'divisibility')
            check(P*P*7**k<2**12*405**k,'P bound')
            check(Q*Q*7**k<2**12*240**k,'Q bound')
            data.append((P,Q))
        (P,Q),(R,S)=data
        check(P*S-Q*R!=0,'nonzero')
    # Each of the two terms is < 1/2 after normalization at k>=1024.
    check(2**(7+64)*405**512 < 448**512, 'first term')
    check(2**(7+448)*15**512 < 28**512, 'second term')
    check(3*4**1024 < 2**448*3**1024,'dyadic exceptional case')
    check(2000**6000 > 2**2483 * 1501**6000,'conditional base')
    check(2**158496 < 3**100000 < 2**158497, 'log bounds')
    print('40 adjacent polynomial pairs by coefficients, 4 large pairs at 8, constants OK')


def convergent(r):
    A,B=2**r,3**r
    limit=isqrt(A*A//B)
    p,q=B,A
    z0,z,j0,j=0,1,1,0
    while q:
        k,x=divmod(p,q)
        if k*j+j0>limit:
            break
        z0,z,j0,j=z,k*z+z0,j,k*j+j0
        p,q=q,x
    check(gcd(z,j)==1 and j*j*B<=A*A and (A*z-B*j)**2<B,'direction')
    return z,j


def verify(r,z,j):
    A,B=2**r,3**r
    u,v=A*z,B*j
    d=u-v
    G=2**min(2*v2(z)+v2(j),r-2+3*v2(j))
    alpha=Fr(4*B**3,A**3)
    R=Fr((2*u+v)*d*d,A*A)
    for P in (near(alpha),alpha.numerator//alpha.denominator+1):
        V=A//4*P*j**3-z*z*(3*v-2*u)
        check(V==R+Fr(A*j**3,4)*(P-alpha),'signed identity')
        check(V%G==0,'dyadic divisibility')
        if P>alpha:
            check(V>=G,'one-sided bound')
    lower=Fr(4,A)*min(1,max(0,G-R)/j**3)
    check(norm(alpha)>=lower,'two-sided bound')
    hits=abs(d)*2**20<=v and 8*B*j*d*d<=A*A*G and j**75<=G**25*2**(6*r)
    if hits:
        check(norm(alpha)**25*2**(31*r)>2**25,'conditional bound')
        for rho in range(3):
            n=3*r-rho
            check(norm(Fr(3**n,2**n))>Fr(1501,2000)**n,'conditional conclusion')
    return int(G>1),int(d<0),int(hits)


def grid_tests():
    samples=[]
    for r in (2048,2049,2050,2100,2200,2400,3072,4096):
        A,B=2**r,3**r
        samples.append(verify(r,*convergent(r)))
        # Test high valuations as well. These need not be short directions.
        for b in (1, r//2, r//2+5):
            z=(B//(A*2**b))*(2**b)
            samples.append(verify(r,z,1))
        for a in (2, r//10):
            j=2**a
            z=((B*j//A)|1)
            samples.append(verify(r,z,j))
    print(len(samples),'actual adjacent-scale samples;',sum(x for x,y,t in samples),
          'nontrivial powers of 2;',sum(y for x,y,t in samples),'negative d;',
          sum(t for x,y,t in samples),'conditional hits')


def synthetic_tests():
    # Artificial B, not 3^r. The exact zero shows why a separate
    # argument involving the pure power is needed for the lower side.
    for r in (2048,2050):
        A=2**r
        for z in (2**(r//2),2**(r//2)+1):
            for d in (-1,1):
                B=A*z-d
                alpha=Fr(4*B**3,A**3)
                P=near(alpha)
                V=A//4*P-z*z*(3*B-2*A*z)
                check((V==0)==(z%2==0),'artificial lower-side zero')
                check(V==Fr((2*A*z+B)*d*d,A*A)+Fr(A,4)*(P-alpha),'artificial formula')
                check(A//4*(alpha.numerator//alpha.denominator+1)>z*z*(3*B-2*A*z),'positive side')
    print('8 artificial tangent samples including 4 exact zeros checked')

def multiply(P,Q):
    ans={}
    for (i,k),a in P.items():
        for (j,l),b in Q.items():
            e=(i+j,k+l)
            ans[e]=ans.get(e,0)+a*b
    return {e:v for e,v in ans.items() if v}


def taylor(P):
    ans={}
    for (i,k),v in P.items():
        for a in range(i+1):
            for b in range(k+1):
                ans[a,b]=ans.get((a,b),0)+v*comb(i,a)*comb(k,b)
    return {e:v for e,v in ans.items() if v}


def score(P,L,T,q,w):
    # Normalized formal weights, checked entirely with rational numbers.
    m=max(i for i,k in P)
    top=max(T*i+3*Fr(317,200)*k for i,k in P)
    bottom=min(L*i+3*k for i,k in P)
    order=min(w*i+3*k for i,k in taylor(P))
    return order-top-m*q+bottom


def model_tests():
    barrier={(0,1):1,(2,0):-3,(3,0):2}
    diag={(0,1):1,(0,0):-1}
    check(taylor(barrier)=={(0,1):1,(2,0):3,(3,0):2},'Taylor expansion')
    count=0
    for L in (Fr(1),Fr(3,2)):
        for T in (Fr(3,2),Fr(317,200)):
            for q in (Fr(0),Fr(1,10),Fr(1,5)):
                for w in (Fr(1),Fr(3,2),T+q):
                    def value(P):
                        return score(P,L,T,q,w)
                    for a in range(1,8):
                        for b in range(1,6):
                            # X^a+Y^b-2 vanishes at (1,1), but not identically
                            # on Y=1 or on Y=X^2*(3-2X).
                            P={(a,0):1,(0,b):1,(0,0):-2}
                            check(value(P)<=0 and value(diag)<0,'restriction')
                            check(value(multiply(P,barrier))==value(P)+value(barrier),'additivity')
                            count+=1
    print(count,'formal weight and product checks passed')


if __name__=='__main__':
    pade_tests()
    grid_tests()
    synthetic_tests()
    model_tests()
