"""Independent exact checks. The small examples are not counterexamples.
Python >=3.10, no dependencies. Logs are deterministic.
"""
from collections import Counter
from fractions import Fraction as F
from random import Random
from math import comb, factorial, gcd, lcm, prod
from itertools import product
C=Counter(); rng=Random(115)
def ck(ok):
    if not ok: raise AssertionError("F115")
def det(A):
    (a,b),(c,d)=A
    return a*d-b*c
def mv(A,x,y):return tuple(a*x+b*y for a,b in A)
def mm(A,B):
    return tuple(tuple(a*x+b*y for x,y in zip(*B)) for a,b in A)
def content(A):return gcd(*A[0],*A[1])
def prim(A):
    d=lcm(*(t.denominator for row in A for t in row))
    A=tuple(tuple(int(t*d) for t in row) for row in A)
    return tuple(tuple(t//content(A) for t in row) for row in A)
def Vint(n,J,b,d):
    # Integrate the original polynomials at 1 and 9 without modular shortcuts.
    def integral(k,z):
        return sum(F((-1)**(s+t)*comb(b,s)*comb(d,t)*9**(d-t)*z**(k+s+t+1),k+s+t+1)
                   for s in range(b+1) for t in range(d+1))
    N=J+b+d;rows=[]
    for k in (J-1,J):
        K=factorial(k+b+d+1)//(factorial(k)*factorial(b)*factorial(d))
        A,B=integral(k,9),integral(k,1)
        rows.append([K*A,K*F(3,2)**n*(B-A)])
    return prim(rows)
def strip(n,m):
    while (t:=gcd(n,m))>1:n//=t
    return n
def egcd(a,b):
    if not b:return (1 if a>0 else -1),0
    t,s=egcd(b,a%b)
    return s,t-(a//b)*s
def root(V,Y):
    (a,b),(c,d)=V
    W=strip(abs(det(V)),6*gcd(a,c))
    s,t=egcd(a,c)
    beta=-(s*b+t*d)*pow(s*a+t*c,-1,W)%W
    W=strip(W,Y-beta)
    ck(all(z%W==0 for z in mv(V,beta,1)))
    return W,beta%W
def step(Y,beta,W,k):
    bm=2**k*beta*pow(3**k,-1,W)%W
    q=3**k*W;p=2**k*Y-3**k*bm
    ck(gcd(q,p)==1)
    return bm,p,q
def matrix_suite():
    for J,b,d in product(range(1,8),range(1,6),range(1,6)):
        n=2*(J+b+d)+rng.randrange(2,13)
        V=Vint(n,J,b,d);D=abs(det(V))
        ck(D and content(V)==1)
        X=F(3,2)**n
        Y=-(-X//1)
        if Y%3==0:Y+=1
        W,beta=root(V,Y);Z=mv(V,Y,1);Zx=mv(V,X,1)
        H=gcd(*Z);u,v=zip(*V)
        ck(H and D%W==0)
        if W>1:C['nontrivial W matrices']+=1
        if H>1:C['nontrivial H matrices']+=1
        last=None
        for k in range(7):
            bm,p,q=step(Y,beta,W,k)
            alpha=(F(2,3)**k*X-bm)/W
            B=tuple((3**k*a,(3**k*bm*a+2**k*c)//W) for a,c in V)
            g=gcd(*u,2**k)*gcd(*v,3**k)
            ck(g==content(B))
            ck(abs(det(B))*W==6**k*D)
            ck(mv(B,p,q)==tuple(6**k*t for t in Z))
            ck(mv(B,alpha,1)==tuple(F(2**k,W)*t for t in Zx))
            ck(gcd(*mv(prim(B),p,q))*g==6**k*H)
            if last:
                bm0,p0,q0,B0=last
                t=(2*bm0-3*bm)//W;A=((3,-t),(0,2))
                ck(mm(B0,A)==B and mv(A,p,q)==(6*p0,6*q0))
                C['sixfold transitions']+=1
            last=bm,p,q,B
            for h,r in [(1,1),(1,pow(p,-1,q)),(4,7),(-2,13),(0,q)]:
                lhs=(r*p-h)%q==0
                rhs=(2**k*Y*r-h)%3**k==0 and all((2**k*r*z-h*a)%W==0 for a,z in zip(u,Z))
                ck(lhs==rhs)
                C['matrix residue tests']+=1
            if Z[1] and Zx[1]:
                w,x=B[0];y,z=B[1]
                t=F(w*p+x*q,y*p+z*q)
                t0=(w*alpha+x)/(y*alpha+z)
                ck(abs(t-t0)*t.denominator**2==F(D,H**2)*(Y-X)*abs(Z[1]/Zx[1]))
                C['normalized errors']+=1
            C['matrix steps']+=1
def vecs(Y,beta,W,k,R,H):
    _,p,q=step(Y,beta,W,k)
    return [(r,h) for r in range(1,R+1) for h in range(-H,H+1) if h and (r*p-h)%q==0]
def late(Y,j,R,H):
    return [(r,h) for r in range(1,2*R+1) for h in range(-H,H+1)
            if h and (r*2**j*Y-h)%3**j==0]
def artificial():
    Y=pow(2**9,-1,3**11);beta=Y-1
    ck((5,5) in vecs(Y,beta,5,9,10,5))
    ck((1,1) not in vecs(Y,beta,5,9,10,5))
    for j in (9,10,11):ck(not vecs(Y,beta,55,j,10,5))
    C['nonprimitive example']+=1
    # Make both an early and a late (mod 3^j only) witness deliberately.
    pool=[5,7,11,13,17,19,23,29,31,37,41,43,47]
    W0=prod(pool)
    for z in range(450):
        R,H=rng.choice([(5,5),(1,20),(12,2),(14,1),(2,11)])
        i=rng.choice([0,1,2]);j0=rng.choice([9,10,11])
        h0=rng.choice([t for t in (-2,-1,1,2) if abs(t)<=H])
        # Y determines both the low 3-adic class and the high one.
        r1=rng.choice([r for r in range(1,2*R+1) if r%3])
        h1=rng.choice([h for h in range(-H,H+1) if h%3])
        Y=h1*pow(2**j0*r1,-1,3**j0)%3**j0
        early=[(r,h) for r in range(1,2*R+1) for h in [h0,-h0]
               if gcd(r*h,3*W0)==1 and (2**i*Y*r-h)%3**i==0]
        if not early:i=0;early=[(1,h0)]
        r0,h0=rng.choice(early)
        beta=Y-h0*pow((2**i)*r0,-1,W0)
        ck((r0,h0) in vecs(Y,beta,W0,i,2*R,H))
        N=r0*h1-2**(j0-i)*r1*h0
        ck(N and 2*R*H<2**(9-i) and 4*R*H*4<3**9)
        B=1
        for p in pool:
            if N%p:
                B*=p
                if B>min(2*R,H):break
        ck(gcd(B,N)==1 and B>min(2*R,H))
        for j in range(9,12):
            for r,h in late(Y,j,R,H):
                ck(2**j*r*h1==2**j0*r1*h)
                T=r0*h-2**(j-i)*r*h0
                ck(h*N==h1*T and 2**(j-i)*r*N==2**(j0-i)*r1*T)
                C['cross products']+=1
            W=B*prod(p for p in pool if B%p and rng.randrange(2))
            ck(not vecs(Y,beta,W,j,2*R,H))
            ck(not vecs(Y,beta,W,j+1,R,H))
            C['paired exclusions']+=1
        C['forced products']+=1
def cf(t):
    a,b=t.numerator,t.denominator
    p,u,q,v=0,1,1,0
    while b:
        e,y=divmod(a,b);a,b=b,y
        p,u=u,p+e*u;q,v=v,q+e*v
        yield F(u,v)
def fraction_suite():
    for _ in range(650):
        Y=rng.choice([1,4,5,7,17,26,52]);beta=rng.randint(-900,900)
        W=prod(p for p in (5,7,11,13,17,19,23,29,31) if (Y-beta)%p)
        k=rng.randint(0,10);R=12;H=14
        if W<10000 or vecs(Y,beta,W,k,2*R,H):continue
        E=rng.choice([F(1,2),F(9,20),F(41,100),F(499,1000)])
        delta=E/(6**k*W)
        for j in (k,k+1):
            bm,p,q=step(Y,beta,W,j)
            x=F(p,q)
            alpha=(F(2,3)**j*(Y-delta)-bm)/W
            chain=list(cf(alpha));e=q*q*(x-alpha)
            ck(e==E*6**(j-k) and (x in chain)==(j==k))
            b=pow(p,-1,q)
            ck(min(min(h*b%q,-h*b%q) for h in range(1,H+1))>R)
            for r in range(1,R+1):
                y=r*alpha
                ck(min(y%1,(-y)%1)>F(H,q))
                C['real exclusion tests']+=1
            t=next(z for z in chain if z.denominator>R)
            ck(t.denominator*H<q)
            C['CF crossings']+=1
            if j==k:
                t=chain.index(x)
                ck(chain[t-1].denominator==b)
                ck(chain[t+1].denominator//q in (1,2))
            else:
                # det 1 or 2 maps with bounded lower-left coefficient.
                for _ in range(12):
                    c=rng.randint(-R,R);d=rng.randint(-R,R)
                    if gcd(c,d)!=1:continue
                    a,l=egcd(d,c);m=rng.choice([1,2])
                    a*=m;b=-l*m
                    y=F(a*p+b*q,c*p+d*q)
                    y0=(a*alpha+b)/(c*alpha+d)
                    ck(abs(y-y0)*y.denominator**2>1 and y not in list(cf(y0)))
                    C['transformed exits']+=1
        C['synthetic paired CF']+=1
def model_suite():
    # Finite analogue with a toy product of primes; no appeal to large-n estimates.
    P=prod([5,11,13,17,19,23,29,31,37,41,43,47,53])
    for M in range(1000,1351,7):
        for n in range(3*M+3,3*M+6):
            u,v=M*19//20,(M+1)//2
            x=F(3,2)**n
            beta=3**(n-2)*pow(2**(n-3),-1,P)%P
            Y=3*((x+1)//3+1)+1
            while gcd(Y-beta,P)>1:Y+=3
            a=-3**n%2**u;B=2**u*3**v
            a+=2**u*((2**n*Y-a)*pow(2**u,-1,3**v)%3**v)
            a+=-((a-x/2)//B)*B
            A=2**n*Y-a
            ck(B<x/4 and x/2<=a<=3*x/4 and gcd(a,6)==1)
            ck((A-3**n)%B==0 and F(A,2**n)-x>1 and Y%3==1)
            for j in [0,M//40,48*M//100,v]:
                ck((F(A,2**n)*F(2,3)**j).denominator==2**(n-j))
            C['surrogate numerators']+=1
if __name__=='__main__':
    matrix_suite();artificial();fraction_suite();model_suite()
    ck(C['synthetic paired CF']>500 and C['nontrivial H matrices']>0)
    for k,v in sorted(C.items()):print(k,v)
    print('F115 AUDIT PASS')
