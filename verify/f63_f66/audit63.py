"""Independent, exact, finite sanity checks. No floating point, no third-party dependencies."""
from fractions import Fraction as F
from random import Random
from math import prod,gcd,comb
from period50 import index
def check(b):
    if not b:raise ArithmeticError('audit failed')
def sub(u,v,n):return tuple(x-y*n for x,y in zip(u,v))
def det(B):
    (a,b),(c,d)=B
    return abs(a*d-b*c)
def triangular(rows):
    A=list(rows)
    n=len(A[0])
    for j in range(n):
        while True:
            i=min((i for i in range(j,len(A)) if A[i][j]),key=lambda i:abs(A[i][j]))
            A[j],A[i]=A[i],A[j]
            if A[j][j]<0:A[j]=tuple(-x for x in A[j])
            w=A[j][j]
            for i in range(j+1,len(A)):
                if A[i][j]: A[i]=sub(A[i],A[j],(2*A[i][j]+w)//(2*w))
            if not any(r[j] for r in A[j+1:]):break
        for i in range(j):
            A[i]=sub(A[i],A[j],(2*A[i][j]+w)//(2*w))
    check(all(not any(r) for r in A[n:]))
    return A[:n]
def multiply(r,v):
    a,b=v
    return tuple(a*x+b*y for x,y in zip(r+(0,),(0,)+r))
def gen(k,t,D):
    # Exact sum of all configurations of cost <= kt, with degree-by-degree row reduction.
    old=[[(1,)]]*(k*t+1)
    for j in range(k):
        old=[triangular(multiply(r,v) for u in range(min(len(D),b+1))
            for v in D[u] for r in old[b-u]) for b in range(k*t+1)]
    return old[-1]
def one(k,t,D,C,L,theta):
    P=[D[min(len(D)-1,k*t//i)] for i in range(1,k+1)]
    H=list(map(det,P))
    d=[gcd(x[0][0],x[1][0]) for x in P]
    h=[z//b for z,b in zip(H,d)]
    check(all(y%x==0 for v in (d,h) for x,y in zip(v,v[1:])))
    rows=gen(k,t,D)
    m=[r[j] for j,r in enumerate(rows)]
    mu=[prod(h[:j])*prod(d[:k-j]) for j in range(k+1)]
    check(all(mu[j]**2<=mu[j-1]*mu[j+1] for j in range(1,k)))
    c=C**(2*k)
    for j,r in enumerate(rows):
        check((m[j]*c)%mu[j]==0 and (mu[j]*c)%m[j]==0)
        check(prod(mu[j:])<=prod(prod(H[:i]) for i in range(j,k+1)))
        check(all(2*abs(r[i])<=m[i] for i in range(j+1,k+1)))
        # Translate a reduced row from Taylor coordinates into the interval coordinates.
        g=[sum(r[i]*L**i*comb(i,s)*(-theta)**(i-s) for i in range(s,k+1)) for s in range(k+1)]
        check(sum(map(abs,g))<=(k+1)*2**k*max(mu[j]*L**j,mu[k]*L**k)*c)
    return int(m!=mu)
def finite():
    rng=Random(20261220)
    count=rows=sf=diff=0
    for k in range(2,8):
        for it in range(36):
            t=1+it%2
            U=t+1+it%3
            R,S=2**rng.randrange(3),3**rng.randrange(5)
            Y=rng.randrange(-130,131)
            D=[((R*Y,R),(S,0))]
            ps=[];C=1
            for i in range(U):
                v,w=D[-1]
                if rng.getrandbits(1):v,w=w,v
                p=([2,3,5,7,11,13][i] if it%3==0 else rng.choice([2,2,3,3,5,7,1]))
                if p in ps:C*=p
                ps.append(p)
                D.append((sub(v,w,rng.randrange(-8,9)),tuple(z*p for z in w)))
            D.reverse()
            check(det(D[0])==R*S*prod(ps))
            diff+=one(k,t,D,C,F(3,7)**(1+it%3),F(it%5,4))
            count+=1;rows+=k+1;sf+=int(C==1)
    print('nested chains, pivots, squarefree chains, unequal profiles:',count,rows,sf,diff)
def examples():
    for M,B,s,num in [(12,5,5,2331),(20,8,7,459)]:
        n=3*(M+1); t=(s-1)//2; S=3**(n-2*(M+B))
        def H(j):return S*index(2*B-j,B-j,M-B+j,s+2*j)
        l,m,r=map(H,[-t,0,t])
        check(l%m==0 and m%r==0 and gcd(l//m,m//r)==1)
        # m/r is squarefree in both tests, so the smaller Smith invariant b1 is 1.
        check(all((m//r)%(z*z)!=0 for z in range(2,m//r+1)))
        V=F(3,4)**(3*n)*m*r*r
        check(num<1000*V<num+1)
        print('n, H0, H+, floor(1000000 V*)',n,m,r,int(10**6*V))
def curve(A,B,C):
    # y^2+xy=x^3+A*x^2+B*x+C
    b2,b4,b6,b8=1+4*A,2*B,4*C,(1+4*A)*C-B*B
    return b2*b2-24*b4,-b2*b2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
def invariants():
    count=0
    for b in range(1,241,2):
        for c in range(32,769,32):
            a=c-b
            if a<=0 or gcd(a,b)>1:continue
            e=1 if a%4==1 else -1
            A=e*(a+c); B=a*c
            check((A-1)%4==0 and B%16==0)
            for y,z,cc,dd in [(B//16,0,A*A-3*B,(a*b*c)**2//256),
                            (-B//4,-A*B//16,A*A+12*B,B*b**4//16)]:
                check(curve((A-1)//4,y,z)==(cc,dd) and gcd(cc,dd)==1)
            count+=1
    print('coprime triples, integral models:',count,2*count)
if __name__=='__main__':
    examples(); finite(); invariants(); print('EXACT CHECKS PASS')

