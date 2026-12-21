"""Independent small exact checks and large digit tests. Numbers shown up to a common nonzero field scalar."""
from localtop import calc,coeff,pair,leading
from height import check,mul,one,v,F
from four import one as fourone
from math import comb
from itertools import product
examples=[(4350502273,4843396915),(4350506230,4844197687),(4349081184,4845758230)]

# Independent high-digit evaluation via recursion on a polynomial at a single target index.
def extract(p,b,d,r):
    if r<0 or r>b+d:return 0
    x=[1]
    for _ in range(b%p):x=mul(x,[1,-1])
    for _ in range(d%p):x=mul(x,[9,-1])
    if b<p and d<p:return x[r]%p
    return sum(x[i]*extract(p,b//p,d//p,(r-i)//p)
               for i in range(r%p,len(x),p) if x[i]%p)%p
def moments(p,b,d,i,y,z):
    a=2*b-1;N=a+b+d+2
    W=1
    while W*p<=N:W*=p
    out=[0,0]
    for k in range(1,N//W+1):
        r=k*W-1-a-i
        q=extract(p,b-y,d-z,r)
        check(q==coeff(p,b-y,d-z,r))
        for j,X in enumerate((1,9)):
            out[j]=(out[j]+q*pow(X,k*W,p)*pow(k,-1,p))%p
    return out
def prefix(p,d,b,x): # prefix 0..b from highest digit, right recursion
    if b<0:return 0,0
    if b==0:return 1,0
    P=1
    while p*P<=b:P*=p
    A=B=0
    for k in range(b//P+1):
        t=d//P%p
        if t+k>=p:break
        u=comb(k+t,k)*pow(x,k*P,p)
        i,j=prefix(p,d%P,min(P-1,b-k*P),x)
        A+=u*i;B+=u*(j+k*P*i)
    return A%p,B%p
# Memorize the independent prefix recursion to avoid enumerating the large coefficient range.
from functools import lru_cache
prefix=lru_cache(None)(prefix)
def sec(p,b,d):
    def I(i,y=0,z=0):return moments(p,b,d,i,y,z)
    def S(x,y):return [2*x[0]*y[0], x[0]*y[1]+x[1]*y[0],2*x[1]*y[1]]
    def V(x):return [x[0]**2,x[0]*x[1],x[1]**2]
    if p==7:
        check(leading(p,b,d))
        A,B=I(0),I(1);u,v,w=I(0,1),I(1,1),I(2,1)
        T=[(1,S(A,B)),(36*(b+d+1),V(A)),(8*b,S(u,w)),(-16*b,V(v))]
    if p==11:
        z,w=prefix(p,d,b,4)
        check((z,w)==pair(11,d,b+1,4))
        A,B,C=I(-1),I(0),I(1)
        T=[((b+1)*z-w,S(A,B)),(-(b+d+2)*z,S(A,C)),(-2*(b+d+2)*z,V(B))]
    if p==13:
        check(leading(13,b,b) and pow(-2,2*b+1,13)!=1)
        A,B=I(0),I(1);u,w=I(0,1,-1),I(1,1,-1)
        T=[(1+b,S(A,B)),(36*(d+1)+2*b,V(A)),(2*b,V(u)),(-b,S(u,w))]
    return tuple(sum(q*r[i] for q,r in T)%p for i in range(3))
def small():
    for p,b,M,C,e in [(7,114,241,352,3*242),(11,35,74,121,2*69),
                     (13,44,93,352,89),(13,44,93,144,89),
                     (5,123,260,2601,2*(260-123)+1),(17,44,93,2601,174)]:
        a=2*b-1;d=M-b;k=0
        while p**(k+1)<=a+M+2:k+=1
        raw=(one if p in (7,11,13) else fourone)(C,a,b,d)
        T=[x*p**(e+2*k) for x in raw]
        r=[x.numerator*pow(x.denominator,-1,p)%p for x in T]
        z=calc(p,b,d)
        check(any(r) and any(z) and all((r[i]*z[j]-r[j]*z[i])%p==0 for i,j in product(range(3),repeat=2)))
        print('direct',p,b,M,C,r,'model',z)
    print('SMALL PASS')
def big():
    for b,d in examples:
        M=b+d;N=2*b+M+1
        check(4729*M<=10000*b<=4732*M)
        print('n M b d N',3*(M+1),M,b,d,N)
        for p,e in [(7,3*(M+1)),(11,4*b-2),(13,2*b+1)]:
            k=0
            while p**(k+1)<=N:k+=1
            z=calc(p,b,d)
            check(z==sec(p,b,d) and all(z))
            print(p,'k',k,'top',z,'exact denominator exponent',e+2*k)
    print('BIG PASS')
if __name__=='__main__':big();small()
