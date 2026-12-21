"""Top prime-power test for the rational integrals at the dominant poles."""
from math import comb
from functools import lru_cache
from itertools import product

@lru_cache(None)
def digits(p,b,d):
    g=[0]*(b+d+1)
    for i in range(b+1):
        for j in range(d+1):
            g[i+j]+=(-1)**(i+j)*comb(b,i)*comb(d,j)*9**(d-j)
    return [z%p for z in g]
def coeff(p,b,d,k):
    if k<0 or k>b+d:return 0
    A,B=1,0
    while b or d or k:
        g=digits(p,b%p,d%p)
        def f(i):return g[i] if 0<=i<len(g) else 0
        r=k%p
        A,B=(A*f(r)+B*f(r-1))%p,(A*f(r+p)+B*f(r+p-1))%p
        b//=p;d//=p;k//=p
        if A==B==0:return 0
    return A
def leading(p,b,d):
    y=1
    while b or d:
        u=b%p;v=d%p
        if u+v>=p:return 0
        y=y*comb(u+v,u)%p
        b//=p;d//=p
    return y
def pair(p,t,j,r):
    # Prefix of binom(t+i,i) r^i for i up to j and its first moment.
    s=0;A=1;W=0;R=0;z=1
    while t or j:
        g=[comb(t%p+i,i)*r**i%p for i in range(p-t%p)]
        a=sum(g[:j%p])%p;b=sum(g)%p;c=g[j%p] if j%p<len(g) else 0
        if z:
            W=sum(i*v for i,v in enumerate(g))%p
            R=sum(i*v for i,v in enumerate(g[:j%p]))%p
        else:
            R=(W*a+R*c)%p;W=W*b%p
        A,s=A*b%p,(A*a+s*c)%p
        j//=p;t//=p;z=0
    # A,s for [0,j) in original variables; include j separately in caller
    return s,R
def calc(p,b,d):
    M=b+d;a=2*b-1;N=a+M+2
    W=1
    while W*p<=N:W*=p
    if p==13 and not leading(13,b,b):return (0,0,0)
    if p==7 and not leading(7,b,d):return (0,0,0)
    if p==5 and not leading(5,d,d):return (0,0,0)
    def I(i,j=0,k=0):
        A=B=0
        for l in range((a+i)//W+1,N//W+1):
            x=coeff(p,b-j,d-k,l*W-a-i-1)
            if not x:continue
            x=x*pow(l,-1,p)%p
            A+=x;B+=x*pow(9,l,p)
        return A%p,B%p
    if p in (11,17):
        t,m,r=(d,b,4) if p==11 else (b,d,(9*pow(8,-1,17))%17)
        z,w=pair(p,t,m+1,r)
        h1=((m+1)*z-w)%p;h2=-(M+2)*z%p
        A,B,C=I(-1),I(0),I(1)
        def f(i,j):return h1*(A[i]*B[j]+B[i]*A[j])+h2*(A[i]*C[j]+C[i]*A[j]+2*B[i]*B[j])
    elif p==7:
        A,B=I(0),I(1)
        C,D,E=I(0,1),I(1,1),I(2,1)
        def f(i,j):return A[i]*B[j]+B[i]*A[j]+36*(M+1)*A[i]*A[j]+8*b*(E[i]*C[j]+C[i]*E[j]-2*D[i]*D[j])
    elif p==13:
        A,B=I(0),I(1)
        C,D=I(0,1,-1),I(1,1,-1)
        def f(i,j):return (b+1)*(A[i]*B[j]+B[i]*A[j])+(36*(d+1)+2*b)*A[i]*A[j]+b*(2*C[i]*C[j]-C[i]*D[j]-D[i]*C[j])
    elif p==5:
        A,B=I(0),I(1)
        C,D=I(0,-1,1),I(1,-1,1)
        def f(i,j):return (d+1)*(A[i]*B[j]+B[i]*A[j])+(4*(b+1)+18*d)*A[i]*A[j]+d*(18*C[i]*C[j]-C[i]*D[j]-D[i]*C[j])
    return tuple(f(i,j)%p for i,j in ((0,0),(0,1),(1,1)))

