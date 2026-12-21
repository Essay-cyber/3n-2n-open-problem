"""Nested congruence lattices, with exact arithmetic only. Python >=3.10."""
from fractions import Fraction as F
from math import gcd,prod
from period50 import primes,carry
from products54 import det,dot,sub,mul
def need(ok):
    if not ok:raise ArithmeticError("check failed")
def levels(M,B,s):
    t=s//2
    need(s==2*t+1)
    return [min(M-B-s+1,(256-i)*t//i) for i in range(1,257)]
def bands(M,B,s,j):
    # Inclusive integer endpoints
    if j>M-B-s:return ()
    J=2*B; N=M+J
    return ((J+s+j,N-j,1),(max(B+s+j,(N+s+j)//3)+1,J-j-1,2))
def powers(x):
    for p in primes(x):
        q=p
        while q<=x:
            yield p,q
            q*=p
def conditions(M,B,s,j,pows):
    return [(p,q,c) for lo,hi,c in bands(M,B,s,j) for p,q in pows if lo<=q<=hi]
def crt(entries,n):
    # For p>=5: alpha*T+beta has beta == -b*alpha modulo p
    b=0; P=1
    for p,q,c in entries:
        if p<5:continue
        v=9**c
        z=(v-1)*pow(3,n,p)*pow(v*pow(2,n,p),-1,p)%p
        b+=P*((z-b)*pow(P,-1,p)%p)
        P*=p
    return P,b
def full(entries,n,M,B):
    # Basis of the actual affine lattice in (slope,constant).
    A=M+B
    m=M+1
    R=(-1)**m*2**(n-3*m);S=3**(n-2*A)
    u,v=(1,0),(0,1)
    for p,q,c in entries:
        if p==2: row=(int(c==2), int(c==1))
        elif p==3:row=(int(c*q>=A),-1 if c*q==A else int(c*q<A))
        else:row=((9**c-1)*pow(9,A,p)%p,9**c*pow(-8,m,p)%p)
        if dot(u,row)%p==0:u,v=v,u
        need(dot(u,row)%p!=0)
        v=sub(v,u,dot(v,row)*pow(dot(u,row),-1,p)%p); u=mul(u,p)
    H=abs(R)*S*prod(p for p,q,c in entries)
    out=[(R*x,S*y) for x,y in (u,v)]
    need(abs(det(*out))==H)
    return out
def metric(x,L,center=False):
    if center:x,L=x+L/2,L/2
    den=x.denominator*L.denominator//gcd(x.denominator,L.denominator)
    X,H=int(x*den),int(L*den)
    return lambda v:(v[0]*X+v[1]*den,v[0]*H),den
def reduce(rows,T):
    u,v=rows
    x,y=T(u),T(v)
    a,b,h=dot(x,x),dot(y,y),dot(x,y)
    while True:
        if b<a:u,v=v,u;a,b=b,a
        if 2*abs(h)<=a:break
        z=(2*h+a)//(2*a)
        v=sub(v,u,z)
        b,h=b+z*(z*a-2*h),h-z*a
    if u[0]<0:u=mul(u,-1)
    x,y=T(u),T(v)
    a,b,h=dot(x,x),dot(y,y),dot(x,y)
    need(a<=b and 2*abs(h)<=a and abs(det(u,v))==abs(det(*rows)))
    return u,v,a,b,h
def gauss_test(rows,x,L):
    T,den=metric(x,L,True)
    f,g,a,b,h=reduce(rows,T)
    c=gcd(*f);H=abs(det(*rows))
    # Compare the centered logarithmic length ratio without floating point.
    ok=F(b,a)*(H*L/2)**2*c**4*4>=H**4
    return ok,f
def cf_last(z,P):
    # Last regular convergent with denominator <= P, followed by first > P.
    n,d=z.numerator,z.denominator
    r,s=0,1;u,v=1,0
    while d:
        q,rem=divmod(n,d)
        r,u=u,r+q*u
        s,v=v,s+q*v
        if v>P:return r,s,u,v
        n,d=d,rem
    return u,v,None,None
def cf_test(x,L,P,b):
    need(2*P*L<1 and x.denominator>P)
    z=(x-b)/P
    p,q,r,h=cf_last(z,P)
    need(h is not None and q<=P<h and abs(p*h-r*q)==1)
    gap=abs(z-F(p,q))
    need(F(1,q*(h+q)) < gap <= F(1,q*h))
    side=F(p,q)>z
    if P%q or not side or h+q<=P/(q*L):return False,'out',q,h
    if h>=P/(q*L):return True,'in',q,h
    return gap<=L/P,'edge',q,h

