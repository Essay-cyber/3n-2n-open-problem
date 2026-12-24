"""Finite, exact checks for F112. Synthetic intervals are explicitly separated."""
from audit111 import matrices,det,prim,same
from fractions import Fraction as F
from math import gcd,isqrt
from collections import Counter
cnt=Counter()
def ck(b):
    if not b:raise ArithmeticError('verification failure')
def val(x,p):
    if not x:return 10**7
    v=0
    while x%p==0:
        v+=1;x//=p
    return v
def act(V,p,q):return tuple(a*p+b*q for a,b in V)
def evaldata(V,p,q):
    D=abs(det(V));u,v=act(V,p,q)
    h=gcd(u,v);g=D//h
    ck(D%h==0)
    Q=h*gcd(2,g,h)
    return h,g,Q,(u//h,v//h)
def pullback(V,k):
    return prim([[a*3**k,b*2**k] for a,b in V])
def convergents(x):
    a,b=x.numerator,x.denominator
    pp,p,qq,q=0,1,1,0
    while b:
        j,r=divmod(a,b)
        pp,p=p,j*p+pp
        qq,q=q,j*q+qq
        yield F(p,q)
        a,b=b,r
def cfcheck(Y,X,k,W,beta):
    ck(0<Y-X and Y%3 and gcd(W,6)==1 and k>=1)
    p=2**k*Y;q=3**k
    b=(2**k*beta*pow(q,-1,W))%W
    g=gcd(W,Y-beta)
    u=(p-q*b)//g;v=q*W//g
    a=F(p-q*b,q*W)
    ck((a.numerator,a.denominator)==(u,v))
    ck(gcd(u,v)==1 and val(v,3)==k and W%v!=0)
    x=(F(2,3)**k*X-b)/W
    e=6**k*W*(Y-X)/g**2
    ck(e==v*v*(a-x))
    B=pow(u,-1,v)
    T=1/e-F(B,v)
    conv=list(convergents(x))
    ck((T>1)==(a in conv))
    for H in (W,q*W,v,v+1,3*v+4):
        pred=(H>=v and T>1 and v*(T//1)+B>H)
        real=next(f for f in reversed(conv) if f.denominator<=H)
        ck(pred==(a==real))
        if H==q*W:
            ck(pred==(T>=g and T>1))
        cnt['CF cutoffs']+=1
    cnt['scaled fractions']+=1
    cnt['is convergent' if T>1 else 'not a convergent']+=1
    return a
def shift(V,Y,k,X,L):
    p=2**k*Y;q=3**k;W=pullback(V,k)
    u=gcd(V[0][0],V[1][0]);w=gcd(V[0][1],V[1][1])
    c=2**min(k,val(u,2))*3**min(k,val(w,3))
    h,g,Q,z=evaldata(V,Y,1)
    h1,g1,Q1,z1=evaldata(W,p,q)
    ck(h1*c==6**k*h and g1*c==g and z==z1 and Q1==h1*gcd(2,g1,h1))
    y=F(p,q);m=F(2,3)**k*X;r=F(4,3)**k*L
    ck((y-m)*2**k*L==(Y-X)*r)
    ck(q*(m+r)-p==q*r-2**k*(Y-X))
    if 0<=Y-X<=L:
        rho=Q1*r*r/(abs(q*m-p)+abs(q*(m+r)-p))**2
        ck(rho==F(Q1,q*q))
        cnt['in-interval evaluations']+=1
    if u%2!=0 and w%3!=0:
        ck(c==1 and Q1==6**k*h*gcd(2,g))
        cnt['transport c=1']+=1
    cnt['transports']+=1
    return Q1
def synthetic():
    V=[[3,-38],[0,70]];Y=40;X=F(40)-F(1,10**8);L=F(1,10**7)
    for k in range(1,5):
        Q=shift(V,Y,k,X,L);rho=F(Q,9**k)
        cf=cfcheck(Y,X,k,35,1)
        tau2=abs(det(pullback(V,k)))*(F(4,3)**k*L)**2
        ck(4*tau2<rho**2)
        if k>1:ck(36*tau2<(1-rho)**2)
        if k==1:ck(cf==F(8,105) and rho==F(4,3))
        print('toy',k,Q,rho,cf)
    # General fixed kernels need not have a contiguous capture window.
    V=[[8,11-8*Y],[0,22]]
    flags=[2*shift(V,Y,k,X,L)>=9**k for k in range(1,6)]
    ck(flags==[True,True,False,True,False])
    print('toy non-contiguous capture',flags)
    for W in (1,5,7,35,77,143,1001):
        for beta in (0,1,7,42,99):
            for Y in (1,2,5,40,101,121):
                for j in (1,4,8,12,18,24,40,55):
                    X=Y-F(1,2**j)
                    for k in range(1,8):cfcheck(Y,X,k,W,beta)
def integral_checks():
    for n in (42,60,83,101,135,177,225,282,447):
        M=n//3-1
        X=F(3,2)**n;L=F(3,4)**n
        for J,b,d in [(838*M//1000,338*M//1000,M-338*M//1000),(5*M//6,M//3,2*M//3),(max(1,M-1),M//3+1,2*M//3+2)]:
            V=matrices(n,J,b,d)
            N=J+b+d;s=b+d+1
            for k in (1,2,3,5):
                W=pullback(V,k)
                ck(same(W,matrices(n-k,J,b,d)))
                cnt['independent matrix shifts']+=1
                for Y in (1,5,8,2**7,11,101):
                    shift(V,Y,k,X,L)
            for p in range(5,N+1):
                if any(p%q==0 for q in range(2,isqrt(p)+1)):continue
                if max(s,J)<p<=N:c=1
                elif max(b,d)<p<min(J,s) and 3*p>N+1:c=2
                else:continue
                root=(9**c-1)*pow(3,n,p)*pow(9**c*pow(2,n,p),-1,p)%p
                ck(det(V)%p==0 and det(V)%(p*p)!=0)
                for Y in (root,root+1,root+2):
                    h,g,Q,z=evaldata(V,Y,1)
                    ck(gcd(h,p)==gcd(Y-root,p))
                    cnt['local equivalences']+=1
    print(dict(cnt))
if __name__=='__main__':
    synthetic()
    integral_checks()
    print('F112 AUDIT PASS')
