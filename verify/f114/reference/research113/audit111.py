"""Independent finite checks of shifts, prime roots, content and constrained rounding."""
from math import gcd, lcm, comb, isqrt
from fractions import Fraction as F
from itertools import product
from collections import Counter
tot=Counter()
def ck(b):
    if not b: raise ValueError('audit failed')
def eg(a,b):
    if b==0:return (1 if a>0 else -1,0)
    u,v=eg(b,a%b)
    return v,u-a//b*v
def det(V):
    (a,b),(c,d)=V
    return a*d-b*c
def prim(V):
    u=lcm(*(t.denominator for row in V for t in row))
    W=[[int(t*u) for t in row] for row in V]
    v=gcd(*W[0],*W[1])
    return [[t//v for t in row] for row in W]
def mat(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def same(V,W):
    return V==W or V==[[-v for v in w] for w in W]
def matrices(n,J,b,d):
    N=J+b+d;m=b+d+1
    V=[];F0=[]
    for i,q in enumerate((J,N+1)):
        k=J-1+i
        S=(-1)**d*sum(comb(k+d-l,d)*comb(b+l,b)*9**l for l in range(k+1))
        E=sum((-9)**l*comb(k+l,l)*comb(N+i,b-l) for l in range(b+1))
        V.append([(-1)**m*F(2)**(n-3*m)*9**i*E,F(3)**(n-2*J-2*d)*S])
        def beta(j,r):return F(1,(j+r+1)*comb(j+r,r))
        low=sum((-1)**s*comb(d,s)*9**(d-s)*beta(k+s,b) for s in range(d+1))
        high=9**(J+i+d)*sum((-9)**s*comb(b,s)*beta(k+s,d) for s in range(b+1))
        F0.append([q*high,q*F(3,2)**n*(low-high)])
    ck(abs(det(V))==F(2)**(n-3*m)*F(3)**(n-2*J-2*d)*comb(N,J)*comb(N-J,b))
    V=prim(V)
    ck(same(V,prim(F0)))
    tot['integral pairs']+=1
    return V
def local(n,J,b,d,V):
    m=b+d+1;N=J+b+d
    for p in range(5,N+1):
        if any(p%q==0 for q in range(2,isqrt(p)+1)):continue
        if max(m,J)<p<=N:c=1
        elif max(b,d)<p<min(J,m) and 3*p>N+1:c=2
        else:continue
        t=(9**c-1)*pow(3,n,p)*pow(9**c*pow(2,n,p),-1,p)%p
        ck(det(V)%p==0 and det(V)%(p*p)!=0)
        ck(all((a*t+e)%p==0 for a,e in V))
        tot['root c='+str(c)]+=1
def direction(V,p,q,x,L):
    u,v=eg(p,q)
    ck(p*u+q*v==1)
    # V*(p,q) and V*(v,-u), columns in the basis (S,ell).
    y,t=[a*p+b*q for a,b in V]
    h=gcd(y,t);D=abs(det(V));g=D//h
    y//=h;t//=h
    a,c=eg(y,t)
    s,j=[r*v-k*u for r,k in V]
    b=a*s+c*j
    ck(abs(y*j-t*s)==g)
    delta=gcd(h,g)
    Q=h*gcd(2,delta)
    # Smith basis through adj(V). Verify the g and d(z) formulas by enumeration below.
    ck(gcd(V[1][1]*y-V[0][1]*t,-V[1][0]*y+V[0][0]*t)==g)
    r=delta//gcd(2*b,delta)
    ck(gcd(delta,b)==1)
    A=Q*g//h
    # B is the S*ell half coefficient. Require 2*b*B = b*b*Q/h (mod delta).
    z=gcd(2*b,delta)
    B0=0 if r==1 else ((b*b*(Q//h)//z)*pow((2*b)//z,-1,r))%r
    t0=q*x-p;t1=q*(x+L)-p;R=abs(t0)+abs(t1)
    val=L/R*(1 if t1>=0 else -1)
    if t0:
        k=(val-u*x-v)/t0
    else:
        k=(-L/R-u*(x+L)-v)/t1
    ends=(x,x+L)
    ck(max(abs(u*w+v+k*(q*w-p)) for w in ends)==L/R)
    B=B0+r*round((Q*k-B0)/r)
    H=B-b*(Q//h)
    rhs=-b*b*(Q//h)-2*b*H
    ck(rhs%delta==0)
    w0=0 if h==delta else (rhs//delta)*pow(g//delta,-1,h//delta)%(h//delta)
    C0=(g*w0-rhs)//h
    step=g//delta
    C=C0+step*((B*B-Q*C0)//(Q*step)+1)
    W=w0+(C-C0)//step*(h//delta)
    ck(Q*C>B*B and A*W>H*H)
    K=[[h,b],[0,g]]
    ck(mat(list(zip(*K)),mat([[A,H],[H,W]],K))==[[D*Q,D*B],[D*B,D*C]])
    rho=Q*(L/R)**2
    def fun(z):
        S=u*z+v;e=q*z-p
        return Q*S*S+2*B*S*e+C*e*e
    sup=max(map(fun,ends))
    ck(rho<=sup<=rho+delta*L+(F(delta*delta,4)+F(2*D,delta))*L*L/rho)
    tot['roundings']+=1
    tot['Q=2h']+=int(Q==2*h)
def run():
    for n in [36,48,63,78,90,107,124,163,225,282,447,561,669]:
        M=n//3-1
        for J,b,d in [(838*M//1000,338*M//1000,M-338*M//1000),(5*M//6,M//3,2*M//3)]:
            N=J+b+d;C=10*J+9*b+d+10
            V=matrices(n,J,b,d)
            local(n,J,b,d,V)
            for A,shift,dd in [
                ([[0,J+1],[-9*(N+1),C]],(1,0,0),9*(J+1)),
                ([[N+1,-J],[9*(N+1),N+2-C]],(0,1,0),-8*(b+1)),
                ([[9*(N+1),-J],[9*(N+1),9*(N+2)-C]],(0,0,1),72*(d+1))]:
                ck(det(A)==(N+1)*dd)
                W=matrices(n,J+shift[0],b+shift[1],d+shift[2])
                ck(same(W,prim(mat(A,V))))
                local(n,J+shift[0],b+shift[1],d+shift[2],W)
                tot['transfers']+=1
            x=F(3,2)**n;L=F(3,4)**n
            Y=int(x)+1
            for p,q in [(Y,1),(Y-1,1),(1,0),(0,1),(2*Y+1,2),(3*Y-1,3)]:
                for center in (x,F(Y)-L/2,F(Y)):
                    direction(V,p,q,center,L)
    # Check d(z) and parity via exact Smith coordinates.
    for D in range(1,161):
        for a,b in product(range(-9,10),repeat=2):
            if gcd(a,b)!=1:continue
            g=gcd(D,b)
            ck(gcd(D*a*a,2*a*b,b*b)==g*gcd(2,g,D//g))
            tot['Smith directions']+=1
    print(dict(tot))
    print('AUDIT F111 PASS')
if __name__=='__main__':run()
