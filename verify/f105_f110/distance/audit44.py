"""Independent small integer regression checks, not a replacement for the uniform estimates."""
from math import comb, factorial as fac, prod
from fractions import Fraction as F
from analytic44 import check

def v(a,p):
    r=0
    while a%p==0:
        r+=1
        a//=p
    return r

def algebra():
    count=0
    for J in range(1,12):
        for b in range(10):
            for d in range(10):
                N=J+b+d; a=J+d; m=b+d+1
                D=1
                for p in range(2,N+1):
                    if any(p%k==0 for k in range(2,p)):continue
                    t=p
                    while t<=N:
                        if N//t-J//t-b//t-d//t==2:D*=p
                        t*=p
                rows=[]
                for i in range(2):
                    k=J-1+i; K=fac(N+i)//(fac(k)*fac(b)*fac(d))
                    P=K*sum(F(comb(d,l)*(-1)**l*9**(d-l)*fac(k+l)*fac(b),fac(k+l+b+1)) for l in range(d+1))
                    E=K*sum(F(comb(b,l)*(-9)**l*fac(k+l)*fac(d),fac(k+l+d+1)) for l in range(b+1))
                    q=[(-1)**d*comb(k+d-l,d)*comb(b+l,b) for l in range(k+1)]
                    Q=sum(w*9**l for l,w in enumerate(q))
                    check(all(w%D==0 for w in q))
                    check(P==(-8)**m*Q+9**(a+i)*E and P%D==0 and E%D==0)
                    rows.append((P,Q,E))
                check(rows[0][2]*rows[1][1]-9*rows[1][2]*rows[0][1]==(-1)**d*fac(N)//(fac(J)*fac(b)*fac(d)))
                count+=1
    print("integral pairs",count)
def endpoints():
    descent=0
    for m in range(3,2501):
        Y=3**m//2**m+1
        r=v(Y,3)
        check(r<=m-2)
        for j in range(r+1):
            n=m-j
            y=3**n//2**n+1
            check(2**j*Y==3**j*y)
            check((2**n*y-3**n)*3**j==2**m*Y-3**m)
            # Also use enlarged thresholds so true and false outcomes are both represented.
            for a,b in ((1,1),(7,5),(4,3),(9,8)):
                check(((2**n*y-3**n)*(2*b)**n < a**n*3**n)==
                      ((2**m*Y-3**m)*2**m*b**n < 2**j*3**m*a**n))
            descent+=1
    print("endpoint pairs",descent)
def windows():
    points=0
    for a in [3,100,101,714,1234]:
        for p in (5,7,10,12):
            g=[52]
            for i in range(1,p-3):
                h=1<<(i+3)
                g.append(g[-1]+1+(117*h+199)//200)
            def rec(n,i,m):
                nonlocal points
                G=g[i]; L=16<<i
                def err(j,val):
                    den=2**(n+j)
                    return ((3**(n+j)*2**G-den*val)%(den*2**(G+L-j))),den
                t,u=err(0,m)
                check(t<2*u)
                if not i:
                    for j in range(16):
                        t,u=err(j,m)
                        check((t+u)*2**j<u*3**(1+j))
                        m=3*m//2
                        points+=1
                    return
                s=L//2; h=G-g[i-1]; mod=2**(s+g[i-1])
                rec(n,i-1,(m>>h)%mod)
                rec(n+s,i-1,((m*3**s)>>(h+s))%mod)
            rec(a,p-4,(3**a*2**g[-1]//2**a)%(2**(g[-1]+2**p)))
    print("window points",points)
if __name__=='__main__':
    algebra()
    endpoints()
    windows()
    print("AUDIT PASS")
