"""Independent integer checks and actual ceilings. No sampling is used in the proofs."""
from proof123 import T
from fractions import Fraction as F
from math import gcd,comb,factorial
from functools import lru_cache
from bisect import bisect_right
def test(x):
    if not x:raise ArithmeticError('test failed')
def primes(n):
    b=bytearray(n+1)
    for i in range(2,n+1):
        if b[i]:continue
        yield i
        for k in range(i*i,n+1,i):b[k]=1
ps=list(primes(50000))
@lru_cache(None)
def tag(j,b,d):
    # direct integral of the low polynomial
    D=factorial(j+b+d+1)
    def I(x):
        return sum((-1)**(r+s)*comb(b,r)*comb(d,s)*9**(d-s)
                   *(D//(j+r+s+1))*x**(j+r+s+1) for r in range(b+1) for s in range(d+1))
    return I(9),I(1)
def cf(x):
    a=[]
    while True:
        t=x.numerator//x.denominator
        a.append(t)
        if x==t:return a
        x=1/(x-t)
def matrix(n):
    J,B,D=(a*n//18 for a in (5,2,4));N=J+B+D;S=J+D;s=B+D+1;k=3*s;h=min(n,2*S)
    A=(-3**n)%(2**n);Y=(3**n+A)>>n
    G=V=1
    for p in ps:
        if p>N:break
        x=p
        while x<=N:
            c=N//x-J//x-B//x-D//x
            if c==2:G*=p
            if x==p and p>=5 and p*p>N+1 and c==1:
                aa,bb=tag(J//p,B//p,D//p)
                if (aa*A+bb*3**n)%p==0:V*=p
            x*=p
    u=[];v=[];Z=[];I=[];C=[]
    for i in range(2):
        l=J-1+i
        q=(-1)**D*sum(comb(l+D-t,D)*comb(B+t,B)*9**t for t in range(l+1))
        f=sum((-9)**t*comb(J-1+i+t,t)*comb(N+i,B-t) for t in range(B+1))
        iv=sum(comb(N+i,t)*comb(B+D-t,D-t)*8**t for t in range(D+1))
        # (9-x)^D=(8+1-x)^D
        cv=(-8)**s*q
        test(iv-cv==9**(S+i)*f and iv%G==q%G==f%G==0)
        I.append(iv);C.append(cv)
        u.append((-1)**s*2**max(0,n-k)*3**(2*(S+i)-h)*f//G)
        v.append(2**max(0,k-n)*3**(n-h)*q//G)
        Z.append(u[i]*Y+v[i])
        test(Z[i]*3**h*G*2**n==(-1)**s*2**max(0,n-k)*(2**n*Y*iv-A*cv))
    M=comb(N,B)*comb(S,D)
    delta=abs(u[0]*v[1]-u[1]*v[0])
    test(delta*G*G==2**abs(n-k)*3**(2*S+n-2*h)*M)
    d=gcd(*u);g=gcd(*Z)
    test(g%V==0 and all((g//V)%p for p in ps if 5<=p<=N and p*p>N+1))
    if u[0]<0:u=[-e for e in u];v=[-e for e in v];Z=[-e for e in Z]
    q,r=[x//d for x in u];W=delta//d
    a=pow(q,-1,r);b=(1-q*a)//r
    gam=(a*v[0]+b*v[1])%W
    p,P=[(m*gam-e)//W for m,e in zip((q,r),v)]
    xi=F(d*Y+gam,W)
    test(abs(q*P-r*p)==1 and xi.denominator*g==W)
    test(q*xi-p==F(Z[0],W) and r*xi-P==F(Z[1],W))
    # Rational interior test. The perturbed argument is deliberately NOT integral.
    y=F(3,2)**n+F(3,4)**n/2
    test(y.denominator>1)
    x=(d*y+gam)/W
    la=(u[1]*y+v[1])/(u[0]*y+v[0]);U=F(r,q)
    R=F(I[1],I[0]);S=F(C[1],C[0])
    test((R-la)/(S-la)==(y-F(3,2)**n)*C[0]/(y*I[0]))
    ok=1<la<2 and 12<U<13
    if ok:
        a=cf(x);j=-1
        prev,t,pp,z=1,0,0,1
        for m,h in enumerate(a):
            prev,t=t,h*t+prev;pp,z=z,h*z+pp
            if t==q and z==p:
                j=m
                test(a[j+1]==10 and a[j+1]*t+prev==r-2*q)
                break
        test(j!=-1)
    return int(ok),int(V>1)
def scan(X,Y):
    hits=odd=events=0;rows=[0]*5
    recent={};pairs=0;best=(0,0);zero=0
    power=3**X
    for n in range(X,Y+1):
        A=(-power)%(1<<n);y=(power+A)>>n
        test((y<<n)==power+A)
        if y%2:
            odd+=1;M=1
            for z,(code,l,r,b,q) in enumerate(T):
                a0=bisect_right(ps,l*n//100000+6);a1=bisect_right(ps,r*n//100000-6)
                for p in ps[a0:a1]:
                    if (q*A+b*power)%p:continue
                    hits+=1;rows[z]+=1;M*=p
                    if (z,p) in recent:
                        i,v=recent[z,p];k=n-i
                        c=3**k*v-2**k*y
                        test(c%p==0 and 0<abs(c)<3**k)
                        pairs+=1
                    recent[z,p]=(n,y)
            if M==1:zero+=1
            if M>best[0]:best=M,n
            if M**50>=(3**n):events+=1
        power*=3
    print('actual interval',X,Y,'odd',odd,'T=1',zero,'hits',hits,'per tag',rows)
    print('repeat checks',pairs,'max T,n',best,'T^50 >= 3^n',events)
if __name__=='__main__':
    for name,l,r,b,q in T:
        v,w=tag(*map(int,name))
        test(F(w,v)==F(b,q))
    res=[matrix(n) for n in range(36,451)]
    print('actual matrices',len(res),'Vall>1',sum(y for x,y in res))
    print('nonintegral test inputs with central 10',sum(x for x,y in res))
    scan(1000,12000)
    print('F123 experiments PASS')
