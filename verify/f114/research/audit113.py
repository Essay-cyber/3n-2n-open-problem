"""Independent finite checks of F113. The test intervals here need not be Waring intervals."""
from fractions import Fraction as F
from collections import Counter
from math import comb,gcd,isqrt,lcm,prod
from random import Random
from itertools import product
from audit111 import matrices,prim,det
checks=Counter()
rng=Random(113)
def ck(ok):
    if not ok:raise AssertionError('check failed')
def primes(n):
    return [p for p in range(5,n+1) if all(p%t for t in range(2,isqrt(p)+1))]
def evaluation(V,y,t=1):
    return gcd(*(a*y+b*t for a,b in V))
def remove(D,a):
    while (u:=gcd(D,a))>1:D//=u
    return D
def full(V):
    (a,b),(c,d)=V
    D=abs(det(V));W=remove(D,gcd(a,c))
    # Recover a common root by an integral row combination, with no factoring.
    def eg(x,y):
        if not y:return (1 if x>0 else -1,0)
        m,n=eg(y,x%y)
        return n,m-(x//y)*n
    l,r=eg(a,c)
    return W,-(l*b+r*d)*pow(l*a+r*c,-1,W)%W
def high(j,b,d,z):
    # Direct antiderivative by binomial expansion, independent of the large matrix.
    return sum(F((-1)**(s+t)*comb(b,s)*comb(d,t)*9**(d-t)*z**(j+s+t+1),j+s+t+1)
        for s in range(b+1) for t in range(d+1))
def local():
    for J,b,d in list(product(range(1,9),repeat=3))+[tuple(rng.randint(1,39) for i in range(3)) for _ in range(165)]:
        N=J+b+d;n=2*N+11
        V=matrices(n,J,b,d)
        D=abs(det(V))
        W,z=full(V)
        for y in (0,1,11,173,z,z+W,2*z+1):
            ck(evaluation(V,y)==gcd(W,y-z));checks['full gcd']+=1
        for p in primes(N):
            if p*p<=N+1:continue
            j,u,v=J//p,b//p,d//p
            if N//p-j-u-v!=1:continue
            H=high(j,u,v,9);C=high(j,u,v,1)
            A=H.numerator*pow(H.denominator,-1,p)%p
            B=C.numerator*pow(C.denominator,-1,p)%p
            a=A*2**n%p;e=(B-A)*3**n%p
            ck(D%p==0 and D%(p*p)!=0 and (a or e))
            ck(all((x*e-y*a)%p==0 for x,y in V))
            ck((W%p==0)==bool(a))
            for y in [0,1,2,3,z]:
                ck((evaluation(V,y)%p==0)==((a*y+e)%p==0))
            checks['single primes']+=1
            if not a:checks['vertical']+=1
            if J%p==0:checks['p divides J']+=1
            if (N+1)%p==0:checks['p divides N+1']+=1
            if (j,u,v) in ((0,0,0),(1,0,0)):
                ck(a and (9**(j+1)*2**n*z-(9**(j+1)-1)*3**n)%p==0)
                checks['two bands']+=1
    for name in ['vertical','p divides J','p divides N+1']:ck(checks[name])
def arbitrary():
    for i in range(2400):
        V=[[rng.randint(-200,200),2**rng.randint(1,8)*rng.randint(-200,200)] for j in range(2)]
        if not det(V) or gcd(*V[0],*V[1])!=1:continue
        W,z=full(V);D=abs(det(V))
        h2=(D&(-D))
        ck(h2>=2 and W%h2==0)
        for y in [z,z+1,z+W//2,z+W,-1,1]:
            H=evaluation(V,y)
            f=H*gcd(2,D//H)
            ck(H==gcd(W,y-z) and f==2*gcd(W//2,y-z))
            checks['factor two']+=1
            if y%3 and gcd(V[0][1],V[1][1])%3:
                U=prim([[3*a,2*b] for a,b in V])
                h=evaluation(U,2*y,3);Q=h*gcd(2,h,abs(det(U))//h)
                ck(Q==6*f and Q//12==gcd(W//2,y-z))
                checks['k=1']+=1
def bands(B):
    return {p:1 if 1000001*B<10**6*p<=1833332*B else 2
      for p in primes(2*B) if 1000001*B<10**6*p<=1833332*B or 75000*B<10**5*p<=77944*B}
def window():
    for M in (30,54,72,95,118,144):
        for offset in [3,4,5]:
            n=3*M+offset
            V=matrices(n,5*M//6,M//3,2*M//3)
            W0,z=full(V)
            for y in [1,4,17,2**50+1,z,z+1]:
                if y%3==0:continue
                a=2**n*y-3**n
                A=a+3**(n-2);B=a+3**(n-4)
                ck(gcd(A,B)==8 and gcd(a,A*B)==1)
                S=U=1
                for k in range(M//4+1):
                    m=n-k;ps=bands(m//3-1);W=prod(ps)
                    b=sum((9**c-1)*3**m*(W//p)*pow(9**c*2**m*(W//p),-1,p) for p,c in ps.items())%W
                    g=gcd(W,2**k*y-3**k*b)
                    ck(W0%W==0 and g==gcd(W,evaluation(V,y)))
                    ck(g==prod(p for p,c in ps.items() if (A if c==1 else B)%p==0))
                    r=F(2**k*y-3**k*b,3**k*W)
                    ck(r.denominator==3**k*(W//g))
                    S=lcm(S,g);U=lcm(U,W)
                    ck(S==gcd(U,evaluation(V,y)))
                    checks['moving steps']+=1
                    if g>1:checks['non-unit gcd']+=1
                    if k:
                        common=gcd(W,prev)
                        ck(gcd(g,common)==gcd(old,common))
                        ck(g//gcd(old,g)<=(2*M)**2 and old//gcd(old,g)<=(2*M)**2)
                    prev,old=W,g
def cf(x):
    a,b=x.numerator,x.denominator
    r,s,t,w=0,1,1,0
    while b:
        l,h=divmod(a,b);r,s=s,l*s+r;t,w=w,l*w+t
        yield F(s,w)
        a,b=b,h
def fractions():
    for W in [1,5,7,35,55,77,1001,5005]:
        for k in range(6):
            for i in range(175):
                y=rng.choice([1,2,5,8,10,22,77,92]);b=rng.randrange(W)
                g=gcd(W,2**k*y-3**k*b)
                s=W//g
                x=F(2**k*y-3**k*b,3**k*W);u=x.numerator;q=x.denominator
                if q<2:continue
                den=rng.choice([2,3,7,31,128,500,4000,1000000,10**9])
                delta=F(rng.randint(1,4),den)
                a=x-F(2,3)**k*delta/W
                z=pow(u,-1,q)
                H=3**k*W
                c=6**k*s*delta*(1+F(z,H))
                prediction=(c<=1 and (g>1 or c<1))
                answer=next(t for t in reversed(list(cf(a))) if t.denominator<=H)
                ck((answer==x)==prediction)
                if 2*6**k*s*delta<1:ck(answer==x)
                checks['CF last']+=1
                checks['true' if answer==x else 'false']+=1
                # Force equality at the last-convergent boundary.
                ae=x-F(1,q*(H+z))
                ans=next(t for t in reversed(list(cf(ae))) if t.denominator<=H)
                ck((ans==x)==(g>1))
                checks['equality g>1' if g>1 else 'equality g=1']+=1
def menu():
    ps=primes(2500)
    for i in range(200):
        G=prod(p for p in rng.sample(ps,48))
        rest=list(ps);rng.shuffle(rest)
        packs=[]
        for j in range(19):
            d=1
            while d<2**95:d*=rest.pop()
            packs.append(d)
        U=prod(packs)
        mods=[prod(packs[(j+h)%19] for h in range(11)) for j in range(19)]
        ck(prod(mods)==U**11)
        ds=[gcd(W,G) for W in mods]
        ck(prod(ds)==gcd(G,U)**11 and min(ds)**19<=G**11)
        checks['cyclic menus']+=1
if __name__=='__main__':
    local();arbitrary();window();fractions();menu()
    for key in sorted(checks):print(key,checks[key])
    V=[[3,-38],[0,70]]
    ck(full(V)==(70,36))
    for y,h,d,v in [(40,2,1,105),(11,5,5,21),(8,14,7,15),(1,35,35,3)]:
        ck(evaluation(V,y)==h and gcd(35,2*y-72)==d)
        ck(h*gcd(2,210//h)==2*d and v==105//d)
        print('toy',y,h,d,F(4*d,3),v)
    print('F113 AUDIT PASS')
