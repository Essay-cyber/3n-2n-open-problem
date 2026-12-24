"""Tests below H, independent of asymptotic inequalities. No large scans."""
from ten125 import *
from itertools import combinations
def old_reduction():
    # Each local line is the span of (1,a) mod p. Choose a compatible planted
    # Z; primes dividing both entries see a different direction from Z/content.
    ps=[101,103,107,109,113,127,131,137]
    M=prod(ps);a=0;L=1
    z=(2,3);bad={101,113}
    for p in ps:
        b=0 if p in bad else 3*pow(2,-1,p)%p
        a+=L*((b-a)*pow(L,-1,p)%p);L*=p
    def red(m):
        u,w=(1,a%m),(0,m)
        while True:
            if norm(w)<norm(u):u,w=w,u
            t=u[0]*w[0]+u[1]*w[1]
            if 2*abs(t)<=norm(u):break
            k=(2*t+norm(u))//(2*norm(u))
            w=w[0]-k*u[0],w[1]-k*u[1]
        check(abs(det(u,w))==m)
        return u if u[0]>=0 else (-u[0],-u[1])
    eligible=0;pair=0
    for k in range(1,9):
        for S in combinations(ps,k):
            g=prod(p for p in S if p in bad)
            m=prod(S)
            if m<=g*g*norm(z):continue
            check(red(m)==(2*g,3*g))
            eligible+=1
            if M//m>norm(z)*(prod(bad)//g)**2:
                y=red(M//m)
                check(det(y,red(m))==0 and gcd(*y)*g==prod(bad));pair+=1
    print('old planted subset directions',eligible,'ordered complement pairs',pair)
def planted():
    # Controlled positive errors, both empty and non-empty match sets.
    count=0
    for n in (900,1800,3600):
        M,bb,_,_=data(n)
        # Deliberately choose an artificial weight with ample separation.
        B=F(1,1<<M.bit_length())
        for U in (M+1,M+bb[0],M+bb[1]*bb[6],M+bb[0]*bb[1]*bb[4]):
            T=U-B/2;G=gcd(U,M)
            for m in bb:
                t=M//m;c=gcd(U,t)
                if 2*B*t>=1:continue
                v,l,area=gauss(M,m,T,B)
                check(v==(U//c,M//c) and gcd(*v)==gcd(U,m))
                check(l<area and c*gcd(U,m)==G)
                cf=cftest(M,m,T,B)
                check(cf and cf[:2]==(U//c,t//c))
                count+=1
    print('planted new directions and CF checks',count)
def real():
    ns=[1800,2700,3600,4500,5400,6300,7200,8100,9000,9900,10000,10800,11700,12600,13500,14400]
    totals=[0]*6
    print('n, area, length exclusion, CF-valid, CF-none, shared primes, shared hits')
    for n in ns:
        N,D,a,b,K,e=params(n)
        M,blocks,T,Bp=data(n)
        B=F(1,1<<e);cap=(B**2+Bp**2)*M**2
        # Independent full sum. Only this audit uses the true ceiling.
        Y=3**n//2**n+1;A=(Y<<n)-3**n
        # Reconstruct exactly the high polynomial by descending binomials.
        P=0;w=1
        for j in range(N,D,-1):
            P=(P+w)*8
            w=w*j//(N-j+1)
        check(w==M)
        U=b*Y-a*P
        rem=b*F(3,2)**n-a*P-T
        check(0<rem and rem+b*F(3,4)**n<=Bp)
        check(U-T==b*(Y-F(3,2)**n)+rem)
        a0=h=cf=miss=shared=hit=0
        for p in primes(N):
            if 3370*n<10000*p<=4960*n:
                shared+=1
                check((U%p==0)==((A+3**(n-2))%p==0))
                hit+=int(U%p==0)
        for m in blocks:
            v,l,area=gauss(M,m,T,B)
            a0+=int(area>cap);h+=int(l>=cap)
            if 2*Bp*(M//m)<1:
                cf+=1
                c=cftest(M,m,T,Bp)
                miss+=int(c is None)
                if c is not None:
                    p,q,_=c
                    check(0<F(p,q)-T*m/M<Bp*m/M)
        print(n,a0,h,cf,miss,shared,hit,flush=True)
        totals=[u+v for u,v in zip(totals,(a0,h,cf,miss,shared,hit))]
    print('total',*totals)
if __name__=='__main__':
    old_reduction();planted();real()
    print('F125 tests PASS')
