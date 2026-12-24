"""F125. Variable even groups and one-sided next digit bounds.
Reference only. Python 3.10+, no high-index sieve intended.
"""
from ten125 import *
from math120 import lo,hi
from heapq import heapify,heappop,heappush

def distribute(factors,r):
    heap=[(1,i) for i in range(r)]
    heapify(heap)
    for a in sorted(factors,reverse=True):
        v,i=heappop(heap)
        heappush(heap,(v*a,i))
    return [z[0] for z in sorted(heap,key=lambda x:x[1])]

def select(n,k):
    """Use a dyadic weight cutoff; fixed precision is checked before use."""
    check(k>=10 and k%2==0)
    N,d,a,b,K,e=params(n)
    band=[];spare=[]
    for p,q in powers(N,d):
        if 3370*n<10000*p<=4960*n:
            check(p==q)
            band.append(q)
        else:spare.append(q)
    t=F(3*n,25*k)
    j=int(t/lo(2))+1
    check((j-1)*hi(2)<t<j*lo(2))
    target=1<<(e+j)
    M=prod(band);use=[]
    check(M<target)
    for q in sorted(spare,reverse=True):
        use.append(q);M*=q
        if M>=target:break
    check(target<=M<target*N)
    ms=distribute(band,k//2)+distribute(use,k//2)
    check(prod(ms)==M and comb(N,d)%M==0)
    return M,ms

def extra(n):
    """Additional s terms, R0. Terms after d are zero."""
    N,d,a,b,K,e=params(n)
    s=(n+1999)//2000
    w=comb(N,d-K-1);u=w
    for i in range(K+2,min(K+s,d)+1):
        w,r=divmod(w*(d-i+1),N-d+i)
        check(r==0);u=8*u+w
    return F(a*u,8**min(K+s,d))

def predicted(R0,L,h,c,qprev,q):
    """Closed integer enclosure for next partial quotient given previous q."""
    check(0<R0 and h==c*q and 0<=qprev<=q)
    loA=F(c*c,h)/(R0+4*L)-F(qprev,q)
    hiA=F(c*c,h)/R0-F(qprev,q)
    return int(loA//1),int(hiA//1)

def predtest(n,k):
    M,ms=select(n,k);B=F(1,1<<params(n)[-1])
    check(3*M*B<min(ms))
    for i in range(k):
        for j in range(i):
            check(gcd(ms[i],ms[j])==1)
    # Actual binomial tail, for these samples only.
    N,d,a,b,K,e=params(n)
    R0=extra(n);L=F(3,4)**n
    r=F(a*comb(N,d-K-1),8**(K+1))
    R=r
    for i in range(K+2,d+1):
        r=r*(d-i+1)/(8*(N-d+i));R+=r
    check(0<=R-R0<L and 2*R0>R)
    # Plant positive errors. These inputs need not be true ceilings.
    good=0
    for U in [M+1,M+ms[0],M+ms[-1]*ms[2]]:
        E=B/2;T=U-E
        for m in ms:
            h=M//m;c=gcd(U,h)
            p,q,z=cftest(M,m,T,B)
            check((p,q)==(U//c,h//c))
            # Recover previous denominator by the simple CF recursion.
            x,y=T.numerator,T.denominator*h
            old,cur=1,0
            denprev=0
            while y:
                digit,t=divmod(x,y)
                den=old+digit*cur
                if den>h:
                    check(z==digit and cur==q)
                    denprev=old
                    break
                old,cur=cur,den
                x,y=y,t
            A=F(c*c,h)/E
            delta=E/(1000*A)
            l,u=predicted(E-delta,delta,h,c,denprev,q)
            check(l<=z<=u and u-l<=1)
            check(0<A-F(z)<2)
            good+=1
    print('thin sample',n,'k',k,'bits',M.bit_length(),'min group bits',min(ms).bit_length(),'planted digit tests',good)
    return good

if __name__=='__main__':
    print('total planted digits',sum(predtest(n,k) for n,k in
          [(14400,10),(18000,12),(24000,16),(36000,24)]))
    print('F125 variable groups PASS')
