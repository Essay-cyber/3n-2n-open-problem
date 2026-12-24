"""F126: exact interval computations. Python 3.10+, standard library."""
from fractions import Fraction as F
from math import comb,gcd,isqrt,prod,lcm
from itertools import combinations
def check(v):
    if not v:raise ValueError("check failed")
def primes(n):
    a=bytearray(b'\1')*(n+1)
    for i in range(2,isqrt(n)+1):
        if a[i]:a[i*i:n+1:i]=b'\0'*((n-i*i)//i+1)
    return [i for i in range(2,n+1) if a[i]]
def data(n):
    N=(n+1)//2;d=(n+2)//3
    z=1<<((N-1).bit_length()).bit_length()
    return N,d,1<<(3*d-n),3**(2*N-n),z
def vp(x,p):
    check(x>0)
    t=0
    while x%p==0:t+=1;x//=p
    return t
def forced(N,m,ps):
    D=1
    for p in ps:
        q=p
        while q*p<=N:q*=p
        if N-m<q<=N:D*=p
    return D
def band_sum(N,m,d):
    # Return W, gcd of unweighted coefficients and binomial(N,m).
    w=comb(N,d);W=g=w
    for j in range(d,m,-1):
        w,r=divmod(w*j,N-j+1)
        check(not r)
        W=8*W+w;g=gcd(g,w)
    return W,g,w
def valmod(N,m,d,p,k):
    # Compute W mod p^k with unit parts, retaining terms that vanish temporarily.
    M=p**k;u=1;v=0;W=0
    for j in range(d+1):
        if j>=m and v<k:
            W=(W+u*pow(p,v,M)*pow(8,j-m,M))%M
        if j==d:break
        t=N-j;r=j+1
        while t%p==0:v+=1;t//=p
        while r%p==0:v-=1;r//=p
        check(v>=0)
        u=u*t*pow(r,-1,M)%M
    return W
def balance(ps,n=6,seed=None):
    bins=([1]*n if seed is None else seed.copy())
    for p in sorted(ps,reverse=True):
        i=min(range(n),key=bins.__getitem__)
        bins[i]*=p
    return bins
def cuts(n):
    N,d,a,b,z=data(n)
    return list(range((N-d)//z*z,N-d-n//100000-1,-z))
def localtest():
    count=aligned=mod=weighted=extra=second=0
    for n in range(6,501):
        N,d,a,b,z=data(n);ps=primes(N)
        W=0;g=0;g8=0
        for m in range(d,-1,-1):
            w=comb(N,m)
            W=8*W+w;g=gcd(g,w);g8=gcd(g8*8,w)
            if m>N-d or m<1:continue
            D=forced(N,m,ps)
            check(D==g and W%D==0)
            count+=1
            if m%z==0:
                check(vp(W,2)==vp(w,2))
                aligned+=1
            if g8//(g8&-g8)!=D//(D&-D):raise ValueError("odd content")
            weighted+=int(g8!=D)
            if m==d-31*n//125:
                for p in ps:
                    if p<=N-m:continue
                    r=N-p
                    expr=sum((-1)**(j-r-1)*pow(8,j-m,p)*pow((j-r)*comb(j,r),-1,p) for j in range(m,d+1))
                    check((W//p-expr)%p==0)
                    second+=1
                for p in (2,3,5,7,11,13):
                    for k in (1,2,4):
                        check(valmod(N,m,d,p,k)==W%p**k)
                        mod+=1
                    extra+=int(W%p==0 and D%p!=0)
    print('intervals',count,'aligned',aligned,'p-power checks',mod)
    print('second-layer formula',second)
    print('extra weighted dyadic factors',weighted,'extra sums at sampled primes',extra)
def real(n):
    N,d,a,b,z=data(n)
    m=N-d
    check(m%z==0)
    ps=primes(N)
    K=31*n//125;deep=d-K-(n+1999)//2000
    W,D,w=band_sum(N,m,d)
    full,fg,_=band_sum(N,deep,d)
    S=a*W;Q=8**(d-m)
    T=F(S,Q);Td=F(a*full,8**(d-deep));R0=Td-T
    U=Td//1+1
    L=F(3,4)**n
    P,_,_=band_sum(N,d+1,N)
    P*=8
    x=F(3,2)**n;Y=x//1+1;A=2**n*Y-3**n
    E=Q*U-S;Pset=[p for p in ps if N-m<p]
    check(D==forced(N,m,ps) and fg==forced(N,deep,ps))
    check(0<b*x-a*P-Td<L and 0<R0)
    check(vp(E,2)==vp(w,2)+vp(a,2))
    check(gcd(E,prod(Pset))==gcd(U,prod(Pset)))
    hits=0
    for p in Pset:
        check(((b*Y-a*P)*2**n-b*(A+3**(n-2)))%p==0)
        hits+=int(U%p==0)
    h=balance(Pset)
    I0=1/(R0+4*L);I1=1/R0
    valid=sum(2*t<I0 for t in h)
    width=(I1-I0)*max(h)**2<1
    unique=sum(2*t<I0 and endfloor(U,t,I0)==endfloor(U,t,I1) for t in h)
    reject=not(0<U-Td<4*L)
    if reject:check(Y-x>=L)
    return [len(Pset),hits,valid,int(width),unique,int(reject)]
def endfloor(U,h,y):
    c=gcd(U,h);q=h//c
    prev=1 if q==1 else pow(U//c,-1,q)
    return (c*y-prev)//q
if __name__=='__main__':
    localtest()
    print('n, primes, U* hits, CF size valid, spacing valid, unique conditional digits, scalar rejection')
    rows=[]
    for n in (1920,2304,2688,3072,3840,4608,5376,6144,6912,7680,8448,9216,10752,12288,15360,18432):
        row=real(n);rows.append(row);print(n,*row,flush=True)
    print('totals',*(sum(t) for t in zip(*rows)))
    print('F126 carry tests PASS')
