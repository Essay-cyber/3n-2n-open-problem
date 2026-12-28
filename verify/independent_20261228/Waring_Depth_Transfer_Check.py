"""Exact certificates for Waring_Depth_Transfer_20261227.md, Python 3.10+.
Only the decimal printouts use floating point. Run normally or with -O.
"""
from fractions import Fraction as F
from math import comb, isqrt, gcd
from functools import lru_cache

N0 = 2**31

# N, theta in millionths, b, v/t, cutoff, z * 1e6, w * 1e4
TABLE = [
    (2**31,   388375, 510,245,  550, 58401,119090),
    (12*10**9,387645,1620,779, 1100, 58429,119151),
    (5*10**11,387050, 530,255, 3800, 58445,119185),
    (10**13,  386890, 825,397, 8000, 58450,119195),
    (10**15,  386820,2905,1398,20000,58451,119199),
]
def check(test, tag):
    if not test:
        raise ArithmeticError(tag)


def unit_log(q):
    check(1 <= q <= 2, "log domain")
    z = (q-1)/(q+1)
    a, s = z, F(0)
    for i in range(27):
        s += 2*a/(2*i+1)
        a *= z*z
    return s, s + 2*a/(55*(1-z*z))


@lru_cache(None)
def log_bounds(q):
    q = F(q)
    check(q >= 1, "log input")
    j = 0
    while q > 2:
        q /= 2
        j += 1
    return tuple(x+j*y for x,y in zip(unit_log(q),unit_log(F(2))))


def lo(q):
    return log_bounds(q)[0]


def hi(q):
    return log_bounds(q)[1]


def root_upper(q):
    s = 10**14
    return F(isqrt(q.numerator*s*s//q.denominator)+1, s)



def good_intervals(r,s,L):
    cuts = {F(0), F(L)}
    for v in (r,s,1+s,1-r):
        cuts.update(j/v for j in range(1,1+int(L*v)))
    edges = sorted(cuts)
    for l,u in zip(edges,edges[1:]):
        x=(l+u)/2
        if (1+s)*x%1 < (r*x)%1+(s*x)%1-1:
            yield l,u


def certify_row(row):
    N, theta, b, a, L, zz, ww = row
    theta, z, w = F(theta,10**6), F(zz,10**6), F(ww,10**4)
    r,s = F(2,5), F(a,b)
    T = (1+theta)/3
    m0 = F(462,1000)*N
    check(T-b/N >= F(".462") and m0/L>max(1427,2*b), "prime endpoint")
    check(4*m0<5*10**18 and 1+s<2,"mixed range")
    check(b%5==0 and 0<r<s<1 and 2*T*(1+s-r)<=1, "denominator")
    check(0<z<F(1,16) and w>1,"radii")
    eps = F(23,10**9)
    D = F(0)
    count = 0
    for l,u in good_intervals(r,s,L):
        check(l>F(1,2),"finite interval")
        term=(1-eps)/l-(1+eps)/u-F("1.95")*root_upper(1/(l*m0))
        term+=F("0.05")*(root_upper(1/(u*m0))-F(1,10**14))
        if term>0:
            D+=F(int(term*10**15),10**15)
            count+=1
    P = ((r-s)*lo(9)+(1-r)*hi(1/(1-z))+r*hi(1/(1-9*z))+s*hi(1/z))
    E = ((r-s)*lo(9)+s*hi(8)+(1+s)*hi((9+w)/8)-s*lo(1+w)-r*lo(w))
    C = P-D-lo(F(9,8))
    eta = D-E
    check(1<C<2 and 0<eta<1, "rate range")
    # Delta1 and Delta2 after allowing m to decrease by up to b.
    A = (T-F(b,N))*(3*lo(2)-C)-hi(F(3,2))
    B = (T-F(b,N))*(2*lo(3)+eta)-hi(3)
    print(N,count,' '.join(f"{float(x):.11f}" for x in (D,C,eta,A,B)))
    check(min(A,B)*N>hi(200*N),"positive margin")


def product(A,B):
    c=[0]*(len(A)+len(B)-1)
    for i,x in enumerate(A):
        for j,y in enumerate(B):
            c[i+j]+=x*y
    return c


def deriv(A):
    return [(i+1)*A[i+1]-i*A[i] for i in range(len(A)-1)]+[-(len(A)-1)*A[-1]]


def pade():
    hits=0
    for m in range(3,22):
        for u in range(1,m-1):
            for v in range(u+1,m):
                Q=[(-1)**i*comb(m+v,i)*comb(u+v-i,v) for i in range(u+1)]
                P=[comb(m-u+i-1,i)*comb(u+v-i,u) for i in range(v+1)]
                Q1=deriv(Q)
                P1=[d-m*x for x,d in zip(P,deriv(P))]
                det=[x-y for x,y in zip(product(P,Q1),product(P1,Q))]
                check(not any(det[:-1]) and det[-1]!=0,"determinant")
                # Evaluate both terms with 9^v so neither has a denominator.
                def ev(A):
                    return sum(x*9**(v-i) for i,x in enumerate(A))
                for i,(p,q) in enumerate(((P,Q),(P1,Q1))):
                    lhs=9**m*ev(q)-8**m*ev(p)
                    rhs=(-1)**u*sum(comb(m+v,j)*comb(j-v-1,u)*8**(m+v-j)*
                                   (1 if not i else 9*j-v-m)
                                   for j in range(u+v+1,m+v+1))
                    check(lhs==rhs,("remainder",m,u,v,i))
                    check(ev(q)%9**(v-u)==0,"denominator alignment")
                for p in range(5,m+v+1):
                    if any(p%z==0 for z in range(2,isqrt(p)+1)):
                        continue
                    if (m+v)%p < (u%p)+(v%p)-p:
                        check(all(x%p==0 for x in P+Q+P1+Q1),"common factor")
                hits+=1
    print("asymmetric polynomial triples:",hits)


def transfer_margins():
    beta_lo,beta_hi = lo(2)/hi(3),hi(2)/lo(3)
    check(F(".630929")<beta_lo<beta_hi<F(".630930"),"beta")
    check(hi(F(4,3))/lo(F(3,2))>F(".7095"),"critical time")
    # The first and second branches of min(t,k) meet at t/m=1/3.
    # Here k may be one below m/3, so we keep 1/N0 slack.
    left,right = F(13,113),F(77,177)
    for u in (left,F(1,3),right):
        L = min(u,F(1,3))-F(1,N0)-beta_hi*u
        E = max(F(0),1-2*beta_lo+beta_hi*u)
        check(L-E>F(".0424"),("spacing",u))
    theta=F(TABLE[0][1],10**6)
    v=F(1,3)-F(1,N0)
    check(beta_lo*(v-theta*(1-v))>F(".0469"),"denominator")
    check(F(".0001")*N0>2,"rounding margin")
    check(hi(F(4,3))/lo(F(3,2)) < F(".71"),"length comparison")
    check(F(".7095")*(1-beta_hi)>F(".26185"),"fraction estimate")


def ceil_pow(n):
    return (3**n+2**n-1)//2**n


def centered(x,M):
    return (x+M//2)%M-M//2


def synthetic_transfers():
    # W is synthetic. The test uses ceil((3/2)^t W - epsilon),
    # allowing epsilon > 1 as well as 0 < epsilon < 1.
    cases=0
    for W in (1,2,4,5,8,11,14,16,19,32,40,101):
        a=(W&-W).bit_length()-1
        for t in range(1,13):
            for e in (F(1,17),F(3,4),F(9,4)):
                x=F(W*3**t,2**t)-e
                T=-(-x//1)
                err=T-F(W*3**t,2**t)
                for k in range(1,14):
                    R=3**k
                    D=2**max(t-a,0)*3**max(k-t,0)
                    for h in range(1,25):
                        r=centered(h*T,R)
                        l=(h*T-r)//R
                        z=h*3**t*W-2**t*l*R
                        check(z%3**min(t,k)==0,"shift determinant")
                        check((h*3**t*W%(2**t*R)==0)==(h%D==0),"D")
                        check(2**t*(r-h*err)==z,"exact transfer")
                        if abs(r)+h*abs(err)<F(3**min(t,k),2**t):
                            check(z==0 and h%D==0,"forced line")
                        cases+=1
    print("synthetic transfers:",cases)


def small_powers():
    count=0
    for n in range(3,221):
        x=F(3**n,2**n)
        L=F(3**n,4**n)
        Y=ceil_pow(n)
        for t in range(2,2*n+3):
            T=ceil_pow(n+t)
            E=centered(2**t*T,3**t)
            if 3**t>2**(n+t):
                check((-L*3**t<E<0)==(Y-x<L),"exact criterion")
                count+=1
    print("exact terminal comparisons:",count)



def hit_interval(W,k0,k1,allowed):
    """Return None or (first,last,p,q). Requires the setup in section 2 with
    monotone budgets with growth < 9 and 2*B_max**2 < 3**k0.
    allowed(k,product) must compare against the budget at k.
    """
    if W%3==0 or k0<=0 or k1<k0:
        raise ValueError("unit and depth range required")
    R=3**k0
    a,b,s,t=R,W%R,0,1
    while b and allowed(k1,abs(t)):
        if allowed(k1,b*abs(t)):
            ratio=F(b,t)
            p,q=ratio.numerator,ratio.denominator
            break
        z=a//b
        a,b,s,t=b,a-z*b,t,s-z*t
    else:
        return None
    # Find min(v3(qW-p),k1), including the case qW=p.
    x=abs(q*W-p)
    lo_k,hi_k=0,k1+1
    while hi_k-lo_k>1:
        mid=(hi_k+lo_k)//2
        if x%3**mid==0:
            lo_k=mid
        else:
            hi_k=mid
    d=lo_k
    def fits(k):
        return allowed(k,abs(p*q)*9**max(0,k-d))
    peak=max(k0,d)
    if not fits(peak):
        return None
    left,right=k0-1,peak
    while right-left>1:
        mid=(left+right)//2
        if fits(mid):
            right=mid
        else:
            left=mid
    first=right
    left,right=peak,k1+1
    while right-left>1:
        mid=(left+right)//2
        if fits(mid):
            left=mid
        else:
            right=mid
    return first,left,p,q


def screen(n,W):
    """Section 2 for 3-units. A reference implementation, not a billion-digit scan."""
    k0,k1=n//3,368*n//1000
    if n<100:
        raise ValueError("use the general small-case routine for smaller parameters")
    @lru_cache(None)
    def cap(k):
        v,r=divmod(15*n+470*(k-k0),1000)
        return 3**v,r
    def allowed(k,m):
        c,r=cap(k)
        if m<=c:
            return True
        if m>=3*c or r==0:
            return False
        b=32
        while True:
            z=(m<<b)//c
            rhs=(3**r)<<(1000*b)
            if z**1000>rhs:
                return False
            if (z+1)**1000<=rhs:
                return True
            b*=2
    return hit_interval(W,k0,k1,allowed)


def multipliers():
    cases=0
    for n in range(4,50):
        s,r=divmod(n,2)
        check(F(3,2)**r*F(9,8)**s==F(3,2)**n/2**s,"power reduction")
        for a in range(s):
            Y=11*2**a
            error=F(3,4)**n*F(99,100)
            x=(Y-error)/2**s
            H=(4**n)//(2*3**n)
            step=2**(s-a)
            for h in {1,H,step-1,step,step+1,step*2,H//step*step}:
                if 1<=h<=H:
                    v=(h*x)%1
                    check((min(v,1-v)<F(1,2**(s+1)))==(h%step==0),"dyadic rule")
                    cases+=1
    print("synthetic multiplier cases:",cases)


def classes_and_intervals():
    # Scaled integer thresholds for a finite analogue. Increase by less
    # than a factor 9 at each step. 2*max(B)^2<3^(k0-smax).
    budgets = [10,14,21,28,39]
    k0,k1=10,14
    from collections import defaultdict
    hits=defaultdict(set)
    vectors=defaultdict(set)
    expected=0
    for i,B in enumerate(budgets):
        k=k0+i
        R=3**k
        for h in range(1,B+1):
            d=gcd(h,R)
            for r in range(-(B//h),B//h+1):
                if not r or r%d:
                    continue
                w=(r//d)*pow(h//d,-1,R//d)%(R//d)
                if w%3==0:
                    continue
                for W in range(w,3**k1,R//d):
                    hits[W].add(k)
                    vectors[W].add(F(r,h))
        for j in range((budgets[i-1] if i else 0)+1,B+1):
            if j%3==0:
                continue
            s=0
            while j*9**(s+1)<=B:
                s+=1
            splits=sum(j%d==0 and gcd(d,j//d)==1 for d in range(1,j+1))
            expected+=2*splits*3**(k1-k+s)
    check(len(hits)==expected,"union size")
    for W,K in hits.items():
        check(len(vectors[W])==1,"primitive ratio")
        q=next(iter(vectors[W]))
        p,h=q.numerator,q.denominator
        depths=set()
        for i,B in enumerate(budgets):
            R=3**(k0+i)
            d=R//gcd(R,W*h-p)
            if abs(p*h)*d*d<=B:
                depths.add(k0+i)
        check(K==depths==set(range(min(K),max(K)+1)),"layer interval")
        ans=hit_interval(W,k0,k1,lambda k,j:j<=budgets[k-k0])
        check(ans==(min(K),max(K),p,h),"single pass")
    for W in range(1,3**k1,211):
        if W%3:
            ans=hit_interval(W,k0,k1,lambda k,j:j<=budgets[k-k0])
            check((ans is not None)==(W in hits),"sample complement")
    for n in (100,203,480,904):
        k0,k1=n//3,368*n//1000
        for W in (1,2,5,3**k0+17,3**k1-1,2*3**(k0-1)+4,3**(k1-2)-7):
            ans=hit_interval(W,k0,k1,lambda k,j:j**1000<=3**(15*n+470*(k-k0)))
            check(screen(n,W)==ans,"integer comparison")
    print("unit classes in union:",len(hits))


if __name__=="__main__":
    print("N intervals D C eta Delta1 Delta2 (decimal display only)")
    for row in TABLE:
        certify_row(row)
    pade()
    transfer_margins()
    synthetic_transfers()
    small_powers()
    multipliers()
    classes_and_intervals()
    print("PASS. Finite examples check identities and certificate arithmetic only.")
