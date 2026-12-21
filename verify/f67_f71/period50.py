"""Exact index of two periods. Standard Python >=3.10. No factorization packages.
Functions primes() and band_layout() are for small examples, not for the analytic range.
"""
from math import isqrt, prod
def need(test):
    if not test: raise ArithmeticError("certificate failure")
def arc(d,h,m,q):
    # Intersect [0,d) and [m,m+h) cyclically in Z/q, including d or h equal to q.
    a=m%q
    return max(0,min(d,a+h)-a)+min(d,max(0,a+h-q))
def carry(J,B,D,s,q):
    d=D%q
    h=(J+s-1)%q
    r=arc(d,h,B+D+1,q)
    return int(r>=s and d+h-r<q)
def residue(J,B,D,s,q):
    e=J%q;f=B%q;d=D%q
    if not q<=e+f+d<2*q:return 0
    if f+d>=q-1:
        return int(e>0 and s<=min(q-f-1,2*q-1-e-f-d))
    return int(s<=min(d,q-e))
def excess(J,B,D,s,q):
    d=(D+1)%q;h=(J+s)%q
    r=arc(d,h,B+D+1,q)
    return max(0,r-max(s+1,d+h-q))
def primes(n):
    a=bytearray(b'\1')*(n+1)
    a[:2]=b'\0\0'
    for x in range(2,isqrt(n)+1):
        if a[x]:a[x*x::x]=bytes((n-x*x)//x+1)
    return [k for k in range(2,n+1) if a[k]]
def factors(J,B,D,s):
    need(J>=1 and D>=1 and B>=0 and s>=1)
    N=J+B+D
    for p in primes(N):
        q=p
        while q<=N:
            if carry(J,B,D,s,q):yield p,q
            q*=p
def index(J,B,D,s):
    return prod(p for p,q in factors(J,B,D,s))
def band_layout(B,D,s):
    # Check for J=2B and D/2 < s <= D in the F44 band.
    J=2*B;N=J+B+D;A=J+D;m=B+D+1
    need(B<D and D<2*B and D<2*s<=2*D)
    need(2*(B+s+1)>A and J+s>m and J<m)
    U=1;V=1;special=[];hit=[]
    for p,q in factors(J,B,D,s):
        if J+s<=q<=N:tag='U'
        elif B+s<q<J:tag='V'
        else:raise ArithmeticError("outside two bands")
        hit.append((tag,p,q))
        if p in (2,3):special.append((p,tag,q))
        elif tag=='U':U*=p
        else:V*=p
    need(prod(p for p,q in factors(J,B,D,s))==U*V*prod(x[0] for x in special))
    return U,V,special,hit
def extra_factor(B,D,s,Y,n):
    """Least positive slope for x -> slope*(x-Y), for any integer Y (two bands)."""
    from math import gcd
    A=2*B+D;m=B+D+1
    need(3*m<=n and 2*A<=n)
    R=2**(n-3*m);S=3**(n-2*A)
    U,V,sp,hits=band_layout(B,D,s)
    g=gcd(U,8*3**n-9*2**n*Y)*gcd(V,80*3**n-81*2**n*Y)
    h=gcd(Y,S)
    e=(-1)**m*(S//h)
    f=-R*(Y//h)
    T=1
    for p,tag,q in sp:
        if p==2:test=f if tag=='U' else e
        elif tag=='V' or q>A:test=e
        elif q<A:test=f
        else:test=e-f
        if test%p:T=T*p//gcd(T,p)
    return R*(S//h)*T*(U*V//g)
