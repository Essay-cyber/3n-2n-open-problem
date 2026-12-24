"""Common odd denominator for .97M <= m < M. Python 3.10+, exact arithmetic."""
from math120 import *
from math import comb,gcd,prod
from functools import lru_cache
def prime(p):return all(p%i for i in range(2,isqrt(p)+1))
def bands():
    # x=s/p. Include all single-carry labels up to x<34.
    y=[F(1),F('.443'),F('.557'),F(2)]
    cuts=sorted({F(i)/a for a in y for i in range(69) if F(i)/a<=34})
    for l,r in zip(cuts,cuts[1:]):
        x=(l+r)/2;j,u,v,h=[floor(t*x) for t in y]
        if h!=j+u+v+1:continue
        z=abs(sum((-9)**i*comb(j+i,i)*comb(h,u-i) for i in range(u+1)))
        check(z>0 and j>=v and h<=67)
        for p in range(2,151):
            while z%p==0:z//=p
        yield (l,r,h,z)
def large():
    rows=list(bands());check(len(rows)==67 and len({x[2] for x in rows})==67)
    eps=F(1,5000000)
    check(F(3*34,2*300000000)<eps)
    check(F(3,200)>F(2,151)+eps and F(2,151)+eps<F(1,2))
    check(F(2)*F('.03')*34<3)
    for a in rows:
        for b in rows:
            if 0<abs(a[2]-b[2])<=3:check(gcd(a[3],b[3])==1)
    keep=[]
    for l,r,h,z in rows:
        if z==1:continue
        v=l-F('.97')*r
        if v<=0:
            keep.append((h,z));continue
        # A possible prime must satisfy v <= 1.97*(2/p + eps).
        if v<=F('1.97')*(F(2,151)+eps):
            cap=floor(2/(v/F('1.97')-eps))
            check(cap<500)
            check(all(z%p for p in range(151,cap+1) if prime(p)))
            print('thin band excluded',h,'prime cap',cap)
    print('remaining large labels',keep)
    return prod(z for h,z in keep)
def E(p,s,i):
    b=443*s//1000;d=557*s//1000
    @lru_cache(None)
    def coeff(b,N,k):
        if not b:return 1
        ans=0
        for j in range(min(b+1,p-k%p)):
            v=(b-j)%p
            if v>N%p:continue
            ans+=pow(-9,j,p)*comb(k%p+j,j)*comb(N%p,v)*coeff((b-j)//p,N//p,k//p)
        return ans%p
    return coeff(b,s+b+d+i,s-1+i)
def smallBound(p,s):
    b=443*s//1000;d=557*s//1000;N=s+b+d
    levels=[];v=p
    while v<=2*s:
        levels.append(N//v-s//v-b//v-d//v)
        v*=p
    if p==5 and s%8==0:return 3+len(levels)
    w=levels.count(1)
    if not w or p==5 or 2 in levels:return w
    if E(p,s,0) or E(p,s,1):return 0
    return w
def small():
    result=[]
    check(3*34*149<300000000 and 34*149< M)
    for p in range(5,151):
        if not prime(p):continue
        data=[smallBound(p,s) for s in range(34*p)]
        bound=0
        for i in range(33,34*p):
            # R=M/Q lies in (i,i+1]; these s are definitely available.
            a=(97*(i+1)+99)//100
            check(a<=i)
            bound=max(bound,min(data[a:i+1]))
        if bound:result.append((p,bound))
    print('small part',result)
    return prod(p**k for p,k in result)
def main():
    big=large();low=small();W=big*low
    print('joint divisor',W,'ln*1e9 upper',up9(hi(W)))
    check(hi(W)<216 and gcd(6,W)==1)
    # h0 and the supplied m-block, orbital theorem and sizes.
    check(H//3-1==M and 3*M+3==H)
    check(F('0.97')*M>560000000 and F('0.97')*M>F(1,34)*M)
    margin('forced length',F(3*479,15479)-F('.09')-F(22,M))
    margin('all rho',F(1)-F(479,15479)*(3+F(5,M))/3-F(1,M)-F('.96'))
    check(F('.96')*M>560000000)
    margin('3 exponent',18-F('3.0958')*17/3)
    margin('den cost',F(2,10**7)-(216+U2+18*U3+2*hi(2*M))/(3*M))
    margin('future',ell-F('.10877')-F('.6645')*(U3+F('.10877')/3)-(hi(8)+F('.10877'))/M-F(2,10**7)*(3+F(5,M)))
    margin('absorbing factor two',F(5,10**8)-U2/H)
    # F119 checks, including the recurrence in the jump construction
    margin('F119-interval',ell-F('.11230')-F('.6608')*(U3+F('.11230')/3)-(hi(4)+F('.11230'))/560000000)
    check(443*3<3**7 and 3**8>3201)
    print('F120 ORBIT PASS')
if __name__=='__main__':main()
