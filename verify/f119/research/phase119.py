"""F119 local boundary. No factorials of size m are formed."""
from math import comb,gcd
from fractions import Fraction as F
from functools import lru_cache
def check(b):
    if not b: raise ArithmeticError("phase")
def v(z):
    if not z: return 10**12
    z=abs(z);a=0
    while z%3==0:z//=3;a+=1
    return a
def fact(n):
    t=0
    while n:n//=3;t+=n
    return t
def weight(n,b):return fact(n)-fact(b)-fact(n-b)
def coef(m):
    b=443*m//1000;d=557*m//1000
    return b,d,m+b+d
def ordinal(m):
    b,d,N=coef(m)
    cap=fact(N)-fact(m)-fact(b)-fact(d)
    result=cap+1
    for i in [0,1]:
        u=F(1);p=u
        for j in range(1,min(cap//2,b)+1):
            u*=F(-9*(m-1+i+j)*(b-j+1),j*(N+i-b+j))
            p+=u
        if p:
            r=2*i+weight(N+i,b)+v(p.numerator)-v(p.denominator)
            result=min(result,r)
    check(0<=result<=cap)
    return result
@lru_cache(None)
def bands(base):
    for_test=[]
    for k in range(2,3201):
        a=[k*i//2000 for i in (1000,443,557)]
        if sum(a)!=k-2: continue
        t=max(F(x,1000*(y+1)) for x,y in zip((1000,443,557),a))
        u=F(2*base-3,base*k)
        if t<u:for_test.append((t,u))
    return for_test
def g3(m):
    base=300000000 if m>=300000000 else 44739275
    cnt=0;x=3
    while x<=2*m:
        if 3201*x>2*m:
            cnt+=sum(t*m<x<=u*m for t,u in bands(base))
        x*=3
    check(cnt<=8)
    return cnt
def B(m):
    b,d,N=coef(m)
    return 2*(m+d)-(182*m+9999)//10000+ordinal(m)-g3(m)
def brute(m):
    b,d,N=coef(m)
    return min(2*i+v(sum((-9)**j*comb(m-1+i+j,j)*comb(N+i,b-j) for j in range(b+1))) for i in range(2))
if __name__=='__main__':
    for m in range(1,801):check(brute(m)==ordinal(m))
    print('independent full sums 1..800 PASS')
    print('k m w(m-1) w(m) G3(m-1) G3(m) B(m-1) B(m) gap')
    for k in (18,19,20,21,22,25,30,50,75,100,200):
        m=(1000*3**k+442)//443
        print(k,m,ordinal(m-1),ordinal(m),g3(m-1),g3(m),B(m-1),B(m),B(m-1)-B(m))
        check(ordinal(m)==0 and ordinal(m-1)>=k-10)
    k=21;m=(1000*3**k+442)//443;n=B(m)+1
    print('test only, hypothetical n',n,'m B(m)-n hit')
    for t in range(m+3,m-9,-1):
        print(t,B(t)-n,int(B(t)>=n))
    print('F119 PHASE PASS')
