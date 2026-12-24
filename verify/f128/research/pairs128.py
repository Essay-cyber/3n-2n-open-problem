"""Integer pair counts. Large sets use one deterministic sample per stratum."""
from math import comb
from fractions import Fraction as F
from random import Random
def data(n,m,k):
    a=1<<((-n)%3)
    N,d=(n+1)//2,(n+2)//3
    b=3**(n%2)
    Q=8**(d-m)
    step=8**(m+k)//a
    A0=(-3**n-1)%step+1
    K=(3**n//2**n-A0)//step+1
    B=sum(comb(N,j)*8**j for j in range(m))
    g=b*8**k
    e=a*(B+b*A0)//8**m
    assert e*8**m==a*(B+b*A0)
    H=[0]
    for j in range(k):
        H.append(H[-1]+a*8**j*comb(N,m+j))
    u=F(Q*g*8**(2*m),(a*B)**2)
    return K,e,g,Q,H,u
def telescope(K,e,g,Q):
    l,r=0,K-1
    while l<r:
        j=(l+r)//2
        if (e+j*g)*(e+(j+1)*g)<=Q*g:l=j+1
        else:r=j
    return l+Q//(e+l*g)-Q//(e+(K-1)*g)
def run(n,m,k,sample=0):
    K,e,g,Q,H,u=data(n,m,k)
    assert K>2
    p=K-1
    if sample:
        assert sample<=p
        rng=Random(1000000*n+1000*m+k)
        indices=(rng.randrange(i*p//sample,(i+1)*p//sample) for i in range(sample))
    else:indices=range(p)
    first=extra=0
    for i in indices:
        E=e+i*g
        if Q//E!=Q//(E+g):
            first+=1
        elif any(Q//(E+h)!=Q//(E+h+g) for h in H[1:]):
            extra+=1
    if not sample:
        assert first==telescope(K,e,g,Q)
        assert extra<=sum(Q//(e+h)-Q//(e+h+p*g) for h in H[1:])
        assert F(extra,p)<=u/323+F(k,p)
    return sample or p,first,extra,float(u)
count=first=extra=0
sets=0
for n in range(36,101):
    for k in range(1,4):
        for m in range(max(1,9*n//100),15*n//100-k+1):
            K=data(n,m,k)[0]
            if not 2<K<=60000:continue
            z,x,y,u=run(n,m,k)
            sets+=1
            count+=z
            first+=x
            extra+=y
print('exhaustive sets pairs first extra',sets,count,first,extra)
print('n m k sample first extra u')
for n0,k0 in [(250,1),(500,1),(800,3),(550,0)]:
    done=False
    for n in range(n0,n0+150):
        k=k0 or n//40
        for m in range(9*n//100,12*n//100+1):
            if not F(42,100)<data(n,m,k)[-1]<F(58,100):continue
            z,x,y,u=run(n,m,k,150000)
            print(n,m,k,z,x,y,'%.8f'%u)
            done=True
            break
        if done:break
    assert done
print('pairs128 PASS')
