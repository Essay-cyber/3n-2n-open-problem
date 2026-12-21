"""Rational certificates. Python 3.10+, no third-party imports. No logarithm via float."""
from math import isqrt
from functools import lru_cache
from fractions import Fraction as F
from bounds50 import log,rt,check,M0
S=10**13
UNIT=10**6
one=(S,S)
ep=(0,(S+M0-1)//M0)
E=F(35,10**6)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def times(x,c):return x[0]*c,x[1]*c
def div(x,d):return x[0]//d,-(-x[1]//d)
def fix(x,y):return div((x*S,y*S),UNIT)
def sm(x,y):return min(x[0],y[0]),min(x[1],y[1])
def check_cost():
    X=F(21,10)*M0
    r=rt(X)
    check(r[0]>90000 and 2034**3>X)
    psi=(1+max(F(94,100)/rt(r[0])[0],F(2,10**8)))*r[1]/M0
    check(psi+2034*log(X)[1]/M0<E)
    check(psi+log(2)[1]/M0<F(231,10**7))
    check(F(94,100)*rt(F(2,M0))[1]<F(211,10**7))
def split(J,B,D,s,N):
    # floor J/q=u, B/q=v, D/q=w. Work throughout with q/M, outward rounded.
    def candidates(X,lo,hi):
        if lo>hi:return
        for j in range(X[0]//hi,X[1]//lo+1):
            a=max(lo,X[0]//(j+1))
            b=min(hi,-(-X[1]//j)) if j else hi
            if a<=b:yield j,a,b
    T=add(one,ep)
    for u,a,b in candidates(J,s[0],N[1]):
        for v,c,d in candidates(B,a,b):
            for w,l,r in candidates(D,c,d):
                k=u+v+w
                lo=[s,div(J,u+1),div(B,v+1),div(D,w+1),div(N,k+2)]
                hi=[div(N,k+1)]
                for X,i in [(J,u),(B,v),(D,w)]:
                    if i:hi.append(div(X,i))
                t=div(T,v+w+1)
                yield (lo+[div(add(add(B,s),ep),v+1),div(add(add(N,s),ep),k+2)],hi+[t])
                if w or D[1]>=s[0]:
                    yield (lo+[t,div(add(J,s),u+1)],hi+([div(sub(D,s),w)] if w else []), w!=0 or D[0]>=s[1])
def merge(data):
    result=[]
    for a,b in sorted(data):
        if a>=b:continue
        if result and a<=result[-1][1]:
            result[-1]=(result[-1][0],max(b,result[-1][1]))
        else:result.append((a,b))
    return result
def error(x):
    check(11*S<x*M0 and x<2*S)
    return max(isqrt(94**2*x*S//(10000*M0))+1, -(-2*x//10**8))
def ranges(J,B,D,s,N):
    if s[0]>D[1]:return [],[]
    inn=[];out=[]
    for lo,hi,*ok in split(J,B,D,s,N):
        if not ok or ok[0]:inn.append((max(x[1] for x in lo)+1,min(y[0] for y in hi)-1))
        out.append((max(x[0] for x in lo)-1,min(y[1] for y in hi)+1))
    return merge(inn),merge(out)
@lru_cache(None)
def price(k,i,sig,bl,bh):
    beta=fix(bl,bh)
    s=add(fix(sig,sig),times(ep,2))
    t=div(sub(s,ep),2)
    check(0<t[0] and t[1]*10<2*S)
    # j_i = min(floor((k-i)t/i), D-s+1)
    D=sub(one,beta)
    unrounded=sub(div(times(t,k-i),i),ep) if k!=i else (0,0)
    cap=add(sub(D,s),ep)
    check(cap[0]>0 and cap[1]<beta[0])
    if unrounded[0]>=cap[1]:return 0,0
    j=sm(unrounded,cap)
    j=(max(j[0],0),j[1])
    J1=sub(times(beta,2),j);B1=sub(beta,j)
    D1=add(D,j);s1=add(s,times(j,2));N1=add(one,J1)
    check(B1[0]>=0 and J1[0]>0 and s1[0]>0 and N1[1]<2*S)
    aa,bb=ranges(J1,B1,D1,s1,N1)
    low=sum(max(0,y-x-error(x)-error(y)) for x,y in aa)
    high=sum(y-x+error(x)+error(y) for x,y in bb)
    return low,high
def bounds(k,sig,step=20):
    check(60000<=sig<=240000 and k>=2)
    K=k*(k+1)//2
    vals=[]
    for l in range(472900,473200,step):
        h=min(473200,l+step)
        v=[price(k,i,sig,l,h) for i in range(1,k+1)]
        lo=(1-2*F(h,UNIT))*log(3)[0]+3*log(F(3,4))[0]-F(20,M0)
        hi=(1-2*F(l,UNIT))*log(3)[1]+3*log(F(3,4))[1]+F(20,M0)
        vl=sum((k-i)*item[0] for i,item in enumerate(v))
        vu=sum((k-i)*item[1] for i,item in enumerate(v))
        # Volume lower bound on complete budget family, upper on the explicit sublattice
        lm=K*(lo-2*E)+F(vl,S)
        um=K*(hi+4*E)+F(vu,S)
        # k+1 coefficients, and linear-product bound (2*sqrt(2/sqrt(3)))^k < 3^k
        pm=um/(k+1)+log(k+1)[1]/M0
        rm=k*(hi/2+E+log(3)[1]/M0)+F(sum(z[1] for z in v),2*S)
        vals.append((lm,um,pm,rm))
    return [min(x[0] for x in vals)]+[max(x[i] for x in vals) for i in (1,2,3)]
def report(k,sig,step=20):
    v=bounds(k,sig,step)
    print(k,sig,(v[0]*10**6).__floor__(),*((x*10**6).__ceil__() for x in v[1:]),flush=True)
    return v


if __name__=='__main__':
    check_cost()
    print('k  sigma(ppm)   vol-LB  vol-UB  one-form-UB  rank-UB; log bounds / M in ppm')
    for k,d,onebound,rankbound in [
            (2,219000,0,2200),(2,220000,0,4900),
            (3,148000,0,0),(3,148400,600,0),(3,150000,10800,0),
            (3,182500,0,850),(3,196400,0,46000),
            (4,127500,2900,0),(4,164500,0,1500),
            (8,96000,12000,0),(8,134000,0,9000),
            (16,80000,23000,0),(16,124000,0,24000),
            (32,73000,50000,0),(32,119000,0,61000),
            (64,70000,170000,0),(64,117000,0,152000),
            (128,68000,250000,0),(128,115000,0,185000),
            (256,67000,390000,0),(256,114000,0,262000)]:
        v=report(k,d)
        if onebound:check(v[2]<-F(onebound,UNIT))
        if rankbound:check(v[3]<-F(rankbound,UNIT))
        if k==3 and d==148000:check(v[0]>F(23,10000))
    print("BOUNDS PASS")

