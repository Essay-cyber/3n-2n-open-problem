"""Directed bounds for the two transitions. Python 3.10+, standard library."""
from functools import lru_cache
from fractions import Fraction as F
from math import isqrt
def check(cond):
    if not cond:raise ArithmeticError('certificate failure')
def up(x,bits=64):
    return F(-((-x.numerator*(1<<bits))//x.denominator),1<<bits)
def low(x,bits=64):
    return -up(-x,bits)
def rt(x):
    t=isqrt((x.numerator<<128)//x.denominator)
    return F(t,2**64),F(t+1,2**64)

def log1(x):
    check(1<=x<=2)
    t=(x-1)/(x+1); v=t
    s=F(0)
    for i in range(26):
        s+=2*v/(2*i+1)
        v*=t*t
    return low(s),up(s+2*v/(53*(1-t*t)))
L2,U2=log1(F(2))
@lru_cache(None)
def log(x):
    x=F(x)
    check(x>0)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    a=x/(F(2)**k)
    if a<1:k-=1;a*=2
    a,b=log1(a)
    return a+min(k*L2,k*U2),b+max(k*L2,k*U2)

M0=3999999999
S=10**13
Z=10**6
def expand(x,y): return (x[0]+y[0],x[1]+y[1])
def diff(x,y):return (x[0]-y[1],x[1]-y[0])
def divide(x,k):return (x[0]//k,-(-x[1]//k))
one=(S,S)
ep=(0,-(-S//M0))
def get_range(a,b,unit=Z):return (S*a//unit,-(-S*b//unit))
def cases(B,s):
    J=expand(B,B);D=diff(one,B);N=expand(one,J)
    check(D[0]>s[1])
    T=expand(one,ep)
    for v in range(1+B[1]//s[0]):
        for u in [2*v,2*v+1]:
            if J[1]*(v+1) < B[0]*u:continue
            qmin=max(s[0],B[0]//(v+1),J[0]//(u+1))
            qmax=min(N[1],-(-B[1]//v) if v else N[1],-(-J[1]//u) if u else N[1])
            if qmin>qmax:continue
            for w in range(D[0]//qmax,1+D[1]//qmin):
                l=[s,divide(J,u+1),divide(B,v+1),divide(D,w+1),divide(N,u+v+w+2)]
                h=[divide(N,u+v+w+1)]
                for x,t in [(J,u),(B,v),(D,w)]:
                    if t:h.append(divide(x,t))
                local=divide(T,v+w+1)
                yield l+[divide(expand(expand(B,s),ep),v+1),divide(expand(expand(N,s),ep),u+v+w+2)],h+[local]
                yield l+[local,divide(expand(J,s),u+1)],h+([divide(diff(D,s),w)] if w else [])
def bounds(B,s):
    # Contract or expand every possible real interval by at least one grid unit at each side.
    low=[];high=[]
    for l,h in cases(B,s):
        x=max(t[0] for t in l)-1;y=min(t[1] for t in h)+1
        if x<y:high.append((x,y))
        x=max(t[1] for t in l)+1;y=min(t[0] for t in h)-1
        if x<y:low.append((x,y))
    def psi(t):
        check(t*M0>11*S)
        return max(isqrt(94**2*t*S//(10000*M0))+1, -(-2*t//10**8))
    def merge(items):
        intervals=[]
        for a,b in sorted(items):
            if intervals and a<=intervals[-1][1]:intervals[-1]=(intervals[-1][0],max(b,intervals[-1][1]))
            else:intervals.append((a,b))
        return intervals
    A,E=merge(low),merge(high)
    return (sum(max(0,r-l-psi(l)-psi(r)) for l,r in A),
            sum(r-l+psi(l)+psi(r) for l,r in E),len(A),len(E))
def proof(z,d1,d2,step=5):
    # sigma=d/10^6; floor on lower side and ceil on upper side
    l=log(z)[0]
    u=log(z)[1]
    L=log(3)[0]
    U=log(3)[1]
    bestlo=1; besthi=-1
    for a in range(472900,473200,step):
        b=min(473200,a+step)
        B=get_range(a,b)
        x=bounds(B,diff(get_range(d1,d1),ep))
        y=bounds(B,expand(get_range(d2,d2),ep))
        tail=(5*max(-l,U,U2)+2*U2)/M0
        low=F(x[0],S)+(1-2*F(b,Z))*L+3*l-tail
        high=F(y[1],S)+(1-2*F(a,Z))*U+3*u+tail
        if low<bestlo:bestlo=low;lo_item=(a,b,x)
        if high>besthi:besthi=high;hi_item=(a,b,y)
    print("z",z,"fractions per million M",d1,d2,"grid",step)
    print("low",int(bestlo*10**9),"high",int(besthi*10**9),"units 1e-9 per M")
    print("limiting cells",lo_item,hi_item)
    return bestlo,besthi
if __name__=='__main__':
    a,b=proof(F(3,5),15120,15600)
    check(a>F(50,10**5) and b<-F(31,10**5))
    a,b=proof(F(3,4),334400,334800)
    check(a>F(15,10**5) and b<-F(11,10**5))
    print("BOUNDS PASS")

