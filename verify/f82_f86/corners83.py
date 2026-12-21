"""Direct integer expansion of the nine two-variable periods and their corners."""
from math import factorial as fac,comb,gcd,lcm
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from period50 import need
@lru_cache(None)
def beta(a,b):return F(fac(a)*fac(b),fac(a+b+1))
@lru_cache(None)
def S(a,b,h):
    return F(fac(a)*fac(b)*fac(a+h)*fac(b+h)*fac(2*h),fac(a+b+h+1)*fac(a+b+2*h+1)*fac(h))
def multiply(a,b):
    z=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]+=x*y
    return z
def at(v,w):return sum(x*w**i for i,x in enumerate(v))
def verify(a,b,c,h):
    H=lcm(*range(1,a+b+c+2*h+3))
    def clear(f):
        f*=H
        need(f.denominator==1)
        return f.numerator
    def row(i):
        j=a+i
        P=[(-1)**(c-d)*comb(c,d)*clear(beta(j+c-d,b)) for d in range(c+1)]
        Q=[(-1)**c*comb(j,d)*clear(beta(b+d,c+j-d)) for d in range(j+1)]
        E=[0]*i+[(-1)**d*comb(b,d)*clear(beta(j+d,c)) for d in range(b+1)]
        need(at(P,9)==(-8)**(b+c+1)*at(Q,9)+9**(a+c+1)*at(E,9))
        return P,Q,E
    rows=[row(i) for i in range(2*h+1)]
    A={}
    for u,v in product(range(3),repeat=2):
        z=[0]*(2*(a+b+c+2*h+2))
        for i in range(2*h+1):
            w=multiply(rows[i][u],rows[2*h-i][v])
            m=(-1)**i*comb(2*h,i)
            for j,x in enumerate(w):z[j]+=m*x
        while z[-1]==0:z.pop()
        A[u,v]=z
    need(all(A[i,j]==A[j,i] for i,j in A))
    pp,qq,ee=A[0,0],A[1,1],A[2,2]
    def coeff(t):return F(abs(t),H*H)
    need(coeff(pp[-1])==S(a,b,h) and coeff(pp[0])==S(a+c,b,h) and coeff(sum(pp))==S(a,b+c,h))
    need(coeff(qq[-1])==S(a+b,c,h) and coeff(qq[0])==S(b,a+c,h))
    for j in range(2*h+1):
        v=coeff(sum(x*comb(k,j) for k,x in enumerate(qq)))
        need(v==(S(b,c,h) if j==2*h else 0))
    need(not any(ee[:2*h]) and coeff(ee[2*h])==S(a,c,h))
    T=[beta(x,y)*beta(x+y+2*h,z) for x,y,z in [(a,b,c),(a,c,b),(b,c,a)]]
    need([coeff(A[0,1][-1]),coeff(A[0,2][0]),coeff(sum(A[0,1]))]==T)
    cs=T+[S(x,y,h) for x,y in [(a,b),(b,c),(a,c),(a+b,c),(a+c,b),(b+c,a)]]
    lower=lcm(*(v.denominator for v in cs))
    den=H*H//gcd(H*H,*(x for v in A.values() for x in v))
    need(den%lower==0)
    J=a+1;N=3*(b+c+1)+2
    t=N-2*(J+c)
    if t>=0:
        R=4;U=3**t
        C=2**min(2,6*h)*3**min(t,4*h)
        def norm(v):
            z=den*at(v,9)
            need(z%(H*H)==0)
            return z//(H*H)
        need((R*R*norm(ee))%C==(2*R*U*norm(A[1,2]))%C==(U*U*norm(qq))%C==0)
    return lower,den
def roots():
    for n,p,q in [(39,503764688988,68339),(63,625082577629090724,5037187)]:
        u=F(2*(p*4**n-q*6**n),q*3**n)-1
        W=max(1,2*u*u-1)
        need(W==1 if n==39 else F('5.05046623')<W<F('5.05046624'))
        print('root',n,'floor(1e9*z/q)',(10**9*u).__floor__(),'floor(1e9*W/q^2)',(10**9*W).__floor__())
if __name__=='__main__':
    roots()
    cnt=eq=0;example=None
    for a,b,c,h in product(range(8),range(6),range(1,7),range(6)):
        l,d=verify(a,b,c,h);cnt+=1;eq+=int(l==d)
        if l!=d and not example:example=(a,b,c,h,l,d)
    print("cases, equal corner cost, strict example",cnt,eq,example)
    print("CORNERS PASS")
