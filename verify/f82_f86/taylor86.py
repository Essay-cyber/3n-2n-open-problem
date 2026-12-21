"""Determinant, explicit Taylor solution and domination in F86, exact rationals."""
from fractions import Fraction as F
from math import comb,factorial as fac,lcm
from itertools import product
from cross86 import poles,solve
from pole85 import det3,residues,check,mul,add,power,val

def determinant(C,a,b,d):
    return F(C**(3*a)*(-1)**(d+1)*8**(b+d+1)*(C-1)**(2*b+1)*(C-81)**(2*d+1)
             *(C-9)**(b+d+1)*fac(b)*fac(d),9**(b+2)*fac(b+d+2))
def tay(C,a,b,d):
    A=8*(C-9)
    lam=[F(sum(comb(i,j)**2*C**j for j in range(i+1)),(C-1)**(2*i)) for i in range(b+1)]
    t=[sum(lam[j]*comb(d+i-j,i-j)*F(9,A)**(i-j) for j in range(i+1)) for i in range(b+1)]
    # y=1+C-X, so the X derivative has a minus sign
    X=[C+1,-1];V=[-A,9];delta=add(mul(X,X),[-4*C])
    dt=[-i*c for i,c in enumerate(t) if i] or [0]
    N=add(mul(X,V,t),mul(delta,add(mul([-9*(d+1)],t),mul(V,dt))))
    while N and N[-1]==0:N.pop()
    check(not any(N[:b]) and len(N)==b+3)
    H=add(*[mul([c],power([C+1,-1],i)) for i,c in enumerate(N[b:])])
    return mul([F((-1)**d,C**a*(C-1)*A**(d+1))],H)
def run():
    cases=pts=0
    for a,b,d in product((0,6,32,40),range(6),range(6)):
        h={}
        for c in poles+(82,243):
            rows=[residues([0]*i+[1],a,b,d,c) for i in range(3)]
            check(det3(rows)==determinant(c,a,b,d))
            h[c]=tay(c,a,b,d)
            check(h[c]==solve(c,a,b,d))
            L=c**a*(c-1)**(2*b+1)*(8*(c-9))**(b+d+1)
            check(L%lcm(*(k.denominator for k in h[c]))==0)
            cases+=1
        for u,v in product((0,F(1,2),1,4,9),repeat=2):
            terms=[(-1)**d*val(h[c],u+v)/(c-u*v) for c in poles]
            Q=terms[0]
            check(Q>0)
            for c,k in zip(poles,terms):
                fac=1 if u+v<=2 else 25
                check(0<k<=Q*fac*F(100,c)**a)
            total=sum(terms[:3])-sum(terms[3:])
            if a>=32 or (a>=6 and u+v<=2):check(total>0)
            if a>=40:check(2*total>Q)
            pts+=1
    for a,r,goal in ((6,1,1),(32,25,1),(40,25,F(1,2))):
        loss=r*sum(F(100,c)**a for c in poles[3:])
        check(loss<goal)
        print("a, factor, floor(loss*1e6)",a,r,int(loss*10**6))
    print("determinants and Taylor solutions, comparison points",cases,pts)
    print("TAYLOR PASS")
if __name__=='__main__':run()
