"""F110. Dual shortest lengths from all 10 full lattice bases. Exact arithmetic."""
from checkmin import form,affine,det,check,coeff,uv,pull
from exact import cross
from height import flog
from math import gcd,isqrt
from fractions import Fraction as F
from itertools import product
import json

def squared(v):
    x,y,z=v
    return 2*x*x+y*y+2*z*z

def test(n,J,b,B,ps):
    V=affine(n,J,b)
    (a,e),(c,d)=V
    D=abs(a*d-e*c)
    check(abs(det(B))==2*D)
    for t in B:
        pull(V,D,D,t)
    W=[form(n,p) for p in B]
    D0=abs(det(W))
    C=[cross(W[(i+1)%3],W[(i+2)%3]) for i in range(3)]
    U=min(map(squared,C))
    # Any dual vector within the initial bound has coordinates within this box.
    box=[isqrt(U*(x*x+2*y*y+z*z)//(2*D0**2)) for x,y,z in W]
    best=min((squared(coeff(C,t)),t) for t in product(*(range(-h,h+1) for h in box)) if any(t))
    a,e,c=coeff(C,best[1])
    inv=F(2*D0**2,best[0]*16**(2*n)) # 1/lambda_E^2
    tau=D*F(3,4)**(2*n)
    m=F(uv(n,coeff(B,ps[1])),16**n)
    check(flog(m)==ps[0])
    rank=1 if e*e==4*a*c else 2
    if rank==2:
        check(inv<=2*tau)
    if inv<=2*tau:
        check(4*m*m<=63*tau)
    else:
        check(rank==1)
    # If 1/lambda_E < 1, no primitive direction can have rho >= 1.
    print(n,J,'log tau',flog(tau)//2,'log m+',flog(m),'log inverse',flog(inv)//2,'rank',rank,'box',*box)
    return inv<1

def boundary():
    # diag(1,9) gives A*T^2 + 2*B*T + 9*C; constant term divisible by 9.
    # Search the entire sublevel set bounded by (3-200T)^2 + T^2.
    # Values are scaled by 10000. In endpoint coordinates use P,Cross,R.
    # A=R-2*Cross+P, 9*C=(4*P-4*Cross+R)/10000.
    # B=(3*Cross-2*P-R)/100. C<=1 by 4P-4Cross+R<=90036.
    best=None
    for P in range(9990,10005):
        for R in range(9968,10005):
            num=4*P+R-90000
            if num%4:continue
            cross0=num//4
            B=3*cross0-2*P-R
            if B%100 or cross0*cross0>=P*R:continue
            A=R-2*cross0+P
            t=(max(P,R),A,B//100,9)
            best=min(best,t) if best else t
    check(best is not None and best[0]==10004)
    print('boundary exact minimum',F(best[0],10000),'witness',best[1:])

if __name__=='__main__':
    passed=[]
    for line in open('minima.jsonl'):
        n,J,b,key,B,_,ps=json.loads(line)
        if key=='full':
            passed.append(test(n,J,b,B,ps))
    check(len(passed)==10)
    print('inverse < 1 in',sum(passed),'of',len(passed))
    boundary()
    print('DUAL PASS')
