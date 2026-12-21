"""Laurent coefficients, simple pole elimination and a higher-pole identity."""
from fractions import Fraction as F
from math import comb
from itertools import product
def check(b):
    if not b:raise ArithmeticError('pole test')
def add(*args):
    v=[0]*max(map(len,args))
    for a in args:
        for i,x in enumerate(a):v[i]+=x
    return v
def mul(*args):
    v=[1]
    for a in args:
        u=[0]*(len(v)+len(a)-1)
        for i,x in enumerate(v):
            for j,y in enumerate(a):u[i+j]+=x*y
        v=u
    return v
def power(p,n):return mul(*([p]*n))
def val(p,z):return sum(c*z**i for i,c in enumerate(p))
def pieces(C,b,d,l):
    A=[1+C,-1];B=[81+C,-9];X=[0,1];D=[-4*C,0,1]
    R=power(X,l)
    R1=[i*r for i,r in enumerate(R)][1:] or [0]
    H=add(mul(X,A,B,R),mul([-1],D,add(mul([b+1],B),mul([9*(d+1)],A)),R),mul(D,A,B,R1))
    while H and H[-1]==0:H.pop()
    check(len(H)==l+4 and H[-1]==9*(b+d+l+3))
    return H
def residues(P,a,b,d,C):
    p=mul([C**a],power([1+C,-1],b),power([81+C,-9],d),P)
    r=[0]*len(p)
    for i,z in enumerate(p):
        for j in range(i//2+1):r[i-2*j]+=comb(i,j)*z*C**j
    def psi(t):return sum(F(z,i)*(t**i-F(C,t)**i) for i,z in enumerate(r) if i)
    return r[0],psi(1),psi(9)
def det3(m):
    x,y,z=m
    return sum(x[i]*(y[(i+1)%3]*z[(i+2)%3]-z[(i+1)%3]*y[(i+2)%3]) for i in range(3))
def test():
    count=rank=tang=rad=0
    for C,a,b,d in product((82,97,243),(0,3),range(5),range(5)):
        check(det3([residues([0]*i+[1],a,b,d,C) for i in range(3)])!=0)
        rank+=1
        for l in range(5):
            H=pieces(C,b,d,l)
            check(not any(residues(H,a,b,d,C)))
            count+=1
            for u,v in [(2,4),(3,5),(6,7)]:
                x=u+v;y=u*v
                # t d_t - s d_s, after factoring f(t) f(s)
                f=lambda t:(1-t)*(9-t)
                z=lambda t:-t*((b+1)*(9-t)+(d+1)*(1-t))
                deriv=x**(l+1)*f(u)*f(v)+(u-v)*(z(u)*f(v)-z(v)*f(u))*x**l
                deriv+=l*(u-v)**2*f(u)*f(v)*x**(l-1) if l else 0
                check(deriv==val(pieces(y,b,d,l),x))
                check((val(H,x)-deriv)%(C-y)==0)
                tang+=1
                if b*d:
                    # Integrate div((u,v) f(u) f(v) x^l /(C-y)^(m-1)).
                    for m in range(2,min(b,d)+2):
                        U=1-x+y;V=81-9*x+y
                        h=(2+2*a+l)*U*V+b*(2*y-x)*V+d*(2*y-9*x)*U
                        z1=(2+2*a+l)-F(b*u,1-u)-F(b*v,1-v)-F(d*u,9-u)-F(d*v,9-v)
                        check(z1*U*V==h)
                        check(F(1,(C-y)**m)-F(2*(m-1)*y+(C-y)*z1,2*(m-1)*C*(C-y)**m)
                              ==(1-z1/(2*(m-1)))/(C*(C-y)**(m-1)))
                        rad+=1
    print("rank, Laurent, tangent, radial",rank,count,tang,rad)
    print("POLE PASS")
if __name__=="__main__":test()

