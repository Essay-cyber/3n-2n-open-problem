"""Independent verification of the 24 witnesses. No reduction or binomial carry routine is needed."""
import json
from fractions import Fraction as F
from math import comb,gcd,lcm,prod,isqrt
from itertools import permutations
def check(x):
    if not x:raise ArithmeticError('witness failed')
def det(z):
    (a,b,c),(d,e,f),(g,h,i)=z
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def affine(n,J,B):
    # Direct integration of t^(J-1+i)(1-t)^B(9-t)^d for i=0,1.
    M=n//3-1;d=M-B;f=[0]*(M+1)
    u=[(-1)**i*comb(B,i) for i in range(B+1)]
    v=[(-1)**i*comb(d,i)*9**(d-i) for i in range(d+1)]
    for k,x in enumerate(u):
        for j,y in enumerate(v):f[j+k]+=x*y
    L=lcm(*range(1,M+J+2))
    out=[]
    for i,q in enumerate([J,J+M+1]):
        z=[q*e*(L//(k+J+i)) for k,e in enumerate(f)]
        a=sum(z);b=0
        for item in reversed(z):b=b*9+item
        b*=9**(J+i)
        out.append([2**n*b,3**n*(a-b)])
    t=gcd(*out[0],*out[1])
    return [[x//t for x in row] for row in out]
def rpart(D,N):
    # Every prime comes from a factorial <= N or 2 or 3.
    R=gcd(D,2)
    for p in range(2,N+1):
        while D%p==0:
            D//=p
            if p%4==1:R*=p
    check(D==1)
    return R
def verify(n,J,B,V,D,R,forms):
    v=affine(n,J,B)
    check(V==v or V==[[-x for x in row] for row in v])
    (a,b),(c,d)=V
    check(D==abs(a*d-b*c) and R==rpart(D,J+n//3-1))
    check(abs(det(forms))*R**2==2*D**3)
    Z=[]
    for i,j,k in forms:
        check(j%2==0)
        def bil(x,y,z,t):return i*x*z+(j//2)*(x*t+y*z)+k*y*t
        for s in [(d,-c),(-b,a)]:
            for t in [(d,-c),(-b,a)]:
                check(R*bil(*s,*t)%D**2==0)
        u=(6**n,4**n);w=(6**n+3**n,4**n)
        Z.append([bil(*u,*u),bil(*u,*w),bil(*w,*w)])
    g=[[sum(t*u for t,u in zip(x,y)) for y in Z] for x in Z]
    d1=g[0][0];d2=d1*g[1][1]-g[0][1]**2;d3=det(g)
    # Squared lengths of orthogonal components (before undoing 16^n).
    q=min(F(d1),F(d2,d1),F(d3,d2))/(3*16**(2*n))
    check(q>1)
    e=(q.numerator.bit_length()-q.denominator.bit_length())//4
    while q<2**(4*e):e-=1
    check(2**(4*e)<=q<2**(4*e+4))
    print(n,J,B,'excluded all 1 <= abs(det U) <= 2^',e,flush=True)
if __name__=="__main__":
    want={(n,int(F(j,1000)*(n//3-1)),int(F(b,1000)*(n//3-1))) for n in [225,282,447,561,669,1200,1887,3003]
           for j,b in [(946,473),(764,382),(838,338)]}
    with open("cert.jsonl",encoding="ascii") as fp:
        for row in fp:
            obj=json.loads(row);want.remove(tuple(obj[:3]));verify(*obj)
    check(not want);print("AUDIT PASS")
