"""Six poles with simultaneous symbolic cancellation. Rational operations only."""
from math import prod,comb,gcd,lcm
from fractions import Fraction as F
from pole85 import residues,det3,check,mul,power
from functools import lru_cache
poles=(100,141,209,113,114,235)
pairs=((1,1),(1,9),(9,9))
def solve(C,a,b,d):
    M=[residues([0]*i+[1],a,b,d,C) for i in (0,1,2)]
    r=det3(M)
    check(r)
    h=[F(det3(M[:i]+[(0,1,0)]+M[i+1:]),r) for i in (0,1,2)]
    check(h[2] and residues(h,a,b,d,C)==(0,1,0))
    return h
def moments(C,a,b,d):
    H=solve(C,a,b,d)
    L=lcm(*(x.denominator for x in H))
    H=[int(x*L) for x in H]
    f=[0]*a+mul(power([1,-1],b),power([9,-1],d))
    N=len(f)+2
    # Numerator table, followed by division modulo uv-C.
    z=[[0]*N for _ in range(N)]
    for i,x in enumerate(f):
        if not x:continue
        for j,y in enumerate(f):
            for k,h in enumerate(H):
                for t in range(k+1):z[i+t][j+k-t]+=x*y*h*comb(k,t)
    P=[[0]*(N-1) for _ in range(N-1)]
    for i in range(N-1,0,-1):
        for j in range(N-1,0,-1):
            P[i-1][j-1]=-z[i][j]
            z[i-1][j-1]+=C*z[i][j]
    check(z[0][0]==0)
    check(all(z[i][0]==z[0][i] for i in range(N)))
    def elementary(A,B):
        R=F()
        for i,row in enumerate(P):
            R+=F(A**(i+1),i+1)*sum(F(t*B**(j+1),j+1) for j,t in enumerate(row))
        for A0,B0 in [(A,B),(B,A)]:
            K=F()
            for m in range(1,N):
                K=K*F(C,B0)+F(A0**m,m)
                R+=K*z[m][0]/m
        return R/L
    return [elementary(*ab) for ab in pairs]
def check_one(J,b,d,n):
    vals=[moments(C,J-1,b,d) for C in poles]
    P,Q,R=[sum(v[:3])-sum(v[3:]) for v in zip(*vals)]
    x=F(3,2)**n
    L=F(3,4)**n
    C=[R,2*x*(Q-R),x*x*(P-2*Q+R)]
    den=lcm(*(v.denominator for v in C))
    y=[int(v*den) for v in C]
    check(any(y))
    g=gcd(*y)
    A,B,D=[v//g for v in y]
    t=[x,x+L]
    if A and x<F(-B,2*A)<x+L:t.append(F(-B,2*A))
    size=max(abs(A*u*u+B*u+D) for u in t)
    lg=size.numerator.bit_length()-size.denominator.bit_length()
    if size<F(2)**lg:lg-=1
    check(F(2)**lg<=size<F(2)**(lg+1))
    print("J,B,D,n",J,b,d,n,"max coefficient bits",max(v.bit_length() for v in (A,B,D)),"floor log2 norm",lg)
if __name__=='__main__':
    for j in [1,9,81]:
        vals=[prod(F(c-j,c) for c in s) for s in (poles[:3],poles[3:])]
        check((vals[0]==vals[1])==(j!=81))
        print("product",j,*vals)
    for T in ((2,1,2,12),(10,5,7,39),(16,8,12,63),(32,16,18,105),(94,47,53,303)):
        check_one(*T)
    print("CROSS PASS")
