"""Simultaneous exact divisibility, reconstruction and weighted moments."""
from math import comb,gcd
from fractions import Fraction as F
from math120 import hi,lo
def vp(m,p):
    assert m>0
    v=0
    while m%p==0:m//=p;v+=1
    return v
def check(n):
    J,N,s,v=18*n//100,(n+1)//2,n//2000,n//100
    b=3**(2*N-n)
    B=N-v
    e2=max(3*i-vp(comb(J+i-1,i),2) for i in range(s+1))
    e3=max(2*i-vp(comb(B,i),3) for i in range(s+1))
    exact=2**e2*3**e3
    coeff=[]
    lcm=1
    for i in range(s+1):
        c=sum(F(comb(B,j)*(-1)**(i-j)*comb(J+i-j-1,i-j),9**j*8**(i-j)) for j in range(i+1))
        lcm=lcm*c.denominator//gcd(lcm,c.denominator)
        coeff.append(c)
    assert lcm==exact
    scale=8**J*9**v*exact
    assert scale%b==0
    step=scale//b
    T=3**n
    den=2**n
    Y=T//den+1
    A=den*Y-T
    low=(T+2*den-1)//(2*den)
    Ap=low+(A-low)%step
    assert 2*den*Ap>=T and 4*den*Ap<=3*T
    assert (A-Ap)%step==0 and A!=Ap
    val=exact*((A-Ap)//step)
    g=[0]*(s+1)
    for i,c in enumerate(coeff):
        assert (val*c).denominator==1
        for j in range(i+1):
            g[j]+=int(val*c)*comb(i,j)*(-8)**(i-j)
    H=[0]*(s+v+1)
    row=1
    for r in range(v+1):
        for j,z in enumerate(g):H[j+r]+=row*z
        row=row*(v-r)//(r+1)
    orig=comb(N,J)
    for j,h in enumerate(H):
        assert orig+h>0
        orig=orig*(N-J-j)//(J+j+1)
    assert 8**J*sum(x<<(3*i) for i,x in enumerate(H))==b*(A-Ap)
    u=[0]+H+[0]
    w=[((J+i)*u[i+1]-(N-J+1-i)*u[i])<<(3*i) for i in range(len(u)-1)]
    for _ in range(s):
        assert sum(w)==0
        w=[(J+i-1)*x for i,x in enumerate(w)]
    print('n v e2 e3 saved_factor',n,v,e2,e3,72**s//exact)
for n in [2000,4001,10000,20001,40000,100000]:check(n)
for c,l,h in [(F(3,2),'.01321089243','.01321089244'),(F(2),'.14414064600','.14414064601')]:
    assert F(l)*hi(9)<lo(c)-F('.18')*hi(8)-F('.0005')*hi(72)
    assert F(h)*lo(9)>hi(c)-F('.18')*lo(8)-F('.0005')*lo(72)
print('stride128 PASS')
