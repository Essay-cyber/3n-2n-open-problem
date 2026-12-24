"""Exact endpoint, zero-obstruction and polynomial-identity tests."""
from math import comb,factorial,gcd
from fractions import Fraction as F
from itertools import product
from pathlib import Path
def coef(J,t,i):
    return sum(F((-1)**(i-l)*comb(J+t,l)*comb(J+i-l-1,i-l),9**l*8**(i-l)) for l in range(i+1))
def test(J,B,D):
    T=J+B+D
    s=B+D+1
    M=factorial(T)//(factorial(J)*factorial(B)*factorial(D))
    rows=[]
    for i in (0,1):
        l=J-1+i
        K=factorial(T+i)//(factorial(l)*factorial(B)*factorial(D))
        P=sum(F(K*(-1)**(u+v)*comb(B,u)*comb(D,v)*9**(D-v),l+1+u+v)
              for u in range(B+1) for v in range(D+1))
        Q=(-1)**D*sum(comb(l+D-v,D)*comb(B+v,B)*9**v for v in range(l+1))
        q=(-1)**D*sum(F(K*comb(l,v)*8**v*factorial(v+B)*factorial(D),factorial(v+B+D+1)) for v in range(l+1))
        assert P.denominator==1 and q==Q
        R=sum(comb(T+i,B-v)*(-9)**v*comb(J+i+v-1,v) for v in range(B+1))
        assert P==(-8)**s*Q+9**(J+D+i)*R
        rows.append((int(P),Q,R))
    for prime in (2,3,5,7,11,13,17,19,23,29,31):
        z=prime
        while z<=T:
            if T//z-J//z-B//z-D//z==2:
                for ell in (J-1,J):
                    for v in range(ell+1):
                        assert (ell+D-v)//z-D//z-(ell-v)//z+(B+v)//z-B//z-v//z>=1
            z*=prime
        if prime>max(J,B,D,3) and 2*prime>T+1 and prime<=T:
            for i,(P,Q,F0) in enumerate(rows):
                assert (9**(J+D+i)*F0-9*P)%prime==0
                assert ((-8)**s*Q+8*P)%prime==0
    (p,q,f),(r,u,g)=rows
    assert abs(f*u-9*g*q)==M
    for n in [2*(J+D)-1,2*(J+D),2*(J+D)+3,3*s+1]:
        a=max(0,n-3*s); b=max(0,3*s-n); h=min(2*(J+D),n)
        coefs=[((-1)**s*2**a*9**(J+D+i)*F0,2**b*3**n*Q0) for i,(_,Q0,F0) in enumerate(rows)]
        Y=3**n//2**n+1
        A=2**n*Y-3**n
        scale=gcd(*(v for pair in coefs for v in pair))

        other=scale//3**h
        assert scale%3**h==0
        while other%2==0:other//=2
        while other%3==0:other//=3
        assert M%(other*other)==0
        for i,(P,Q,_) in enumerate(rows):
            assert (-1)**s*2**a*Y*P-2**b*A*Q==coefs[i][0]*Y+coefs[i][1]
            assert (coefs[i][0]*Y+coefs[i][1])%scale==0
def scan():
    for n in range(5,100):
        r=pow(3,n,2**n)
        assert min(r,2**n-r)*100000**n>(2*58073)**n
    for n in range(2,100):
        assert (3**n-1)//(2**n-1)==3**n//2**n
    log=(Path(__file__).resolve().parents[1]/'reference/window119.log').read_text().splitlines()
    assert len(log)==32 and 3**200<2**317
    values=[]
    for i,line in enumerate(log):
        fields=line.split()
        a,b,g,l,v,ne,m,t=map(int,fields[:8])
        assert fields[8]=='PASS' and a==100+i*2**26 and b==a+2**26-1
        assert g==39258761 and l==2**22 and v==2**26 and ne==0 and m>4096 and a<=t<=b
        values.append((m,t))
    assert 3*3**15<2048*2**15 and 2**52*3**100<2048*4**100
    assert min(values)==(5528886,92600006)
    print('F119 log only; blocks',len(log),'minimum',*min(values))
if __name__=='__main__':
    scan()
    for J,t in product(range(1,24),range(25)):
        assert coef(J,t,t+1)==comb(J+t,t+1)*F(-1,72)**(t+1)
    print('critical coefficients',23*25)
    for J,B,D in product(range(1,12),repeat=3):
        test(J,B,D)
    print('integral triples',11**3,'integer row pairs',4*11**3)
    print('identity129 PASS')
