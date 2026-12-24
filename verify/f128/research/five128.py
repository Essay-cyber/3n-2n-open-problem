"""Test the fifth forward difference on artificial numerators; no P sieve."""
from math import comb,log,pi,prod,factorial
from decimal import Decimal,localcontext
from fractions import Fraction as F
from math120 import lo,hi
def check(n):
    t=.09689248938745226
    rho=8*(.5-t)/t
    a=2**((-n)%3)
    b=3**(n%2)
    N=(n+1)//2
    C=log(a/b)-(2*N-n)*log(1-2*t)-log(2*pi*t*(1-2*t)*(rho-1)**2)
    m=round(t*n+(log(n)+log(8)-C)/log(rho**2/8))
    J=(n+5)//6+1
    with localcontext() as ctx:
        ctx.prec=n//30+60
        q=int((Decimal(51)*n/1000).exp()*3/4)
    assert hi(q)<=F(51,1000)*n and lo(2*q)>F(51,1000)*n
    V=q*8**J
    den=2**n
    F0=3**n
    A=den*(F0//den+1)-F0
    start=(F0+2*den-1)//(2*den)
    A0=start+(A-start)%8**J
    K=(3*F0//(4*den)-A0)//V+1
    assert m+1<J and K>10
    B=sum(comb(N,r)*8**r for r in range(m))
    CJ=comb(N,J)
    D5=[(-1)**(5-i)*comb(5,i) for i in range(6)]
    print('n m J bitlength(K)',n,m,J,K.bit_length())
    for j in range(2):
        z=B+b*A0
        s=b*V
        numerator=120*den*s**5
        denom=prod(z+s*i for i in range(6))
        assert 0<numerator<denom
        count=min(K,10005)
        assert CJ+b*((A-A0-(count-1)*V)//8**J)>0
        assert (A-A0)%8**J==0 and 2*(z+s*(count-1))<den
        D=[den//(z+s*i) for i in range(count)]
        vals=[sum(c*d for c,d in zip(D5,D[i:i+6])) for i in range(count-5)]
        assert min(vals)>=-16 and max(vals)<=15
        for i in (0,count-6):
            fs=[F(den,z+s*(i+l)) for l in range(6)]
            diff=sum(c*y for c,y in zip(D5,fs))
            assert diff==-F(numerator,prod(z+s*(i+l) for l in range(6)))
            T=sum(-c*(f-int(f)) for c,f in zip(D5,fs[:-1]))
            assert (T+diff)//1==vals[i]
        print('j',j,'groups',len(vals),'max epsilon %.6g'%float(F(numerator,denom)),'range',min(vals),max(vals))
        B+=comb(N,m)*8**m
for n in [2400,4800,7200]:check(n)
print('five128 PASS')
