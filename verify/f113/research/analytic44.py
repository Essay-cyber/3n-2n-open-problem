"""Recompute the F44 parameters and check the infinite range. Python 3.10+."""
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
def log(x):
    x=F(x)
    check(x>0)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    a=x/(F(2)**k)
    if a<1:k-=1;a*=2
    a,b=log1(a)
    return a+min(k*L2,k*U2),b+max(k*L2,k*U2)


H0=2**27+100
M0=H0//3-1
SS=10**14
def ceil(a,b):
    return -(-a//b)
def coeff(M,a,c,z):
    b=F(a,c)
    J=2*b;d=1-b;R=J+1
    check(F(47,100)+F(1,M)<=b<=F(48,100) and M>10**7)
    v=10*J+9*b+d;w=9*J+8*b-R
    i,j=rt(v*v-36*J*R)
    t,T=18*J/(v+j),18*J/(v+i)
    i,j=rt(w*w+32*b*R)
    r,U=(w+i)/(16*R),(w+j)/(16*R)
    check(0<t<=T<1 and 0<r<=U<1)
    E=R*log(R)[1]-sum(x*log(x)[0] for x in (J,b,d))
    p=E+J*log(T)[1]+b*log(1-t)[1]+d*log(9-t)[1]
    q=E+b*log(U)[1]+d*log(1-r)[1]+J*log(1+8*U)[1]
    e=(60+2*log(2*M+1)[1])/M
    z=F(z,10**8)
    check(F(1,2)<z<F(3,4))
    w=(1-2*b)*log(3)[1]+e
    return p+w-3*L2,q+w+3*log(2*z/3)[1]

def analytic(M,a,c,K):
    # Per interval, subtract 2/k and 1/(r3+1) from the width before theta.
    y=2*a+c
    check(y*M>=1423*(K+1)*c+2)
    total=count=0
    for k in range(2,K+1):
        i=2*a*k//y; j=a*k//y; h=(c-a)*k//y
        if i+j+h!=k-2:continue
        # Upper cutoff (R*M-2)/k, lower cutoff max(x_i*M/(1+r_i))+1/(h+1)
        # max(x_i/(1+r_i)) >= R/(k+1), since sum(1+r_i)=k+1.
        x=y*SS//(k*c)
        l=max(ceil(e*SS,c*f) for e,f in ((2*a,i+1),(a,j+1),(c-a,h+1)))
        shift=ceil(2*SS,k*M)+ceil(SS,(h+1)*M)
        eps=max(isqrt((195*SS)**2*y//(10000*k*c*M))+1,ceil(4*y*SS,10**8*k*c))
        gain=x-l-shift-eps
        if gain>0:total+=gain;count+=1
    return F(total,SS),count
def upper(x):
    return ceil(x.numerator*SS,x.denominator)
def test(M,a,c,z,K,g=None):
    p,q=coeff(M,a,c,z)
    if g is None:g,count=analytic(M,a,c,K)
    else:count='finite'
    print(M,a,c,z,K,count,int(g*SS),upper(p-g),upper(q-g),flush=True)
    check(max(p,q)<g)

if __name__=='__main__':
    print("M a c z(1e-8) K count g(1e-14) p-g(1e-14) q-g(1e-14)")
    test(M0,589,1245,58050000,2400,F(23374,100000))
    test(2**36,589,1245,58050000,3600)
    test(3999999999,841,1778,58065000,4250,F(234153,10**6))
    test(400000000000,841,1778,58065000,6500)
    for H,a,c,z,K in (
        (5*10**12,35,74,58070000,11000),
        (10**13,4729643,10**7,58071500,13000),
        (10**15,4729385,10**7,58075900,56000),
        (10**17,4729330,10**7,58076850,260000),
        (10**18,47293215,10**8,58077000,570000)
    ):
        test(H//3-1,a,c,z,K)
    print("ANALYTIC PASS")
