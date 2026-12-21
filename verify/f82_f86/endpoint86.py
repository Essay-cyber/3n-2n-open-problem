"""Primitive triple, exact content and the monotone endpoint test in F86."""
from math import lcm,gcd
from fractions import Fraction as F
from cross86 import moments,poles,check
def logfloor(x):
    y=x.numerator.bit_length()-x.denominator.bit_length()
    if x<F(2)**y:y-=1
    check(F(2)**y<=x<F(2)**(y+1))
    return y
def run(a,b,d,ns):
    check(a>=32 and b%2==0)
    vals=[moments(c,a,b,d) for c in poles]
    W=[(-1)**d*(sum(v[:3])-sum(v[3:])) for v in zip(*vals)]
    check(min(W)>0)
    den=lcm(*(z.denominator for z in W))
    p,q,r=(int(z*den) for z in W)
    h=gcd(p,q,r)
    p,q,r=p//h,q//h,r//h
    check(gcd(p,q,r)==1)
    print('a,b,d',a,b,d,'p,q,r bits',*(t.bit_length() for t in (p,q,r)))
    for n in ns:
        x=F(3,2)**n
        L=F(3,4)**n
        A,B,C=4**n*r,2*6**n*(q-r),9**n*(p-2*q+r)
        g=gcd(A,B,C)
        g2,g3=gcd(g,4**n),gcd(g,9**n)
        check(g2*g3==g)
        v2,v3=g2.bit_length()-1,0
        while g3>1:g3//=3;v3+=1
        check(g==2**v2*3**v3)
        I=9**n*(4**n*p+2**(n+1)*q+r)
        Y=F(I,4**n*g)
        check(Y>1 and Y>F(p,4**n))
        def evalG(t):return (A*t**2+B*t+C)/g
        check(evalG(x+L)==Y and 0<evalG(x)<Y)
        check(2*A*x+B>0)
        print('n,v2,v3,floor log2 norm',n,v2,v3,logfloor(Y))
if __name__=='__main__':
    run(35,18,20,[117])
    run(87,44,49,[282,283,284])
    print('ENDPOINT PASS')
