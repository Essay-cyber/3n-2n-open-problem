"""F46--F48. Python 3.10+, no external packages. Run next to params46.json."""
from pathlib import Path
import json
from functools import lru_cache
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
@lru_cache(None)
def log(x):
    x=F(x)
    check(x>0)
    k=x.numerator.bit_length()-x.denominator.bit_length()
    a=x/(F(2)**k)
    if a<1:k-=1;a*=2
    a,b=log1(a)
    return a+min(k*L2,k*U2),b+max(k*L2,k*U2)



UNIT=10**9
S=10**15
CONFIG={'a':(134217828,400,F(289,500),F(5,3)),
        'b':(12000000000,1300,F(29,50),F(83,50))}
DEF=F(1586,1000)
def ceil(x,y):
    return -(-x//y)
def floor15(x):
    return x.numerator*S//x.denominator
def upper15(x):
    return -floor15(-x)
def lower2(x): # x >=1
    check(x>=1)
    return log(x)[0]/U2
def upper2(x):
    check(x>=1)
    return log(x)[1]/L2
def prime(H,K,J,B,C):
    R=UNIT+J;D=UNIT-B
    check(R*C*H>=3*UNIT**2*(1423*(K+1)+3))
    g=count=0
    for k in range(2,K+1):
        t=[(k*x)//R+1 for x in (J,B,D)]
        if sum(t)!=k+1:continue
        l=max(ceil(x*S,UNIT*y) for x,y in zip((J,B,D),t))
        u=R*S//(k*UNIT)
        loss=ceil(9*UNIT*S,C*H*k)
        r=isqrt((195*S)**2*R*3//(10000*C*H*k))+1
        err=max(r,ceil(4*R*S,10**8*k*UNIT))
        gain=u-l-loss-err
        if gain>0:
            g+=gain
            count+=1
    return F(g,S),count
def bounds(name,J,B,C):
    H,K,_,_=CONFIG[name]
    j,b,c=[F(i,UNIT) for i in (J,B,C)]
    d=1-b;R=1+j
    check(all(F(36,100)<x<1 for x in (j,b,d)) and 1<=c<=F(151,100))
    g,count=prime(H,K,J,B,C)
    V=10*j+9*b+d;W=9*j+8*b-R
    v0,v1=rt(V*V-36*j*R)
    w0,w1=rt(W*W+32*b*R)
    l,u=18*j/(V+v1),18*j/(V+v0)
    r,t=(W+w0)/(16*R),(W+w1)/(16*R)
    check(0<l<=u<1 and 0<r<=t<1)
    E=R*log(R)[1]-sum(x*log(x)[0] for x in (j,b,d))
    P=E+j*log(u)[1]+b*log(1-l)[1]+d*log(9-l)[1]
    Q=E+b*log(t)[1]+d*log(1-r)[1]+j*log(1+8*t)[1]
    check(min(P,Q)>g)
    e=(60+2*log(2*H+1)[1])/H
    common=log(3)[1]*max(0,1-2*(j+d)*c/3)+e
    p=((P-g)*c/3+common)/L2
    a=((Q-g)*c/3+common)/L2
    return F(upper15(p),S),F(upper15(a),S),c,g,count
def affine(p,a,c,x,y,z,w):
    # lower bounds for the slack at the two endpoints
    f=upper2(w)
    q=lower2(F(3,2)/z)
    return min(c-p,x-p,*(q-f*(v-1)-a-max(0,c-v) for v in (x,y)))
def weights(rows,name):
    H,K,z,w=CONFIG[name]
    x=F(1)
    worst=F(1)
    print('# weight',name,'H',H,'K',K,'z',z,'w',w)
    print('# index left right p(up) a(up) g(down) segments slack(down); units 1e-15')
    for i,(J,B,C,T) in enumerate(rows):
        p,a,c,g,num=bounds(name,J,B,C)
        y=F(T,UNIT)
        check(y>x)
        gap=affine(p,a,c,x,y,z,w)
        print(i+1,floor15(x),floor15(y),upper15(p),upper15(a),floor15(g),num,floor15(gap))
        check(gap>0)
        x=y
        worst=min(gap,worst)
    check(x==DEF)
    check(upper2(3)+F(1,H)<DEF)
    print("WEIGHT PASS",name,len(rows),floor15(worst))
def singles(rows):
    actual=[]
    for name,Z,J,B,C,T in rows:
        z=F(Z,10**6);x=F(T,UNIT)
        p,a,c,g,num=bounds(name,J,B,C)
        gap=affine(p,a,c,x,DEF,z,F(1))
        print('step',name,Z,T,upper15(p),upper15(a),floor15(g),num,floor15(gap))
        check(gap>0)
        actual.append((name,Z,T))
    # Use integers for the actual check, including the 1.3877 endpoint.
    required=[('a',600000,105700),('a',650000,120300),('a',728700,122900),('a',750000,139300),
              ('b',600000,103300),('b',650000,120000),('b',730750,122473),('b',740000,138500),
              ('b',750000,138770),('b',800000,146000)]
    check(sorted(actual)==sorted((n,z,t*10000) for n,z,t in required))
    print('STEP PASS')
def ternary():
    for name,B,R in [('a',381120000,3268),('b',380780000,3258)]:
        p,a,c,g,num=bounds(name,B,B,1500000000)
        t=F(10000,10000-R)
        gap=min(t-p,c-p,t*lower2(F(3,2))-a-max(0,c-t))
        print('ternary',name,R,upper15(p),upper15(a),floor15(g),num,floor15(gap))
        check(gap>0)
    print('TERNARY PASS')
if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('params46.json').read_text('utf8'))
    for n in CONFIG:
        weights(data[n],n)
    singles(data['single'])
    ternary()


def short_range():
    # From the earlier exact window certificate we use ||x_n||>2^-41 for n>=100 in that range.
    check(3**16<2048*2**15)
    check(F(4,5)**256<F(1,2**41))
    check(F(5,3)*F(4,5)**256<F(1,2**41))
    check(F(289,500)**5*F(5,3)**3<F(4,5)**5)
    check(F(2,3)**12<F(5,6)**25 and F(5,6)**256<F(1,2**41))
    check(F(3,2)**5<2**3)
    check(4*3**5<4**5)
    for n in range(5,513):
        q=2**n;x=3**n
        for y in (x//q,x//q+1):
            a=(y&-y).bit_length()-1
            b=0;k=y
            while k%3==0:b+=1;k//=3
            v=F(abs(q*y-x),q)
            check(10000*b<3268*n and n-b>=5)
            check(v>F(289,500)**n*F(5,3)**a*F(1250,289)**b)
            for z,t in [(6000,57),(6500,203),(7287,229),(7500,393)]:
                if 1000*a>=t*n:check(v>F(z,10000)**n)
    print('SHORT PASS 5..512, both integers; 513..134217827 uses the F44 zero-hit window log')
    for z,c in ((728700,4157),(730750,3752),(740000,1937)):
        check(upper2(F(750000,z))<F(c,10**5))
    print('CLUSTER PASS')
if __name__=='__main__':
    short_range()

