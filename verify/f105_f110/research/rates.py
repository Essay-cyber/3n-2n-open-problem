"""Rational enclosures, no floating-point decisions."""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
def ck(b):
    if not b:raise ArithmeticError('rate bound')
class I:
    def __init__(self,x,y=None):
        self.a=F(x);self.b=self.a if y==None else F(y)
        ck(self.a<=self.b)
    def __add__(self,y):
        y=it(y);return I(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,y):return self+-it(y)
    def __rsub__(self,y):return it(y)+-self
    def __mul__(self,y):
        y=it(y);p=[i*j for i in (self.a,self.b) for j in (y.a,y.b)]
        return I(min(p),max(p))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=it(y);ck(y.a>0);return self*I(1/y.b,1/y.a)
    def __rtruediv__(self,y):return it(y)/self
    def show(self):
        D=10**9
        return (int(self.a*D//1),int(-((-self.b*D)//1)))
def it(x):return x if isinstance(x,I) else I(x)
def sq(x):
    D=10**15
    return I(F(isqrt(int(x.a*D**2)),D),F(isqrt(int(x.b*D**2))+1,D))
@lru_cache(None)
def reduced(x):
    ck(1<=x<=2)
    v=(x-1)/(x+1)
    w=sum(2*v**(2*i+1)/(2*i+1) for i in range(20))
    E=2*v**41/(41*(1-v*v))
    D=10**14
    return I(F(int(w*D),D),F(int((w+E)*D)+1,D))
ln2=reduced(F(2))
@lru_cache(None)
def point(x):
    ck(x>0)
    e=0
    while x<1:x*=2;e-=1
    while x>2:x/=2;e+=1
    return reduced(x)/ln2+e
def lg(x):return I(point(it(x).a).a,point(it(x).b).b)
def rates(b,c):
    t=28*b+1;A=2*b+1;d=sq(t*t-72*b*A)
    u=(t-d)/(2*A);v=(t+d)/(2*A)
    l=2*b*lg(u)+b*lg(1-u)+(1-b)*lg(9-u)
    h=2*b*lg(v)+b*lg(v-1)+(1-b)*lg(9-v)
    phi=-2*b*lg(c)-b*lg(b)-(1-b)*lg(1-b)+b*lg(9)-lg(8*(c-9))
    p,q,r=[(phi+j)/3 for j in [2*l,l+h,2*h]]
    ex=[6+2*b,4*b,2,1,1,1,2*b,2*b,1] if c==100 else [3+10*b,3+2*b,1,3,4*b,2*b,0,0,0]
    D=sum(w*lg(z) for w,z in zip(ex,(2,3,5,7,11,13,19,47,113)))/3
    L=2*(1+2*b)/(3*ln2)
    loss=(2-4*(1+b)/3)*lg(3)
    return dict(u=u,v=v,h1=l,h9=h,phi=phi,P=p,Q=q,R=r,D=D,L=L,loss=loss,threshold=r+D+L+loss-4,cap=4-r)
if __name__=='__main__':
    for c in (100,99):
        print('C',c,'center; full band, units of 1e-9')
        center=rates(I('0.473'),c)
        rows=[rates(I(F(47290+j,100000),F(47291+j,100000)),c) for j in range(30)]
        for k in center:
            x=I(min(z[k].a for z in rows),max(z[k].b for z in rows))
            print(k,center[k].show(),x.show())
            if k=='threshold':
                ck(x.a>(F('9.98') if c==100 else F('8.02')))
    print('RATES PASS')
