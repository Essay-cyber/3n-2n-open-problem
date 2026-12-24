"""F120. Directed arithmetic from F119, using only Python integers and fractions."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,comb,lcm
def check(v):
    if not v: raise ArithmeticError("bound failed")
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



def lo(x):return log(x)[0]
def hi(x):return log(x)[1]
def floor(x):return x.numerator//x.denominator
def down(x):return floor(x*10**9)
def up9(x):return -down(-x)
def margin(label,x):
    print(label,down(x))
    check(x>0)
M=715827915
H=2**31+100
ell=3*lo(F(4,3));ellu=3*hi(F(4,3));L3=lo(3);U3=hi(3);L6=lo(6);U6=hi(6)
