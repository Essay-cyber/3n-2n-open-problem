from math import isqrt,gcd,prod
from fractions import Fraction as F
def search(L,delta=9):
    for t in range(delta+2,L):
        T=t*(t-1)*(t-delta);h=3*t*t-2*(1+delta)*t+delta
        # smallest A=t-a, other B=t+b,D=t+d
        # 1/a = h/T+1/b+1/d
        for a in range(1,T//h+1):
            if T%a:continue
            r=T//a
            if (r-h)%a:continue
            s=(r-h)//a
            z=s*s-4*r
            if z<0:continue
            d=isqrt(z)
            if d*d!=z or (s+d)%2:continue
            sol=(t-a,t+(s-d)//2,t+(s+d)//2,t)
            for j in (1,delta):
                assert prod(F(c-j,c) for c in sol[:3])==F(t-j,t)**2
            print(sol,flush=True)
if __name__=="__main__":search(30000)
