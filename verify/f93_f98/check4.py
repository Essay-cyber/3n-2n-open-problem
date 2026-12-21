from fractions import Fraction as F
from math import prod
from four import poles,hpoly,one,check,den
from pole85 import residues,det3
import cross86

def cramer(C,a,b,d):
    M=[residues([0]*i+[1],a,b,d,C) for i in (0,1,2)]
    r=det3(M)
    return [F(det3(M[:i]+[(0,0,1)]+M[i+1:]),r) for i in range(3)]
def test():
    for k in (21,369,441,525):
        c=[F((k*k-9)**2,4*k*(k-1)*(k-9)),F(k*(k*k-9),3*k*k-20*k+9),F(k)]
        for j in (1,9):
            check((1-j/c[0])*(1-j/c[2])**2==(1-j/c[1])**2)
    for j in (9,81):
        a=prod(F(C-j,C) for C in poles[:3])
        check(a==F(153-j,153)**2)
        print('common product',j,a)
    check(F(387,100)**2<15 and (24+6*F(387,100)*F(199,200))/36>F(13,10))
    check(F(1,1)/(1+F(10,13*112))>F(99,100))
    check(F(1,32)-400*(F(4,112))**38>F(1,33))
    check(F(32,25)**39/33>3)
    check(F(1,135)-F(2,1750)-F(65,1750)**2>F(4,1000))
    check(F(54)<F(74,76)*F(5268,10000)*112)
    check(F(24,76)+112*(F(5271,10000)+F(1,74))+2<65)
    h0=(540+F(5268,10000)*2688-2*(112*F(5271,10000)-24)-2)*F(74,76)
    check(h0>1750 and 540+F(5271,10000)*2688<2100)
    eps=4*66*F(5,4)**2*F(5,8)**39*F(15,17)**69*F(112,128)**36
    check(eps<F(7,10**12) and eps*20000<F(1,10**6))
    check(4*70*F(1,10**6)+2*F(1,10**12)<F(1,2))
    print('bounds PASS')
    old=cross86.solve
    cross86.solve=cramer
    try:
        count=0
        for a,b,d in [(0,0,0),(0,1,2),(1,3,2),(3,4,7),(11,6,7),(35,18,20)]:
            for c in poles:
                N,H,t=hpoly(c,a,b,d)
                h=[F(x,N) for x in H]
                check(residues(h,a,b,d,c)==(0,0,1))
                check(h==cramer(c,a,b,d))
                check(one(c,a,b,d)==cross86.moments(c,a,b,d))
                if d>=2:
                    u=c//9+9;A=8*(c//9-1);M=b+d
                    z=(M+2)*t[d]
                    s=(u+(d+1)*A)*t[d]+(M+1)*t[d-1]
                    v=(4*c*(M+1)+A*d*u)*t[d]+(M*u-d*A)*t[d-1]-M*t[d-2]
                    check(h[0]*z==-h[2]*v and h[1]*z==-h[2]*s)
                count+=1
    finally:cross86.solve=old
    print('exact polynomials and integrals',count,count*3,'PASS')
if __name__=='__main__':test()
