"""Rigorous rate and finite-witness comparisons with rational intervals."""
from rates import I,F,rates,lg,sq,ck
from audit import examples
def four(b):
    y=rates(b,99);r=24-6*sq(I(15))
    H=-2*b*lg(135)-(1-b)*lg(9*r)-b*lg(112+r)
    A=(H+2*y['h9'])/3
    D=(8+(4+2*b)*lg(3)+2*(1-b)*lg(35)+4*b*lg(17))/3
    z=A+D-4+y['L']+y['loss']
    return dict(P=(H+2*y['h1'])/3,R=A,phi=H,D=D,loss=y['loss'],L=y['L'],threshold=z,cost=4+2*(y['h1']-y['h9'])/3,benefit=y['threshold']-z)
def finite(b,d,five):
    M=b+d;a=2*b-1;n=3*(M+1);B=F(b,M);N=2*b+M+1
    k=lambda p:next(i for i in range(1,100) if p**i>N)-1
    h=-lg(100)+a*lg(F(666,100))+b*lg(F(566,100))+d*lg(F(233,100))
    if five:
        E=(3*(M+1)+2*k(7))*lg(7)+(4*b-2+2*k(11))*lg(11)+(2*b+1+2*k(13))*lg(13)
        ent=-B*lg(B)-(1-B)*lg(1-B)
        L=lg(F(9,98*720))-a*lg(99)+b*lg(9)-M*lg(720)+M*ent
        R=L+2*h-lg(10)
    else:
        E=(4*M+2*b+2*k(3))*lg(3)+(4*b-2+2*k(17))*lg(17)
        L=d*lg(F(32,25))-lg(33)-a*lg(135)-d*lg(9)-lg(6)-(b+1)*lg(112)
        R=L+2*h
    t=(E+R-4*n-1)/n
    print('witness',n,'Dmin, R, necessary h0 exponents, lower certificates',(E/n).show(),(R/n).show(),t.show())
    ck(t.a>(F(67,100) if five else F(32,100)))
if __name__=='__main__':
    center=four(I('0.473'))
    rows=[four(I(F(47290+j,100000),F(47291+j,100000))) for j in range(30)]
    print('units 1e-9, center and full parameter band')
    for k in center:
        x=I(min(r[k].a for r in rows),max(r[k].b for r in rows))
        print(k,center[k].show(),x.show())
    for b,d in examples:finite(b,d,True)
    finite(2028*3**15,2259*3**15,False)
    print('BUDGET PASS')
