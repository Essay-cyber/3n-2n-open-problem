"""Rational certificates. All decimal printing follows exact checks."""
from math120 import F,lo,hi
h=F(1,2)
def f(t,lower):
    L,U=(lo,hi) if lower else (hi,lo)
    return h*L(h)-t*U(t)-(h-t)*U(h-t)
def rho(t):
    return 8*(h-t)/t
def bounds(lam,left,right):
    l,t=F(left),F(right)
    assert 2*f(l,False)-(F(1,3)-l+lam)*lo(8)<0
    assert 2*f(t,True)-(F(1,3)-t+lam)*hi(8)>0
    small,big=rho(t),rho(l)
    r=(F(1,3)-t)*lo(8)-f(t,False)
    ell=hi(F(4,3))
    inv=1/lo(small**2/8)
    assert small>29 and r>F('0.20856') and 3*r>2*ell
    assert 1/(4*(small**2-1))<F('0.000295')
    print('lambda',lam,'t in',left,right)
    print('rho=%.10f invbeta=%.10f r=%.10f gain_bound=%.11f'%(small,inv,r,1/(4*(small**2-1))))
    if lam==0:
        assert r>F('.24583245')
        assert 1/(4*(small**2-1))<F('.000225887')
        assert 1/(4*small**2)<F('.000225683')
        assert F('.42173831')<lo(8)/hi(big**2/8)<hi(8)*inv<F('.42173832')
        mlo=(1-8/small**2)**2/(2*hi(big**2/8)*big**2)
        mhi=(1-8/big**2)**2*inv/(2*small**2)
        assert F('.00009022548')<mlo<mhi<F('.00009022550')
        print('mean=%.12f shift=%.10f'%(mlo,inv*hi(8)))
        s=(F(1,6)-l)*hi(8)+F('.051')
        assert s<F('.1962') and 4*r>5*F('.1962')
        assert 6*r-5*ell>F('.0365')
        assert 2*r-ell-F('.1962')>F('.0077')
        print('stride exponent upper %.11f, margins %.9f %.9f %.9f'%(s,4*r-5*F('.1962'),6*r-5*ell,2*r-ell-F('.1962')))
        assert (F(1,6)-t)*lo(8)+F('.05880')>4*((F(1,3)-l)*hi(8)-f(l,True))/5
for args in [(F(0),'.09689248938745','.09689248938746'),
             (F(1,80),'.10223738296137','.10223738296138'),
             (F(1,40),'.10773289509429','.10773289509430')]:
    bounds(*args)
def run5(lam,L,T,s):
    bounds(lam,L,T)
    l,t=F(L),F(T)
    rl=(F(1,3)-t)*lo(8)-f(t,False)
    rh=(F(1,3)-l)*hi(8)-f(l,True)
    dl=lo(F(3,2))-hi(8)/6-s
    dh=hi(F(3,2))-lo(8)/6-s
    gl=6*rl-5*hi(F(4,3))
    gh=6*rh-5*lo(F(4,3))
    assert gl-4*dh>F('.0000279') and 5*dl-gh>F('.0000635')
    print('sigma',s,'Delta %.12f gamma %.12f margins %.12f %.12f'%(dl,gl,gl-4*dh,5*dl-gh))
run5(F(0),'.09689248938745','.09689248938746',F('.051'))
run5(F(163,40000),'.09861877559056','.09861877559057',F('.0588'))
tau=F('.18')
s=F('.0005')
slack=f(tau,True)+tau*lo(8)-hi(2)
cost=s*(1+hi(2*F('.682')/s))
cap=lo(F(3,2))-tau*hi(8)-s*hi(72)-F('.0289')
assert slack>F('.00786') and cost<F('.00446') and cap>F('.000127')
assert F('.0641')-s*hi(72)>F('.06196')
print('block margin %.10f cost %.10f spare %.10f'%(slack,cost,cap))
print('proof128 PASS')
