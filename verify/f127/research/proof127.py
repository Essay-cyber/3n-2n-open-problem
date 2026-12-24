"""Directed rational proof checks. Python 3.10+."""
from math120 import F,lo,hi,H,check,floor
def f(x):return F(str(x))
def show(name,x):
    print(name,'in units of 1e-12',floor(x*10**12),-floor(-x*10**12))
def ent(c,x):
    return c*lo(c)-x*hi(x)-(c-x)*hi(c-x),c*hi(c)-x*lo(x)-(c-x)*lo(c-x)
def run():
    t=F(1,H);L=hi(H)/H;l=lo(2);u=hi(2);a=lo(3);b=hi(3)
    z=2*(L/l+2*t)
    # Sieve and common binary modulus
    k0=F(1,2)-3*(z+t)
    k1=F(1,2)+4*t+L/l
    check(k0>f('.4999998') and k1<f('.5000001'))
    v0=F(1,6)-t;v1=F(1,6)+t
    r0=k0*l+v0*a;r1=k1*u+v1*b
    show('2,3 combined lower',r0);show('2,3 combined upper',r1)
    check(r0>f('.5296753') and r1<f('.5296759'))
    check(r0+f('.16348')>u+u*t)
    check(r0+f('.16662')-u>f('.00314'))
    check((F(19,60)-3*t)*l+v0*a+f('1.06217')*(F(1,3)-2*t)-u>f('.06349'))
    # Original h=1 or 6 h's.
    for h,p in [('.00000','.10687'),('.02780','.13467')]:
        check(r0+f(p)>u-2*f('.02831')+f(h)+hi(100)*t)
    check(5*f('.02776')>f('.13467'))
    # Alternate cut, m=floor(.1475 n).
    c=F(1,2);x=f('.1475');ll,rr=ent(c,x)
    low=(F(1,3)-x)*lo(8)-rr-12*t-3*L
    upp=(F(1,3)-x+2*t)*hi(8)-ll+12*t+3*L+hi(30)*t
    show('alternate R rate lower',low);show('alternate R rate upper',upp)
    check(low>f('.08314') and upp<f('.08316'))
    check((x-t)/(8*(c-x+3*t))>F(1,30) and (x/(8*(c-x)))<F(1,12))
    check(r0>u-2*f('.08314')+hi(100)*t)
    # Small-error modified coefficient family
    small=lo(F(3,2))-3*(F(1,6)+z+t)*u-f('.05880')
    show('small family free rate lower',small)
    check(small>f('.00009')+hi(32)*t)
    check(f('.16671')/lo(F(H,3))*3<f('.026'))
    check(2*f('.16671')/lo(F(H,3))<1)
    check(3*(F(1,6)-z-t)*l>f('.34657'))
    check(lo(F(4,3))>f('.28768') and f('.346595')-f('.28768')+hi(4)*t<f('.318249'))
    # Simultaneous digit stability
    w=f('.06')
    check(hi(4)*t+2*f('.02835')-w<-f('.00328'))
    check(f('.16662')-f('.0015')-f('.00010')>f('.02836')+2*f('.0015'))
    per=6*(f('.00001')*u+L)*(1+u/lo(H))
    check(per<f('.00005') and 6*hi(2*H)*t<f('.000001'))
    check(f('.16662')/6-hi(2*H)*t>f('.02776'))
    check((f('.16671')+f('.000001'))/6+hi(2*H)*t<f('.02780'))
    check(f('.02831')-f('.02780')>hi(8)*t)
    # Larger-error model: unchanged P congruences, m=0.18 n.
    x=f('.18');ll,rr=ent(c,x)
    check(ll-12*t-3*L>f('.3266'))
    check(f('.3266')-(F(1,3)-x+2*t)*hi(8)>f('.007'))
    step=(1-3*x)*l-f('.16671')-f('.000001')-f('.08')*b-hi(3)*t
    show('wide model minus log step / n lower',step)
    check(step>f('.0641') and step>w+f('.004')+hi(8)*t)
    check(f('.16671')+f('.000001')+v1*b+hi(64)*t<f('.35'))
    check(f('.16662')-hi(2)*t>f('.16660'))
    # Room for a simultaneous odd lift in a different neighborhood.
    check(f('.35')<lo(F(3,2)))
    def chi(x):
        l0,h0=ent(F(1,2),x)
        return 2*l0-(F(1,3)-x)*hi(8),2*h0-(F(1,3)-x)*lo(8)
    A=f('.09689248938');B=f('.09689248940')
    check(chi(A)[1]<0<chi(B)[0])
    check(1/(2*hi((c-A)/A)+hi(8))>f('.20281'))
    check(1/(2*lo((c-B)/B)+lo(8))<f('.20282'))
    for t0 in [f('.09'),f('.1')]:
        # bounds for ln(Q R^2)/n; C estimate absorbs floor in m.
        er=2*(12*t+3*L+hi(40)*t)+2*t*hi(8)
        l0,h0=chi(t0)
        show('chi '+str(t0),l0)
        if t0==f('.09'):check(h0+er<-f('.03460'))
        else:check(l0-er>f('.01519'))
    check((f('.09')-t)/(8*(c-f('.09')+3*t))>F(1,40))
    check(f('.10')/(8*(c-f('.10')))<F(1,12))
    check((F(1,3)-f('.1'))*lo(8)-ent(c,f('.1'))[1]-12*t-3*L>f('.2349'))
    check((F(1,3)-f('.09')+2*t)*hi(8)-ent(c,f('.09'))[0]+12*t+3*L+hi(40)*t<f('.27031'))
    check(lo(F(4,3))-f('.27031')>hi(100)*t)
    check(hi(100)*t<f('.00001'))
    check(f('.01519')-hi(100)*t>f('.01518'))
    check((F(1,3)-f('.1'))*lo(8)-hi(F(4,3))>f('.1975'))
    check((f('.16671')+6*hi(2*H)*t+f('.08')*b)<f('.25462'))
    print('F127 rational inequalities PASS')
if __name__=='__main__':run()
