"""F118, Python 3.10+, standard library. Directed log and two-carry routines from F46."""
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
CONFIG={}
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

sets=[
(201326692,600,".20231",(680910000,433316605,1202314797),".39168",(478335000,400500000,1391678689),".22317"),
(12000000000,1300,".20048",(682076201,432567897,1200472214),".38766",(480862981,399997617,1387657905),".22117"),
(500000000000,4400,".19996",(682400435,432359080,1199960301),".38713",(480862981,399997617,1387657905),".22066"),
(100000000000000,7400,".19979",(682508963,432288394,1199788291),None,None,None)]
print('H test active p_upper A_upper gain_lower slack_lower (units 1e-15)')
for H,K,span,trip,d,u,t in sets:
    CONFIG['x']=(H,K,None,None)
    rows=[('span',span,trip,None)]
    if d:rows += [('2',d,u,F(3,4)),('high',t,(630317098,420211302,1239184515),F('.68'))]
    for key,threshold,vec,z in rows:
        p,a,c,g,num=bounds('x',*vec)
        target=1+F(threshold)
        rhs=target if z is None else lower2(F(3,2)/z)
        gap=min(c-p,target-p,rhs-a-max(0,c-target))
        print(H,key,num,upper15(p),upper15(a),floor15(g),floor15(gap))
        check(gap>F(1,10**9))
        # Validate the signs of the log derivatives for all rounded exponents.
        j,b,c=(F(v,UNIT) for v in vec);v=1-b;e=F(6,H)
        check(min(j,b,v)-e>F('.35') and (1+j)*c/3+F(1,H)<2)
        for y,sg in [(F(1,20),1),(F(19,20),-1)]:
            for dj in [j-e,j]:
                for db in [b-e,b]:
                    for dd in [v-e,v]:
                        check(sg*(dj/y-db/(1-y)-dd/(9-y))>0)
                        check(sg*(8*dj/(1+8*y)+db/y-dd/(1-y))>0)
def lo(x):return log(F(x))[0]
def hi(x):return log(F(x))[1]
def pos(name,x):
    print(name,floor15(x));check(x>0)
print('slacks lower, units 1e-15')
M0=44739275
H=201326692
M=H//3-1
check(M==67108896 and 134217828+2**26==H)
ell=3*lo(F(4,3))
check(F('.6112')<1 and M*(1-F('.6112')/3)-1>M0)
check(3**16<2048*2**15 and 3**200<2**317)
check((4**100)*2048>3**100*2**52)
pos('high-switch',F('1.1608')+(3+F(5,M))*lo('.68'))
pos('future-kink',ell-F('1.18')*hi(F(3,2)))
pos('weight',F('1.646')+(3+F(5,M))*lo('.578'))
pos('two-cap',F('1.18')-F('.39168')*(3+F(5,M)))
pos('future-upper',F('1.70')*lo(3)-F('1.646')-F('1.18')*hi(F(6,5)))
pos('exact-side',ell-F('1.70')*hi(F(3,2)))
pos('future-maximum',F('1.53')*lo(3)+F('.124948')*(1+F('1.53')/3-F(1,M))-F('1.646')-F('1.18')*hi(F(6,5)))
pos('future-side',ell-F('1.53')*hi(F(3,2))-F('.124948')*(1+F('1.53')/3+F(1,M))-hi(8)/M)
pos('future-kink-full',ell-F('1.18')*hi(F(3,2))-F('.124948')*(1+F('1.18')/3+F(1,M))-hi(8)/M)
pos('grid-total',F('.124948')-F('1.776592')+F('1.63165')+F('.0182')*lo(3))
pos('narrow',F('1.63165')+F('.125241')-F('.145')-F('1.61189')-hi(2)/M0)
check(F('.019701')==F('1.776592')-F('1.63165')-F('.125241'))
pos('past-gap',ell-F('.019701')-F('.6112')*(hi(4)-F('.019701')/3)-(hi(8)+F('.019701'))/M)
pos('past-eps',F('1.61189')-(3+F(5,M0))*hi(F(4,3))-hi(2)/M0)
pos('first-run',F('.0958')*(1-F('.09283')/3)-F('.09283')-(11+hi(2*M)/lo(3))/M)
pos('hole',F('.09284')-F('.0958')*(1-F('.09284')/3)-(1+2*hi(2*M)/lo(3))/M)
pos('fake-interval',3*lo(2)+F('.145')-F('1.776592')-F('.4478')-hi(2)/M0)
pos('fake-error',F('.145')-F('.144777426')-hi(2)/M0)
pos('fake-upper',3*lo(F(3,2))-F('.4478')-hi(2)/M0)
pos('no-large',F('.57281')+F('.0182')*lo(3)-F('.59280'))
pos('fake-full',F('1.63165')-F('.914')-hi(2)/M0)
pos('aux-3',F('.054')*lo(3)-(2*hi(2*M)+4*hi(3))/M)
pos('row3',F('.114')*lo(3)-(9*hi(3)+2*hi(3*M))/M-F('.12524'))
pos('row3-tail',F('.294')*lo(3)-(9*hi(3)+2*hi(3*M))/M-F('.32299'))
pos('origin-v3',F('.12524')-F('.0144')*F('1.632')/ell-F('.0892')*hi(3))
pos('column-size',F('.293761')-F('.18')*(F('1.632')+hi(F(3,2))/M))
pos('den-2',F('.000001')-2*hi(3*M)/M)
pos('row-tag',F('.8')-F(5,M)-max(F('1.95')*rt(F(2,M))[1],F('.00000008'))-F('.7996'))
pos('shared-line',F('.7996')+F('.12524')-2*(F('.16')+F('.293761')+F('.000001'))-hi(2)/M)
pos('tail-price',F('.32299')-F('.293761')-F('.0292'))
pos('comparison',F('.0292')-F('.0144')*F('1.632')/ell)
check(M*9283//100000==6229718)
check(min(t*6112//10000-ceil(t*9284,100000)+1 for t in (M,M+1))==34786568)
check((M+2)*51836//100000==34786568)
print('predecessors',M*9283//100000,'absent',M*6112//10000-ceil(M*9284,100000)+1)
pos('aux-min',F('.054')-F(2,M0)-2*hi(2*M0)/(M0*lo(3)))
pos('tag468',F('.468')-max(F('1.95')*rt(F('1.468')/M0)[1],F('.00000008'))-F('.4676'))
pos('tag-action',F('.4676')+F('.125241')-F('.59280'))
pos('tag447',F('.4478')-F('.447')-max(F('1.95')*rt(F('1.447')/M0)[1],F('.00000008')))
print('F118 BOUNDS PASS')



